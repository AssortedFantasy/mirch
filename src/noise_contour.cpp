#include "noise_contour.hpp"
#include "error.hpp"
#include "magnetics.hpp"
#include "wide_float.hpp"
#include "node_groups.hpp"
#include "ac_ports.hpp"

#include <algorithm>
#include <complex>
#include <cmath>
#include <numbers>

namespace mirch {
namespace {
using Complex = std::complex<long double>;

// A voltage measurement tests the node pair with a unit current.
// A current measurement puts a unit voltage in series with that part.
struct Port {
    int p,n;
    const Device* part=nullptr;

    Port(const Circuit& c,const Query& q) : p(q.index),n(q.negative) {
        if (!q.current) return;
        if (q.device_current>=0) part=&c.devices[q.device_current];
        else for (const auto& d:c.devices) if (d.branch==q.index) {
            part=&d;
            break;
        }
        if (!part) throw Error("E_NOISE_PROBE",q.name+" has no branch to sense");
        p=part->pin[0];
        n=part->pin[1];
    }
};

// A degree-two node makes the two branch currents equal up to sign,
// including their direct thermal terms. Independent I sources are open
// for these fluctuations. Collapse entire chains, including the return.
NodeGroups current_paths(const Circuit& c) {
    struct Pair { int count=0, first=-1, second=-1; };
    vector<Pair> incident(c.nodes+1);
    NodeGroups path(c.devices.size());
    for (size_t i=0;i<c.devices.size();++i) {
        const auto& d=c.devices[i];
        if (d.kind==Kind::I || d.kind==Kind::K) continue;
        for (int pin:{d.pin[0],d.pin[1]}) {
            auto& pair=incident[pin+1];
            if (++pair.count==1) pair.first=i;
            else pair.second=i;
        }
    }
    for (const auto& pair:incident) if (pair.count==2)
        path.join(pair.first,pair.second);
    return path;
}

// On the nonzero imaginary axis a lossless mode has zero voltage and
// zero current at every resistor. Merge ideal voltage sources into KCL
// supernodes, leaving the resistors as voltage equalities only. In any
// homogeneous equation with one unknown left, that unknown must be zero.
// Keeping separate winding currents matters: an open winding can have
// nonzero induced voltage, and a shorted winding can carry current.
//
// For a reciprocal transform, short a voltage probe or open the input
// ammeter. In the signal-null test, impose only the probe null and omit
// KCL at the ends of the unknown driving current. With a drive resistance
// but no probe, disconnect the entire series branch (zero source current).
bool equal_potentials(const Circuit& c, const Port* probe=nullptr,
                      const Device* drive=nullptr) {
    const int offset=c.nodes+1;
    NodeGroups wires(offset);
    for (const auto& d:c.devices) {
        switch (d.kind) {
        case Kind::R:
            if (d.model.noiseless || !(d.value>0)) return false;
            break;
        case Kind::V:
            if (!probe || probe->part!=&d) wires.join(d.pin[0]+1,d.pin[1]+1);
            break;
        case Kind::C: case Kind::L:
            if (!(d.value>0)) return false;
            break;
        case Kind::I: case Kind::K: break;
        default: return false;
        }
    }
    if (probe && !probe->part && !drive) wires.join(probe->p+1,probe->n+1);
    int p=-1,n=-1;
    if (drive && probe) {
        p=wires.find(drive->pin[0]+1);
        n=wires.find(drive->pin[1]+1);
        if (p==n) return false;
    }

    // Node rows enforce KCL, device rows enforce the branch laws.
    // Unknowns are node potentials and C/L currents, respectively.
    struct Row { int left=0, last=0; };
    struct Unknown { vector<int> rows; bool zero=false; };
    vector<Row> rows(offset+c.devices.size());
    vector<Unknown> vars(rows.size());
    auto term=[&](int row,int var) {
        vars[var].rows.push_back(row);
        ++rows[row].left;
        rows[row].last^=var; // XOR leaves the last unknown in O(1)
    };
    for (int k=0;k<int(c.devices.size());++k) {
        const auto& d=c.devices[k];
        if (d.kind==Kind::K && d.value) {
            auto [i,j]=d.windings;
            term(offset+i,offset+j);
            term(offset+j,offset+i);
            continue;
        }
        bool storage=d.kind==Kind::L || d.kind==Kind::C;
        if (!storage && !(d.kind==Kind::R && !drive)) continue;
        int a=wires.find(d.pin[0]+1), b=wires.find(d.pin[1]+1);
        int branch=offset+k;
        if (storage) term(branch,branch);
        if (a==b) continue;
        for (int i:{a,b}) {
            term(branch,i);
            if (storage && i!=p && i!=n) term(i,branch);
        }
    }
    vector<int> queue;
    auto zero=[&](int i) {
        if (!vars[i].zero) {
            vars[i].zero=true;
            queue.push_back(i);
        }
    };
    if (drive && probe && (!probe->part || probe->part->kind==Kind::V)) {
        // Use the common probe potential as the voltage reference.
        zero(wires.find(probe->p+1));
        zero(wires.find(probe->n+1));
    } else {
        zero(0);
        if (drive && probe) zero(offset+int(probe->part-c.devices.data()));
    }
    for (const auto& row:rows) if (row.left==1) zero(row.last);
    for (size_t k=0;k<queue.size();++k) {
        int i=queue[k];
        for (int j:vars[i].rows) {
            auto& row=rows[j];
            row.last^=i;
            if (--row.left==1) zero(row.last);
        }
    }
    for (int i=0;i<offset;++i)
        if (!vars[wires.find(i)].zero) return false;
    // Even at zero voltage a rank-deficient winding block can carry a
    // current. Prove that no such current could balance a Norton drive.
    if (drive && probe) for (int k=0;k<int(c.devices.size());++k)
        if (c.devices[k].kind==Kind::L && !vars[offset+k].zero) return false;
    return true;
}

// With a single noisy resistance, the signal and thermal source enter
// through the same port if the input is a parallel current or a series
// voltage. No output may include the ideal source side of the resistor.
// Then the input PSD is constant wherever the transfer is nonzero. If a
// null would force all node voltages equal, that would leave the Norton
// drive unbalanced, so even a large phase swing cannot hide a zero.
bool single_loss(const Circuit& c,const Device& input,const Port& port) {
    const Device* resistor=nullptr;
    for (const auto& d:c.devices) if (d.kind==Kind::R) {
        if (resistor) return false;
        resistor=&d;
    }
    if (!resistor) return false;
    int a=resistor->pin[0],b=resistor->pin[1];
    int p=input.pin[0],n=input.pin[1];
    if (input.kind==Kind::I) {
        // The resistor current itself includes the generator directly.
        if (port.part==resistor || !((p==a && n==b) || (p==b && n==a))) return false;
    } else {
        // Eliminate the node between source and resistor.
        if ((p<0)==(n<0)) return false;
        int tap=std::max(p,n);
        if (a!=tap && b!=tap) return false;
        for (const auto& d:c.devices) {
            if (&d==&input || &d==resistor || d.kind==Kind::I || d.kind==Kind::K) continue;
            if (d.pin[0]==tap || d.pin[1]==tap) return false;
        }
        // At zero series current the remaining network would have to
        // support a nonzero voltage with neither resistance nor drive.
        if (port.part==&input || port.part==resistor)
            return equal_potentials(c,nullptr,resistor);
        if (port.p==tap || port.n==tap) return false;
    }
    return equal_potentials(c,&port,resistor);
}

// At complex frequency in Hz, evaluate the driving-point impedance
// (node voltage) or admittance (short-circuit current) at this port.
struct Response {
    const Circuit& c;
    const System& system;
    const Query& q;
    const Port& port;
    Stats& stats;
    Linear solve;
    Entries matrix;

    Response(const Circuit& c,const System& s,const Query& q,const Port& port,Stats& stats)
        : c(c), system(s), q(q), port(port), stats(stats) {}

    // Opposing winding fluxes can cancel nearly all the terminal
    // response. Correct the unit-current solve against dF + s dQ before
    // rounding each self and mutual impedance to binary64.
    void refine_voltage(Vec& x,double real,double omega) {
        using Wide=detail::DoubleDouble;
        vector<Wide> residual(x.size());
        if (q.index>=0) residual[2*q.index]=1;
        if (q.negative>=0) residual[2*q.negative]+=-1;
        auto subtract=[&](int i,int j,Wide g,Wide b) {
            residual[2*i]+=b*x[2*j+1]-g*x[2*j];
            residual[2*i+1]+=-b*x[2*j]-g*x[2*j+1];
        };
        for (auto [i,j,g]:system.df) subtract(i,j,g,0);
        for (auto [i,j,h]:system.dq) subtract(i,j,Wide(h)*real,Wide(h)*omega);
        Vec dx(x.size());
        for (size_t k=0;k<dx.size();++k) dx[k]=double(residual[k]);
        solve.resolve(dx,stats);
        for (size_t k=0;k<x.size();++k) x[k]+=dx[k];
    }

    Complex operator()(long double sigma,long double freq) {
        ++stats.steps;
        matrix.clear();
        const double real=double(2*std::numbers::pi_v<long double>*sigma);
        const double omega=double(2*std::numbers::pi_v<long double>*freq);
        append_ac_matrix(system,omega,matrix);
        if (sigma) for (auto [i,j,value]:system.dq) {
            if (!std::isfinite(real*value) || (real*value==0 && value!=0))
                throw Error("E_NOISE_RANGE","Real contour stamp outside floating-point range");
            matrix.push_back({2*i,2*j,real*value});
            matrix.push_back({2*i+1,2*j+1,real*value});
        }
        Vec x(2*c.size());
        Complex y{};
        bool norton=port.part && (port.part->kind==Kind::R || port.part->kind==Kind::C);
        if (norton) {
            // A unit series source on a passive with no MNA branch
            // unknown is equivalent to a parallel current source y.
            const auto& d=*port.part;
            y=d.kind==Kind::R ? Complex{1.L/d.value} :
                               Complex(real,omega)*static_cast<long double>(d.value);
            auto inject=[&](int node,Complex value) {
                if (node<0) return;
                x[2*node]+=double(value.real());
                x[2*node+1]+=double(value.imag());
            };
            inject(port.p,y);
            inject(port.n,-y);
        } else if (port.part) {
            x[2*port.part->branch]=1;
        } else {
            if (q.index>=0) x[2*q.index]=1;
            if (q.negative>=0) x[2*q.negative]-=1;
        }
        solve.solve(matrix,x,stats);
        if (auto z=checked(x,real,omega,norton,y)) return *z;
        refine_voltage(x,real,omega);
        if (auto z=checked(x,real,omega,norton,y)) return *z;
        throw Error("E_RESIDUAL","Noise contour power balance failed for "+q.name);
    }

    std::optional<Complex> checked(const Vec& x,double real,double omega,bool norton,Complex y) const {
        auto read=[&](int i) {
            return i<0 ? Complex{} : Complex{x[2*i],x[2*i+1]};
        };
        Complex z=read(port.p)-read(port.n);
        if (q.current) z=norton ? y*(1.L-z) : -read(port.part->branch);
        // The driving-point admittance at unit voltage equals the sum
        // of conjugate voltage times current over the network. Use this
        // form to recover a small dissipative component without subtracting
        // nearly equal currents. Cross-check against the terminal response.
        long double loss=0, electric=0, magnetic=0, scale=0;
        const double frequency=std::hypot(real,omega);
        for (const auto& d:c.devices) {
            if (d.kind==Kind::R || d.kind==Kind::C) {
                Complex a=read(d.pin[0]), b=read(d.pin[1]);
                auto u=a-b;
                if (port.part==&d) u-=1.L;
                if (q.current) scale+=(std::abs(a)+std::abs(b)+(port.part==&d)) *
                    (d.kind==Kind::R ? 1.L/d.value : frequency*d.value);
                if (d.kind==Kind::R) loss+=std::norm(u)/d.value;
                else electric+=std::norm(u)*d.value;
            } else if (d.kind==Kind::L) magnetic+=std::norm(read(d.branch))*d.value;
            else if (d.kind==Kind::K && d.value) {
                // Both off-diagonal entries of the real symmetric L matrix.
                auto [i,j]=d.windings;
                auto a=read(c.devices[i].branch), b=read(c.devices[j].branch);
                magnetic+=2.L*mutual_inductance(c,d)*(std::conj(a)*b).real();
            }
        }
        long double power=loss+real*(electric+magnetic);
        if (q.current) {
            Complex work{power,omega*(electric-magnetic)};
            // Current recovery can subtract large node terms in KCL,
            // especially far below an RC corner. Bound that roundoff
            // against the terms before summation.
            if (!(std::abs(work-z)<=1e-8L*std::abs(work)+1e-14L*scale))
                throw Error("E_RESIDUAL","Noise contour complex power balance failed for "+q.name);
            return work;
        }
        if (!(std::abs(power-z.real()) <= 1e-8L*power + 1e-14L*std::abs(z))) return {};
        // A direct imaginary-axis integral uses the dissipated power.
        // Nearly identical windings can lose bits in the voltage difference.
        return real ? z : Complex{power,z.imag()};
    }
};

struct Integral {
    long double value=0, magnitude=0;
    void add(Complex z,Complex weight) {
        value += (z*weight).real();
        magnitude += std::abs(weight)*std::abs(z);
    }
    bool stable(const Integral& prev) const {
        // This is a quadrature and cancellation test, not a certified bound.
        return value>0 && value>1e-8L*magnitude &&
               std::abs(value-prev.value) <= 2e-9L*value;
    }
};

// The right semicircle joins i*lo to i*hi. Using tanh for its vertical
// coordinate puts every imaginary-axis resonance outside |Im u| < pi/2.
// Halving the trapezoidal step reuses all even nodes. Use exp(-|u|)
// to retain the approach to the endpoints without subtracting near equals.
void band(Response& response,NoiseTrace& trace,const NoiseReport& data,long double input_scale,bool direct) {
    long double lo=data.hz.front(),hi=data.hz.back(),radius=(hi-lo)/2;
    Integral out,in,prev_out,prev_in;
    // A fixed left cutoff would miss the low endpoint once the ratio
    // exceeds exp(48), even if halving the integration step looks stable.
    constexpr long double step=.7L;
    int left=int(std::ceil((48+std::log(hi)-std::log(lo))/step));
    int right=int(std::ceil(48/step));
    for (int level=0;level<5;++level) {
        long double h=step/(1<<level);
        prev_out=out;
        prev_in=in;
        out={prev_out.value/2,prev_out.magnitude/2};
        in={prev_in.value/2,prev_in.magnitude/2};
        for (int k=-(left<<level);k<=(right<<level);++k) {
            if (level && k%2==0) continue;
            long double a=std::exp(-h*std::abs(k)), r=2*a/(1+a*a);
            long double x=radius*r, y=k<0 ? lo+x*a : hi-x*a;
            long double t=(k<0?-1:1)*(1-a*a)/(1+a*a);
            // Pure RC and RL networks have only real poles. Stay on the
            // imaginary axis for a small loss under a large reactive
            // current or opposing winding voltages.
            Complex weight=h*x*Complex(r,direct ? 0 : t);
            auto z=response(direct ? 0 : x,y);
            out.add(direct ? z.real() : z,weight);
            if (input_scale) {
                auto inverse=input_scale/z;
                in.add(direct ? inverse.real() : inverse,weight);
            }
        }
        if (level>=2 && out.stable(prev_out) && (!input_scale || in.stable(prev_in))) break;
    }
    auto rms=[&](const Integral& x) {
        auto value=double(std::sqrt(4*1.380649e-23L*data.resistor_kelvin*x.value));
        if (!(value>0 && std::isfinite(value)))
            throw Error("E_NOISE_RANGE",trace.name+" integrated noise outside floating point range");
        return value;
    };
    auto finish=[&](std::optional<double>& result,string& method,
                    const Integral& value,const Integral& prev) {
        if (value.stable(prev)) {
            result=rms(value);
            method="passive_contour";
        } else {
            result.reset();
            method="unresolved_contour";
        }
    };
    finish(trace.output_rms,trace.output_integration,out,prev_out);
    if (input_scale) finish(trace.input_rms,trace.input_integration,in,prev_in);
}

// Identify a signal current at the observation port. A single drive
// resistor from an ideal voltage source acts as a Norton current V/R.
// Its input-referred spectrum is 4kT R² Re(1/Z).
long double collocated(const Circuit& c,const Device& input,const Query& q) {
    auto [p,n,cp,cn]=input.pin;
    auto match=[&](int a,int b) {
        return (q.index==a && q.negative==b) || (q.index==b && q.negative==a);
    };
    if (input.kind==Kind::I) return match(p,n) ? 1 : 0;
    if ((p<0)==(n<0)) return 0;
    int node=std::max(p,n);
    long double r=0;
    for (const auto& d:c.devices) {
        if (&d==&input || d.kind==Kind::I || d.kind==Kind::K) continue;
        int a=d.pin[0],b=d.pin[1];
        if (a!=node && b!=node) continue;
        if (d.kind!=Kind::R || r || !match(a==node ? b : a,-1)) return 0;
        r=d.value;
    }
    return r*r;
}
} // namespace

void noise_contour(const Circuit& c,const System& system,const Device& input,
                   const vector<Query>& probes,NoiseReport& data,Stats& stats) {
    if (system.dq.empty() || !equal_potentials(c)) return;
    bool inductive=false,capacitive=false,coupled=false;
    for (const auto& d:c.devices) {
        inductive|=d.kind==Kind::L;
        capacitive|=d.kind==Kind::C;
        coupled|=d.kind==Kind::K && d.value;
    }
    std::optional<NodeGroups> paths;
    const NoiseTrace* drive_trace=nullptr;
    for (size_t k=0;k<probes.size();++k) {
        const auto& q=probes[k];
        auto& trace=data.traces[k];
        if (!trace.output_rms || *trace.output_rms==0) continue;
        Port port(c,q);
        if (q.current && input.kind==Kind::V) {
            if (!paths) paths=current_paths(c);
            auto group=[&](const Device* d) { return paths->find(d-c.devices.data()); };
            if (group(port.part)==group(&input)) {
                // Use the same driving-point admittance for a source
                // current and any series probe. Reuse only full results.
                if (drive_trace && drive_trace->output_rms && trace.input_rms && drive_trace->input_rms) {
                    trace.output_rms=drive_trace->output_rms;
                    trace.input_rms=drive_trace->input_rms;
                    trace.output_integration=drive_trace->output_integration;
                    trace.input_integration=drive_trace->input_integration;
                    continue;
                }
                port.part=&input;
                port.p=input.pin[0];
                port.n=input.pin[1];
                drive_trace=&trace;
            }
        }
        long double input_scale=0;
        if (trace.input_rms)
            input_scale=q.current ? port.part==&input : collocated(c,input,q);
        // All storage directly across the port contributes pure susceptance
        // on the imaginary axis. The input-referred power is constant. Avoid
        // cancelling large reactive terms on the contour to recover it.
        bool shunt=!q.current && input_scale && std::all_of(c.devices.begin(),c.devices.end(),[&](const Device& d) {
            if (d.kind!=Kind::C && d.kind!=Kind::L) return true;
            auto [p,n,a,b]=d.pin;
            return (p==q.index && n==q.negative) || (n==q.index && p==q.negative);
        });
        if (trace.input_rms && (shunt || single_loss(c,input,port))) {
            double ref=*trace.points.front().input_psd;
            for (const auto& point:trace.points)
                if (std::abs(*point.input_psd-ref)>1e-7*ref)
                    throw Error("E_RESIDUAL","Inconsistent input-referred noise at "+q.name);
            trace.input_integration="constant_port_loss";
            input_scale=0;
        } else if (input_scale && !equal_potentials(c,&port)) {
            // The reciprocal can have an imaginary pole even when
            // the original port is damped. Its residue would invent
            // noise. Such a pole is also a possible signal zero.
            trace.input_rms.reset();
            trace.input_integration="possible_gain_null";
            input_scale=0;
        }
        Response z(c,system,q,port,stats);
        bool direct=(q.current || coupled) && !(inductive && capacitive);
        band(z,trace,data,input_scale,direct);
    }
}
} // namespace mirch
