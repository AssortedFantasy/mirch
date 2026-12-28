#include "noise_contour.hpp"
#include "error.hpp"
#include "ac_ports.hpp"

#include <algorithm>
#include <complex>
#include <cmath>
#include <numbers>

namespace mirch {
namespace {
using Complex = std::complex<long double>;

// Short ideal voltage sources and require strict resistive grounding.
// Otherwise a lossless mode can put a pole right on the imaginary axis.
// Its contour residue would count a fluctuation absent from resistor noise.
bool damped(const Circuit& c) {
    vector<vector<int>> link(c.nodes+1);
    for (const auto& d:c.devices) {
        switch (d.kind) {
        case Kind::R:
            // Contour integration uses all dissipated power. With a
            // noiseless resistor, retain the source-by-source spectrum.
            if (d.model.noiseless) return false;
            [[fallthrough]];
        case Kind::V: {
            int p=d.pin[0]+1, n=d.pin[1]+1;
            link[p].push_back(n);
            link[n].push_back(p);
            break;
        }
        case Kind::C: case Kind::L: case Kind::I: break;
        default: return false;
        }
    }
    vector<bool> visited(link.size());
    vector<int> stack{0};
    visited[0]=true;
    for (size_t k=0;k<stack.size();++k)
        for (int j:link[stack[k]]) if (!visited[j]) {
            visited[j]=true;
            stack.push_back(j);
        }
    return stack.size()==link.size();
}

// Complex frequency in Hz. The circuit is reciprocal here. Solving the
// adjoint with a unit current at the observation gives its impedance.
struct Impedance {
    const Circuit& c;
    const System& system;
    const Query& q;
    Stats& stats;
    Linear solve;
    Entries matrix;

    Impedance(const Circuit& c,const System& s,const Query& q,Stats& stats)
        : c(c), system(s), q(q), stats(stats) {}

    Complex operator()(long double sigma,long double freq) {
        ++stats.steps;
        matrix.clear();
        const double real=double(2*std::numbers::pi_v<long double>*sigma);
        append_ac_matrix(system,double(2*std::numbers::pi_v<long double>*freq),matrix);
        for (auto [i,j,value]:system.dq) {
            if (!std::isfinite(real*value) || (real*value==0 && value!=0))
                throw Error("E_NOISE_RANGE","Real contour stamp outside floating-point range");
            matrix.push_back({2*i,2*j,real*value});
            matrix.push_back({2*i+1,2*j+1,real*value});
        }
        Vec x(2*c.size());
        if (q.index>=0) x[2*q.index]=1;
        if (q.negative>=0) x[2*q.negative]-=1;
        solve.solve(matrix,x,stats);
        auto read=[&](int i) {
            return i<0 ? Complex{} : Complex{x[2*i],x[2*i+1]};
        };
        Complex z=read(q.index)-read(q.negative);
        // The real input power equals resistive loss plus dissipation due
        // to the real shift. Check actual drops, including tiny differences.
        long double power=0;
        for (const auto& d:c.devices) {
            if (d.kind==Kind::R || d.kind==Kind::C) {
                auto u=read(d.pin[0])-read(d.pin[1]);
                power+=std::norm(u)*(d.kind==Kind::R ? 1.L/d.value : real*d.value);
            } else if (d.kind==Kind::L) power+=std::norm(read(d.branch))*real*d.value;
        }
        if (!(std::abs(power-z.real()) <= 1e-8L*power + 1e-14L*std::abs(z)))
            throw Error("E_RESIDUAL","Noise contour power balance failed for "+q.name);
        return z;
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
void band(Impedance& impedance,NoiseTrace& trace,const NoiseReport& data,long double input_scale) {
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
            Complex weight=h*x*Complex(r,t);
            auto z=impedance(x,y);
            out.add(z,weight);
            if (input_scale) in.add(input_scale/z,weight);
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
        if (&d==&input || d.kind==Kind::I) continue;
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
    if (system.dq.empty() || !damped(c)) return;
    for (size_t k=0;k<probes.size();++k) {
        const auto& q=probes[k];
        auto& trace=data.traces[k];
        if (q.current || q.index==q.negative || !trace.output_rms || *trace.output_rms==0)
            continue;
        long double input_scale=trace.input_rms ? collocated(c,input,q) : 0;
        // All storage directly across the port contributes pure susceptance
        // on the imaginary axis. The input-referred power is constant. Avoid
        // cancelling large reactive terms on the contour to recover it.
        if (input_scale && std::all_of(c.devices.begin(),c.devices.end(),[&](const Device& d) {
            if (d.kind!=Kind::C && d.kind!=Kind::L) return true;
            auto [p,n,a,b]=d.pin;
            return (p==q.index && n==q.negative) || (n==q.index && p==q.negative);
        })) {
            double ref=*trace.points.front().input_psd;
            for (const auto& point:trace.points)
                if (std::abs(*point.input_psd-ref)>1e-7*ref)
                    throw Error("E_RESIDUAL","Inconsistent shunt noise at "+q.name);
            trace.input_integration="constant_port_loss";
            input_scale=0;
        }
        Impedance z(c,system,q,stats);
        band(z,trace,data,input_scale);
    }
}
} // namespace mirch
