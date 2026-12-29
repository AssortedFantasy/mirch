#include "stb.hpp"
#include "ac_sensitivity.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <set>
#include <sstream>

namespace mirch {
namespace {

using Z = std::complex<long double>;
constexpr double degrees = 180 / std::numbers::pi;
struct Arm {
    int p, n, branch, sign;
};
using Probe = vector<Arm>;

Probe probe(const Circuit& c, const StbRequest& request) {
    if (c.opt.analysis != Analysis::AC) throw Error("E_STB", "stb requires an AC deck.");
    if (request.probes.empty() || request.probes.size()>2 || (request.common && request.probes.size()!=2))
        throw Error("E_STB_PROBE", "Expected one probe or one pair of probes.");
    Probe arms;
    std::set<int> nodes;
    for (int index : request.probes) {
        const auto& d = c.devices.at(index);
        if (d.kind!=Kind::V || d.source.wave!=Wave::DC || d.value!=0 || d.source.ac || d.branch<0)
            throw Error("E_STB_PROBE", d.name+" must be a constant 0 V source without AC drive.");
        for (int node : {d.pin[0],d.pin[1]})
            if (node<0 || !nodes.insert(node).second)
                throw Error("E_STB_PROBE", "Use distinct non-ground terminals for each probe.");
        for (const auto& other : c.devices)
            if (other.control==d.branch)
                throw Error("E_STB_PROBE", other.name+" senses "+d.name+". Insert a separate series probe.");
        arms.push_back({d.pin[0],d.pin[1],d.branch,arms.empty() || request.common ? 1 : -1});
    }
    if (request.hz.empty()) throw Error("E_STB_FREQ", "Expected at least one frequency.");
    double previous = 0;
    for (double hz : request.hz) {
        if (!(hz>previous && std::isfinite(hz)))
            throw Error("E_STB_FREQ", "Expected strictly increasing positive finite frequencies.");
        previous = hz;
    }
    return arms;
}

// Excite only the selected mode, keeping the orthogonal loop closed. Divide
// the projections by the squared norm of the drive vector (one or two).
Vec drive(const Probe& arms, int size, bool series) {
    Vec rhs(2*size);
    for (auto [p,n,k,sign] : arms) {
        if (series) rhs[2*k] += sign;
        else rhs[2*p] += sign;
    }
    return rhs;
}

struct Response { Z p, n, i; };
Response project(const Probe& arms, auto read) {
    Response r{};
    for (auto [p,n,k,sign] : arms) {
        long double weight = static_cast<long double>(sign) / arms.size();
        r.p += weight*read(p);
        r.n += weight*read(n);
        r.i += weight*read(k);
    }
    return r;
}

// Tian et al. (2001), eq. 20. Call the admittance seen into the two
// terminals with the probe removed Y, S = sum(Y). A series unit voltage
// gives a=(Y12+Y22)/S, b=a-1, i=-det(Y)/S. Unit current into p with
// the probe shorted gives u=1/S, j=(Y21+Y22)/S. Recover (Y12+Y21)/S
// and (Y11+Y22)/S separately to avoid 1-x cancellation at large gain.
struct Transmission {
    Response v, h;
    Z x, y;
    bool resolved;
    Transmission(Response series, Response shunt) : v(series), h(shunt) {
        Z cross = 2.L*v.i*h.p;
        x = v.p*(1.L-h.i) - v.n*h.i + cross;
        y = v.p*h.i - v.n*(1.L-h.i) - cross;
        // Disconnected ports can have an exact zero numerator but a
        // nonzero roundoff remnant with arbitrary phase. Retain the raw
        // estimate, never use this angle for a gain margin.
        resolved = std::abs(x)>1e-14L*(std::abs(v.p*(1.L-h.i))+std::abs(v.n*h.i)+std::abs(cross));
        if (!(std::abs(y)>1e-15L*(1+std::abs(cross)+std::abs(v.p*h.i))))
            throw Error("E_STB_RATIO", "Bilateral return-ratio denominator is unresolved.");
    }
    Phasor value() const {
        auto t = static_cast<Phasor>(x/y);
        if (!std::isfinite(std::abs(t))) throw Error("E_STB_RATIO", "Nonfinite return ratio.");
        // A reciprocal resistor stamp can differ from an opposing
        // transconductance by less than one ulp. A wide solve may
        // return a finite number, yet 1 + T is zero in the reported
        // coordinates. Do not classify it as a flat unity response.
        if (t == -1.)
            throw Error("E_STB_RATIO", "Cannot resolve the closed-loop return difference 1 + T. "
                        "Check for a singular loop at the critical point.");
        return t;
    }
    Z log_slope(Response dv, Response dh) const {
        Z dcross = 2.L*(dv.i*h.p+v.i*dh.p) - (v.p+v.n)*dh.i;
        return (dv.p*(1.L-h.i)-dv.n*h.i+dcross)/x -
               (dv.p*h.i-dv.n*(1.L-h.i)-dcross)/y;
    }
};

Transmission measure(const Circuit& c, const Probe& arms, int size, const Entries& matrix,
               Linear& factor, Stats& stats) {
    AcDrives drives(c,matrix,factor);
    auto solve = [&](bool series) {
        Vec x = drive(arms,size,series);
        Vec low = drives.solve(x,stats,true);
        auto at = [&](int i) { return static_cast<long double>(x[i]) + (low.empty() ? 0 : low[i]); };
        return project(arms,[&](int i) { return Z(at(2*i),at(2*i+1)); });
    };
    auto series = solve(true);
    return Transmission(series,solve(false));
}

void polarity(const Circuit& c, const Probe& arms, const System& system, LoopReport& out) {
    if (!c.cascades.empty() || std::any_of(c.devices.begin(),c.devices.end(),
            [](const Device& d) { return d.kind==Kind::T; })) {
        out.dc_status = "distributed_network";
        return;
    }
    Linear factor;
    try {
        // Retain the same AC equation checks for zero-frequency idle islands.
        Entries matrix;
        for (auto [r,k,x] : system.df) {
            matrix.push_back({2*r,2*k,x});
            matrix.push_back({2*r+1,2*k+1,x});
        }
        auto dc = measure(c,arms,c.size(),matrix,factor,out.stats);
        double t = dc.value().real();
        out.dc = t;
        out.polarity = !dc.resolved || std::abs(t)<1e-14 ? "indeterminate" : t>0 ? "negative" : "positive";
    } catch (const Error& e) {
        // A capacitor can establish an AC reference absent at zero frequency.
        // Preserve the failure of this auxiliary check alongside the AC data.
        if (e.code!="E_SINGULAR" && e.code!="E_STB_RATIO" && e.code!="E_RESIDUAL") throw;
        out.dc_status = e.code;
        out.dc_error = e.what();
    }
}

// Search only sampled brackets. Solve again inside each bracket, including
// at a phase wrap. Imag(T)=0 also finds the positive real axis, which must
// never be counted as a phase crossover.
void crossings(LoopReport& out, bool unity, auto evaluate) {
    auto& hits = unity ? out.unity : out.phase;
    auto unknown = [&](LoopPoint a) {
        if (unity || a.resolved) return false;
        out.phase_unresolved=true;
        return true;
    };
    auto level = [&](LoopPoint a) {
        return unity ? std::abs(a.ratio)-1 : a.ratio.imag();
    };
    auto add = [&](LoopPoint a, string direction) {
        auto t = a.ratio;
        if (!unity && !(t.real()<0)) return;
        double margin = unity ? degrees*std::arg(-t) : -20*std::log10(std::abs(t));
        hits.push_back({a.hz,margin,direction});
    };
    const auto& points = out.points;
    for (size_t k=0; k<points.size(); ++k) {
        LoopPoint a = points[k];
        if (unknown(a)) continue;
        if (!level(a)) {
            size_t start = k;
            while (k+1<points.size() && !unknown(points[k+1]) && !level(points[k+1])) ++k;
            if (start!=k) {
                if (!unity)
                    while (start<k && points[start].ratio.real()>=0) ++start;
                add(points[start],"flat");
            } else if (!k || k+1==points.size()) add(a,"boundary");
            else {
                double l = level(points[k-1]), r = level(points[k+1]);
                add(a,(l>0)==(r>0) ? "touch" : (l>0)==unity ? "falling" : "rising");
            }
            continue;
        }
        if (k+1==points.size()) continue;
        LoopPoint b = points[k+1];
        if (unknown(b) || !level(b) || (level(a)>0)==(level(b)>0)) continue;
        bool falling = (level(a)>0)==unity;
        bool unresolved=false;
        for (int step=0; step<80 && b.hz-a.hz>1e-12*a.hz; ++step) {
            // Use a secant in log frequency. Keep the bracket and fall back
            // to bisection if interpolation stalls on a steep feature.
            auto ordinate = [&](LoopPoint p) {
                double mag=std::abs(p.ratio);
                return unity ? std::log(mag) : p.ratio.imag()/mag;
            };
            double l=ordinate(a), r=ordinate(b), t=l/(l-r);
            if (step>=20 || !std::isfinite(t)) t=.5;
            double f = std::exp(std::lerp(std::log(a.hz),std::log(b.hz),std::clamp(t,.01,.99)));
            if (!(a.hz<f && f<b.hz)) break;
            LoopPoint m = evaluate(f);
            if (unknown(m)) { unresolved=true; break; }
            if (!level(m)) { a=b=m; break; }
            if ((level(a)>0)==(level(m)>0)) a=m;
            else b=m;
        }
        if (unresolved) continue;
        LoopPoint root = std::abs(level(a)) < std::abs(level(b)) ? a : b;
        if (std::abs(level(root)) > 1e-7*(unity ? 1 : std::abs(root.ratio)))
            throw Error("E_STB_CROSSING","Unresolved crossing or pole at "+std::to_string(root.hz)+" Hz.");
        add(root,falling ? "falling" : "rising");
    }
}

// Two linear functionals per drive are enough. If z = d log T/dv,
// d log T = z (d Re v + j d Im v), giving the two real adjoint seeds.
// For a simple crossover the implicit function theorem gives
// d PM/dp = Im Lp - Im Lf * Re Lp / Re Lf, L = log T (radians).
void gradient(Circuit& c, const StbRequest& request, const Probe& arms,
              AcSweep& sweep, LoopReport& out) {
    const auto& hit = out.unity.front();
    if (std::abs(hit.margin)>=180-1e-9)
        throw Error("E_SENSITIVITY", "Phase margin at the signed angle cut has no unique derivative.");
    c.opt.freq = hit.hz;
    int n = sweep.assemble(c,out.stats);
    ++out.evaluations;
    auto t = measure(c,arms,n,sweep.matrix,*sweep.factor,out.stats);
    bool compact=false, geometry=false;
    for (const auto& d : c.devices) {
        if ((d.kind!=Kind::NMOS && d.kind!=Kind::PMOS) || d.model.level<=2) continue;
        compact=true;
        for (const auto& name : request.fields) geometry |= name==d.name+".w" || name==d.name+".l";
    }
    c.queries.resize(2);
    c.queries[0].name="log_magnitude";
    c.queries[1].name="phase_rad";
    for (auto& q : c.queries) q.metric=Metric::Real;
    AcSensitivityCachePtr cache;
    Z df{};
    vector<Z> dp(request.fields.size());
    for (bool series : {true,false}) {
        AcFunctional probe{drive(arms,n,series),vector<Vec>(2,Vec(2*n))};
        auto seed = [&](int index, long double weight, Response change) {
            Z z = weight*(series ? t.log_slope(change,{}) : t.log_slope({},change));
            probe.rows[0][2*index] += z.real();
            probe.rows[0][2*index+1] -= z.imag();
            probe.rows[1][2*index] += z.imag();
            probe.rows[1][2*index+1] += z.real();
        };
        for (auto [p,b,k,sign] : arms) {
            long double scale = static_cast<long double>(sign)/arms.size();
            seed(p,scale,{1,0,0});
            seed(b,scale,{0,1,0});
            seed(k,scale,{0,0,1});
        }
        auto r = ac_functional_sensitivity(c,cache,geometry,probe);
        out.gradient_factors += r.forward.factors+r.reverse.factors;
        out.gradient_solves += r.forward.solves+r.reverse.solves;
        for (const auto& v : r.values)
            if (v.status!="ok") throw Error("E_SENSITIVITY", "stb derivative unavailable: "+v.status);
        df += Z(r.freq_gradients[0],r.freq_gradients[1]);
        for (size_t i=0; i<request.fields.size(); ++i) {
            const auto& key=request.fields[i];
            auto it=std::find(r.parameters.begin(),r.parameters.end(),key);
            if (it==r.parameters.end()) throw Error("E_SENSITIVITY","No AC derivative for "+key);
            size_t k=it-r.parameters.begin();
            dp[i] += Z(r.gradients[0].at(k),r.gradients[1].at(k));
        }
    }
    if (!(df.real()*hit.hz < -1e-8L))
        throw Error("E_SENSITIVITY","Expected a resolved falling log magnitude slope at unity.");
    for (auto d : dp) {
        double slope = degrees*(d.imag()-df.imag()*d.real()/df.real());
        if (!std::isfinite(slope)) throw Error("E_SENSITIVITY","Nonfinite phase margin derivative.");
        out.gradient.push_back(slope);
    }
    out.gradient_method=compact ? "coupled_adjoint_local_compact_stencils" : "coupled_adjoint";
}

} // namespace

LoopReport stb(const Circuit& circuit, const StbRequest& request) {
    auto arms = probe(circuit,request);
    Circuit c = circuit;
    c.opt.band = {};
    for (auto& d : c.devices) if (d.kind==Kind::V || d.kind==Kind::I) d.source.ac=0;
    c.queries.clear();
    LoopReport out;
    AcSweep sweep;
    auto evaluate = [&](double hz) -> LoopPoint {
        c.opt.freq = hz;
        try {
            int n = sweep.assemble(c,out.stats);
            if (!sweep.reference.empty())
                throw Error("E_STB_PROBE","Probe injection requires a grounded AC network.");
            ++out.evaluations;
            auto t=measure(c,arms,n,sweep.matrix,*sweep.factor,out.stats);
            return {hz,t.value(),t.resolved};
        } catch (const Error& error) {
            std::ostringstream message;
            message.precision(17);
            message << error.what() << " (stb at " << hz << " Hz)";
            throw Error(error.code,message.str(),error.dc);
        }
    };
    for (double hz : request.hz) out.points.push_back(evaluate(hz));
    polarity(c,arms,sweep.derivatives,out);
    out.stability = equilibrium_stability(c,&sweep.derivatives);
    crossings(out,true,evaluate);
    crossings(out,false,evaluate);
    if (!request.fields.empty() && out.unity.size()==1 && out.unity.front().direction=="falling")
        gradient(c,request,arms,sweep,out);
    return out;
}
} // namespace mirch
