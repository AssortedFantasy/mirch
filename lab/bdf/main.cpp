// Experimental variable-step BDF on terminal charge. Separate executable.
#include "analysis.hpp"
#include "cli.hpp"
#include "corner.hpp"
#include "dc.hpp"
#include "dc_balance.hpp"
#include "device_plan.hpp"
#include "meter.hpp"
#include "nodal_linear.hpp"
#include "regeneration.hpp"
#include "session.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <deque>
#include <iomanip>
#include <iostream>
#include <limits>

namespace mirch {
namespace {
constexpr double eps = std::numeric_limits<double>::epsilon();
struct Port { double current, charge; };
struct Point {
    double t;
    Vec x, q;
    vector<Port> ports;
};

// Time nodes relative to the proposed endpoint, in units of the new h.
// D is the derivative of the degree-k interpolant. P extrapolates k+1
// already accepted points. Use differences to suppress DC cancellation.
struct Formula {
    int k;
    double h, alpha = 0, local;
    double r[6]{}, d[6]{}, pred[6]{};

    Formula(double end, const std::deque<Point>& past) {
        h = end - past[0].t;
        k = std::max(1,int(past.size())-1);
        for (int i=0; i<int(past.size()); ++i) r[i] = (end-past[i].t)/h;
        for (int i=0; i<k; ++i) {
            alpha += 1/r[i];
            d[i] = -1/r[i];
            for (int j=0; j<k; ++j) if (i!=j)
                d[i] *= r[j]/(r[j]-r[i]);
        }
        // Applied to a monomial of degree k+1, the predictor error
        // and BE/BDF endpoint truncation error have opposite signs and
        // magnitude ratio alpha*h*r[k]. Startup has no predictor yet.
        local = 1/(1+alpha*r[k]);
        alpha /= h;
        for (int i=1; i<int(past.size()); ++i) {
            pred[i] = 1;
            for (int j=0; j<int(past.size()); ++j) if (i!=j)
                pred[i] *= r[j]/(r[j]-r[i]);
        }
    }
};

class BDF {
    const Circuit& c;
    Stats& stats;
    const bool projected;
    DevicePlan plan;
    std::unique_ptr<DCBalance> balance = DCBalance::currents(c);
    SlopeCorners corners{c};
    NodalLinear linear;
    System sys;
    std::deque<Point> past;
    Vec x, expected, history, rhs, currents, scale, dense, start_flow;
    vector<std::pair<int,int>> controls;
    bool controlled = false;
    // A structural return path through controlled channels. Capacitive
    // coupling and gate leakage still enter F, Q and both Jacobians.
    void feedback() {
        vector<vector<int>> graph(c.nodes);
        vector<bool> fixed(c.nodes);
        for (auto& d:c.devices) if (d.kind==Kind::V && d.pin[1]<0 && d.pin[0]>=0) fixed[d.pin[0]]=true;
        auto edge = [&](int u,int v) {
            if (u>=0 && v>=0 && !fixed[u] && !fixed[v]) graph[u].push_back(v);
        };
        for (auto& d : c.devices) {
            auto [p,n,u,v] = d.pin;
            if (d.kind==Kind::NMOS || d.kind==Kind::PMOS) {
                edge(p,u); edge(u,p); edge(n,p); edge(n,u);
            } else if (d.kind==Kind::R) { edge(p,n); edge(n,p); }
            else if (d.kind==Kind::G) { edge(u,p); edge(v,p); edge(u,n); edge(v,n); }
        }
        for (auto& d : c.devices) if (d.kind==Kind::NMOS || d.kind==Kind::PMOS) {
            auto [p,n,u,v] = d.pin;
            if (n<0 || fixed[n]) continue;
            vector<bool> seen(c.nodes);
            vector<int> stack{p,u};
            while (!stack.empty()) {
                int node=stack.back();
                stack.pop_back();
                if (node<0 || seen[node]) continue;
                seen[node]=true;
                for (auto x:graph[node]) stack.push_back(x);
            }
            if (seen[n]) { controls.emplace_back(n,p); controls.emplace_back(n,u); }
        }
    }
    vector<const Device*> drives;
    Meter meter;
    Sample verify;

    double tol(int i, double v) const {
        return (i<c.nodes ? c.opt.atol : 1e-3*c.opt.atol) + c.opt.rtol*std::abs(v);
    }
    double boundary(double t) const {
        double end = c.opt.stop;
        for (auto d : drives) end = std::min(end, d->source.next(t));
        return end;
    }

    // Without a slope projector, recover a grounded source integral
    // from its KCL row. F contains the source itself. Subtract it to
    // isolate conduction, then difference terminal charge separately.
    struct Integral {
        size_t query;
        int node, branch;
        double sign;
        long double sum = 0;
    };
    vector<Integral> integrals;
    void prepare_ports() {
        if (corners.supported()) return;
        for (size_t i=0; i<c.queries.size(); ++i) {
            auto& q = c.queries[i];
            if (!q.current) continue;
            for (auto& d : c.devices) if (d.kind==Kind::V && d.branch==q.index) {
                int p=d.pin[0], n=d.pin[1];
                if ((p<0)==(n<0) || q.negative>=0)
                    throw Error("E_PROBE","Compact BDF needs grounded source integrals");
                int node = std::max(p,n);
                for (auto& other : c.devices)
                    if (other.kind==Kind::V && other.branch!=d.branch &&
                        (other.pin[0]==node || other.pin[1]==node))
                        throw Error("E_PROBE","Compact BDF needs a single voltage source at the measured node");
                integrals.push_back({i,node,d.branch,p>=0 ? 1. : -1.});
            }
        }
    }
    vector<Port> ports() {
        if (integrals.empty()) return {};
        dense = sys.q;
        plan.add_storage(x,dense);
        vector<Port> values;
        for (auto& m : integrals)
            values.push_back({x[m.branch]-m.sign*sys.f[m.node], -m.sign*dense[m.node]});
        return values;
    }
    void integrate(const Formula& f, double end, const vector<Port>& values) {
        for (size_t i=0; i<integrals.size(); ++i) {
            auto& m = integrals[i];
            auto& q = c.queries[m.query];
            double lo=std::max(past[0].t,q.from), hi=std::min(end,q.to);
            if (hi<=lo) continue;
            auto at = [&](double u) {
                if (u==0) return past[0].ports[i];
                Port v = values[i];
                for (int j=0; j<f.k; ++j) {
                    double w = (1-u)/f.r[j];
                    for (int l=0; l<f.k; ++l) if (l!=j)
                        w *= (f.r[l]-(1-u))/(f.r[l]-f.r[j]);
                    auto a = past[j].ports[i];
                    v.current += w*(a.current-values[i].current);
                    v.charge += w*(a.charge-values[i].charge);
                }
                return v;
            };
            // Three-point Gauss integrates the degree <=5 conduction
            // interpolant exactly, including on a clipped interval.
            double a=(lo-past[0].t)/f.h, b=(hi-past[0].t)/f.h;
            double mid=(a+b)/2, offset=(b-a)*std::sqrt(.15);
            double mean=(5*(at(mid-offset).current+at(mid+offset).current)+8*at(mid).current)/18;
            m.sum += static_cast<long double>(at(b).charge)-at(a).charge + (hi-lo)*mean;
        }
    }

    // Retain weak currents between large, cancelling terms during
    // assembly. A zero residual after rounding them away proves nothing.
    void evaluate(double t) {
        if (balance) balance->reset_nodes();
        plan.evaluate(x,t,t,sys,&currents,balance.get());
        if (balance) balance->finish_nodes(sys.f);
    }

    // The arriving sample is the left limit. Restart the polynomial
    // from the right limit, including jumps in ideal-source currents.
    void restart(double t) {
        bool jump = corners.update(t,x,stats);
        if (jump) meter.jump(t,x);
        if (jump || t==0) evaluate(t);
        start_flow = sys.f;
        past.clear();
    }

    void solve(double end, const Formula& f) {
        const auto& a = past[0];
        for (int i=0; i<c.size(); ++i) {
            double e = 0, q = 0, v = 0;
            for (int j=1; j<int(past.size()); ++j) {
                e += f.pred[j]*(past[j].x[i]-a.x[i]);
                if (j < f.k) {
                    q += f.d[j]*(past[j].q[i]-a.q[i]);
                    v += f.d[j]*(past[j].x[i]-a.x[i]);
                }
            }
            expected[i] = x[i] = a.x[i]+e;
            history[i] = q/f.h;
            dense[i] = v/f.h;
        }
        plan.add_storage(dense,history);
        double update = infinity;
        for (int pass=0; pass<16; ++pass) {
            ++stats.newton;
            evaluate(end);
            for (int i=0; i<c.size(); ++i) {
                dense[i] = x[i]-a.x[i];
                rhs[i] = sys.q[i]-a.q[i];
                scale[i] = 0;
            }
            plan.add_storage(dense,rhs);
            for (auto [i,j,v] : sys.df) scale[i] += std::abs(v*x[j]);
            double worst = 0;
            for (int i=0; i<c.size(); ++i) {
                double dynamic = f.alpha*rhs[i] + history[i];
                rhs[i] = -sys.f[i] - dynamic;
                double roundoff = 64*eps*(scale[i] + f.alpha*
                                  (std::abs(a.q[i])+std::abs(sys.q[i])));
                // Residual units are A for KCL and V for voltage constraints.
                double floor = c.opt.atol * (i<c.nodes ? 1e-3 : 1);
                double budget = .01*(floor + c.opt.rtol*std::abs(sys.f[i])) + roundoff;
                if (i<c.nodes) {
                    double kcl = .5*(floor + c.opt.rtol*(currents[i]+std::abs(dynamic)))
                         + 64*eps*f.alpha*(std::abs(a.q[i])+std::abs(sys.q[i]));
                    budget = std::min(budget,kcl);
                }
                double ratio = std::abs(rhs[i])/budget;
                if (!std::isfinite(ratio) || !std::isfinite(x[i]) || !std::isfinite(budget))
                    throw Error("E_NEWTON","Nonfinite candidate at "+c.names[i]);
                worst = std::max(worst,ratio);
            }
            // Never accept the extrapolation without a correction.
            // A sub-tolerance initial seed can drive a full swing.
            if (pass > 0 && worst <= 1 && update <= .1) {
                worst_residual = std::max(worst_residual,worst);
                return;
            }
            if (pass%2) linear.resolve(rhs,stats);
            else linear.solve(c,sys,f.alpha,rhs,stats,x,end);
            update = 0;
            for (int i=0; i<c.size(); ++i)
                update = std::max(update,std::abs(rhs[i])/tol(i,x[i]));
            if (pass > 0 && worst <= 1 && update <= .1) {
                worst_residual = std::max(worst_residual,worst);
                return;
            }
            for (int i=0; i<c.size(); ++i) x[i] += rhs[i];
        }
        throw Error("E_NEWTON","BDF Newton did not converge");
    }

    double defect(const Formula& f) {
        // First after each corner, estimate the difference between
        // backward Euler and a trapezoidal charge update. Map the
        // current discrepancy through the last Newton matrix.
        if (past.size()==1) {
            for (int i=0; i<c.size(); ++i)
                rhs[i] = .5*(sys.f[i]-start_flow[i]);
            linear.resolve(rhs,stats);
            double worst = 0;
            for (int i=0; i<c.nodes; ++i)
                worst = std::max(worst,std::abs(rhs[i])/tol(i,x[i]));
            return worst;
        }
        const auto& a = past[0].x;
        double worst = 0;
        for (int i=0; i<c.nodes; ++i) {
            double error = std::abs(x[i]-expected[i]);
            double limit = tol(i,std::max(std::abs(a[i]),std::abs(x[i])));
            worst = std::max(worst,error/limit);
        }
        if (projected) {
            // Extrapolate nonlinear Q independently of x, including
            // fixed storage. Bound the entire projected response.
            // Cancel the local-error factor applied at return below.
            for (int i=0; i<c.size(); ++i) {
                rhs[i] = sys.q[i] - past[0].q[i];
                for (int j=1; j<int(past.size()); ++j)
                    rhs[i] -= f.pred[j]*(past[j].q[i]-past[0].q[i]);
                dense[i] = x[i]-expected[i];
            }
            plan.add_storage(dense,rhs);
            for (double& v : rhs) v*=f.alpha;
            linear.resolve(rhs,stats);
            for (int i=0; i<c.nodes; ++i) {
                double limit = tol(i,std::max(std::abs(a[i]),std::abs(x[i])));
                double response = std::abs(rhs[i])/(limit*f.local);
                if (!std::isfinite(response)) throw Error("E_STEP","Nonfinite projected defect");
                worst = std::max(worst,response);
            }
        }
        // For regenerative modes, compare defect to increment. A
        // tolerance based on the common-mode voltage can lose the
        // entire growing component. For controlled sources also test
        // the static Jacobian times each difference, before taking abs.
        for (auto [p,n] : controls) {
            auto drop = [&](const Vec& u){ return get(u,p)-get(u,n); };
            double s = drop(a), b = drop(x);
            double floor = 64*eps*(std::abs(get(x,p))+std::abs(get(x,n)));
            double limit = floor + .02*c.opt.rtol*c.opt.atol + c.opt.rtol*std::abs(b-s);
            worst = std::max(worst,(f.alpha*f.h)*std::abs(b-drop(expected))/limit);
        }
        if (controlled) {
            Vec change(c.nodes), err(c.nodes), norm(c.nodes);
            for (auto [i,j,v] : sys.df) if (i<c.nodes) {
                change[i] += v*(x[j]-a[j]);
                err[i] += v*(x[j]-expected[j]);
                norm[i] += std::abs(v*x[j]);
            }
            for (int i=0; i<c.nodes; ++i) {
                double budget = 64*eps*norm[i] + 2e-5*c.opt.rtol*c.opt.atol +
                                c.opt.rtol*std::abs(change[i]);
                worst = std::max(worst,(f.alpha*f.h)*std::abs(err[i])/budget);
            }
        }
        return worst*f.local;
    }

    // Interpolate x on the nodes of the degree-k charge polynomial.
    void sample(const Formula& f, double end) {
        constexpr int pieces = 16;
        double last = past[0].t;
        for (int j=1; j<pieces; ++j) {
            double u = double(j)/pieces, t = past[0].t+u*f.h;
            if (t <= last || t >= end) continue;
            last = t;
            dense = x;
            for (int m=0; m<f.k; ++m) {
                double w = (1-u)/f.r[m];
                for (int l=0; l<f.k; ++l) if (l!=m)
                    w *= (f.r[l]-(1-u))/(f.r[l]-f.r[m]);
                for (int i=0; i<c.size(); ++i)
                    dense[i] += w*(past[m].x[i]-x[i]);
            }
            meter.sample(t,dense);
        }
        meter.sample(end,x);
    }
public:
    double worst_residual = 0;
    BDF(const Circuit& c, Stats& s, bool project) : c(c), stats(s), projected(project),
        plan(c), x(c.size()),
        expected(c.size()),history(c.size()),rhs(c.size()),currents(c.size()),
        scale(c.size()),dense(c.size()),meter(c) {
        if (c.opt.analysis!=Analysis::Tran || c.prebias || !c.derived.empty())
            throw Error("E_OPTION","Expected a native transient with primitive measurements");
        for (auto& q : c.queries)
            if (q.device_current>=0 || q.thermal || (q.current && q.metric!=Metric::Integral))
                throw Error("E_PROBE","BDF supports voltages and integrated branch currents");
        for (const Device& d : c.devices) {
            switch(d.kind) {
            case Kind::R: case Kind::C: case Kind::V: case Kind::I: break;
            case Kind::G: controlled=true; break;
            case Kind::NMOS: case Kind::PMOS: break;
            default: throw Error("E_OPTION","Unsupported BDF device "+d.name);
            }
            if (d.source.wave!=Wave::DC) {
                if ((d.kind!=Kind::I && d.kind!=Kind::V) ||
                    (d.source.wave!=Wave::PWL && d.source.wave!=Wave::Pulse))
                    throw Error("E_OPTION","BDF needs affine sources");
                drives.push_back(&d);
            }
        }
        prepare_ports();
        feedback();
        plan.split_storage();
    }

    Results run() {
        x = c.opt.given ? initial(c,stats) : transient_bias(c,stats);
        verify = regeneration_check(c,stats);
        meter.sample(0,x);
        restart(0);
        past.push_front({0,x,sys.q,ports()});
        double t = 0, edge = boundary(t);
        double h = std::min(c.opt.maxstep,edge*c.opt.rtol);
        int retries = 0;
        double prior = 1;
        while (t<c.opt.stop) {
            if (stats.steps>=c.opt.maxsteps || retries>20)
                throw Error("E_STEPS","BDF limit after "+std::to_string(stats.steps)+" steps");
            double span = edge-t;
            double end = h>=span ? edge : t+(span<1.1*h ? span*.5 : h);
            if (!(end>t)) throw Error("E_TIME_RESOLUTION","BDF cannot advance");
            Formula f(end,past);
            try {
                solve(end,f);
            } catch (const Error& e) {
                if (e.code!="E_NEWTON" && e.code!="E_BACKWARD" &&
                    e.code!="E_SINGULAR" && e.code!="E_DEVICE") throw;
                ++stats.rejected;
                if (++retries>=20) throw;
                h = .25*f.h;
                continue;
            }
            double error = defect(f);
            if (!std::isfinite(error)) throw Error("E_STEP","Nonfinite BDF defect");
            double factor = std::clamp(.85*std::pow(error,-1./(f.k+1)),.2,1.35);
            // Damp step-size oscillations only at full order. Restart
            // or retry with the single-error controller above.
            if (projected && error <= 1) {
                if (!retries && past.size() == 6) {
                    double pi = .9*std::pow(error,-.7/(f.k+1))*std::pow(prior,.4/(f.k+1));
                    factor = std::clamp(pi,.2,1.35);
                }
                prior = std::max(error,1e-10);
            }
            h = std::min(c.opt.maxstep,f.h*factor);
            if (error>1) {
                ++stats.rejected;
                ++retries;
                continue;
            }
            if (verify) verify(end,x);
            auto readings = ports();
            integrate(f,end,readings);
            sample(f,end);
            ++stats.steps;
            retries = 0;
            t=end;
            if (t==edge && t<c.opt.stop) {
                restart(t);
                edge=boundary(t);
                h=std::min(h,(edge-t)*c.opt.rtol);
            }
            past.push_front({end,x,sys.q,std::move(readings)});
            if (past.size()>6) past.pop_back();
        }
        auto results = meter.finish();
        for (auto& m : integrals) results[m.query].value = double(m.sum);
        return results;
    }
};
}
} // namespace mirch

int main(int argc, char** argv) try {
    using namespace mirch;
    int pos = 1;
    if (argc>3 && string(argv[1])=="--osdi") {
        load_osdi(argv[2]);
        pos+=2;
    }
    if (argc!=pos+1) throw Error("E_OPTION","usage: bdf [--osdi module] input");
    auto begin = std::chrono::steady_clock::now();
    auto c = parse(argv[pos]);
    prepare_models(c);
    Stats s;
    const char* selected = std::getenv("MIRCH_BDF_CONTROL");
    string control = selected ? selected : "local";
    if (control!="local" && control!="projected")
        throw Error("E_OPTION","MIRCH_BDF_CONTROL must be local or projected");
    BDF method(c,s,control=="projected");
    auto rows = method.run();
    for (const auto& r : rows)
        if (r.status=="ok" && !std::isfinite(r.value))
            throw Error("E_PROBE","Nonfinite BDF measurement");
    bool ok = std::all_of(rows.begin(),rows.end(),[](auto& r){return r.status=="ok";});
    std::cout << std::setprecision(17) << R"({"solve":"ok","status":)" << json(ok?"ok":"incomplete")
              << R"(,"results":{)";
    for (size_t i=0; i<rows.size(); ++i) {
        auto& row = rows[i];
        if (i) std::cout << ',';
        std::cout << json(c.queries[i].name) << R"(:{"unit":)" << json(row.unit)
                  << R"(,"status":)" << json(row.status);
        if (row.status=="ok") std::cout << R"(,"value":)" << row.value;
        std::cout << '}';
    }
    auto elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now()-begin).count();
    std::cout << R"(},"stats":{"method":"lab-bdf5","control":)" << json(control)
              << R"(,"steps":)" << s.steps
              << R"(,"rejected":)" << s.rejected << R"(,"newton":)" << s.newton
              << R"(,"solves":)" << s.solves << R"(,"factors":)" << s.factors
              << R"(,"factor_columns":)" << s.factor_columns << R"(,"unknowns":)" << c.size()
              << R"(,"worst_backward_error":)" << s.worst_backward_error
              << R"(,"scaled_residual":)" << method.worst_residual
              << R"(,"seconds":)" << elapsed << R"(,"confirmed_at":{)";
    bool comma=false;
    for (size_t i=0;i<rows.size();++i) if (rows[i].confirmed_at>=0) {
        if (comma) std::cout<<',';
        std::cout<<json(c.queries[i].name)<<':'<<rows[i].confirmed_at;
        comma=true;
    }
    std::cout<<"}}}\n";
    return !ok;
} catch (const mirch::Error& e) {
    std::cout << R"({"solve":"failed","status":"failed","error":)" << mirch::json_error(e) << "}\n";
    return 1;
}
