// Variable-step BDF on terminal charge, developed in lab/bdf.
#include "bdf.hpp"
#include "stack_charge.hpp"
#include "profile.hpp"
#include "level1_bias.hpp"
#include "prebias.hpp"
#include "probe.hpp"
#include "mos_steps.hpp"
#include "corner.hpp"
#include "dc.hpp"
#include "dc_balance.hpp"
#include "device_plan.hpp"
#include "meter.hpp"
#include "nodal_linear.hpp"
#include "node_groups.hpp"
#include "regeneration.hpp"
#include "sine.hpp"
#include "transient_feedback.hpp"
#include "feedback_graph.hpp"

#include <algorithm>
#include <cmath>
#include <deque>
#include <iomanip>
#include <numbers>
#include <sstream>

namespace mirch {
namespace {
constexpr double eps = std::numeric_limits<double>::epsilon();

string number(double x) {
    std::ostringstream out;
    out << std::setprecision(17) << x;
    return out.str();
}

struct Port { double current, charge; };
struct MosState {
    MosPoint point;
    MosPoint::Pins rate{};
    double current(int k) const { return point.f[k]+rate[k]; }
};
struct Point {
    double t;
    Vec x, q, tail;
    vector<Port> ports;
    Vec flow;
    vector<MosState> mos;
};

// Time nodes relative to the proposed endpoint, in units of the new h.
// D is the derivative of the degree-k interpolant. P extrapolates k+1
// already accepted points. Use differences to suppress DC cancellation.
struct Formula {
    int k;
    double h, alpha = 0, local;
    double r[6]{}, d[6]{}, pred[6]{};

    bool trapezoid;

    Formula(double end, const std::deque<Point>& past, bool trap)
        : trapezoid(trap && past.size()>1) {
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
        // One BE step after each restart supplies a consistent initial
        // flow. Thereafter solve 2*dQ/h + F_new + F_old = 0. For t^3
        // the endpoint error is h^3/2 and the predictor misses by
        // h^3*r[1]*r[2]. Keep BE's conservative two-point test at k=1.
        if (trapezoid) {
            alpha=2;
            if (k==2) local=1/(1+2*r[1]*r[2]);
        }
        alpha /= h;
        if (!std::isfinite(alpha))
            throw Error("E_TIME_RESOLUTION","Step too small for the charge derivative.");
        for (int i=1; i<int(past.size()); ++i) {
            pred[i] = 1;
            for (int j=0; j<int(past.size()); ++j) if (i!=j)
                pred[i] *= r[j]/(r[j]-r[i]);
        }
    }

    // Lagrange weight of history point i for normalized time u in [0,1].
    double weight(int i, double u) const {
        double w = (1-u)/r[i];
        for (int j=0; j<k; ++j) if (j!=i)
            w *= (r[j]-(1-u))/(r[j]-r[i]);
        return w;
    }

    // Difference of interpolation weights on [a,b]. Propagate the
    // divided difference, retaining a one-tick interval at either end.
    double difference(int i, double a, double b, double width) const {
        double first=(1-a)/r[i], slope=-1/r[i];
        for (int j=0; j<k; ++j) if (j!=i) {
            slope=(slope*(r[j]-1+b)+first)/(r[j]-r[i]);
            first*=(r[j]-1+a)/(r[j]-r[i]);
        }
        return slope*width;
    }
};

// A voltage constraint's current is the sum of conduction and dQ/dt.
// Remove its edge from the V/E/H graph and sum KCL over the ungrounded
// side. Internal constraint currents cancel. This also covers a floating
// current sensor in series with a supply. Track measured currents even
// when every voltage in the nonlinear circuit is prescribed.
struct Observations {
    struct Signal {
        size_t query;
        int sign = 0;
        vector<int> nodes;
        long double integral = 0;
        int segments = 0;
        const Device* capacitor = nullptr;
        int mos = -1;
        bool drain_area = false;
    };
    const Circuit& c;
    vector<Signal> signals;
    vector<const Device*> transistors;
    explicit Observations(const Circuit& c) : c(c) {
        vector<vector<std::pair<int,int>>> graph(c.nodes);
        // An isolated capacitive load gives the exact integral from
        // endpoint charge. Prefer that side of a floating sensor over
        // a nonlinear driver's integrated KCL, in either orientation.
        vector<bool> other(c.nodes), load(c.nodes);
        for (const auto& d : c.devices) {
            if (d.kind == Kind::V || d.kind == Kind::E || d.kind == Kind::H) continue;
            if (capacitor_device(d)) {
                for (int pin : {d.pin[0],d.pin[1]}) if (pin >= 0) load[pin]=true;
                continue;
            }
            auto mark = [&](int pin) { if (pin>=0 && pin<c.nodes) other[pin]=true; };
            for (int pin : d.pin) mark(pin);
            if (d.physics) for (int pin : d.physics->resolved_pins) mark(pin);
#ifdef MIRCH_OSDI
            if (d.osdi_binding) for (int pin : d.osdi_binding->pins) mark(pin);
#endif
        }
        vector<const Device*> constraint(c.size());
        for (const auto& d : c.devices)
            if (d.kind==Kind::V || d.kind==Kind::E || d.kind==Kind::H) {
                constraint[d.branch]=&d;
                int a=d.pin[0], b=d.pin[1];
                if (a>=0) graph[a].emplace_back(b,d.branch);
                if (b>=0) graph[b].emplace_back(a,d.branch);
            }
        for (size_t i=0; i<c.queries.size(); ++i) {
            const auto& q = c.queries[i];
            if (!q.current) continue;
            if (q.device_current>=0 && capacitor_device(c.devices[q.device_current])) {
                const auto& d=c.devices[q.device_current];
                if (!q.power && q.area() && d.kind==Kind::C && !driven_storage(d))
                    signals.emplace_back(i).capacitor=&d;
                continue;
            }
            auto& m = signals.emplace_back(i);
            if (q.device_current>=0 && mos_drain(c.devices[q.device_current])) {
                const Device* d = &c.devices[q.device_current];
                auto it = std::find(transistors.begin(),transistors.end(),d);
                m.mos = int(it-transistors.begin());
                if (it == transistors.end()) transistors.push_back(d);
                m.drain_area = !q.power && q.area();
                continue;
            }
            if (q.power || !q.area() || q.index<0 || !constraint[q.index]) continue;
            const auto& d = *constraint[q.index];
            auto side = [&](int first, int opposite) {
                m.nodes.clear();
                if (first<0) return false;
                vector<bool> seen(c.nodes);
                m.nodes.push_back(first);
                seen[first]=true;
                for (size_t j=0; j<m.nodes.size(); ++j)
                    for (auto [n,branch] : graph[m.nodes[j]]) if (branch!=d.branch) {
                        if (n<0 || n==opposite) return false;
                        if (!seen[n]) { seen[n]=true; m.nodes.push_back(n); }
                    }
                return true;
            };
            int negative=d.pin[1];
            if (negative>=0 && load[negative] && !other[negative] && graph[negative].size()==1) {
                m.sign = -1;
                m.nodes = {negative};
            } else if (side(d.pin[0],d.pin[1])) m.sign = 1;
            else if (side(d.pin[1],d.pin[0])) m.sign = -1;
            else throw Error("E_PROBE","Cannot isolate the branch charge of "+d.name+" by KCL.");
        }
    }

    vector<MosState> terminals(const Vec& x) const {
        vector<MosState> out;
        out.reserve(transistors.size());
        for (auto* d : transistors) out.push_back({mos_point(c,*d,x)});
        return out;
    }

    vector<Port> values(double t, const Vec& x, const System& sys, const vector<MosState>& mos) const {
        if (signals.empty()) return {};
        vector<Port> out;
        out.reserve(signals.size());
        for (const auto& m : signals) {
            const auto& q = c.queries[m.query];
            if (m.mos>=0) {
                // Control interpolation of conduction separately from
                // potentially discontinuous charge rates.
                out.push_back({mos[m.mos].point.f[0]/q.current_copies,0});
            } else if (m.capacitor) out.push_back({0,0});
            else if (!m.sign && q.power) {
                auto current = q;
                current.power = false;
                out.push_back({read_probe(c,current,x,t),0});
            } else if (!m.sign) out.push_back({read_probe(c,q,x,t),0});
            else {
                long double current=x[q.index], charge=0;
                for (int n : m.nodes) {
                    current -= m.sign*sys.f[n];
                    charge -= m.sign*sys.q[n];
                }
                out.push_back({double(current),double(charge)});
            }
        }
        return out;
    }

    double defect(const Formula& f, const std::deque<Point>& past, const vector<Port>& values) const {
        if (past.size()==1) return 0;
        double worst = 0;
        for (size_t i=0; i<signals.size(); ++i) {
            double a=past[0].ports[i].current, b=values[i].current;
            double error=b-a;
            for (size_t j=1; j<past.size(); ++j)
                error -= f.pred[j]*(past[j].ports[i].current-a);
            double limit = 1e-3*c.opt.atol+c.opt.rtol*std::max(std::abs(a),std::abs(b));
            if (!std::isfinite(error)) throw Error("E_STEP","Nonfinite projected current prediction.");
            worst = std::max(worst,std::abs(error)*f.local/limit);
        }
        return worst;
    }

    template<class Charge, class Fixed>
    void integrate(const Formula& f, const std::deque<Point>& past, double end,
                   const vector<Port>& values, const Charge& clipped, const Fixed& fixed) {
        for (size_t i=0; i<signals.size(); ++i) {
            auto& m = signals[i];
            if (!m.sign && !m.capacitor && !m.drain_area) continue;
            auto& q = c.queries[m.query];
            double lo=std::max(past[0].t,q.from), hi=std::min(end,q.to);
            if (hi<=lo) continue;
            ++m.segments;
            m.integral+=fixed(m,lo,hi);
            if (m.capacitor) continue;
            auto at = [&](double u) {
                double v=values[i].current;
                for (int j=0; j<f.k; ++j)
                    v+=f.weight(j,u)*(past[j].ports[i].current-values[i].current);
                return v;
            };
            // Three-point Gauss integrates the degree <=5 conduction
            // interpolant exactly, including on a clipped interval.
            double a=(lo-past[0].t)/f.h, b=(hi-past[0].t)/f.h;
            double mid=(a+b)/2, offset=(b-a)*std::sqrt(.15);
            double mean=(5*(at(mid-offset)+at(mid+offset))+8*at(mid))/18;
            // A prescribed gate voltage can be perfectly affine while
            // its nonlinear terminal charge bends sharply. Restamp Q on
            // the dense voltage at a clipped boundary instead of fitting Q.
            if (m.drain_area) {
                // fixed() has already added the entire terminal charge.
                m.integral += (hi-lo)*mean;
                continue;
            }
            double left = lo==past[0].t ? past[0].ports[i].charge : clipped(m,lo);
            double right = hi==end ? values[i].charge : clipped(m,hi);
            m.integral += static_cast<long double>(right)-left + (hi-lo)*mean;
        }
    }
    void finish(Results& out) const {
        for (const auto& m : signals) if (m.sign || m.capacitor || m.drain_area) {
            const auto& q = c.queries[m.query];
            double value = double(m.integral/(q.metric == Metric::Avg ? q.to-q.from : 1));
            if (!std::isfinite(value)) throw Error("E_TRACE","Nonfinite projected charge integral.");
            out[m.query].value = value;
            out[m.query].sampling[0].segments = m.segments;
        }
    }
};

// On any one damped oscillatory mode, the winding voltage (flux
// derivative) obeys v'' + b v' + w^2 v = 0. Differentiate once and solve
// the two equations for b and w^2. Use dimensionless time and a cubic
// through four accepted samples, centred to cancel the leading quartic
// error in v'''. This is a local warning, not a spectral bound on a DAE.
struct Ringing {
    const Device* coil;
    double previous = 0;
    double until = 0;

    double frequency(const std::deque<Point>& points, double atol) const {
        auto [p,n,u,v]=coil->pin;
        double span=points[0].t-points[3].t;
        double z[4], y[4], center=0, peak=0, floor=atol;
        for (int j=0; j<4; ++j) {
            const auto& a=points[j];
            z[j]=(a.t-points[0].t)/span;
            center+=z[j]*.25;
            double plus=get(a.x,p), minus=get(a.x,n);
            y[j]=plus-minus;
            peak=std::max(peak,std::abs(y[j]));
            floor=std::max(floor,64*eps*(std::abs(plus)+std::abs(minus)));
        }
        if (peak<=8*floor) return 0;
        for (int j=1; j<4; ++j)
            for (int i=3; i>=j; --i) {
                if (z[i]==z[i-j]) return 0;
                y[i]=(y[i]-y[i-1])/(z[i]-z[i-j]);
            }
        // Evaluate the Newton polynomial and its first three derivatives.
        double a=center-z[0], b=center-z[1], c=center-z[2];
        double f=y[0]+a*(y[1]+b*(y[2]+c*y[3]));
        double df=y[1]+(a+b)*y[2]+(a*b+b*c+c*a)*y[3];
        double ddf=2*(y[2]+(a+b+c)*y[3]), dddf=6*y[3];
        double det=df*df-f*ddf;
        if (!(det>0)) return 0;
        double damping=(f*dddf-df*ddf)/det;
        double w2=(ddf*ddf-df*dddf)/det;
        // zeta = b/(2*w). Include growing as well as decaying modes.
        if (!(damping*damping < .16*w2)) return 0;
        return std::sqrt(w2)/span;
    }

    bool guard(const std::deque<Point>& points, double atol) {
        if (points.size()<4) {
            previous=0;
            until=0;
            return false;
        }
        double t=points[0].t, h=t-points[1].t;
        double w=frequency(points,atol);
        // Require repeat evidence, then hold for half a period. A lower
        // release threshold prevents BDF2's shorter steps from immediately
        // undoing the change. Tiny phase advances are well resolved.
        if (w*h > (t<until ? .001 : .04) && std::abs(w-previous) < .15*w)
            until=t+std::numbers::pi/w;
        previous=w;
        return t<until;
    }
};

class BDF {
    const Circuit& c;
    Stats& stats;
    AlgebraicStacks stacks{c,stats.dc_floating};
    TransientProfile* profile;
    const Sample& sample;
    const Sample& jump;
    Observations observations{c};
    MosSamples& mos;
    bool pending_jump = false;
    double maxstep = c.opt.maxstep;
    sine::Steps sine_steps;
    Vec breaks;
    vector<int> dynamic;
    vector<Ringing> windings;
    bool trap = c.opt.method==TranMethod::Trap;
    vector<const Device*> channels;
    Vec slopes, next_corner, voltage_rate;
    vector<const Device*> voltage;
    bool project_sine = false;
    vector<bool> sensors;
    vector<int> constraints;
    bool nonlinear = false;
    DevicePlan plan;
    std::unique_ptr<DCBalance> balance = DCBalance::currents(c);
    SlopeCorners corners{c};
    NodalLinear linear;
    System sys, clipped;
    Vec tail;
    std::deque<Point> past;
    Vec x, expected, history, rhs, currents, scale, dense, start_flow;
    struct Gate {
        int p,n;
        const Device* compact;
        double swing = 0, mean_step = 0;

        void accepted(const Vec& before, const Vec& after, double h) {
            if (!compact) return;
            // Terminal charges depend on all electrode differences.
            // Retain accepted motion on its physical time scale, as
            // in SDIRK2. A cluster of tiny steps at a turning point
            // must not erase it. Pure common-mode motion adds nothing.
            double motion=0;
            for (int pin : compact->pin) {
                double a=get(before,p)-get(before,pin), b=get(after,p)-get(after,pin);
                motion=std::max(motion,std::abs(b-a));
            }
            double keep=mean_step ? 1/(1+h/mean_step/7) : 0;
            swing=keep*swing+motion;
            if (motion) mean_step+=(h-mean_step)*(motion/swing);
        }
    };
    vector<Gate> controls;
    bool controlled = false;
    // A structural return path through controlled channels. Capacitive
    // coupling and gate leakage still enter F, Q and both Jacobians.
    void feedback() {
        if (std::none_of(c.devices.begin(),c.devices.end(),[](const auto& d) {
            return d.kind==Kind::NMOS || d.kind==Kind::PMOS;
        })) return;
        vector<vector<int>> graph(c.nodes);
        // Follow floating ideal voltage constraints in either orientation.
        // Only the extra regenerative defect test uses this graph. A
        // package return through a common body-tied rail is not a gate
        // loop. Recognize supply terminals with a passive path to a
        // source, excluding any node also used as a signal source or drain.
        // All supply dynamics remain in the Newton, winding and charge
        // defect tests. In particular a cross-coupled pair still loops.
        NodeGroups ideal(c.nodes+1), feed(c.nodes+1);
        vector<bool> rail(c.nodes), signal(c.nodes), fixed(c.nodes);
        for (auto& d : c.devices) {
            auto [p,n,u,v] = d.pin;
            if (d.kind==Kind::V) ideal.join(p+1,n+1);
            if (d.kind==Kind::V || d.kind==Kind::R || d.kind==Kind::L)
                feed.join(p+1,n+1);
            if (d.kind==Kind::NMOS || d.kind==Kind::PMOS) {
                if (v>=0 && (p==v || u==v)) rail[v]=true;
                for (int pin : {p,u}) if (pin>=0 && pin!=v) signal[pin]=true;
            }
        }
        for (int i=0; i<c.nodes; ++i)
            fixed[i]=!ideal.find(i+1) || (rail[i] && !signal[i] && !feed.find(i+1));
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
        // Every free gate already has edges to its free source and
        // drain. A path back exists exactly when they share a component.
        // Traverse once, even on a long chain with overlapping fanout.
        auto component = feedback_components(graph);
        for (auto& d : c.devices) if (d.kind==Kind::NMOS || d.kind==Kind::PMOS) {
            auto [p,n,u,v] = d.pin;
            if (n<0 || fixed[n]) continue;
            if ((p>=0 && component[n]==component[p]) || (u>=0 && component[n]==component[u])) {
                auto stored=d.model.level==54 || d.model.uses_osdi() ? &d : nullptr;
                controls.emplace_back(n,p,stored);
                controls.emplace_back(n,u,stored);
            }
        }
    }
    vector<const Device*> drives;
    Sample verify;

    string method_label() const { return trap ? "Trapezoidal integration" : "BDF"; }

    double tol(int i, double v) const {
        return (i<c.nodes ? c.opt.atol : 1e-3*c.opt.atol) + c.opt.rtol*std::abs(v);
    }
    double boundary(double t) const {
        double end = c.opt.stop;
        for (auto d : drives) end = std::min(end, d->source.next(t));
        auto next = std::upper_bound(breaks.begin(),breaks.end(),t);
        return next==breaks.end() ? end : std::min(end,*next);
    }

    // Retain weak currents between large, cancelling terms during
    // assembly. A zero residual after rounding them away proves nothing.
    void evaluate(double t, bool predict=false) {
        TransientTimer timer(profile ? &profile->device : nullptr);
        if (balance) balance->reset_nodes();
        plan.evaluate(x,t,t,sys,&currents,balance.get(),predict ? &sys : nullptr);
        if (balance) balance->finish_nodes(sys.f);
    }

    // A slope belongs to a whole PWL or PULSE segment. An unrelated
    // breakpoint must not cause it to be recomputed from rounded values.
    // A smooth SIN source needs its current derivative at every endpoint.
    Vec excitation(double t, bool absolute) {
        Vec drive(corners.supported() ? 0 : c.size());
        for (size_t i=0; i<drives.size(); ++i) {
            const auto& d = *drives[i];
            if (d.kind!=Kind::V && d.kind!=Kind::I) continue;
            const auto& source=d.source;
            if (!absolute && next_corner[i]!=t) continue;
            double slope=slopes[i];
            if (source.wave==Wave::Sin) slope=absolute ? sine::arriving_slope(source,t) : source.sin_slope(t);
            if (!absolute) {
                double next=next_corner[i]=source.next(t);
                if (source.wave!=Wave::Sin)
                    slope=std::isfinite(next) ? (source.at(next,0)-source.at(t,0))/(next-t) : 0;
                if (d.kind==Kind::V) voltage_rate[d.branch]=slope;
                slope-=std::exchange(slopes[i],slope);
            }
            if (drive.empty() || (t==0 && c.opt.given)) continue;
            if (d.kind==Kind::V) drive[d.branch]+=slope;
            else {
                if (d.pin[0]>=0) drive[d.pin[0]]-=slope;
                if (d.pin[1]>=0) drive[d.pin[1]]+=slope;
            }
        }
        return drive;
    }

    // In mixed compact circuits the passive derivative network omits
    // nonlinear terminal charge. For a change b in the drive slope,
    // lim_{s->0} (Jf + Jq/s)^(-1) s*b is the algebraic jump. Eliminate
    // the leading smooth O(s) motion and check convergence on refinement.
    // Never perturb stored variables. A nonlinear *voltage* jump would
    // require a new state solve and cannot be inferred from a tangent.
    bool mixed_limit(double t, double span, const Vec& drive, bool absolute) {
        if (!absolute && std::all_of(drive.begin(),drive.end(),[](double v){return v==0;})) return false;
        Vec prior(c.size()), limit(c.size());
        double h = std::min(sine_steps.limit(t,maxstep),span)*1e-4;
        for (int k=0; k<14 && std::isfinite(1/h); ++k,h/=16) {
            for (int i=0; i<c.size(); ++i) rhs[i]=h*drive[i];
            if (absolute) {
                // Recover instantaneous currents at smooth SIN points.
                // Constraint residuals from rounded voltages would look
                // like impulsive drives when multiplied by 1/h.
                for (int i=0; i<c.size(); ++i) rhs[i]-=sys.f[i];
                for (int i : constraints) rhs[i]=h*drive[i];
            }
            {
                TransientTimer timer(profile ? &profile->linear : nullptr);
                linear.solve(c,sys,1/h,rhs,stats,x,t);
            }
            bool converged = k>=2;
            for (int i=0; i<c.size(); ++i) {
                double v = (16*rhs[i]-prior[i])/15;
                double budget = .01*tol(i,std::max(std::abs(x[i]),std::abs(v)));
                converged &= std::abs(v-limit[i]) <= budget;
                limit[i]=v;
            }
            if (converged) {
                bool changed = false;
                for (int i=0; i<c.size(); ++i) {
                    if (std::abs(limit[i]) <= .02*tol(i,x[i])) { limit[i]=0; continue; }
                    if (i<c.nodes && nonlinear)
                        throw Error("E_STEP",method_label()+" cannot project a nonlinear voltage jump at "+c.names[i]);
                    changed=true;
                }
                if (!changed) return false;
                // An algebraic jump must conserve every stored charge
                // and flux. A numerically flat extrapolation alone could
                // come from a fast but finite mode on a very stiff net.
                Vec delta(c.size()), norm(c.size());
                for (auto [i,j,v] : sys.dq) {
                    delta[i]+=v*limit[j];
                    norm[i]+=std::abs(v*limit[j]);
                }
                for (int i=0; i<c.size(); ++i) {
                    if (!(std::abs(delta[i])<=64*eps*norm[i]))
                        throw Error("E_STEP",method_label()+" algebraic projection would change storage at "+c.names[i]);
                    x[i]+=limit[i];
                }
                return true;
            }
            prior=rhs;
        }
        throw Error("E_STEP",method_label()+" could not resolve the algebraic jump at "+number(t)+" s.");
    }

    void restart(double t, double span) {
        if (t==0) evaluate(t);
        Vec change=excitation(t,false);
        bool changed=corners.supported() ? corners.update(t,x,stats) : mixed_limit(t,span,change,false);
        if (changed) {
            if (mos.empty()) jump(t,x);
            else pending_jump = true;
            evaluate(t);
        }
        start_flow = sys.f;
        past.clear();
    }

    void solve(double end, const Formula& f) {
        const auto& a = past[0];
        for (int i=0; i<c.size(); ++i) {
            double e = 0, q = 0, v = 0;
            for (int j=1; j<int(past.size()); ++j) {
                double dx = (past[j].x[i]-a.x[i])+(past[j].tail[i]-a.tail[i]);
                e += f.pred[j]*dx;
                if (!f.trapezoid && j < f.k) {
                    q += f.d[j]*(past[j].q[i]-a.q[i]);
                    v += f.d[j]*dx;
                }
            }
            expected[i] = x[i] = a.x[i]+e;
            tail[i] = 0;
            history[i] = f.trapezoid ? a.flow[i] : q/f.h;
            dense[i] = v/f.h;
        }
        plan.add_storage(dense,history);
        double update = infinity;
        int failing = 0;
        double residual = 0;
        for (int pass=0; pass<16; ++pass) {
            ++stats.newton;
            // Both exits below require pass > 0. Only the initial
            // extrapolation may use a CMG tangent. At a restart even
            // the first pass uses the full device laws.
            if (!stats.dc_floating.empty()) stacks.project(x);
            evaluate(end,pass==0 && past.size()>1);
            for (int i=0; i<c.size(); ++i) {
                dense[i] = (x[i]-a.x[i])+(tail[i]-a.tail[i]);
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
                if (ratio>worst) {
                    worst=ratio;
                    failing=i;
                    residual=rhs[i];
                }
            }
            // A one-tick step at high bias can have identical rounded
            // endpoint voltages while charging a capacitor. Apply KVL to
            // the increments as well as checking the absolute residual
            // above. Only the affine constraints have known increments.
            for (auto d : voltage) {
                auto [p,n,u,v]=d->pin;
                int i=d->branch;
                double drive=d->kind==Kind::E ? d->value*(get(dense,u)-get(dense,v)) :
                             d->kind==Kind::H ? d->value*dense[d->control] : f.h*voltage_rate[i];
                rhs[i]=drive-(get(dense,p)-get(dense,n));
            }
            // Never accept the extrapolation without a correction.
            // A sub-tolerance initial seed can drive a full swing.
            if (pass > 0 && worst <= 1 && update <= .1) {
                trial_residual = worst;
                return;
            }
            {
                TransientTimer timer(profile ? &profile->linear : nullptr);
                if (pass%2) linear.resolve(rhs,stats);
                else linear.solve(c,sys,f.alpha,rhs,stats,x,end);
            }
            update = 0;
            for (int i=0; i<c.size(); ++i)
                update = std::max(update,std::abs(rhs[i])/tol(i,x[i]));
            if (pass > 0 && worst <= 1 && update <= .1) {
                trial_residual = worst;
                return;
            }
            // A fixed C or L can have a large DC offset and a physical
            // displacement smaller than one ulp on a short step. Keep
            // that displacement in the storage term and its history.
            // Static terminal currents still use the rounded endpoint.
            for (int i=0; i<c.size(); ++i) {
                double a=x[i], b=rhs[i]+tail[i], sum=a+b;
                tail[i]=std::abs(a)>=std::abs(b) ? (a-sum)+b : (b-sum)+a;
                x[i]=sum;
            }
        }
        throw Error("E_NEWTON",method_label()+" Newton did not converge at "+c.names[failing]+
                    ", residual "+number(residual)+", scaled update "+number(update)+".");
    }

    double defect(const Formula& f) {
        // First after each corner, estimate the difference between
        // backward Euler and a trapezoidal charge update. Map the
        // current discrepancy through the last Newton matrix.
        if (past.size()==1) {
            for (int i=0; i<c.size(); ++i)
                rhs[i] = .5*(sys.f[i]-start_flow[i]);
            {
                TransientTimer timer(profile ? &profile->linear : nullptr);
                linear.resolve(rhs,stats);
            }
            double worst = 0;
            for (int i : dynamic)
                worst = std::max(worst,std::abs(rhs[i])/tol(i,x[i]));
            return worst;
        }
        const auto& a = past[0].x;
        double worst = 0;
        for (int i : dynamic) {
            double error = std::abs(x[i]-expected[i]);
            double limit = tol(i,std::max(std::abs(a[i]),std::abs(x[i])));
            worst = std::max(worst,error/limit);
        }
        {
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
            {
                TransientTimer timer(profile ? &profile->linear : nullptr);
                linear.resolve(rhs,stats);
            }
            // Compare solutions of the same differentiated KCL. A
            // prescribed current through an inductor fixes the island
            // voltage analytically. Its Q predictor error divided by h
            // is not a defect in the projected voltage.
            if (corners.projects_voltage()) {
                std::fill(dense.begin(),dense.end(),0);
                for (auto [i,j,v] : sys.df) dense[i] += v*rhs[j];
                corners.project_voltage_error(past[0].t+f.h,rhs,dense,stats);
            }
            for (int i : dynamic) {
                double limit = tol(i,std::max(std::abs(a[i]),std::abs(x[i])));
                double response = std::abs(rhs[i])/(limit*f.local);
                if (!std::isfinite(response)) throw Error("E_STEP","Nonfinite projected defect");
                worst = std::max(worst,response);
            }
        }
        // For regenerative modes, compare defect to increment. A
        // tolerance based on the common-mode voltage can lose the
        // entire growing component. On linear controlled networks
        // project differences through the static Jacobian first.
        for (const auto& [p,n,compact,swing,mean_step] : controls) {
            auto drop = [&](const Vec& u){ return get(u,p)-get(u,n); };
            double s = drop(a), b = drop(x);
            // A near-ground compact gate shares a terminal-charge
            // subtraction with all electrodes. Its source and drain
            // may have a large bias even when this drop is near zero.
            double operands = std::abs(get(x,p))+std::abs(get(x,n));
            if (compact) {
                operands=0;
                for (int pin : compact->pin) operands+=std::abs(get(x,pin));
            }
            double floor = 64*eps*operands;
            double limit = floor + .02*c.opt.rtol*c.opt.atol + c.opt.rtol*std::abs(b-s);
            // Cap the extra scale at 5% of the absolute budget.
            // A quiet latch starts with no additional allowance.
            if (compact) limit += std::min(.05*c.opt.atol,.2*std::sqrt(c.opt.rtol)*swing);
            worst = std::max(worst,(f.alpha*f.h)*std::abs(b-drop(expected))/limit);
        }
        if (controlled) {
            // A tangent can misinterpret the curvature of a clamping
            // diode as error even with nearly constant net KCL current.
            // Extrapolate the actual nonlinear net current instead.
            Vec change(c.nodes), err(c.nodes);
            if (nonlinear) {
                for (int i=0; i<c.nodes; ++i) if (sensors[i]) {
                    change[i]=err[i]=sys.f[i]-past[0].flow[i];
                    for (size_t j=1; j<past.size(); ++j)
                        err[i]-=f.pred[j]*(past[j].flow[i]-past[0].flow[i]);
                }
            } else {
                for (auto [i,j,v] : sys.df) if (i<c.nodes) {
                    change[i] += v*(x[j]-a[j]);
                    err[i] += v*(x[j]-expected[j]);
                }
            }
            // A current-controlled source senses a branch unknown.
            for (int i=c.nodes; i<c.size(); ++i) if (sensors[i]) {
                double budget=64*eps*std::abs(x[i])+2e-5*c.opt.rtol*c.opt.atol+
                              c.opt.rtol*std::abs(x[i]-a[i]);
                worst=std::max(worst,(f.alpha*f.h)*std::abs(x[i]-expected[i])/budget);
            }
            for (int i=0; i<c.nodes; ++i) if (sensors[i]) {
                double budget = 64*eps*scale[i] + 2e-5*c.opt.rtol*c.opt.atol +
                                c.opt.rtol*std::abs(change[i]);
                worst = std::max(worst,(f.alpha*f.h)*std::abs(err[i])/budget);
            }
        }
        // A gate can turn on just as its drain falls to zero. The
        // channel current then vanishes at both ends of the step. Bound
        // the unresolved turn-on region by the square-law current floor.
        for (auto d : channels) {
            double u = level1_bias(*d,a).over, v = level1_bias(*d,x).over;
            if ((u>0)==(v>0)) continue;
            double beta=d->model.kp*d->w/d->l;
            double scale=std::sqrt(2e-3*c.opt.atol/beta);
            worst=std::max(worst,std::max(u,v)/(scale*f.local));
        }
        return worst*f.local;
    }

    // Interpolate x on the nodes of the degree-k charge polynomial.
    void interpolate_at(const Formula& f, double u) {
        dense = x;
        for (int m=0; m<f.k; ++m) {
            double w = f.weight(m,u);
            for (int i=0; i<c.size(); ++i)
                dense[i] += w*(past[m].x[i]-x[i]);
        }
    }

    // Apply the same charge derivative as the converged Newton residual.
    // A rejected trial never becomes history. For trap keep the previous
    // displacement separately, even when hidden by large conduction.
    void rates(const Formula& f, vector<MosState>& values) {
        if (values.empty()) return;
        const auto& a=past.front();
        for (int j=0; j<(f.trapezoid ? 1 : f.k); ++j) {
            const auto& v=j ? past[j].x : x;
            const auto& low=j ? past[j].tail : tail;
            for (int k=0; k<c.size(); ++k)
                dense[k]=(v[k]-a.x[k])+(low[k]-a.tail[k]);
            for (size_t m=0; m<values.size(); ++m) {
                const auto& point=j ? past[j].mos[m].point : values[m].point;
                auto delta=mos_delta(a.mos[m].point,point,dense);
                for (int k=0; k<4; ++k) {
                    double rate=(j ? f.d[j]/f.h : f.alpha)*delta[k];
                    if (f.trapezoid) rate-=a.mos[m].rate[k];
                    values[m].rate[k]+=rate;
                }
            }
        }
        if (past.size()!=1) return;
        // History restarts with backward Euler. Its first accepted
        // secant gives a one-sided estimate of the departing current.
        for (size_t m=0; m<values.size(); ++m) {
            auto& start=past.front().mos[m];
            start.rate=values[m].rate;
            MosPoint::Pins right;
            for (int k=0; k<4; ++k) right[k]=start.current(k);
            auto& d=*observations.transistors[m];
            pending_jump |= right!=mos.current(d);
            mos.projected(d,right);
        }
        if (std::exchange(pending_jump,false)) jump(a.t,a.x);
    }

    void interpolate(const Formula& f, double end, const vector<MosState>& values) {
        auto currents_at = [&](double u) {
            for (size_t m=0; m<values.size(); ++m) {
                MosPoint::Pins value;
                for (int k=0; k<4; ++k) {
                    double y=values[m].current(k);
                    value[k]=y;
                    if (u<1) for (int i=0; i<f.k; ++i)
                        value[k]+=f.weight(i,u)*(past[i].mos[m].current(k)-y);
                }
                mos.projected(*observations.transistors[m],value);
            }
        };
        constexpr int pieces = 16;
        double last = past[0].t;
        for (int j=1; j<pieces; ++j) {
            double u = double(j)/pieces, t = past[0].t+u*f.h;
            if (t <= last || t >= end) continue;
            last = t;
            interpolate_at(f,(t-past[0].t)/f.h);
            currents_at((t-past[0].t)/f.h);
            sample(t,dense);
        }
        currents_at(1);
        sample(end,x);
    }

    double trial_residual = 0;

public:
    BDF(const Circuit& c, Stats& s, const Sample& output, const Sample& right, TransientProfile* timing, MosSamples& observer)
        : c(c), stats(s), profile(timing), sample(output), jump(right), mos(observer), plan(c), tail(c.size()), x(c.size()),
          expected(c.size()), history(c.size()), rhs(c.size()), currents(c.size()),
          scale(c.size()), dense(c.size()) {
        stats.method = trap ? "trap" : "bdf";
        stats.bdf_order_limit=trap ? 2 : 5;
        for (int i=0; i<c.nodes; ++i) dynamic.push_back(i);
        for (const Device& d : c.devices) {
            if (d.kind==Kind::L || saturating_coil(d)) {
                if (!trap) windings.push_back({&d});
                dynamic.push_back(d.branch);
            }
            if (d.kind==Kind::V || d.kind==Kind::E || d.kind==Kind::H) {
                constraints.push_back(d.branch);
                if (d.source.wave!=Wave::Sin) voltage.push_back(&d);
            }
            if (d.kind==Kind::G || d.kind==Kind::E || d.control>=0) controlled=true;
            if (!corners.supported() && d.source.wave==Wave::Sin) project_sine=true;
            if (mos_drain(d) && d.model.level==1 && !d.physics) channels.push_back(&d);
            nonlinear |= mos_drain(d) || d.kind==Kind::D || d.kind==Kind::NPN ||
                         d.kind==Kind::PNP || d.physics!=nullptr;
            if (d.physics && d.physics->guarded)
                throw Error("E_OPTION", d.name + " needs behavioral event location. Use tran.method=auto.");
            if (d.physics && !d.physics->current_inputs.empty()) controlled=true;
            if (d.physics && d.physics->model->breakpoints)
                d.physics->model->breakpoints(d.physics->params,breaks);
            if (d.source.wave!=Wave::DC) {
                if (d.source.wave==Wave::Sin) sine_steps.add(d.source,.03125);
                if (d.source.wave==Wave::Tone)
                    maxstep = std::min(maxstep,.03125/d.source.args[2]);
                if (d.source.wave!=Wave::Tone) drives.push_back(&d);
            }
        }
        if (!corners.supported()) check_open_motion(c);
        std::sort(breaks.begin(),breaks.end());
        slopes.resize(drives.size());
        next_corner.resize(drives.size());
        voltage_rate.resize(c.size());
        if (controlled) {
            sensors=sdirk::Feedback(c,false,false).controllers();
            controlled=std::any_of(sensors.begin(),sensors.end(),[](bool b){return b;});
        }
        feedback();
        plan.split_storage();
        linear.prepare(c);
    }

    Vec flow() const { return trap || (controlled && nonlinear) ? sys.f : Vec{}; }

    void run(Vec initial) {
        x=std::move(initial);
        verify=regeneration_check(c,stats);
        if (!mos.empty()) mos.start(c,x);
        sample(0,x);
        double t=0, edge=boundary(t);
        restart(0,edge);
        auto initial_mos=observations.terminals(x);
        past.push_front({0,x,sys.q,tail,observations.values(0,x,sys,initial_mos),flow(),std::move(initial_mos)});
        double h=std::min(sine_steps.limit(0,maxstep),edge*c.opt.rtol);
        // Resume from the previous viable scale after adjacent corners.
        // A growth request of 1.35 times one tick still rounds to one
        // tick, so carrying only that final interval can stall forever.
        double resume=0;
        int order_limit=stats.bdf_order_limit;
        int retries=0;
        double prior=1;
        while (t<c.opt.stop) {
            if (stats.steps>=c.opt.maxsteps)
                throw Error("E_STEPS",method_label()+" reached the step limit at "+number(t)+" s.");
            double span=edge-t;
            double tick=std::nextafter(t,edge)-t;
            double step_limit=sine_steps.limit(t,maxstep);
            if (step_limit<tick)
                throw Error("E_TIME_RESOLUTION",method_label()+" maxstep is below one time increment at "+number(t)+" s.");
            h=std::clamp(h,tick,step_limit);
            double end = t+h>=edge ? edge : t+(span<1.1*h ? span*.5 : h);
            if (!(end>t))
                throw Error("E_TIME_RESOLUTION",method_label()+" cannot advance at "+number(t)+" s.");
            Formula f(end,past,trap);
            try {
                solve(end,f);
            } catch (const Error& e) {
                if (e.code!="E_NEWTON" && e.code!="E_BACKWARD" && e.code!="E_NONFINITE" &&
                    e.code!="E_SINGULAR" && e.code!="E_DEVICE") throw;
                ++stats.rejected;
                if (profile) {
                    if (e.code=="E_NEWTON") ++profile->newton_retries;
                    else ++profile->other_solve_retries;
                }
                // At a current ramp corner the first voltage motion can
                // be quadratic in h. Resolving a compact charge difference
                // at span*rtol can already be impossible. A shorter step
                // then magnifies roundoff through dQ/h. Once, try the
                // second-order controller's scale as a fresh proposal.
                // Keep all Newton, balance and defect tests unchanged.
                if (!trap && !retries && past.size()==1 && (e.code=="E_NEWTON" || e.code=="E_BACKWARD") &&
                    std::any_of(drives.begin(),drives.end(),[](const Device* d) {
                        return d->kind==Kind::I && (d->source.wave==Wave::PWL || d->source.wave==Wave::Pulse);
                    }) && std::any_of(c.devices.begin(),c.devices.end(),[](const Device& d) {
                        return d.model.level==54 || d.model.uses_osdi();
                    })) {
                    double proposal=std::min(step_limit,span*std::min(.01,std::cbrt(c.opt.rtol)));
                    if (proposal>f.h) {
                        ++retries;
                        h=proposal;
                        continue;
                    }
                }
                if (++retries>=24 || t+f.h/4==t)
                    throw Error(e.code,"At "+number(t)+" s with h="+number(f.h)+" s. "+e.what());
                h=.25*f.h;
                continue;
            }
            bool projected = past.size()>1 && corners.projects_voltage();
            if (projected) {
                corners.project(end,x,sys,stats);
                evaluate(end);
            }
            double error=defect(f);
            if (error<=1 && corners.projects()) {
                if (!projected) {
                    corners.project(end,x,sys,stats);
                    evaluate(end);
                }
            } else if (error<=1 && project_sine &&
                       mixed_limit(end,std::min(step_limit,c.opt.stop),excitation(end,true),true))
                evaluate(end);
            auto pins=observations.terminals(x);
            auto readings=observations.values(end,x,sys,pins);
            double probe_error=observations.defect(f,past,readings);
            bool probe_limited=probe_error>error;
            error=std::max(error,probe_error);
            if (!std::isfinite(error)) throw Error("E_STEP","Nonfinite projected charge defect.");
            if (profile) {
                auto& counts = error>1 ? profile->rejected : profile->accepted;
                ++counts[probe_limited ? TransientProfile::Current :
                    error ? TransientProfile::Projected : TransientProfile::Zero];
            }
            double factor=std::clamp(.85*std::pow(error,-1./(f.k+1)),.2,1.35);
            if (error<=1) {
                if (!retries && f.k==order_limit) {
                    double pi=.9*std::pow(error,-.7/(f.k+1))*std::pow(prior,.4/(f.k+1));
                    factor=std::clamp(pi,.2,1.35);
                }
                // Contact-current noise can keep the predictor above
                // the PI target even as h shrinks. Do not shrink after
                // a passing probe test alone. Failed trials still retry.
                // With trap, a near-balanced latch can alternate between
                // zero and one ulp of predictor error. The PI memory of
                // zero then repeatedly shrinks an already accurate step.
                if (probe_limited || (trap && error<.1)) factor=std::max(factor,1.);
                prior=std::max(error,1e-10);
            }
            double requested=h;
            h=std::min(maxstep,f.h*factor);
            if (factor>1 && t+f.h==t+h && end<edge)
                h=std::min(maxstep,std::max(h,requested*factor));
            if (error>1) {
                ++stats.rejected;
                if (++retries>=32 || std::nextafter(t,end)==end)
                    throw Error("E_STEP",method_label()+" defect "+number(error)+" at "+number(t)+
                                " s with h="+number(f.h)+" s. Check slopes and tolerances.");
                if (!(t+h<end)) h=std::nextafter(end,t)-t;
                if (!(t+h>t)) h=std::nextafter(t,end)-t;
                continue;
            }
            if (verify) verify(end,x);
            rates(f,pins);
            observations.integrate(f,past,end,readings,[&](const Observations::Signal& m, double time) {
                interpolate_at(f,(time-past[0].t)/f.h);
                {
                    TransientTimer timer(profile ? &profile->device : nullptr);
                    plan.evaluate(dense,time,clipped);
                }
                long double charge=0;
                for (int n : m.nodes) charge-=m.sign*clipped.q[n];
                return double(charge);
            },[&](const Observations::Signal& m, double lo, double hi) {
                // Difference state first, then apply fixed storage. In
                // particular C*dV can be measurable below one ulp of C*V.
                std::fill(dense.begin(),dense.end(),0);
                bool full=lo==t && hi==end;
                for (int j=0; j<(full ? 1 : f.k); ++j) {
                    double w=full ? -1 : f.difference(j,(lo-t)/f.h,(hi-t)/f.h,(hi-lo)/f.h);
                    for (int i=0; i<c.size(); ++i)
                        dense[i]+=w*((past[j].x[i]-x[i])+(past[j].tail[i]-tail[i]));
                }
                if (m.drain_area) {
                    const auto& a=past[0].mos[m.mos].point;
                    const auto& b=pins[m.mos].point;
                    int copies=c.queries[m.query].current_copies;
                    if (full) return static_cast<long double>(mos_delta(a,b,dense)[0])/copies;
                    Vec delta=dense;
                    auto at = [&](double time) {
                        interpolate_at(f,(time-t)/f.h);
                        return mos_point(c,*observations.transistors[m.mos],dense);
                    };
                    auto left=lo==t ? a : at(lo);
                    auto right=hi==end ? b : at(hi);
                    return static_cast<long double>(mos_delta(left,right,delta)[0])/copies;
                }
                if (auto d=m.capacitor)
                    return static_cast<long double>(d->value)*(get(dense,d->pin[0])-get(dense,d->pin[1]))/
                           c.queries[m.query].current_copies;
                std::fill(rhs.begin(),rhs.end(),0);
                plan.add_storage(dense,rhs);
                long double charge=0;
                for (int n : m.nodes) charge-=m.sign*rhs[n];
                return charge;
            });
            for (auto& gate : controls) gate.accepted(past[0].x,x,f.h);
            interpolate(f,end,pins);
            stats.bdf_peak_order=std::max(stats.bdf_peak_order,f.k);
            stats.bdf_scaled_residual=std::max(stats.bdf_scaled_residual,trial_residual);
            ++stats.steps;
            retries=0;
            t=end;
            if (t==edge && t<c.opt.stop) {
                edge=boundary(t);
                restart(t,edge-t);
                h=std::max(h,resume);
                double start=(edge-t)*c.opt.rtol;
                resume=start<std::nextafter(t,edge)-t ? h : 0;
                h=std::min(h,start);
                pins=observations.terminals(x);
                readings=observations.values(t,x,sys,pins);
            }
            past.push_front({end,x,sys.q,tail,std::move(readings),flow(),std::move(pins)});
            // Adjust only after acceptance. Discard older points so the
            // predictor, derivative and dense output all use the same order.
            bool ringing=false;
            for (auto& winding : windings) ringing |= winding.guard(past,c.opt.atol);
            if (ringing && order_limit>2) ++stats.bdf_order_drops;
            order_limit=ringing ? 2 : stats.bdf_order_limit;
            while (int(past.size())>order_limit+1) past.pop_back();
        }
    }

    Results finish(const Meter& meter) {
#ifdef MIRCH_OSDI
        if (profile) profile->osdi_predictions += plan.osdi_predictions();
#endif
#ifdef MIRCH_BSIM4
        if (profile) profile->bsim_predictions += plan.bsim_predictions();
#endif
        Results results=meter.finish();
        observations.finish(results);
        return results;
    }
};
} // namespace

Results bdf(const Circuit& original, Meter& meter, const Sample& sample,
            const Sample& jump, Stats& stats, TransientProfile* profile, MosSamples& mos) {
    std::unique_ptr<Circuit> released;
    Vec x;
    {
        TransientTimer timer(profile ? &profile->initial : nullptr);
        if (original.prebias) {
            released=std::make_unique<Circuit>(original);
            x=prebias_start(*released,stats);
        } else x=original.opt.given ? initial(original,stats) : transient_bias(original,stats);
    }
    BDF step(released ? *released : original,stats,sample,jump,profile,mos);
    step.run(std::move(x));
    return step.finish(meter);
}
} // namespace mirch
