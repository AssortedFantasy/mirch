#include "regions_trace.hpp"
#include "pulse_load.hpp"
#include "extraction/periodic.hpp"
#include <algorithm>
#include <cmath>

namespace mirch {
namespace {
using pulse::Real;
using pulse::Index;
using pulse::Phase;

// The rest of either region can be arbitrarily complicated. An ideal
// clamp fixes its terminal voltage, and a passive tap seeing only clamps,
// grounded storage and prescribed currents has one scalar equation
//     tau * x' + x = dc + gain * u.
// Reject any other path into the tap, even an apparently quiet one.
struct Tap {
    const Source* drive = nullptr;
    Real dc = 0, gain = 0, conductance = 0, cap = 0, initial = 0, tau = 0, correction = 0;
    bool valid = true, simple = true;
    double resistor = 0;

    // Compare the original component and waveform parameters. Equal
    // rounded time constants alone cannot establish cancellation.
    bool matches(const Tap& other) const {
        return valid && other.valid && simple && other.simple && cap && cap==other.cap &&
               resistor==other.resistor && gain==other.gain && drive && other.drive &&
               drive->wave==other.drive->wave && drive->args==other.drive->args;
    }

    void add(const Device& d, Real scale) {
        if (d.kind == Kind::V && d.pin[0] < 0) scale = -scale;
        const auto& s = d.source;
        if (s.wave == Wave::DC) {
            Real term = scale*d.value, sum = dc+term;
            correction += std::abs(dc)>=std::abs(term) ? (dc-sum)+term : (term-sum)+dc;
            dc = sum;
        } else if ((s.wave == Wave::PWL || s.wave == Wave::Pulse) && (!drive || drive == &s)) {
            drive = &s;
            gain += scale;
        } else valid = false;
    }

    Real at(double t) const { return drive ? dc+gain*drive->at(t,0) : dc; }

    // Limit the translation to a voltage present in every drive
    // endpoint and in the initial state. A large DC supply canceled
    // by an opposing current need not imply a large observed voltage.
    Real common() const {
        Real nearest=dc;
        auto include=[&](Real v) {
            if ((v>0)!=(nearest>0)) nearest=0;
            if (std::abs(v)<std::abs(nearest)) nearest=v;
        };
        include(initial);
        if (drive) {
            const auto& args=drive->args;
            if (drive->wave==Wave::Pulse) {
                include(dc+gain*args[0]);
                include(dc+gain*args[1]);
            } else {
                for (size_t i=1; i<args.size(); i+=2) include(dc+gain*args[i]);
            }
        }
        return nearest;
    }

    void finish(bool given) {
        if (!(conductance > 0)) { valid = false; return; }
        dc = (dc+correction)/conductance;
        gain /= conductance;
        tau = cap/conductance;
        if (!given || !cap) initial = at(0);
        valid &= std::isfinite(double(initial)) && std::isfinite(tau);
    }
};

struct Arc {
    Phase p;
    Real x;
    Real at(Real t) const { return p.tau ? p.load(x,t) : p.input(t); }
    Real area(Real l, Real r) const {
        Real dt=r-l;
        if (!p.tau) return dt*std::midpoint(at(l),at(r));
        Real z=dt/p.tau;
        if (z<1e-3L) return p.short_area(x,l,r,1,0);
        // Average the local ramp response without subtracting two
        // primitives measured all the way from the phase origin.
        Real y=at(l), phi=Phase::ramp(z);
        return dt*(y+(p.input(l)-y)*phi+p.slope()*dt*(.5L-phi/z));
    }
    Real tail() const { return p.tau ? (p.u-x)/p.tau-p.slope() : 0; }
    Real derivative(Real t) const {
        if (!p.tau) return p.slope();
        Real z=t/p.tau;
        return (p.u-x)/p.tau*std::exp(-z)-p.slope()*std::expm1(-z);
    }
};

// Time of the only possible zero of a exp(-t/p) - b exp(-t/n).
Real zero(Real a, Real p, Real b, Real n) {
    if (!p || !n || p == n || !a || !b || (a > 0) != (b > 0)) return -1;
    Real change=(a-b)/b;
    return (std::abs(change)<.5L ? std::log1p(change) : std::log(a/b))*p*n/(n-p);
}

template<class F> Real isolate(Real l, Real r, F positive) {
    for (;;) {
        Real m = std::midpoint(l,r);
        if (l == m || m == r) break;
        if (positive(m)) r = m;
        else l = m;
    }
    return r;
}

struct Span {
    Real start;
    Arc a,b;
    bool at_rest;
    Real width() const { return a.p.h; }
    Real at(Real t) const { return a.at(t) - b.at(t); }
    Real slope(Real t) const { return a.derivative(t) - b.derivative(t); }
    Real bend() const {
        if (!a.p.tau || !b.p.tau) return -1;
        return zero(a.tail()/a.p.tau,a.p.tau,b.tail()/b.p.tau,b.p.tau);
    }

    // The difference is affine plus at most two exponentials. Split
    // its derivative at the single possible bend, then isolate both
    // stationary points. Neither terminal's own peak need be a candidate.
    template<class F> bool arcs(F visit) const {
        Real split = bend(), last = 0;
        auto interval = [&](Real l, Real r) {
            Real dl = slope(l), dr = slope(r);
            if ((dl < 0 && dr > 0) || (dl > 0 && dr < 0)) {
                Real turn = isolate(l,r,[&](Real t) { return dr > 0 ? slope(t)>=0 : slope(t)<=0; });
                if (!visit(last,turn)) return false;
                last = turn;
            }
            return true;
        };
        Real h = width();
        if (!(split > 0 && split < h)) split = h;
        return interval(0,split) && (split == h || interval(split,h)) && visit(last,h);
    }
};

struct Calendar {
    struct Ramp { Real begin, end, lo, hi; };
    vector<Ramp> parts;
    size_t next = 0;

    bool build(const Tap& tap, Real end, bool repeat) {
        const Source* drive = tap.drive;
        if (!drive) parts.push_back({0,end,tap.dc,tap.dc});
        else if (repeat) {
            const auto& args = drive->args;
            Real lo=tap.dc+tap.gain*args[0], hi=tap.dc+tap.gain*args[1];
            if (args[2]) parts.push_back({0,args[2],lo,lo});
            for (int k=0;; ++k) {
                Real t=Real(args[2])+k*Real(args[6]);
                if (t>=end) break;
                if (k>=64) return false;
                Real up=t+args[3], down=up+args[5], low=down+args[4], stop=t+args[6];
                if (std::abs(stop-low)<=2*std::numeric_limits<double>::epsilon()*args[6]) low=stop;
                if (!(t<up && up<=down && down<low && low<=stop)) return false;
                parts.push_back({t,up,lo,hi});
                if (up<down) parts.push_back({up,down,hi,hi});
                parts.push_back({down,low,hi,lo});
                if (low<stop) parts.push_back({low,stop,lo,lo});
            }
        } else {
            for (double t=0; t<end;) {
                if (parts.size()>=4096) return false;
                double u=drive->next(t);
                // Clip the original PWL span in extended precision
                // when the stop lies inside the last ramp.
                if (!std::isfinite(u) || (drive->wave==Wave::Pulse && u>end)) u=double(end);
                if (!(t<u)) return false;
                parts.push_back({t,u,tap.at(t),tap.at(u)});
                t=u;
            }
        }
        return true;
    }

    const Ramp& current() const { return parts[next]; }

    Phase clip(Real t, Real end, Real tau) {
        const auto& p = current();
        auto at = [&](Real x) { return std::lerp(p.lo,p.hi,(x-p.begin)/(p.end-p.begin)); };
        if (end == p.end) ++next;
        return {at(t),at(end),end-t,tau};
    }
};

// After both pulse trains start, every fixed-phase value is a periodic
// solution plus two free decays. Keep each pole's correction separately.
struct Response {
    vector<Span> prefix, cycle;
    Real origin=0, period=0, scale=0, jitter=0, slope_jitter=0, corner=0;
    struct Decay {
        Real tau=0, amplitude=0;
        Real at(Real t) const { return tau ? amplitude*std::exp(-t/tau) : 0; }
        Real drift(Real t, Real width) const {
            return tau ? std::abs(at(t))*-std::expm1(-width/tau) : 0;
        }
    } p,n;

    // Never round a nearly synchronous pair into phase lock. Small
    // integer multiples of binary64 periods are exact in 64-bit mantissas.
    static Real shared_period(Real a,Real b) {
        if (a==b || !a) return b;
        if (std::numeric_limits<Real>::digits<59) return 0;
        for (int i=1,j=1; i<=32 && j<=32;) {
            if (a*i==b*j) return a*i;
            if (a*i<b*j) ++i;
            else ++j;
        }
        return 0;
    }

    bool build(Tap a, Tap b, const Options& opt) {
        if (!a.valid || !b.valid || (!a.drive && !b.drive)) return false;
        // Subtract a common DC component before adding the excitation.
        // Adding a nanovolt to 10^12 V erases it even in extended precision.
        if ((a.dc>0)==(b.dc>0) && a.dc && b.dc) {
            Real u=a.common(), v=b.common();
            Real reference=std::abs(u)<std::abs(v) ? u : v;
            for (Tap* tap : {&a,&b}) {
                tap->dc-=reference;
                if (opt.given && tap->cap) tap->initial-=reference;
                else tap->initial=tap->at(0);
            }
        }
        bool repeat = true;
        Real first=infinity;
        for (const Tap* tap : {&a,&b}) if (tap->drive) {
            if (tap->drive->wave != Wave::Pulse) { repeat=false; break; }
            const auto& args=tap->drive->args;
            period=shared_period(period,args[6]);
            if (!period) { repeat=false; break; }
            first=std::min(first,Real(args[2]));
            origin=std::max(origin,Real(args[2]));
        }
        repeat &= origin-first<period && origin+8*period<opt.stop;
        if (!repeat) { origin=opt.stop; period=0; }
        else for (const Tap* tap : {&a,&b}) if (tap->drive) {
            const auto& u=tap->drive->args;
            if (!extraction::Periodic::supported(u,opt)) return false;
            if (!extraction::Periodic::exact(u,opt.stop)) {
                // A time warp by at most dt changes the input by dt
                // times its largest slope. A passive filter cannot
                // amplify this, and its ODE bounds the slope error.
                Real dt=std::numeric_limits<double>::epsilon()*(opt.stop+period+origin);
                Real h=std::min(u[3],u[4]);
                Real error=dt*std::abs(tap->gain*(Real(u[1])-u[0]))/h;
                jitter+=error;
                if (!tap->tau) corner=dt;
                slope_jitter+=2*error/(tap->tau ? tap->tau : h-2*dt);
            }
        }

        Calendar aa,bb;
        Real end=origin+period;
        if (!aa.build(a,end,repeat) || !bb.build(b,end,repeat)) return false;
        Real x=a.initial,y=b.initial;
        bool quiet=x==a.at(0) && y==b.at(0);
        auto fill = [&](vector<Span>& spans,Real start,Real stop) {
            for (Real t=start; t<stop;) {
                if (aa.next>=aa.parts.size() || bb.next>=bb.parts.size()) return false;
                Real u=std::min({stop,aa.current().end,bb.current().end});
                if (!(u>t)) return false;
                Phase r=aa.clip(t,u,a.tau), s=bb.clip(t,u,b.tau);
                auto& f=spans.emplace_back(Span{t-start,{r,x},{s,y},quiet});
                quiet &= r.u==r.end && s.u==s.end;
                scale=std::max({scale,std::abs(x),std::abs(y),std::abs(r.u),std::abs(r.end),
                                std::abs(s.u),std::abs(s.end)});
                x=f.a.at(u-t);
                y=f.b.at(u-t);
                t=u;
            }
            return std::isfinite(scale) && std::isfinite(x) && std::isfinite(y);
        };
        if (!fill(prefix,0,origin)) return false;
        if (!repeat) return true;

        Real x0=x,y0=y;
        x=y=0;
        if (!fill(cycle,origin,end)) return false;
        // One-period map from zero supplies the affine offset.
        if (a.tau) x/=-std::expm1(-period/a.tau);
        if (b.tau) y/=-std::expm1(-period/b.tau);
        p={a.tau,x0-x};
        n={b.tau,y0-y};
        for (auto& f:cycle) {
            f.a.x=x;
            f.b.x=y;
            x=f.a.at(f.width());
            y=f.b.at(f.width());
        }
        return std::isfinite(x) && std::isfinite(y);
    }

    Span span(const Span& sf,Index k) const {
        Span f=sf;
        Real t=k*period+f.start;
        f.at_rest &= k==0;
        f.a.x=f.at_rest ? f.a.p.u : f.a.x+p.at(t);
        f.b.x=f.at_rest ? f.b.p.u : f.b.x+n.at(t);
        f.start=origin+t;
        return f;
    }

    // A sampled leg lost scale against the difference. Reconstruct
    // the requested linear functional of the finite ramp response.
    bool linear(const Query& q, Result& out) const {
        if (period) return false;
        if (q.metric==Metric::Value) {
            for (const auto& f:prefix) if (q.at<=f.start+f.width()) {
                double value=double(f.at(Real(q.at)-f.start));
                if (!std::isfinite(value)) return false;
                out=Result{unit(q),value};
                return true;
            }
            return false;
        }
        Real value=0, correction=0;
        for (const auto& f:prefix) {
            Real l=std::max(0.L,q.from-f.start), r=std::min(f.width(),q.to-f.start);
            if (l>=r) continue;
            Real term=f.a.area(l,r)-f.b.area(l,r), sum=value+term;
            correction+=std::abs(value)>=std::abs(term) ? (value-sum)+term : (term-sum)+value;
            value=sum;
        }
        if (!std::isfinite(double(value+correction))) return false;
        out=Result{unit(q),double(value+correction)};
        return true;
    }

    Real guard() const { return jitter+256*std::numeric_limits<Real>::epsilon()*scale; }
};

struct Search {
    const Response& wave;
    const Query& q;
    Real sign = q.metric == Metric::Rise || q.metric == Metric::Max ? 1 : -1;
    bool edge = q.metric == Metric::Rise || q.metric == Metric::Fall;
    Real best=-infinity;
    int left=q.count, budget=256;

    // An interval around one representative cycle bounds all others
    // in this block. To skip a crossing its direction must be preserved
    // throughout the band where any member can touch the threshold.
    bool count(const Span& f, Real delta, Real slope_delta, int& events) const {
        if (wave.corner) {
            // Direct (unfiltered) ramps can have the wrong slope in
            // the small interval traversed by a rounded corner. Keep
            // the possible crossing band outside those intervals.
            auto speed=[](const Arc& x) {
                return std::max(std::abs(x.derivative(0)),std::abs(x.p.slope()));
            };
            delta+=wave.corner*(speed(f.a)+speed(f.b)+slope_delta);
        }
        Real bend=f.bend();
        auto v = [&](Real t){ return sign*(f.at(t)-q.level); };
        return f.arcs([&](Real l,Real r) {
            Real a=v(l), b=v(r);
            if (std::min(a,b)>delta || std::max(a,b)<-delta) return true;
            if (!f.a.p.tau && !f.b.p.tau && !wave.jitter) {
                if (a<0 && b>=0) ++events;
                return true;
            }
            if (std::abs(a)<=delta || std::abs(b)<=delta) return false;
            Real direction = b>a ? 1 : -1;
            auto steep=[&](Real t) { return direction*sign*f.slope(t)>slope_delta; };
            for (int j=0; j<32; ++j) {
                if (steep(l) && steep(r) && (!(l<bend && bend<r) || steep(bend))) {
                    if (direction>0) ++events;
                    return true;
                }
                Real m=std::midpoint(l,r), x=std::midpoint(l,m), y=std::midpoint(m,r);
                if (direction*v(m)<-delta) l=m;
                else if (direction*v(m)>delta) r=m;
                else if (direction*v(x)<-delta && direction*v(y)>delta) { l=x; r=y; }
                else return false;
            }
            return false;
        });
    }

    bool visit(const Span& f) {
        if (double(f.start)>q.to || double(f.start+f.width())<q.from || (edge && !left)) return true;
        int events=0;
        if (edge && wave.jitter && !(f.at_rest && f.at(0)==q.level) &&
            !count(f,wave.guard(),wave.slope_jitter,events)) return false;
        return f.arcs([&](Real l,Real r) {
            if ((edge && !left) || double(f.start+r)<q.from || double(f.start+l)>q.to) return true;
            if (!edge) {
                l=std::clamp(Real(q.from)-f.start,l,r);
                r=std::clamp(Real(q.to)-f.start,l,r);
                best=std::max({best,sign*f.at(l),sign*f.at(r)});
                return true;
            }
            Real a=sign*(f.at(l)-q.level), b=sign*(f.at(r)-q.level);
            if (!std::isfinite(a) || !std::isfinite(b)) return false;
            // Equality before the first command is a departure, not an arrival.
            if (l==0 && f.at_rest && a==0) return true;
            if (f.a.p.tau || f.b.p.tau || wave.jitter) {
                // Do not turn a rounded tangency or an unresolved tail
                // into a count. Pure affine knots can attain a level.
                Real margin=wave.guard();
                if (std::min(a,b)>margin || std::max(a,b)<-margin) return true;
                if (std::abs(a)<=margin || std::abs(b)<=margin) return false;
            }
            if (a<0 && b>=0) {
                Real t = b==0 ? r : isolate(l,r,[&](Real s){ return sign*(f.at(s)-q.level)>=0; });
                double event=double(f.start+t);
                if (event>=q.from && event<=q.to && --left==0) best=event;
            }
            return true;
        });
    }

    bool cycle(Index k) {
        for (const auto& f:wave.cycle) if (!visit(wave.span(f,k))) return false;
        return true;
    }

    bool block(Index lo,Index hi) {
        if (lo>hi || !left) return true;
        if (--budget<0) return false;
        if (lo==hi) return cycle(lo);
        int events=0;
        for (const auto& f:wave.cycle) {
            Real t=lo*wave.period+f.start, width=(hi-lo)*wave.period;
            Real p=wave.p.drift(t,width), n=wave.n.drift(t,width);
            Real derivative=wave.slope_jitter;
            if (p) derivative+=p/wave.p.tau;
            if (n) derivative+=n/wave.n.tau;
            if (!count(wave.span(f,lo),p+n+wave.guard(),derivative,events)) {
                Index mid=std::midpoint(lo,hi);
                return block(lo,mid) && block(mid+1,hi);
            }
        }
        if (!events) return true;
        Index skip=std::min<Index>(hi-lo+1,(left-1)/events);
        left-=int(skip*events);
        return lo+skip>hi || (cycle(lo+skip) && !left);
    }

    bool run(Result& out) {
        for (const auto& f:wave.prefix) {
            if (edge && !left) break;
            if (!visit(f)) return false;
        }
        const Real h=wave.period;
        if (h && q.to>=wave.origin && (!edge || left)) {
            // Include the previous cycle for a closed-window arrival.
            Index lo=std::max(Index(0),Index((q.from-wave.origin)/h)-1);
            Index hi=Index((q.to-wave.origin)/h);
            if (!cycle(lo)) return false;
            if (edge) {
                if (hi>lo && !cycle(lo+1)) return false;
                if (!block(lo+2,hi-1)) return false;
            } else {
                // At any fixed phase, only the sum of two free decays
                // varies across cycles. Its derivative vanishes once at
                // most. Both neighbors of that absolute time, and the
                // end cycles, cover every phase's discrete extremum.
                if (lo+1<hi && !cycle(lo+1)) return false;
                if (lo+2<hi && !cycle(lo+2)) return false;
                if (hi-1>lo && !cycle(hi-1)) return false;
                const auto& p=wave.p;
                const auto& n=wave.n;
                if (p.tau && n.tau) {
                    Real t=zero(p.amplitude/p.tau,p.tau,n.amplitude/n.tau,n.tau);
                    if (t>=0 && t<=hi*h)
                        for (Index k=Index(t/h)-1;k<=Index(t/h)+1;++k)
                            if (k>lo && k<hi && !cycle(k)) return false;
                }
            }
            if (hi>lo+(edge ? 1:0) && !cycle(hi)) return false;
        }
        out=Result{unit(q)};
        if (edge && left) out.status="no_crossing_in_window";
        else out.value=double(edge ? best : sign*best);
        return std::isfinite(out.value);
    }
};
} // namespace

void regional_traces(const Circuit& c, const vector<int>& candidates, Results& out, vector<string>& methods) {
    if (candidates.empty()) return;
    vector<const Device*> clamp(c.nodes);
    for (const auto& d:c.devices) if (d.kind==Kind::V && std::min(d.pin[0],d.pin[1])<0) {
        int i=std::max(d.pin[0],d.pin[1]);
        if (i>=0) clamp[i]=&d;
    }
    vector<int> slot(c.nodes,-1);
    vector<Tap> taps;
    for (int i:candidates) {
        const auto& q=c.queries[i];
        if (q.current || q.thermal || q.index>=c.nodes || q.negative>=c.nodes) return;
        for (int node:{q.index,q.negative}) if (slot[node]<0) {
            slot[node]=int(taps.size());
            auto& tap=taps.emplace_back();
            if (clamp[node]) {
                tap.conductance=1;
                tap.add(*clamp[node],1);
            }
        }
    }
    for (const auto& d:c.devices) for (int k=0;k<int(d.pin.size());++k) {
        int i=d.pin[k];
        if (i<0 || i>=c.nodes || slot[i]<0 || clamp[i]) continue;
        auto& tap=taps[slot[i]];
        int j=d.pin[k^1];
        if (d.kind==Kind::R && d.value>0 && (j<0 || clamp[j])) {
            if (tap.resistor) tap.simple=false;
            tap.resistor=d.value;
            tap.conductance+=1.L/d.value;
            if (j>=0) tap.add(*clamp[j],1.L/d.value);
        } else if (d.kind==Kind::C && d.source.wave==Wave::DC && d.value>0 && j<0) {
            Real v=k ? -d.ic : d.ic;
            if (tap.cap) tap.simple=false;
            if (c.opt.given && tap.cap && tap.initial!=v) tap.valid=false;
            tap.initial=v;
            tap.cap+=d.value;
        } else if (d.kind==Kind::I) {
            tap.simple=false;
            tap.add(d,k ? 1:-1);
        } else tap.valid=false;
    }
    for (auto& tap:taps) tap.finish(c.opt.given);
    for (int i:candidates) {
        const auto& q=c.queries[i];
        bool linear=q.metric==Metric::Value || q.metric==Metric::Integral;
        if (!linear && q.metric!=Metric::Rise && q.metric!=Metric::Fall &&
            q.metric!=Metric::Min && q.metric!=Metric::Max) continue;
        const auto& a=taps[slot[q.index]];
        const auto& b=taps[slot[q.negative]];
        if (!linear && a.matches(b) && pulse::free_decay(a.tau,a.initial-b.initial,q,out[i])) {
            methods[i]="difference-decay";
            continue;
        }
        Response wave;
        if (!wave.build(a,b,c.opt)) continue;
        if (linear ? wave.linear(q,out[i]) : Search{wave,q}.run(out[i]))
            methods[i]=wave.period ? "difference-periodic" : "difference-ramp";
    }
}
} // namespace mirch
