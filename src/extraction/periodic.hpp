#pragma once
#include "extraction/spectrum.hpp"
#include <algorithm>
#include <cmath>

namespace mirch::extraction {

// A train of equal pulses, allowing bounded knot rounding. Each output is the
// periodic steady response plus one decaying startup spectrum. At fixed
// phase the startup can have many signs, so never assume monotone cycles.
class Periodic {
    using Index = long long;
    struct Phase { Real start,end; Spectrum wave; };
    vector<Phase> phases;
    Spectrum initial, startup;
    Real delay,period,area,margin;
    Real resolution=0,warp=0,error=0,derivative=0;
    static constexpr int search_budget=512;

    static Spectrum combine(const Spectrum& wave, const Spectrum& tail, Real t, Real sign) {
        Spectrum result=wave;
        result.constant+=sign*tail.constant;
        result.guard+=tail.guard;
        result.slope_guard+=tail.slope_guard;
        result.poles.clear();
        auto p=wave.poles.begin();
        for (auto [r,w,_]:tail.poles) {
            while (p!=wave.poles.end() && p->rate<r) result.poles.push_back(*p++);
            Spectrum::Pole q{r,0};
            if (p!=wave.poles.end() && p->rate==r) q=*p++;
            q.weight+=sign*w*std::exp(-r*t);
            result.poles.push_back(q);
        }
        result.poles.insert(result.poles.end(),p,wave.poles.end());
        for (const auto& [i,b]:tail.bins) {
            auto& dst=result.bins[i];
            dst.lo=b.lo;
            dst.norm+=b.norm*std::exp(-b.lo*t);
        }
        if (!result.bins.empty()) result.shortest=.5L/result.bins.rbegin()->second.lo;
        return result;
    }

    // Bound all other cycles of the block about its first member,
    // uniformly in phase. Magnitude and derivative both matter for
    // proving an invariant number of events.
    void widen(Spectrum& wave,Real at,Real length) const {
        for (auto [r,w,_]:startup.poles) {
            Real e=std::abs(w)*std::exp(-r*at)*(-std::expm1(-r*length));
            wave.guard+=e;
            wave.slope_guard+=r*e;
        }
    }

    static bool edge(const Query& q) { return q.metric==Metric::Rise || q.metric==Metric::Fall; }

    static void consider(const Query& q,Result& out,double v,Real at) {
        double t=at<0 ? -1 : std::clamp(double(at),q.from,q.to);
        if ((q.metric==Metric::Max ? v>out.value : v<out.value) ||
            (v==out.value && t>=0 && (out.extremum_at<0 || t<out.extremum_at))) {
            out.value=v;
            out.extremum_at=t;
        }
    }

    bool scan(Index k,Index last,Real from,Real to,const Query& q,
              int& left,Result& out) const {
        if (!edge(q)) {
            for (const auto& part:phases) {
                Real a=std::max(from,part.start), b=std::min(to,part.end);
                if (a>=b) continue;
                Real t=k*period+std::midpoint(a,b);
                consider(q,out,sample(t),delay+t);
            }
        }
        for (const auto& part:phases) {
            Real a=std::max(from,part.start), b=std::min(to,part.end);
            if (a>=b) continue;
            Real base=k*period+part.start;
            auto wave=combine(part.wave,startup,base,1);
            if (last>k) widen(wave,base,(last-k)*period);
            if (edge(q) && resolution) {
                wave.guard+=error;
                wave.slope_guard+=derivative;
                // The independent initial decay is sampled at a shifted
                // time, with phase slope perturbed by at most warp.
                for (const auto& [_,bin]:initial.bins) {
                    Real r=2*bin.lo;
                    Real d=bin.norm*r*std::exp(-bin.lo*std::max(0.L,base+delay-resolution));
                    wave.guard+=resolution*d;
                    wave.slope_guard+=(warp+r*resolution)*d;
                }
            }
            Query local=q;
            local.from=double(a-part.start);
            local.to=double(b-part.start);
            Result r;
            if (!wave.measure(local,r,&left,out.value)) return false;
            if (edge(q)) {
                if (r.status=="no_crossing_in_window") continue;
                if (r.status=="ok") r.value=double(delay+base+r.value);
                out=r;
                break;
            }
            consider(q,out,r.value,r.extremum_at<0 ? -1 : delay+base+r.extremum_at);
        }
        return true;
    }

    bool block(Index first,Index last,const Query& q,int& left,Result& out,int& budget) const {
        if (last<first || (edge(q) && out.status!="no_crossing_in_window")) return true;
        if (--budget<0) return false;
        if (first==last) return scan(first,first,0,period,q,left,out);
        if (edge(q)) {
            int maximum=std::numeric_limits<int>::max(), count=maximum;
            Result probe=out;
            if (scan(first,last,0,period,q,count,probe) &&
                probe.status=="no_crossing_in_window") {
                int per=maximum-count;
                if (per==0) return true;
                Index skip=(left-1)/per;
                if (skip>last-first) {
                    left-=int((last-first+1)*per);
                    return true;
                }
                left-=int(skip*per);
                Index k=first+skip;
                return scan(k,k,0,period,q,left,out) && out.status!="no_crossing_in_window";
            }
        } else {
            // The periodic part cancels in a fixed-phase comparison.
            // Endpoint cycles suffice if the startup is monotone over
            // this block or its endpoint chord has negligible curvature.
            Real a=first*period,b=(last+1)*period;
            Real bow=startup.second(a)*(b-a)*(b-a)/8;
            if (last==first+1 || bow<=margin ||
                std::abs(startup.value(b)-startup.value(a))>4*bow+2*margin) {
                return scan(first,first,0,period,q,left,out) && scan(last,last,0,period,q,left,out);
            }
        }
        Index mid=std::midpoint(first,last);
        if (last>8*first) mid=static_cast<Index>(std::sqrt(Real(first)*last));
        return block(first,mid,q,left,out,budget) && block(mid+1,last,q,left,out,budget);
    }

    Real steady(Real lo,Real hi) const {
        Real sum=0;
        for (const auto& part:phases) {
            Real x=std::max(lo,part.start),y=std::min(hi,part.end);
            if (x<y) sum+=part.wave.value(x-part.start,y-x);
        }
        return sum;
    }

    Real sample(Real t) const {
        Real time=std::fmod(t,period);
        for (const auto& part:phases)
            if (time<part.end) return part.wave.value(time-part.start)+startup.value(t);
        return std::numeric_limits<Real>::quiet_NaN();
    }

    static constexpr Real eps=std::numeric_limits<double>::epsilon();
    static Real plateau(const Vec& a) {
        Real rest=Real(a[6])-a[3]-a[4]-a[5];
        return std::abs(rest)<=2*eps*a[6] ? 0:rest;
    }

public:
    static bool exact(const Vec& args,Real stop) {
        if (args.size()!=7 || !(args[6]>0) || stop/args[6]>=0x1p52L) return false;
        int exponent;
        std::frexp(stop+args[6],&exponent);
        Real ulp=std::ldexp(1.L,std::max(-1074,exponent-53));
        for (int i=2; i<=6; ++i) if (std::fmod(Real(args[i]),ulp)!=0) return false;
        return args[6]>=Real(args[3])+args[4]+args[5];
    }

    static bool supported(const Vec& a,const Options& opt) {
        if (a.size()!=7 || !(a[2]>=0 && a[3]>0 && a[4]>0 && a[5]>=0 && a[6]>0) ||
            opt.stop/a[6]>=0x1p52L || plateau(a)<0) return false;
        if (exact(a,opt.stop)) return true;
        Real dt=eps*(Real(opt.stop)+a[6]+a[2]);
        for (Real h:{Real(a[3]),Real(a[4]),Real(a[5]),plateau(a)})
            if (h && h<=8*dt) return false;
        Real tolerance=opt.atol+opt.rtol*std::max(std::abs(a[0]),std::abs(a[1]));
        return dt*std::abs(Real(a[0])-a[1])<=tolerance*std::min(a[3],a[4]);
    }

    Periodic(const Spectrum& before,const Spectrum& step,const Vec& args,
             const Options& options={})
        : initial(before), delay(args[2]), period(args[6]) {
        Real rise=args[3],high=args[5],rest=plateau(args),fall=period-rise-high-rest;
        if (options.stop && !exact(args,options.stop)) {
            resolution=eps*(options.stop+period+delay);
            Real shortest=std::min(rise,fall);
            if (high) shortest=std::min(shortest,high);
            if (rest) shortest=std::min(shortest,rest);
            // Map nominal phase endpoints to their rounded absolute
            // times by a piecewise affine map. The input at matched
            // phases is identical and |dt'/dt-1| <= 2*resolution/h.
            // A normalized pole deficit z obeys z'=-r z+u'. Against
            // the rounded timing, its error is forced by -r(dt'/dt-1)z.
            // |z|<=min(1,1/(r H (1-warp))) for unit ramps of width >=H.
            warp=2*resolution/shortest;
            Real h=std::min(rise,fall);
            error=resolution*std::abs(step.value(0))/h;
            for (const auto& [_,bin]:step.bins) {
                Real z=std::min(1.L,1/(bin.lo*h*(1-warp)));
                error+=bin.norm*(warp*z+resolution/h);
                derivative+=4*warp*bin.lo*z*bin.norm;
            }
        }
        // Stable closed form of the periodic deficit. Subtract one from
        // both ramp responses before differencing for r*period << 1.
        Spectrum settled=step;
        settled.constant=initial.constant;
        settled.guard*=4;
        settled.slope_guard*=4;
        for (auto& p:settled.poles) {
            auto deficit=[&](Real tail, Real width) {
                Real x=p.rate*tail;
                return -std::expm1(-x)+std::exp(-x)*Spectrum::complement(p.rate*width);
            };
            Real den=-std::expm1(-p.rate*period);
            p.weight*=(deficit(rest,fall)-deficit(period-rise,rise))/den;
        }
        Spectrum delayed=initial;
        for (auto& p:delayed.poles) p.weight*=std::exp(-p.rate*delay);
        for (auto& [_,bin]:delayed.bins) bin.norm*=std::exp(-bin.lo*delay);
        startup=combine(delayed,settled,0,-1);
        margin=32*(initial.guard+settled.guard);
        area=period*initial.constant+step.constant*(high+(rise+fall)/2);
        Real t=0;
        auto phase=[&](Real duration,Real scale) {
            if (!duration) return;
            settled.advance(scale ? &step:nullptr,scale,duration);
            phases.push_back({t,t+duration,settled});
            t+=duration;
        };
        phase(rise,1);
        phase(high,0);
        phase(fall,-1);
        phase(rest,0);
    }

    Real at(Real t) const { return t<=delay ? initial.value(t) : sample(t-delay); }

    bool measure(const Query& q,Result& out) const {
        out=Result{unit(q)};
        if (q.metric==Metric::Value && q.at<=delay) return initial.measure(q,out);
        if (q.metric!=Metric::Value && q.to<=delay) return initial.measure(q,out);
        int count=q.count,work=search_budget;
        Result prefix;
        bool before=q.metric!=Metric::Value && q.from<delay;
        if (before) {
            Query pre=q;
            pre.to=double(delay);
            if (!initial.measure(pre,prefix,&count)) return false;
            if (edge(q) && prefix.status!="no_crossing_in_window") {
                out=prefix;
                return true;
            }
        }
        Real a=std::max(0.L,q.from-delay),b=std::max(0.L,q.to-delay);
        Index first=static_cast<Index>(a/period),last=static_cast<Index>(b/period);
        Real start=a-first*period,end=b-last*period;
        if (q.metric==Metric::Value) out.value=sample(q.at-delay);
        else if (q.metric==Metric::Integral) {
            if (b>a) {
                Real dc=first==last ? steady(start,end) :
                    steady(start,period)+steady(0,end)+(last-first-1)*area;
                out.value=dc+startup.value(a,b-a)+(before ? initial.value(q.from,delay-q.from):0);
            }
        } else {
            if (edge(q)) {
                out.status="no_crossing_in_window";
                if (a==b && sample(a)==q.level) out.status="uncertain_crossing";
            } else if (q.metric==Metric::Max || q.metric==Metric::Min) {
                out.value=sample(a);
                out.extremum_at=double(delay+a);
                if (before) consider(q,out,prefix.value,prefix.extremum_at);
            } else return false;
            if (!scan(first,first,start,first==last ? end:period,q,count,out)) return false;
            if (!block(first+1,last-1,q,count,out,work)) return false;
            if (first!=last && (!edge(q) || out.status=="no_crossing_in_window"))
                if (!scan(last,last,0,end,q,count,out)) return false;
        }
        if (out.extremum_at>=0 && !(std::abs(at(out.extremum_at)-out.value)<=
            margin+8*eps*std::abs(out.value))) out.extremum_at=-1;
        return std::isfinite(out.value);
    }
};
} // namespace mirch::extraction
