#pragma once
#include "query.hpp"
#include "result.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <numbers>
#include <numeric>

namespace mirch::extraction {
using Real = long double;
using Row = vector<Real>;
constexpr Real pi = std::numbers::pi_v<Real>;

// Compress sums of exponential modes, including mixed signs. Interpolate
// exp(-rate*t) in *rate*, on [a,2a], at N Chebyshev zeros. The product in
// the interpolation remainder is at most 2*(a/4)^N. For t>=0 we thus have
//   error <= 2*4^-N * (a*t)^N exp(-a*t) / N! <= 2*4^-N.
// This bound is uniform in time and independent of the fleet of poles.
class Spectrum {
    friend class Periodic;
    static constexpr int N = 24;
    struct Basis {
        std::array<Real,N> x;
        std::array<std::array<Real,N>,N> cosines;
        Basis() {
            for (int j=0; j<N; ++j) {
                Real theta = pi*(j+0.5L)/N;
                x[j] = std::cos(theta);
                for (int k=0; k<N; ++k)
                    cosines[j][k] = (k ? 2.L : 1.L)*std::cos(k*theta)/N;
            }
        }
    };
    struct Octave {
        Real lo = 0, norm = 0, ramp = 0;
        std::array<Real,N> moment{};
    };
    struct Pole { Real rate, weight, ramp=0; };
    std::map<int,Octave> bins;
    vector<Pole> poles;
    Real norm = 0, independent_error = 0;
    Real guard = 0, slope_guard = 0, slope_decay = 0, peak_limit = infinity;
    Real shortest = 0, duration = 0, rise = 0;

    static Real phi(Real x) { return x ? -std::expm1(-x)/x : 1; }
    static Real complement(Real x) {
        if (x>1e-3L) return 1-phi(x);
        return x*(.5L-x*(1.L/6-x*(1.L/24-x*(1.L/120-x/720))));
    }

public:
    Real constant = 0;

    // Limit the trajectory error separately from the error allowed
    // while searching for a peak on that trajectory.
    void charge(Real value_error,Real scaled_derivative) {
        guard+=value_error;
        slope_decay+=scaled_derivative;
    }

    bool within(Real tolerance) {
        peak_limit=tolerance/4;
        return guard<=tolerance/4 && std::isfinite(slope_decay);
    }

    void add(Real rate, Real weight) {
        if (weight == 0) return;
        int exponent;
        Real x = 4*std::frexp(rate, &exponent)-3;
        auto& b = bins[exponent];
        b.lo = std::ldexp(1.L, exponent-1);
        b.norm += std::abs(weight);
        Real previous = weight, value = x*weight;
        b.moment[0] += weight;
        b.moment[1] += value;
        for (int i=2; i<N; ++i) {
            Real next = 2*x*value - previous;
            b.moment[i] += next;
            previous = value;
            value = next;
        }
    }

    bool finish(Real initial, Real error=0, Real slope_error=0) {
        static const Basis basis;
        norm = std::abs(constant);
        for (auto& [_,b] : bins) {
            norm += b.norm;
            if (!(b.lo > 0) || !std::isfinite(b.lo)) return false;
            for (int j=N-1; j>=0; --j) {
                Real w = std::inner_product(b.moment.begin(),b.moment.end(),
                                            basis.cosines[j].begin(),0.L);
                poles.push_back({b.lo*(1.5L+0.5L*basis.x[j]),w});
            }
            shortest = 0.5L/b.lo;
        }
        independent_error = error;
        guard = 2e-13L * norm + error;
        slope_guard = slope_error;
        return std::isfinite(norm) && std::abs(value(0) - initial) <= guard;
    }

    // Propagate every compressed pole across the previous source
    // segment, then blend in the next drive increment. The time average
    // of a uniformly accurate step approximation has the same bound.
    void advance(const Spectrum* change,Real scale,Real width,Real age=0) {
        constant+=rise;
        for (auto& p:poles) {
            Real x=p.rate*duration;
            p.weight=p.weight*std::exp(-x)+p.ramp*phi(x);
            p.ramp=0;
        }
        for (auto& [_,b]:bins) {
            Real x=b.lo*duration;
            b.norm=b.norm*std::exp(-x)+b.ramp*phi(x);
            b.ramp=0;
        }
        duration=width;
        rise=0;
        if (!change) return;
        rise=scale*change->constant;
        // A finite ramp averages step responses over width. The
        // octave interpolation remainder contains x^N exp(-x)/N!
        // with x=b.lo*t. This factor is at most one and has integral
        // one in x. Fast poles therefore cost at most 1/(b.lo*width)
        // of the step allowance, even during the ramp. This matters
        // for contact currents with large but short step responses.
        Real tail=2e-13L*std::abs(change->constant);
        for (const auto& [_,b]:change->bins) {
            Real bound=2e-13L/std::max(Real(1),b.lo*width);
            if (age>0) {
                // If all queries open later, both the exact pole and
                // its N interpolants have already decayed by this age.
                Real decay=std::exp(-std::min(Real(500),age*b.lo));
                bound=std::min(bound,(2*N+2)*decay);
            }
            tail+=b.norm*bound;
        }
        Real allowance=std::min(change->guard,change->independent_error+tail);
        guard+=std::abs(scale)*allowance;
        slope_guard+=std::abs(scale)*change->slope_guard;
        for (auto& [e,z]:change->bins) {
            auto& b=bins[e];
            b.lo=z.lo;
            b.ramp=std::abs(scale)*z.norm;
        }
        if (!bins.empty()) shortest=.5L/bins.rbegin()->second.lo;
        vector<Pole> next;
        next.reserve(std::max(poles.size(),change->poles.size()));
        auto old=poles.begin();
        for (auto [rate,weight,_]:change->poles) {
            while (old!=poles.end() && old->rate<rate) next.push_back(*old++);
            Real prior=0;
            if (old!=poles.end() && old->rate==rate) prior=(old++)->weight;
            next.push_back({rate,prior,scale*weight});
        }
        next.insert(next.end(),old,poles.end());
        poles.swap(next);
    }

    Real value(Real t, Real width=0) const {
        Real baseline=constant;
        if (rise) baseline+=rise*((t+width/2)/duration);
        Real sum=width ? width*baseline:baseline;
        for (auto [r,w,ramp] : poles) {
            if (!duration && r*t>64) break;
            Real p=r*t>64 ? 0:std::exp(-r*t);
            if (width) {
                sum+=w*p*width*phi(r*width);
                // 1-exp(-rt) phi(rh), without cancellation on short slices.
                if (ramp) sum+=ramp*width*(-std::expm1(-r*t)+p*complement(r*width))/(r*duration);
            } else {
                sum+=w*p;
                if (ramp) sum+=ramp*(t/duration)*phi(r*t);
            }
        }
        return sum;
    }

    // On [a,b] with midpoint m and radius h <= a/7, expand in
    // u=(t-m)/h. Each step pole's order-N remainder is bounded by
    // |w| (h/a)^N since exp(-x) x^N/N! <= 1. For a ramp the bound
    // is |ramp| (h/duration) (h/a)^(N-1)/N. At N=20 either factor
    // is below 1.3e-17, before coefficient and evaluation rounding.
    std::array<Real,20> series(Real m,Real h) const {
        std::array<Real,20> c{};
        c[0]=value(m);
        Real fraction=duration ? h/duration : 0;
        c[1]=rise*fraction;
        for (auto [r,w,ramp]:poles) {
            // m<=8a/7, so omitted motion is below exp(-112)
            // per unit weight over the entire interval.
            if (r*m>128) break;
            Real x=-r*h;
            Real term=std::exp(-r*m)*(x*w+fraction*ramp);
            for (size_t k=1; k<c.size(); ++k) {
                c[k]+=term;
                term*=x/Real(k+1);
            }
        }
        return c;
    }

    // Work with the original absolute modal weights, so derivative bounds
    // do not rely on the sign or sharpness of interpolated coefficients.
    Real second(Real t) const {
        Real bound = 0;
        for (auto& [_,b] : bins)
            bound+=(4*b.lo*b.lo*b.norm + (b.ramp ? 2*b.lo*b.ramp/duration:0))
                   *std::exp(-b.lo*t);
        return bound;
    }

    // Early on a long wire every fast pole can have a large curvature
    // even though their sum is almost flat. Bound the *compressed* peak
    // by expanding its second derivative on [a,a+h]. Keep signed sums
    // through degree five and bound the remaining tail by absolute mass.
    Real peak_bow(Real a,Real h) const {
        std::array<Real,6> terms{};
        Real tail=0;
        for (auto [rate,w,ramp]:poles) {
            Real x=rate*h;
            if (rate*a>128) break;
            if (x>1024) return infinity;
            Real t=(x*w-(ramp ? ramp*h/duration:0))*x*std::exp(-rate*a);
            for (int k=0; k<6; ++k) {
                terms[k]+=t;
                t*=-x/(k+1);
            }
            tail+=std::abs(t);
        }
        for (Real x:terms) tail+=std::abs(x);
        return tail/8;
    }

    struct Interval { Real a,b,l,r; };

    // If the chord slope exceeds h sup|f''|/2, every slope
    // has that sign. For a projection, t |e'(t)| is bounded
    // since its last drive corner. All earlier corners are
    // at least as old. Subdivide before asserting monotonicity.
    bool directed(Real a,Real h,Real swing,Real bow) const {
        Real drift=slope_guard+(slope_decay ? (a ? slope_decay/a : infinity) : 0);
        return std::abs(swing)>4*bow+2*guard+h*drift;
    }
    Real split(Real a,Real b) const {
        if (shortest && b-a>8*(a+shortest)) return std::sqrt((a+shortest)*(b+shortest))-shortest;
        return std::midpoint(a,b);
    }

    // Find the last entry from either side of a voltage band. Scan
    // right to left inside each source segment. A definite violation
    // erases all earlier evidence, including a possible near touch.
    bool held(const Query& q,Result& out,double start,Real lo,Real hi,bool prior) const {
        const auto margin=[&](Real v) { return std::min(v-q.lower,q.upper-v); };
        Real l=value(lo),r=value(hi);
        if (!std::isfinite(l) || !std::isfinite(r)) return false;
        const Real tol=guard+64*std::numeric_limits<double>::epsilon()*
            (std::abs(constant)+std::abs(rise)+std::abs(l)+std::abs(r));
        auto uncertain=[&]() { out={"s",0,"uncertain_settling"}; return true; };
        if (margin(r)<-tol) {
            out={"s",0,"not_settled"};
            return true;
        }
        if (margin(r)<=tol) return uncertain();
        vector<Interval> stack{{lo,hi,l,r}};
        int work=0;
        while (!stack.empty()) {
            if (++work>8192) return false;
            auto [a,b,x,y]=stack.back();
            stack.pop_back();
            Real h=b-a,bow=second(a)*h*h/8;
            if (std::min(margin(x),margin(y))>tol+bow) continue;
            if (margin(y)<=tol) return uncertain();
            if (directed(a,h,y-x,bow)) {
                if (margin(x)>tol) continue;
                if (margin(x)>=-tol) return uncertain();
                for (int k=0; k<80 && double(a)!=double(b); ++k) {
                    Real mid=std::midpoint(a,b);
                    if (margin(value(mid))<0) a=mid;
                    else b=mid;
                }
                double entry=double(Real(start)+std::midpoint(a,b));
                if (!(q.from<entry && entry<q.to)) return uncertain();
                out={"s",entry};
                return true;
            }
            if (std::abs(y-x)+2*bow<=8*tol) return uncertain();
            Real m=split(a,b);
            if (!(a<m && m<b)) return uncertain();
            Real z=value(m);
            if (std::abs(margin(z))<=tol) {
                m=std::midpoint(a,m);
                z=value(m);
            }
            stack.push_back({a,m,x,z});
            stack.push_back({m,b,z,y});
        }
        // This whole piece was clear. Keep the suffix from the
        // preceding segment unless this is the start of the window.
        if (!prior) out={"s",q.from};
        else if (out.status=="not_settled") return uncertain();
        return true;
    }

    // Refine the witness inside the winning interval. The voltage
    // bound comes from the search, even for a plateau or multiple
    // stationary points. This step may only improve its witness.
    Real stationary(Real a,Real b,Real sign,Real fallback) const {
        auto slope=[&](Real t) {
            Real s=rise ? rise/duration : 0;
            for (auto [r,w,ramp]:poles) {
                if (r*t>64) break;
                s+=((ramp ? ramp/duration:0)-r*w)*std::exp(-r*t);
            }
            return sign*s;
        };
        Real left=slope(a), right=slope(b);
        if (!(left>0 && right<0)) return fallback;
        for (int k=0; k<12; ++k) {
            Real x=a+(b-a)*(left/(left-right));
            if (!(a<x && x<b)) break;
            Real v=slope(x);
            if (v==0) return x;
            if (v>0) { a=x; left=v; }
            else { b=x; right=v; }
        }
        return left<-right ? a:b;
    }

    // The peak may lie between adjacent representable clock ticks.
    // Its value remains useful even if no timestamp can reproduce it.
    bool witnesses(Real t,double y) const {
        Real allowance=std::min(peak_limit,32*guard)+
                       8*std::numeric_limits<double>::epsilon()*std::abs(y);
        return std::abs(value(t)-y)<=allowance;
    }

    bool measure(const Query& q, Result& result, int* count=nullptr,
                 Real previous=std::numeric_limits<Real>::quiet_NaN()) const {
        result = Result{unit(q)};
        const bool edge = q.metric == Metric::Rise || q.metric == Metric::Fall;
        const Real sign = q.metric == Metric::Fall || q.metric == Metric::Min ? -1 : 1;
        if (q.metric==Metric::Settled) return held(q,result,0,q.from,q.to,false);
        if (q.metric == Metric::Value) result.value = value(q.at);
        else if (q.metric == Metric::Integral) {
            if (q.to > q.from) result.value = value(q.from, Real(q.to)-q.from);
        } else if (edge || q.metric == Metric::Max || q.metric == Metric::Min) {
            const Real level = sign*q.level;
            auto f = [&](Real t) { return sign*value(t); };
            vector<Interval> stack{{q.from,q.to,f(q.from),f(q.to)}};
            Real peak = std::max(stack[0].l,stack[0].r);
            Real at=stack[0].l>=stack[0].r ? q.from:q.to;
            Real lo=q.from, hi=q.to;
            const Real floor=std::isfinite(previous) ? sign*previous : -infinity;
            int local=q.count, work=0;
            int& remaining=count ? *count:local;
            if (edge) {
                result.status = "no_crossing_in_window";
                if (poles.empty() && (slope_guard || slope_decay) && std::abs(peak-level)<=guard)
                    result.status = "uncertain_crossing";
            }
            while (!stack.empty() && (!poles.empty() || rise)) {
                if (++work > 8192) return false;
                auto [a,b,l,r] = stack.back();
                stack.pop_back();
                const Real h = b-a;
                // The error in the endpoint chord is <= h² sup|f''|/8.
                // If its slope exceeds h sup|f''|/2, every slope has that sign.
                Real error = second(a)*h*h/8;
                Real high = std::max(l,r) + error, low = std::min(l,r) - error;
                Real swing = r-l;
                bool monotone=directed(a,h,swing,error);
                if (!edge) {
                    Real ceiling=std::max(peak,floor)+std::min(peak_limit,32*guard);
                    if (monotone || high<=ceiling) continue;
                    if (std::max(l,r)+peak_bow(a,h)<=ceiling) continue;
                } else {
                    if (high < level-guard || low > level+guard) continue;
                    if (monotone && swing < 0) continue;
                    if (monotone && l < level-guard && r > level+guard) {
                        if (--remaining) continue;
                        for (int k=0; k<80 && double(a)!=double(b); ++k) {
                            Real mid = std::midpoint(a,b);
                            if (f(mid)<level) a=mid;
                            else b=mid;
                        }
                        result.status = "ok";
                        result.value = std::midpoint(a,b);
                        return std::isfinite(result.value);
                    }
                    // The threshold may be tangent or on the boundary.
                    if (high-low <= 8*guard || h == 0) {
                        result.status = "uncertain_crossing";
                        return true;
                    }
                }
                Real mid=split(a,b);
                if (!(a<mid && mid<b)) return false;
                Real m = f(mid);
                if (edge && std::abs(m-level)<=guard) {
                    // Avoid placing an isolated crossing on a subdivision knot.
                    mid = std::midpoint(a,mid);
                    m = f(mid);
                }
                if (!edge) {
                    if (m>peak || (m==peak && mid<at)) {
                        peak=m;
                        at=mid;
                        lo=a;
                        hi=b;
                    } else if (at==a) hi=mid;
                    else if (at==b) lo=mid;
                }
                stack.push_back({mid,b,m,r});
                stack.push_back({a,mid,l,m});
                // Visit the more promising half first for peaks. Edges always
                // visit left to right, even if the later pulse is larger.
                if (!edge && r>l) std::iter_swap(stack.end()-1,stack.end()-2);
            }
            if (!edge) {
                if (peak>=floor && at>q.from && at<q.to) {
                    Real x=stationary(lo,hi,sign,at);
                    Real v=f(x);
                    if (v>=peak) { peak=v; at=x; }
                }
                result.value=sign*peak;
                if (double(at)==at || witnesses(double(at),result.value))
                    result.extremum_at=double(at);
            }
        } else return false;
        return std::isfinite(result.value);
    }
};
} // namespace mirch::extraction
