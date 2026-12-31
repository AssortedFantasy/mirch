#pragma once
#include "extraction/rc_metric.hpp"
#include <ranges>
#include <span>

// Voltages across the network at a common time. Instead of projecting
// from each end of a transfer, combine *all* launches before applying
// the matrix function. See bench/spef/snapshot.md for the error bounds.
namespace mirch::extraction::rc {
class Snapshot {
    static constexpr int count=96;
    using Coeff=std::array<Real,count>;
    static constexpr Real eps=Metric::eps;
    template<bool narrow> struct Table {
        using Wide=detail::DoubleDouble;
        using Weight=std::conditional_t<narrow,Wide,Real>;
        Coeff rate;
        std::array<std::array<Weight,count>,count> transform;
        Table() {
            // The argument of cos is an integer multiple of pi/(2N).
            // On binary64-only machines keep a second word through
            // the transform. Generate its cosines from one small
            // angle. At N=96 the next Taylor term is below 1e-36.
            std::array<Weight,4*count> grid;
            if constexpr (narrow) {
                Wide angle=Wide(std::numbers::pi,1.2246467991473532e-16)/(2*count);
                Wide z=-angle*angle, term=1, cosine=1;
                for (int k=2;k<=14;k+=2) {
                    term=term*z/(k*(k-1));
                    cosine+=term;
                }
                grid[0]=1;
                grid[1]=cosine;
                for (int j=2;j<4*count;++j) grid[j]=2*cosine*grid[j-1]-grid[j-2];
            } else {
                for (int j=0;j<4*count;++j) grid[j]=std::cos(pi*j/(2*count));
            }
            for (int j=0;j<count;++j) {
                // tan^2(theta/2) avoids cancellation at the two
                // endpoints. Evaluate only in the first octant.
                int m=2*std::min(j,count-1-j)+1;
                Real t=std::tan(pi*m/(4*count));
                rate[j]=j<count/2 ? t*t : 1/(t*t);
                for (int k=0;k<count;++k) {
                    int l=((2*j+1)*k)%(4*count);
                    transform[k][j]=grid[l]*(k ? 2 : 1)/count;
                }
            }
        }

        void coefficients(const Coeff& samples,Coeff& out) const {
            for (int k=0;k<count;++k) {
                if constexpr (narrow) {
                    Wide sum;
                    for (int j=0;j<count;++j) sum+=transform[k][j]*samples[j];
                    out[k]=double(sum);
                } else {
                    Real sum=0,tail=0;
                    for (int j=0;j<count;++j) {
                        Real x=transform[k][j]*samples[j], next=sum+x;
                        tail+=Metric::remainder(sum,x,next);
                        sum=next;
                    }
                    out[k]=sum+tail;
                }
            }
        }
    };

    // In drop coordinates M y' + y = f. At age a after a ramp of
    // width w the lag is exp(-a/M) phi(w/M) times the drive increment,
    // with phi(z)=(1-exp(-z))/z. For each time band s interpolate
    // this function in x=(M-s)/(M+s), on [-1,1] including M=0.
    struct Ramp { int id; Real age, width, scale; };
    struct Drive {
        vector<int> index;
        Row value;
        Real magnitude=0, plate=0;
    };
    vector<Drive> drives;
    size_t entries=0;
    const Metric& system;
    Mesh graph;
    Real error=0;

    static Real norm(const Row& a) {
        return std::sqrt(std::inner_product(a.begin(),a.end(),a.begin(),Real(0)));
    }

    // Cover every nonzero age in a group by [4s,64s]. A short
    // ramp uses the entire interval [a,a+w]. A long one is two
    // integrals from zero, each requiring just its upper endpoint.
    // Never subtract two late ages to recover a short ramp. They
    // can round to the same clock.
    static Real youngest(const Ramp& r) { return r.age ? r.age : r.width; }

    static void split(vector<Ramp>& ramps,int id,Real age,Real width,Real slope) {
        if (width>=age) {
            Real end=age+width;
            ramps.push_back({id,0,end,slope*end});
            if (age) ramps.push_back({id,0,age,-slope*age});
        } else ramps.push_back({id,age,width,slope*width});
    }

    // DCT on the scalar source kernels. Combining opposite drive
    // corners here leaves just one vector-valued series per band.
    using Weights=std::map<int,Coeff>;
    int weights(Real s,std::span<const Ramp> ramps,Weights& columns) {
        static const Table<Metric::narrow> table;
        if (!(s>0 && std::isfinite(1/s))) return 0;
        Real variation=0;
        Row scales(drives.size()),envelope(system.n);
        Weights compensation;
        for (auto [id,a,w,scale]:ramps) {
            auto& values=columns[id];
            auto& low=compensation[id];
            scales[id]+=std::abs(scale);
            variation+=std::abs(scale)*drives[id].magnitude;
            for (int j=0;j<count;++j) {
                Real x=(w/s)*table.rate[j];
                Real phi=x ? -std::expm1(-x)/x : 1;
                Real term=scale*phi*std::exp(-(a/s)*table.rate[j]);
                Real sum=values[j]+term;
                low[j]+=Metric::remainder(values[j],term,sum);
                values[j]=sum;
            }
        }
        for (auto& [id,column]:columns) {
            const auto& d=drives[id];
            for (size_t i=0;i<d.index.size();++i)
                envelope[d.index[i]]+=scales[id]*std::abs(d.value[i]);
            const auto& low=compensation.at(id);
            Coeff samples;
            for (int j=0;j<count;++j) samples[j]=column[j]+low[j];
            table.coefficients(samples,column);
        }
        // Separate uniform interpolation error and a working precision
        // allowance for scalar kernel evaluation and the transform.
        // The rounding allowance per coefficient acts on the
        // assembled vector. Bound each component before taking its
        // norm. Distinct pads need not have collinear errors. Keep
        // the independent interpolation bound per input kernel.
        // With the two-word DCT, its working-precision errors are
        // at the samples and the final cast. The DCT has 2-norm
        // sqrt(2/N), and summing N contractions costs sqrt(N)
        // times the coefficient 2-norm (Cauchy-Schwarz).
        Real scalar=Metric::narrow ? 24*std::sqrt(Real(2*count)) : 64*count;
        Real allowance=variation*5e-16L+scalar*eps*norm(envelope);
        // Discard only a tail with small *total* norm. Every T_k(X)
        // has norm at most one, even on a floating capacitor island.
        // Charge the omitted terms on top of interpolation error.
        // Keep the truncation itself close to interpolation noise
        // even if the working-precision estimate is much larger.
        Real budget=variation*5e-16L+eps*norm(envelope);
        Real tail=0;
        int terms=count;
        while (terms>1) {
            Real bound=tail;
            for (const auto& [id,c]:columns)
                bound+=drives[id].magnitude*std::abs(c[terms-1]);
            if (!(bound<=budget)) break;
            tail=bound;
            --terms;
        }
        error+=allowance+tail;
        return std::isfinite(error) ? terms : 0;
    }

    // The dense separator work need only produce a candidate.
    // Check it in the original coordinates, where the shifted
    // inverse has norm <= 1. Use the same factor for a correction.
    // A stiff or out-of-range shift can still use a wide factor.
    struct Shift {
        const Metric& system;
        const Mesh& graph;
        Real s;
        Mesh::Factor<double> factor;
        Mesh::Factor<Real> wide;
        Vec input,guess,scratch;

        Shift(const Metric& m,const Mesh& g,Real scale)
            : system(m),graph(g),s(scale),input(m.n),guess(m.n),scratch(m.n) {}

        bool promote() {
            factor={};
            return !Metric::narrow && graph.factor<Real>(wide,nullptr,1/s);
        }

        bool build() {
            return (1/s<=std::numeric_limits<double>::max() &&
                    graph.factor<double>(factor,nullptr,double(1/s))) || promote();
        }

        Real solve(const Row& a,Row& x,Row& y) {
            auto residual=[&] {
                system.voltage(y,x);
                Row r=system.residual(y,x,-s);
                for (int i=0;i<system.n;++i) r[i]=r[i]/s-a[i];
                return r;
            };
            Real scale=norm(a);
            if (wide.root.empty()) {
                std::copy(a.begin(),a.end(),input.begin());
                system.shifted(graph,factor,input,scratch,guess);
                std::copy(guess.begin(),guess.end(),y.begin());
                Row r=residual();
                Real res=norm(r);
                // These thresholds only choose the arithmetic. The
                // measured residual always enters the error account.
                if (res>scale*1e-16L) {
                    std::copy(r.begin(),r.end(),input.begin());
                    system.shifted(graph,factor,input,scratch,guess);
                    for (int i=0;i<system.n;++i) y[i]-=guess[i];
                    res=norm(residual());
                }
                if (Metric::narrow || res<=32*std::numeric_limits<double>::epsilon()*scale)
                    return res+4*eps*scale;
                if (!promote()) return infinity;
            }
            system.shifted(graph,wide,a,x,y);
            return norm(residual())+4*eps*scale;
        }
    };

    // X=I-2(I+M/s)^-1 is a contraction. An error in recurrence
    // row k amounts to perturbing coefficient k. It reaches the
    // answer through T_k(X), also a contraction. Check every solve
    // on the original capacitor stencil, including both plates.
    bool clenshaw(Real s,const Weights& columns,int terms,Row& lag,Real rounding) {
        Shift shift(system,graph,s);
        if (!shift.build()) return false;
        const int n=system.n;
        Row a(n),b(n),y(n),x(n),work(n),low(Metric::narrow ? n : 0);
        for (int k=terms-1;k>=0;--k) {
            Real mult=k ? 2 : 1;
            if (k!=terms-1) {
                Real local=shift.solve(a,x,y);
                if (!std::isfinite(local)) return false;
                for (int i=0;i<n;++i) work[i]=std::abs(y[i]);
                system.voltage(work,x);
                system.mass<true>(x,work);
                local+=rounding*(norm(work)/s+norm(y));
                error+=2*mult*local;
                for (int i=0;i<n;++i) {
                    Real value=mult*(a[i]-2*y[i])-b[i];
                    work[i]=mult*(std::abs(a[i])+2*std::abs(y[i]))+std::abs(b[i]);
                    b[i]=value;
                }
            }
            for (const auto& [id,column]:columns) {
                Real c=column[k];
                const auto& d=drives[id];
                for (size_t j=0;j<d.index.size();++j) {
                    Real value=c*d.value[j];
                    int i=d.index[j];
                    Real sum=b[i]+value;
                    if constexpr (Metric::narrow) low[i]+=Metric::remainder(b[i],value,sum);
                    b[i]=sum;
                    work[i]+=std::abs(value);
                }
            }
            if constexpr (Metric::narrow) for (int i=0;i<n;++i) {
                b[i]+=low[i];
                low[i]=0;
            }
            error+=(Metric::narrow ? 6 : 4+columns.size())*eps*norm(work);
            if (!std::isfinite(error)) return false;
            b.swap(a);
        }
        error+=eps*(norm(a)+norm(lag));
        for (int i=0;i<n;++i) lag[i]+=a[i];
        return true;
    }

public:
    Snapshot(const Metric& metric,size_t patterns):drives(patterns),system(metric) {}

    template<class Range,class Value>
    bool add(int id,const Range& index,Value value,Real plate) {
        auto& d=drives[id];
        for (int i:index) if (Real x=value(i)) {
            if (++entries>4000000) return false;
            d.index.push_back(i);
            d.value.push_back(x);
        }
        d.plate=plate;
        d.magnitude=norm(d.value);
        return std::isfinite(d.plate+d.magnitude);
    }

    bool add(int id,const Row& drive,Real plate) {
        return add(id,std::views::iota(0,system.n),[&](int i){return drive[i];},plate);
    }

    template<class Segments>
    Real solve(const Segments& segments,double time,Real rounding,Row& lag) {
        vector<Ramp> ramps;
        error=0;
        for (auto [start,end,id,slope]:segments) {
            if (start>=time) break;
            if (id<0) continue;
            double stop=std::min(time,end);
            // A residual rectangular pulse is filtered by
            // exp(-a/m)-exp(-(a+w)/m) <= w/(a+w), by concavity.
            error+=std::abs(slope)*drives[id].plate*((Real(stop)-start)/(Real(time)-start));
            if (!drives[id].magnitude) continue;
            split(ramps,id,Real(time)-stop,Real(stop)-start,slope);
        }
        if (!ramps.empty() && graph.order.empty() && !system.joint(graph)) return infinity;
        lag.assign(system.n,0);
        std::sort(ramps.begin(),ramps.end(),[](const Ramp& a,const Ramp& b) {
            return youngest(a)<youngest(b);
        });
        // Anchor at the first actual age. A fixed logarithmic grid
        // would pay for two factors on opposite sides of a tick.
        int bands=0;
        std::span<const Ramp> pending(ramps);
        while (!pending.empty()) {
            if (++bands>16) return infinity;
            Real lo=youngest(pending.front()),hi=lo;
            size_t take=0;
            for (const auto& r:pending) {
                Real end=r.age+r.width;
                if (end>16*lo) break;
                hi=std::max(hi,end);
                ++take;
            }
            if (!take) return infinity;
            Real s=std::clamp((lo/16)*std::sqrt(hi/lo),hi/64,lo/4);
            Weights columns;
            int terms=weights(s,pending.first(take),columns);
            if (!terms || !clenshaw(s,columns,terms,lag,rounding)) return infinity;
            pending=pending.subspan(take);
        }
        return error;
    }
};
} // namespace mirch::extraction::rc
