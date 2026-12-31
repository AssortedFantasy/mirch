#pragma once
#include "extraction/rc_metric.hpp"

// Voltages across the network at a common time. Instead of projecting
// from each end of a transfer, combine *all* launches before applying
// the matrix function. See bench/spef/snapshot.md for the error bounds.
namespace mirch::extraction::rc {
class Snapshot {
    static constexpr int count=96;
    using Coeff=std::array<Real,count>;
    static constexpr Real eps=Metric::eps;
    struct Table {
        Coeff rate;
        std::array<Coeff,count> transform;
        Table() {
            // The argument of cos is an integer multiple of pi/(2N).
            // Reduce modulo 2pi first, including at the high orders.
            for (int j=0;j<count;++j) {
                Real angle=pi*(2*j+1)/(2*count);
                Real x=std::cos(angle);
                rate[j]=(1-x)/(1+x);
                for (int k=0;k<count;++k) {
                    int l=((2*j+1)*k)%(4*count);
                    transform[k][j]=std::cos(pi*l/(2*count))*(k ? 2 : 1)/count;
                }
            }
        }
    };

    // In drop coordinates M y' + y = f. At age a after a ramp of
    // width w the lag is exp(-a/M) phi(w/M) times the drive increment,
    // with phi(z)=(1-exp(-z))/z. For each time band s interpolate
    // this function in x=(M-s)/(M+s), on [-1,1] including M=0.
    struct Ramp { int id; Real age, width, scale; };
    std::map<Real,vector<Ramp>> bands;
    struct Drive {
        vector<int> index;
        Row value;
        Real magnitude=0, plate=0;
    };
    vector<Drive> drives;
    size_t entries=0;
    const Metric& system;
    Mesh graph;
    Mesh::Factor<Real> factor;
    Real error=0;

    static Real norm(const Row& a) {
        return std::sqrt(std::inner_product(a.begin(),a.end(),a.begin(),Real(0)));
    }

    static Real band(Real t) {
        int e=std::ilogb(t);
        return std::ldexp(Real(1),e-((e%4+4)%4)-2);
    }

    // Average over [a,a+w] in a single band, or integrate from
    // zero to its endpoints separately. Never difference two late
    // ages to recover a short ramp. They can round to the same clock.
    void split(int id,Real age,Real width,Real slope) {
        if (width>=age) {
            Real end=age+width;
            bands[band(end)].push_back({id,0,end,slope*end});
            if (age) bands[band(age)].push_back({id,0,age,-slope*age});
        } else {
            Real s=band(age);
            Real first=std::min(width,64*s-age);
            bands[s].push_back({id,age,first,slope*first});
            if (width>first) bands[16*s].push_back({id,64*s,width-first,slope*(width-first)});
        }
    }

    // DCT on the scalar source kernels. Combining opposite drive
    // corners here leaves just one vector-valued series per band.
    using Weights=std::map<int,Coeff>;
    bool weights(Real s,const vector<Ramp>& ramps,Weights& columns) {
        static const Table table;
        if (!(s>0 && std::isfinite(1/s))) return false;
        Real variation=0;
        for (auto [id,a,w,scale]:ramps) {
            auto& values=columns[id];
            variation+=std::abs(scale)*drives[id].magnitude;
            for (int j=0;j<count;++j) {
                Real x=(w/s)*table.rate[j];
                Real phi=x ? -std::expm1(-x)/x : 1;
                values[j]+=scale*phi*std::exp(-(a/s)*table.rate[j]);
            }
        }
        for (auto& [_,column]:columns) {
            Coeff samples=column;
            for (int k=0;k<count;++k) {
                const auto& row=table.transform[k];
                Real sum=0,tail=0;
                for (int j=0;j<count;++j) {
                    Real x=samples[j]*row[j], next=sum+x;
                    tail+=std::abs(sum)>=std::abs(x) ? (sum-next)+x : (x-next)+sum;
                    sum=next;
                }
                column[k]=sum+tail;
            }
        }
        // Separate uniform interpolation error and a working precision
        // allowance for scalar kernel evaluation and the transform.
        error+=variation*(5e-16L+(64*count+4*ramps.size())*eps);
        return std::isfinite(error);
    }

    // X=I-2(I+M/s)^-1 is a contraction. An error in recurrence
    // row k amounts to perturbing coefficient k. It reaches the
    // answer through T_k(X), also a contraction. Check every solve
    // on the original capacitor stencil, including both plates.
    bool clenshaw(Real s,const Weights& columns,Row& lag,Real rounding) {
        if (!graph.factor<Real>(factor,nullptr,1/s)) return false;
        const int n=system.n;
        Row a(n),b(n),y(n),x(n),work(n);
        for (int k=count-1;k>=0;--k) {
            Real mult=k ? 2 : 1;
            if (k!=count-1) {
                system.shifted(graph,factor,a,x,y);
                system.voltage(y,x);
                Row residual=system.residual(y,x,-s);
                for (int i=0;i<n;++i) residual[i]=residual[i]/s-a[i];
                Real local=norm(residual)+4*eps*norm(a);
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
                    b[d.index[j]]+=value;
                    work[d.index[j]]+=std::abs(value);
                }
            }
            error+=(4+columns.size())*eps*norm(work);
            if (!std::isfinite(error)) return false;
            b.swap(a);
        }
        error+=eps*(norm(a)+norm(lag));
        for (int i=0;i<n;++i) lag[i]+=a[i];
        return true;
    }

public:
    Snapshot(const Metric& metric,size_t patterns):drives(patterns),system(metric) {}

    bool add(int id,const Row& drive,Real plate) {
        auto& d=drives[id];
        d.plate=plate;
        d.magnitude=norm(drive);
        if (!std::isfinite(d.plate+d.magnitude)) return false;
        for (int i=0;i<system.n;++i) if (drive[i]) {
            if (++entries>4000000) return false;
            d.index.push_back(i);
            d.value.push_back(drive[i]);
        }
        return true;
    }

    template<class Segments>
    Real solve(const Segments& segments,double time,Real rounding,Row& lag) {
        bands.clear();
        error=0;
        for (auto [start,end,id,slope]:segments) {
            if (start>=time) break;
            if (id<0) continue;
            double stop=std::min(time,end);
            // A residual rectangular pulse is filtered by
            // exp(-a/m)-exp(-(a+w)/m) <= w/(a+w), by concavity.
            error+=std::abs(slope)*drives[id].plate*((Real(stop)-start)/(Real(time)-start));
            if (!drives[id].magnitude) continue;
            split(id,Real(time)-stop,Real(stop)-start,slope);
        }
        if (bands.size()>16 || (!bands.empty() && graph.order.empty() && !system.joint(graph)))
            return infinity;
        lag.assign(system.n,0);
        for (const auto& [s,ramps]:bands) {
            Weights columns;
            if (!weights(s,ramps,columns) || !clenshaw(s,columns,lag,rounding)) return infinity;
        }
        return error;
    }
};
} // namespace mirch::extraction::rc
