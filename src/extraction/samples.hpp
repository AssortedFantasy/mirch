#pragma once
#include "error.hpp"
#include "extraction/spectrum.hpp"

namespace mirch::extraction {

// A few uniformly sampled terminal signals. A projection can be
// discarded and retried after earlier probes have succeeded. Collect
// by column and publish only once every requested row is present.
struct Samples {
    Vec time;
    vector<Vec> columns;
    vector<int> slot;

    Samples(size_t queries,const vector<int>& probes,double start,double stop,size_t n)
        : slot(queries,-1) {
        if (probes.empty() || n<2 || !(0<=start && start<stop && std::isfinite(stop)))
            throw Error("E_TRACE","An extracted trace needs named probes, a nonempty window and at least two points.");
        if (n>(1u<<24)/(1+probes.size()))
            throw Error("E_TRACE","Extracted trace exceeds 16,777,216 values including time. Reduce --trace-points or the number of probes.");
        time.resize(n);
        for (size_t j=0; j<n; ++j) {
            time[j]=double(std::lerp(Real(start),Real(stop),Real(j)/(n-1)));
            if (j && !(time[j]>time[j-1]))
                throw Error("E_TIME_RESOLUTION","Trace points coincide. Widen --trace-window or reduce --trace-points.");
        }
        for (int i:probes) {
            slot.at(i)=int(columns.size());
            columns.emplace_back(n,std::numeric_limits<double>::quiet_NaN());
        }
    }

    bool wants(size_t i) const { return slot[i]>=0; }

    void record(size_t i,const Spectrum& wave,double start,double end) {
        if (!wants(i) || end<time.front() || start>time.back()) return;
        auto& y=columns[slot[i]];
        // The earlier interval owns a common endpoint, as for 'at'.
        auto it=start==0 ? time.begin() : std::upper_bound(time.begin(),time.end(),start);
        auto last=std::upper_bound(it,time.end(),end);
        while (it!=last) {
            Real a=Real(*it)-start;
            auto stop=std::upper_bound(it,last,Real(*it)+a/4);
            Real b=Real(stop[-1])-start;
            Real m=std::midpoint(a,b), h=std::max(m-a,b-m);
            if (stop-it<64 || !(h>0 && h<=a/7)) {
                for (; it!=stop; ++it) y[it-time.begin()]=double(wave.value(Real(*it)-start));
                continue;
            }
            // Evaluate at the actual rounded row times. Restart at
            // every source corner. No recurrence across sample rows.
            auto c=wave.series(m,h);
            for (; it!=stop; ++it) {
                Real u=((Real(*it)-start)-m)/h;
                Real v=c.back();
                for (int k=int(c.size())-2; k>=0; --k) v=c[k]+u*v;
                y[it-time.begin()]=double(v);
            }
        }
    }
};
} // namespace mirch::extraction
