#pragma once
#include "circuit.hpp"
#include "extraction/samples.hpp"
#include <algorithm>
#include <cmath>

namespace mirch::extraction {

// Compute one normalized direction without dividing synchronized
// ramps by their common duration twice. Rounding of the absolute
// breakpoints can change that duration from one cycle to the next.
struct DrivePattern {
    vector<Source::Ramp> ramps;
    Real scale=0;
    Source::Ramp largest;

    void add(const Device& d,double t,int sign) {
        auto r=d.source.right_ramp(t);
        r.delta*=sign;
        r.delta_tail*=sign;
        ramps.push_back(r);
        Real slope=r.delta/r.width;
        if (std::abs(slope)>std::abs(scale)) {
            largest=r;
            scale=slope;
        }
    }
    Row direction() const {
        Row key;
        for (auto r:ramps)
            key.push_back(r.width==largest.width ? r.delta/largest.delta : (r.delta/r.width)/scale);
        return key;
    }

    // A shared duration cancels exactly, even if pulse periods round
    // differently on later cycles. For different durations, divide
    // before normalizing, retaining the quotient remainder by FMA.
    // Use a binary scale in both cases. Otherwise 1/3 + 1/6 - 1/2
    // can drive a false voltage across a high-impedance return.
    Row current_direction(size_t first) {
        auto loads=ramps.begin()+first;
        bool common=std::all_of(loads,ramps.end(),[&](const auto& r) {
            return !r.delta || (r.width==largest.width && r.width_tail==largest.width_tail);
        });
        auto power=[](Real x) {return std::copysign(std::scalbn(Real(1),std::ilogb(x)),x);};
        if (!common) largest={scale,1};
        largest.delta=power(largest.delta);
        scale=largest.delta/largest.width;
        Row key=direction();
        for (size_t i=first;i<ramps.size();++i) {
            auto r=ramps[i];
            if (!r.delta) continue;
            Real tail=r.delta_tail;
            if (!common) {
                Real q=r.delta/r.width;
                tail=(std::fma(-q,Real(r.width),Real(r.delta))+
                      (tail-q*r.width_tail))/r.width;
            }
            if (!tail) continue;
            // Include low words in the cache key so distinct small
            // currents cannot alias the same dominant waveform.
            if (key.size()==ramps.size()) key.resize(2*ramps.size()-first);
            key[ramps.size()+i-first]=tail/largest.delta;
        }
        return key;
    }
};

// Clip each query to consecutive source segments. Carry edge counts and
// signed integral sums through breakpoints, handling one endpoint only
// once for point samples.
class Timeline {
    const Circuit& circuit;
    Samples* samples;
    Results answers;
    vector<int> remaining;
    Row integral;
    vector<bool> seen;
public:
    Timeline(const Circuit& c,Samples* grid) : circuit(c), samples(grid), answers(c.queries.size()),
        remaining(answers.size()), integral(answers.size()), seen(answers.size()) {
        for (size_t i=0; i<answers.size(); ++i) reset(i);
    }

    // A failed projection may already have contributed part of an
    // integral, or consumed a crossing. Retry only its own region.
    void reset(size_t i) {
        const auto& q=circuit.queries[i];
        answers[i]=Result{unit(q)};
        if (q.metric==Metric::Rise || q.metric==Metric::Fall)
            answers[i].status="no_crossing_in_window";
        remaining[i]=q.count;
        integral[i]=0;
        seen[i]=false;
    }

    bool sampled(size_t i) const { return samples && samples->wants(i); }

    bool uncertain(size_t i) const {
        return answers[i].status=="uncertain_crossing" || answers[i].status=="uncertain_settling";
    }

    double horizon(const vector<size_t>& indices) const {
        double last=0;
        for (size_t i:indices) {
            const auto& q=circuit.queries[i];
            last=std::max(last,q.metric==Metric::Value ? q.at : q.to);
            if (samples && samples->wants(i)) last=std::max(last,samples->time.back());
        }
        return last;
    }

    // A late-time error estimate must cover the trace window as
    // well as every scalar request still open on the same terminal.
    double first(const vector<size_t>& indices,double start) const {
        double t=circuit.opt.stop;
        for (size_t i:indices) {
            const auto& q=circuit.queries[i];
            if (q.metric==Metric::Value) {
                if (q.at>start) t=std::min(t,q.at);
            } else if (q.to>=start) t=std::min(t,q.from);
            if (samples && samples->wants(i) && samples->time.back()>start)
                t=std::min(t,samples->time.front());
        }
        return t;
    }

    bool record(size_t i, const Spectrum& state, double start, double end) {
        if (samples) samples->record(i,state,start,end);
        Query q=circuit.queries[i];
        auto& r=answers[i];
        if (q.metric==Metric::Value) {
            if (!seen[i] && q.at>=start && q.at<=end) {
                r.value=state.value(Real(q.at)-start);
                seen[i]=true;
            }
            return true;
        }
        const double a=std::max(start,q.from), b=std::min(end,q.to);
        if (a>b) return true;
        const bool edge=q.metric==Metric::Rise || q.metric==Metric::Fall;
        if (edge && r.status!="no_crossing_in_window") return true;
        if (q.metric==Metric::Settled) {
            if (a==b) return true;
            if (!state.held(q,r,start,Real(a)-start,Real(b)-start,seen[i])) return false;
        } else if (q.metric==Metric::Integral) {
            if (a<b) integral[i]+=state.value(Real(a)-start,Real(b)-a);
        } else {
            q.from=a-start;
            q.to=b-start;
            Result local;
            if (!state.measure(q,local,&remaining[i])) return false;
            if (edge) {
                if (local.status=="ok") local.value+=start;
                r=local;
            } else if (!seen[i] || (q.metric==Metric::Min ? local.value<r.value : local.value>r.value)) {
                r=local;
                if (local.extremum_at>=0) {
                    double t=std::clamp(start+local.extremum_at,a,b);
                    Real offset=Real(t)-start;
                    r.extremum_at=offset==local.extremum_at || state.witnesses(offset,r.value) ? t : -1;
                }
            }
        }
        seen[i]=true;
        return true;
    }

    bool finish(Results& out) {
        for (size_t i=0; i<answers.size(); ++i) {
            if (circuit.queries[i].metric==Metric::Integral) answers[i].value=integral[i];
            if (!seen[i] || !std::isfinite(answers[i].value)) return false;
        }
        out=std::move(answers);
        return true;
    }
};
} // namespace mirch::extraction
