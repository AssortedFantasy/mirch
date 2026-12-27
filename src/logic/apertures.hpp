#pragma once

#include "error.hpp"
#include "logic/events.hpp"

namespace mirch::directed {

// Boundary time refers to the proposed capture. The optional crossing
// is the signal event that limited it, before shifting for setup or hold.
struct Boundary {
    double time;
    bool included;
    string source;
    std::optional<Arrival> event;
};

struct Interval {
    Boundary begin, end;

    bool nonempty() const {
        return begin.time < end.time ||
               (begin.time == end.time && begin.included && end.included);
    }
    bool contains(double t) const {
        return (begin.included ? begin.time <= t : begin.time < t) &&
               (end.included ? end.time >= t : end.time > t);
    }
};

struct Apertures {
    bool covered = true;
    vector<Interval> times;
};

struct Requirement {
    string source;
    double level;
    bool high;
    double setup, hold;
    double allowance = 0;
};

// A legal capture requires a continuous interval of strict validity.
// Erode each such interval independently. A threshold touch splits it,
// even if the voltage immediately returns to the same side of the level.
inline Apertures legal_samples(const Waveform& wave, double start, double end,
                               const Requirement& r) {
    if (!(start <= end && r.setup >= 0 && r.hold >= 0 && r.allowance >= 0))
        throw Error("E_WINDOW","Invalid capture window, setup, hold or voltage allowance.");
    double level = r.high ? r.level+r.allowance : r.level-r.allowance;
    auto valid = [&](double y) { return r.high ? y > level : y < level; };
    double covered = start;
    bool seen = false;
    Apertures result;
    auto& times = result.times;
    for (auto& span : wave) {
        if (span.t > end) break;
        portions(span,start,end,level,[&](const Portion& p) {
            if (covered != p.start) result.covered = false;
            covered = p.end;
            seen = true;
            bool first = valid(p.first), last = valid(p.last);
            if (!first && !last) return;
            Boundary left{p.start,first,r.source,{}}, right{p.end,last,r.source,{}};
            // For strict validity, err toward shrinking the available
            // interval by the width of the interpolation bracket.
            if (!first && p.event) {
                left.time = p.event->upper;
                left.event = p.event;
            } else if (!first && p.first != level) result.covered = false;
            if (!last && p.event) {
                right.time = p.event->lower;
                right.event = p.event;
            } else if (!last && p.last != level) result.covered = false;
            if (!times.empty() && times.back().end.time == left.time &&
                (times.back().end.included || left.included)) {
                times.back().end = right;
            } else times.push_back({left,right});
        });
    }
    if (!seen || !result.covered || covered != end) return {false,{}};
    for (auto& t : times) {
        if (t.begin.included && t.begin.time == start) t.begin.source = "window start";
        if (t.end.included && t.end.time == end) t.end.source = "window end";
        t.begin.time += r.setup;
        t.end.time -= r.hold;
    }
    std::erase_if(times,[](auto& t){ return !t.nonempty(); });
    return result;
}

// Both input lists are ordered and disjoint. Preserve the limiting
// signal and corner on each side, including strict ties.
inline Apertures intersect(const Apertures& a, const Apertures& b) {
    if (!a.covered || !b.covered) return {false,{}};
    size_t i = 0, j = 0;
    Apertures out;
    while (i < a.times.size() && j < b.times.size()) {
        auto& x = a.times[i];
        auto& y = b.times[j];
        auto tighter = [](const Boundary& a, const Boundary& b, bool begin) {
            if (a.time == b.time) return a.included ? b : a;
            return (begin ? a.time > b.time : a.time < b.time) ? a : b;
        };
        Interval t{tighter(x.begin,y.begin,true),tighter(x.end,y.end,false)};
        if (t.nonempty()) out.times.push_back(std::move(t));
        if (x.end.time <= y.end.time) ++i;
        if (y.end.time <= x.end.time) ++j;
    }
    return out;
}

} // namespace mirch::directed
