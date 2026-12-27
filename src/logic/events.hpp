#pragma once

#include "logic/arc.hpp"

#include <algorithm>
#include <cmath>
#include <optional>

namespace mirch::directed {

// Keep the solver's native interval separate from the interpolation bracket.
// The latter says where this cubic crosses, not where nature crosses.
struct Arrival {
    bool rise;
    double time, slope;
    double start, end;     // source span
    double lower, upper;   // root in that span
};

struct Portion {
    double start, end, first, last;
    std::optional<Arrival> event;
};

// Split on changes of direction, then inspect each monotone piece. Test
// the incoming side *before* clipping to retain an arrival exactly at from.
template<class Emit>
void portions(const Span& s, double from, double to, double level, Emit emit) {
    if (s.end < from || s.t > to) return;
    double k[4];
    int n = s.knots(k);
    double y = s.y, t = s.t;
    for (int j = 1; j <= n; ++j) {
        double z = j == n ? s.z : s.value(k[j]);
        double u = j == n ? s.end : std::lerp(s.t,s.end,k[j]);
        double a = std::max(t,from), b = std::min(u,to);
        if (a <= b) {
            Portion piece{a,b,a == t ? y : s.at(a),b == u ? z : s.at(b),{}};
            if ((y < level && z >= level) || (y > level && z <= level)) {
                bool rise = y < level;
                double lo = k[j-1], hi = k[j];
                if (z == level) lo = hi;
                else for (int rep = 0; rep < 56; ++rep) {
                    double m = (lo+hi)*0.5;
                    if (m == lo || m == hi) break;
                    if (rise ? s.value(m) >= level : s.value(m) <= level) hi = m;
                    else lo = m;
                }
                double time = std::lerp(s.t,s.end,hi);
                if (from <= time && time <= to) {
                    double low = std::lerp(s.t,s.end,lo);
                    piece.event = Arrival{rise,time,s.slope(hi)/(s.end-s.t),s.t,s.end,low,time};
                    if (a == time) piece.first = level;
                    if (b == time) piece.last = level;
                }
            }
            emit(piece);
        }
        t = u;
        y = z;
    }
}

struct Arrivals {
    size_t count = 0;
    std::optional<Arrival> first, last;
    void add(Arrival e) {
        if (!count++) first = e;
        last = e;
    }
};

enum class Evidence { MissingCoverage, InvalidAtEnd, TooShort, AlreadyValid, Entered };

struct Suffix {
    Evidence status;
    double duration = 0;
    std::optional<Arrival> entry;
};

struct Point { double time = 0, value = 0; };

enum class Validity { MissingCoverage, EndpointInvalid, Violation, Boundary, Valid };

struct Aperture {
    Validity status;
    Point worst;
    double margin; // negative when violating
};

// Independent of event rank. Reaching VIH and then falling below it is
// still a rise, but cancels all evidence of a *terminal* high interval.
class Window {
    double from, to, level, covered, since;
    bool high, seen = false, gap = false, valid = false;
    std::optional<Arrival> entry;
    Point worst;
    double final = 0;

    double margin(double y) const { return high ? y-level : level-y; }

    void accept(const Portion& p) {
        if (p.start != covered) gap = true;
        covered = p.end;
        // Portions are monotone. Include both ends so a voltage peak
        // between accepted time points remains available as a witness.
        if (!seen || margin(p.first) < margin(worst.value)) worst = {p.start,p.first};
        if (margin(p.last) < margin(worst.value)) worst = {p.end,p.last};
        final = p.last;
        seen = true;
        auto meets = [&](double y) { return high ? y >= level : y <= level; };
        if (p.event) (p.event->rise ? rises : falls).add(*p.event);
        if (!meets(p.last)) {
            valid = false;
            entry.reset();
        } else if (!valid || !meets(p.first)) {
            valid = true;
            if (p.event && p.event->rise == high) entry = p.event;
            else entry.reset();
            since = entry ? entry->time : p.start;
        }
    }

public:
    Arrivals rises, falls;

    Window(double from, double to, double level, bool high)
        : from(from), to(to), level(level), covered(from), since(from), high(high) {}

    // Feed accepted spans online, or revisit the same arcs retrospectively.
    // The sink is optional. Keeping just the summary costs constant space.
    template<class Sink>
    void push(const Span& span, Sink sink) {
        portions(span,from,to,level,[&](const Portion& p) {
            accept(p);
            if (p.event) sink(*p.event);
        });
    }

    void push(const Span& span) { push(span,[](const Arrival&){}); }

    // Select the aperture [sample-setup, sample+hold] as this Window.
    // Allowance is a caller-supplied voltage uncertainty, in signal units.
    Aperture aperture(double allowance = 0) const {
        if (!seen || gap || covered != to || !(allowance >= 0))
            return {Validity::MissingCoverage,{},0};
        double m = margin(worst.value);
        if (m > allowance) return {Validity::Valid,worst,m};
        if (m >= -allowance) return {Validity::Boundary,worst,m};
        return {margin(final) < -allowance ? Validity::EndpointInvalid :
                Validity::Violation,worst,m};
    }

    Suffix suffix(double hold) const {
        if (!seen || gap || covered != to || !(hold >= 0))
            return {Evidence::MissingCoverage,0,{}};
        if (!valid) return {Evidence::InvalidAtEnd,0,{}};
        double duration = to-since;
        if (duration < hold)
            return {entry ? Evidence::TooShort : Evidence::MissingCoverage,duration,entry};
        return {entry ? Evidence::Entered : Evidence::AlreadyValid,duration,entry};
    }
};

} // namespace mirch::directed
