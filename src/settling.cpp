#include "settling.hpp"
#include "meter.hpp"
#include "power.hpp"

#include <algorithm>
#include <functional>
#include <bit>
#include <cmath>
#include <cstdint>
#include <numeric>

namespace mirch {

// Compute the start of the longest in-band suffix in one forward pass.
// A monotone segment lies in a closed band iff both endpoints do. Every
// definite violation erases ALL earlier evidence, including uncertainty.
void Meter::Settlement::segment(const Options& opt, const Query& q, Result& r,
                                double begin, double t, double prev, double y,
                                double roundoff, bool jump, const Junction* junction,
                                const PowerCurve* power) {
    double a = std::max(begin,q.from), b = std::min(t,q.to);
    double guard = std::max(last_roundoff,roundoff);
    last_roundoff = roundoff;
    if (jump) {
        // A jump at the end of the window belongs to the next interval.
        // At the start consider both the accepted left and right limits.
        if (a > b || t == q.to) return;
    } else if (a >= b) return;
    const bool gap = state == Gap;
    if (gap) {
        // Do not even infer a final violation from an interpolation
        // across an unresolved jump. The accepted endpoint is usable.
        state = Ambiguous;
        if (q.to < t) return;
    }
    auto at = [&](double s) {
        const double u = (s-begin)/(t-begin);
        if (power) return s == begin ? prev : s == t ? y : double(power->at(u));
        return junction ? junction->at(u) : std::lerp(prev,y,u);
    };
    double left = jump ? prev : at(a);
    double right = jump ? y : at(b);

    // A near miss can change the answer by the length of the whole
    // window. Distinguish a clear violation from merely touching a limit.
    auto margin = [&](double limit) {
        return guard + (power ? 0 : opt.atol * (q.current ? 1e-3 : 1)) + opt.rtol * std::abs(limit);
    };
    auto far = [&](double v) {
        if (q.lower != -infinity && v < q.lower - margin(q.lower)) return -1;
        if (q.upper != infinity && v > q.upper + margin(q.upper)) return 1;
        return 0;
    };
    auto clear = [&](double v) {
        return (q.lower == -infinity || v > q.lower + margin(q.lower)) &&
               (q.upper == infinity || v < q.upper - margin(q.upper));
    };

    auto portion = [&](double lo, double hi, double left, double right) {
        if (state == Start) {
            if ((side = far(left))) state = Outside;
            else if (clear(left)) {
                state = Inside;
                r.value = a;
                r.sampling[0] = {begin,t};
            } else state = Ambiguous;
        }
        if (int violation = far(right)) {
            side = violation;
            state = Outside;
        } else if (state == Outside) {
            // Approach through the outside margin, then record the nominal
            // threshold intercept. Wait for an interior sample to confirm.
            const double limit = side < 0 ? q.lower : q.upper;
            if (side < 0 ? right >= limit : right <= limit) {
                if (jump) r.value = t;
                else if (power || junction) {
                    const double fraction = power ? power->contact(limit,lo,hi,side < 0) :
                                                    junction->contact(limit);
                    if (!std::isfinite(fraction)) {
                        state = Ambiguous;
                        return;
                    }
                    r.value = std::clamp(std::lerp(begin,t,right == limit ? hi : fraction),a,b);
                } else {
                    const long double u = (static_cast<long double>(limit)-left) /
                                          (static_cast<long double>(right)-left);
                    r.value = std::lerp(a,b,double(u));
                }
                r.sampling[0] = {begin,t};
                if (clear(right)) state = Inside;
                else if (std::abs(right-limit) <= margin(limit)) state = Entering;
                else state = Ambiguous; // landed next to the opposite bound
            }
        } else if (state == Entering) {
            if (clear(right)) state = Inside;
            else if (side < 0 ? right <= left : right >= left) state = Ambiguous;
        } else if (state == Inside && !clear(right)) {
            // A possible re-entry after a near touch cannot be confirmed
            // merely by waiting longer on the same side of the threshold.
            state = Ambiguous;
        }
    };
    if (power && !jump && !gap) {
        const double lo = (a-begin)/(t-begin), hi = (b-begin)/(t-begin);
        const double split = power->turn();
        if (lo < split && split < hi) {
            const double turn = power->extremum(split);
            portion(lo,split,left,turn);
            portion(split,hi,turn,right);
        } else portion(lo,hi,left,right);
    } else portion(0,1,left,right);

    if (b == q.to) {
        if (state == Inside && r.value < q.to) {
            r.status = "ok";
            r.confirmed_at = t;
        } else r.status = far(right) ? "not_settled" : "uncertain_settling";
    }
}

// The extrema of [t,to] move inward as t increases. This remains true
// under ringing, bias drift, or a billion intervening threshold crossings.
bool settle_suffix(const Query& q, Result& out, long double scale, double period,
                   const std::function<bool(const Query&, Result&)>& measure,
                   double monotone_entry) {
    out = {"s",0,"uncertain_settling"};
    if (!std::isfinite(scale)) return false;
    const double eps = std::numeric_limits<double>::epsilon();
    const long double guard = 256*eps*scale;

    // Bounds are tested on the SAME suffix. Use the smaller signed
    // distance to either limit. Preserve an unresolved extremum, even
    // if a coarser sampled trajectory would have returned a number.
    bool supported = true;
    Query probe = q;
    auto clearance = [&](double from) {
        probe.from = from;
        long double margin = infinity;
        for (Metric mode : {Metric::Min,Metric::Max}) {
            const bool low = mode == Metric::Min;
            if (low ? q.lower == -infinity : q.upper == infinity) continue;
            probe.metric = mode;
            Result r;
            if (!measure(probe,r)) supported = false;
            if (!supported || r.status != "ok" || !std::isfinite(r.value))
                return std::numeric_limits<long double>::quiet_NaN();
            long double distance = low ? static_cast<long double>(r.value)-q.lower
                                       : static_cast<long double>(q.upper)-r.value;
            margin = std::min(margin,distance);
        }
        return margin;
    };
    const auto end = clearance(q.to);
    if (!(end > guard)) {
        if (end < -guard) out.status = "not_settled";
        return supported;
    }
    const auto start = clearance(q.from);
    if (!(start < -guard)) {
        if (start > guard) out = {"s",q.from};
        return supported;
    }

    // A monotone response with a clear violation and an in-band end
    // can only enter once. On a slow tail, the values just either side
    // of that crossing may round alike even when the time is resolvable.
    if (std::isfinite(monotone_entry)) {
        if (q.from < monotone_entry && monotone_entry < q.to)
            out = {"s",monotone_entry};
        return true;
    }

    // Search positive binary64 timestamps in representation order. The
    // bisection count stays below 64 even if a time constant is 1e-200
    // of the observation window. Canonicalize a possible negative zero.
    auto lo = std::bit_cast<std::uint64_t>(std::max(0.,q.from));
    auto hi = std::bit_cast<std::uint64_t>(q.to);
    while (hi-lo > 1) {
        auto mid = std::midpoint(lo,hi);
        auto distance = clearance(std::bit_cast<double>(mid));
        if (std::isnan(distance)) return supported;
        if (distance >= 0) hi = mid;
        else lo = mid;
    }
    const double t = std::bit_cast<double>(hi);
    if (t >= q.to) return true;
    // A late, near-tangent excursion can move the apparent entry by
    // many periods. Require an unambiguous violation and an unambiguous
    // valid suffix close to the answer. Check locally even for long runs.
    // A long startup can make the slope very small while preserving
    // distinct adjacent cycles. Cap the timing check at 1/1024 cycle.
    double span = std::min(t,q.to-q.from);
    double delta = std::max(8*eps*t,std::min(period/1024,std::sqrt(eps)*span));
    if (clearance(std::max(q.from,t-delta)) < -guard &&
        clearance(std::min(q.to,t+delta)) > guard)
        out = {"s",t};
    return supported;
}

} // namespace mirch
