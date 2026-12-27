#include "mirch.hpp"

#include <cmath>

namespace mirch {

// Compute the start of the longest in-band suffix in one forward pass.
// A straight segment lies in a closed band iff both endpoints do. Every
// definite violation erases ALL earlier evidence, including uncertainty.
void Meter::Settlement::segment(const Options& opt, const Query& q, Result& r,
                                double begin, double t, double prev, double y,
                                double roundoff, bool jump) {
    double a = std::max(begin,q.from), b = std::min(t,q.to);
    double guard = std::max(last_roundoff,roundoff);
    last_roundoff = roundoff;
    if (jump) {
        // A jump at the end of the window belongs to the next interval.
        // At the start consider both the accepted left and right limits.
        if (a > b || t == q.to) return;
    } else if (a >= b) return;
    if (state == Gap) {
        // Do not even infer a final violation from an interpolation
        // across an unresolved jump. The accepted endpoint is usable.
        state = Ambiguous;
        if (q.to < t) return;
    }
    auto at = [&](double s) {
        return std::lerp(prev,y,(s-begin)/(t-begin));
    };
    double left = jump ? prev : at(a);
    double right = jump ? y : at(b);

    // A near miss can change the answer by the length of the whole
    // window. Distinguish a clear violation from merely touching a limit.
    auto margin = [&](double limit) {
        return guard + opt.atol * (q.current ? 1e-3 : 1) + opt.rtol * std::abs(limit);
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
            const long double u = (static_cast<long double>(limit)-left) /
                                  (static_cast<long double>(right)-left);
            r.value = jump ? t : std::lerp(a,b,double(u));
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

    if (b == q.to) {
        if (state == Inside && r.value < q.to) {
            r.status = "ok";
            r.confirmed_at = t;
        } else r.status = far(right) ? "not_settled" : "uncertain_settling";
    }
}

} // namespace mirch
