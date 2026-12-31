#pragma once
#include "meter.hpp"
#include "feed_tape.hpp"
#include <algorithm>
#include <cmath>
#include <optional>

namespace mirch::feed_detail {
inline double tolerance_scale(const Options& opt) {
    return std::min(1.,std::sqrt(std::sqrt(opt.rtol/1e-3)));
}

// Bin the physical stability limit, not the requested refinement. Rounding
// *after* scaling once gave three identical "refinements" for Mp6.w=3u.
// Apply maxstep last so an explicit time cap can force a common schedule.
inline double replay_cap(const Options& opt, double tau) {
    double physical = 0.8*tau;
    if (!(physical>0)) return 0;
    if (!std::isfinite(physical)) return opt.maxstep;
    return std::min(opt.maxstep,std::scalbn(tolerance_scale(opt),std::ilogb(physical)));
}

// A level 1 inverter with tied bulk, no terminal charges and an independent
// load obeys C dy/dt = Ip(u,y) - In(u,y). In [0,Vdd], neither device reverses.
struct Mos {
    double beta, threshold, lambda;
    bool operator==(const Mos&) const = default;
    struct Partial { double current, gm, gds; };
    Partial eval(double gate, double drain) const {
        double over = gate - threshold;
        if (over <= 0) return {};
        double m = std::min(over, drain);
        double base = beta*m*(over-0.5*m);
        double scale = 1 + lambda*drain;
        return {base*scale, beta*m*scale, beta*(over-m)*scale + lambda*base};
    }
    double current(double gate, double drain) const {
        return eval(gate,drain).current;
    }
    double bound(double vdd) const {
        return beta * (vdd - threshold) * (1 + lambda * vdd);
    }
};

struct Gate {
    int in, out;
    double invc;
    Mos n, p;
    bool operator==(const Gate&) const = default;
};

inline double interpolate(double a, double b, double da, double db, double s,
                          double* slope = nullptr) {
    // Keep the dense extension monotone where a device switches regions.
    // In units of secant slope, the four corners of [0,3]^2 all give
    // nonnegative cubic derivatives. Their convex hull does too.
    double span = 3*(b-a);
    da = std::clamp(da, std::min(0.,span), std::max(0.,span));
    db = std::clamp(db, std::min(0.,span), std::max(0.,span));
    if (s==1) {
        if (slope) *slope=db;
        return b;
    }
    double c = span-2*da-db, d = da+db-2*(b-a);
    if (slope) *slope = da+s*(2*c+s*3*d);
    return a + s*(da + s*(c + s*d));
}

// The integration schedule is a property of the circuit. Extra measurements
// use its accepted knots, while the cubic crossing and RK charge rules remain
// active for every query they support.
class Observations {
    const Circuit& circuit;
    const vector<Gate>& gates;
    double rail;
    int supply;
    Stats& stats;
    vector<size_t> indices;
    std::unique_ptr<Meter> meter;
    Vec samples;
    struct Reading {
        double value = 0, time = -1;
        Result::Sampling bracket;
    };
    vector<Reading> readings;
    double previous = 0, before = 0;
public:
    Observations(const Circuit& c, const vector<Gate>& g, double v, int i, Stats& work)
        : circuit(c), gates(g), rail(v), supply(i), stats(work) {}
    void add(size_t j);
    explicit operator bool() const { return bool(meter); }
    bool has(size_t j) const { return std::binary_search(indices.begin(),indices.end(),j); }
    void sample(double t, const Vec& x, double current, double charge,
                const Vec& left = {}, const Vec& right = {});
    void apply(Results& results) const;
};

struct Cache;
double invert(double y0, double y1, double s0, double s1, double t, double u, double level);

struct Edge { int pin; double level; bool rising; };

class Forest {
    const Circuit& c;
    double rail = 0, margin = 0, hmax = infinity, ramp_step = 0;
    double replay_step = 0;
    int supply = -1;
    vector<const Device*> sources;
    vector<Gate> gates;
    Vec state;

    bool compile();
    double edge_guard() const { return std::max(margin, 2e-14*rail); }
    bool fixed(int pin) const;
    std::optional<Edge> interior(const Query&) const;
    bool boundary(const Query&, Result&) const;
    double eval(const Vec& x, Vec& f) const;
    bool settled(const Vec& x) const;

public:
    explicit Forest(const Circuit& circuit) : c(circuit), state(c.nodes) {}
    bool solve(Results&, Stats&);
    bool replay(Results&, Stats&, FeedTape* tape, Cache* cache,
                bool certify_tape = false);
};
} // namespace mirch::feed_detail
