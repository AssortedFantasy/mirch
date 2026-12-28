#pragma once

#include "error.hpp"
#include "types.hpp"

namespace mirch {

enum class Analysis { Op, Tran, AC, HB, DC };
struct Options {
    Analysis analysis = Analysis::Op;
    double stop = 0, maxstep = infinity, rtol = 1e-5, atol = 1e-8;
    double freq = 0; // Hz, AC at a single frequency
    bool given = false;
    int maxsteps = 1000000;
    double temp_c = 27;
    double freq2 = 0;
    int harmonics = 1, harmonics2 = 0, samples = 0;
    bool bdf = false; // explicit projected-charge BDF, never an automatic specialization
};
enum class Metric { Value, Rise, Fall, Min, Max, Integral, Real, Imag, Mag, Phase, Settled };
struct Query {
    string name, probe;
    int index = -1, negative = -1; // x[index] - x[negative] for solved quantities, -1 for ground
    bool current = false;
    Metric metric = Metric::Value;
    double at = 0, from = 0, to = 0, level = 0;
    int count = 1;
    int k = 0, l = 0; // harmonic indices
    bool thermal = false; // private junction temperature rise, in K
    double lower = -infinity, upper = infinity; // settling band, in probe units
    int device_current = -1; // for i() without an unknown, index into Circuit::devices
    int current_copies = 1; // divide a synchronized stamp to observe one indexed copy
};

inline double read(const Vec& x, const Query& q) {
    if (q.device_current >= 0) throw Error("E_PROBE", q.probe + " requires the device law.");
    return get(x,q.index) - get(x,q.negative);
}
string unit(const Query& q);

} // namespace mirch
