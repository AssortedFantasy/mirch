#pragma once

#include "cascade.hpp"
#include "derived_plan.hpp"
#include "device.hpp"
#include "query.hpp"

namespace mirch {

struct Prebias {
    struct Clamp { int node; double volts; string origin; };
    vector<Clamp> clamps;
    double current_ramp = 0; // s from clamped DC to zero current
    explicit operator bool() const { return !clamps.empty(); }
};
struct DCSweep {
    int device = -1, count = 0;
    double start = 0, stop = 0, step = 0;
    double at(int index) const;
};

struct Circuit {
    vector<string> names; // unknowns, node voltages first, then branch currents
    int nodes = 0; // excludes ground
    vector<Device> devices;
    Options opt;
    vector<Query> queries;
    DerivedPlan derived; // observations composed after solving the primitive queries
    vector<Cascade> cascades;
    bool has_parallel = false; // synchronized replicas cannot represent independent noise
    Prebias prebias;
    vector<Prebias::Clamp> nodeset; // temporary Newton bias, removed before the final DC solve
    DCSweep sweep;
    int size() const { return static_cast<int>(names.size()); }
};

Circuit parse(const string& path, const Overrides& set = {}, bool legacy = false);

} // namespace mirch
