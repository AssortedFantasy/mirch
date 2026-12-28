#pragma once

#include "analysis.hpp"
#include "physics_models.hpp"

namespace mirch {

// A change in voltage slope can jump a sensed current, even with
// continuous input and capacitor voltages.
bool sensed_capacitor_loop(const Circuit&);

// Immutable expression and the scalar surfaces defining its smooth regions.
// An event with a slot changes a predicate. A knot only divides a step.
struct BehaviorLaw {
    struct Boundary {
        ExprId positive, negative;
        int slot = -1;
        bool inclusive = false;
    };
    PhysicsGraph graph;
    vector<Boundary> boundaries;
    ExprId root;
    int branch;

    void operator()(PhysicsBuilder&) const;
    double sample(const PhysicsDeviceData&, const Vec&, const Vec* increment,
                double t, Vec& scratch, Vec& distances) const;
};

class BehaviorEvents {
    struct Monitor {
        PhysicsDeviceData* data;
        const BehaviorLaw* law;
        Vec start, mid, end;
    };
    vector<Monitor> monitors;
    Vec scratch;
public:
    // A discontinuous predicate needs per-trajectory state, never shared
    // across parameter cases, parallel instances or rejected steps.
    static bool latched(const Circuit&);
    void start(const Circuit&, const Vec&);
    bool empty() const { return monitors.empty(); }
    double boundary(const Vec& x, const Vec& first, const Vec& last,
                    bool absolute, double t, double end, bool accepted);
    bool depart();
};

} // namespace mirch
