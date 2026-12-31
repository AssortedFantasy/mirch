#pragma once

#include "analysis.hpp"
#include "physics_models.hpp"

namespace mirch {

// A change in voltage slope can jump a sensed current, even with
// continuous input and capacitor voltages.
bool sensed_capacitor_loop(const Circuit&);

// Immutable expression and the scalar surfaces defining its smooth regions.
// Ordinary knots split a step. When recovering capacitor current, a
// knot on a voltage law also selects the approaching branch of its slope.
struct BehaviorLaw {
    enum class Surface { Threshold, Bin, Phase, Knot };
    struct Boundary {
        ExprId positive, negative;
        int slot = -1;
        bool inclusive = false;
        Surface surface = Surface::Threshold;
        bool latched(bool knots) const {
            return slot >= 0 && (knots || surface != Surface::Knot);
        }
        // Bin latches keep their transient enable in slot and their
        // floor value in slot+1. Thresholds only need one sign bit.
        int state() const { return surface == Surface::Bin ? slot+1 : slot; }
    };
    // One private MNA coordinate per integral or primitive rate.
    // Coordinates follow all
    // external controls, before the voltage-source branch if present.
    struct State {
        ExprId input, initial;
        bool differentiate;
        bool prescribed = false;
        ExprId scale = kInvalidExpr;
    };
    PhysicsGraph graph;
    vector<Boundary> boundaries;
    ExprId root;
    int branch;
    bool dynamic_condition = false;
    bool unlatched_condition = false; // A raw truth test has no switching surface.

    vector<State> states;
    int first_state = -1;
    bool initializing = false;

    void operator()(PhysicsBuilder&) const;
    bool piecewise_constant() const;
    double sample(const PhysicsDeviceData&, const Vec&, const Vec* increment,
                double t, Vec& scratch, Vec& distances) const;
};

// Known terminal rates are evaluated at each stage, avoiding a
// subtraction of two nearly equal absolute source samples.
struct BehaviorRate {
    int row;
    const Source* source;
    int sign;
    std::function<double(double,bool)> clock;
    double at(double t, bool right = false) const;
    static vector<std::pair<int,int>> voltage_inputs(const Circuit&);
    enum class Mode { Direct, Replay, Adjoint, Switched };
    static vector<BehaviorRate> prepare(const Circuit&, std::unique_ptr<Circuit>&, Mode,
                                        vector<BehaviorRate>* mixed = nullptr);
};

// Partial derivatives of one behavioral voltage law. The time partial
// holds every input fixed. Voltage controls use the same local pin order
// as the device stamp, including repeated nodes on different ports.
struct BehaviorSlope {
    static bool constrained(const Device&, const std::function<bool(int,int)>& fixed);
    PhysicsGraph graph;
    vector<ExprId> partial;
    ExprId clock;
    Vec value;
    explicit BehaviorSlope(const Device&);
    void evaluate(const Device&, const Vec&, double t);
};

class BehaviorEvents {
    struct Monitor {
        PhysicsDeviceData* data;
        const BehaviorLaw* law;
        Vec start, mid, end;
    };
    vector<Monitor> monitors;
    bool project_knots = false;
    struct Bracket {
        const Monitor* monitor = nullptr;
        size_t index = 0;
        double begin = 0., left = 0., trial = 0., right = 0.;
    } bracket;
    Vec scratch;
public:
    // A latched surface needs per-trajectory state, never shared
    // across parameter cases, parallel instances or rejected steps.
    static bool latched(const Circuit&, bool knots);
    void start(const Circuit&, const Vec&, bool knots);
    bool empty() const { return monitors.empty(); }
    // A retry can expand a clipped probe, never past the original span.
    double boundary(const Vec& x, const Vec& first, const Vec& last,
                    bool absolute, double t, double end, bool accepted);
    // The trial can land exactly on a continuous corner without a
    // crossing retry. Ignore a control that stays on the threshold.
    bool reaches_knot() const {
        for (const auto& m : monitors)
            for (size_t j=0; j<m.end.size(); ++j)
                if (m.start[j]!=0 && m.end[j]==0 &&
                    m.law->boundaries[j].surface==BehaviorLaw::Surface::Knot) return true;
        return false;
    }
    bool depart(bool& knot);
};

} // namespace mirch
