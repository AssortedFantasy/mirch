#pragma once

#include "behavior_events.hpp"
#include "circuit.hpp"
#include "linear.hpp"

namespace mirch {

// A continuous source can have a discontinuous slope. In a passive RLC
// network only two quantities can jump: potentials of entire islands fed
// through inductors, and currents in ideal voltage sources driving C loops.
// Reuse the two boundary problems for instantaneous algebraic outputs
// when C, L or a source derivative varies. Static networks keep their cached factors.
class SlopeCorners {
public:
    enum class Use { Transient, Adjoint, Shooting, StageCharge };
private:
    friend class CapacitorCurrents;
    struct Drive {
        const Device* d;
        int plus, minus;
        double next = 0, slope = 0;
        double change(double t);
    };
    struct Boundary {
        Entries matrix;
        Vec rhs;
        vector<Drive> inputs, moving;
        struct VoltageLaw {
            const Device* d;
            int row;
            vector<int> columns;
            BehaviorSlope slope;
        };
        vector<VoltageLaw> laws;
        // A zero-resistance junction exposes a terminal current and an
        // internal charge equation in addition to its two external pins.
        struct Junction { int row, branch, plus, minus; bool prescribed; };
        vector<Junction> junctions;
        Vec capacitance;
        size_t voltage_entries = 0; // fixed tree stamp preceding the bias-dependent charge Jacobian
        void load_charge(const System& sys);
        void remove_displacement(const Vec& f);
        vector<std::pair<int,int>> balance;
        struct Coil { const Device* d; int a, b; };
        vector<Coil> coils;
        vector<std::pair<int,int>> outputs;
        Linear linear;
        bool factored = false, sinusoidal = false, affine = false;
        void input(const Device& d, int p, int n) {
            if (d.source.wave == Wave::DC) return;
            inputs.push_back({&d,p,n});
            sinusoidal |= d.source.wave == Wave::Sin;
        }
        bool projects() const {
            return voltage_entries || affine || sinusoidal || !moving.empty() || !junctions.empty() || !laws.empty();
        }
        bool current_network(const Circuit&, vector<int>* mapping, bool junction, bool external = false);
        void solve_slopes(double t, const Vec& x, Stats&, bool jump = false);
        bool solve(double t, Vec& x, Stats&, const Vec* f = nullptr);
        bool update(const Circuit&, double t, bool given, Vec& x, Stats&);
        void project(double t, Vec& x, const Vec& f, Stats&, bool homogeneous = false);
    };
    Boundary capacitive, inductive;
    struct CurrentBalance {
        vector<std::pair<int,int>> members;
        Entries coils;
        struct Ramp { const Drive* drive; int plus, minus; };
        vector<Ramp> ramps;
        void prepare(const Circuit&, const vector<int>& root, const vector<Drive>&);
    } currents;
    struct Cutset;
    std::unique_ptr<Cutset> cutset;
    vector<const Device*> check_shift;
    const Circuit& circuit;
    void passive(const Circuit&, vector<int>* mapping, bool stage_adjoint);
    bool given, complete = false, coupled = false;
    struct AffineAdjoint {
        vector<int> root;
        Linear transpose;
        bool factored = false;
    };
    std::unique_ptr<AffineAdjoint> adjoint;
    void terminal_projection(const Circuit&);
    bool affine(const Circuit&, vector<int>* mapping, Use);
    bool controlled(const Circuit&, vector<int>* mapping);
    bool voltage_jumps(const Circuit&);
    SlopeCorners(const Circuit&, vector<int>* mapping, Use = Use::Transient);
public:
    explicit SlopeCorners(const Circuit& c, Use use = Use::Transient)
        : SlopeCorners(c,nullptr,use) {}
    ~SlopeCorners();
    static bool prescribed_terminals(const Circuit&);
    bool update(double t, Vec&, Stats&);
    bool fixes_current() const { return !currents.ramps.empty(); }
    void current_constraints(Vec& rhs, const Vec* dx, double dt) const;
    bool supported() const { return complete && check_shift.empty(); }
    bool conditional() const { return complete && !check_shift.empty(); }
    bool projects() const { return capacitive.projects() || inductive.projects(); }
    const Vec* prescribed_rate() const { return capacitive.voltage_entries ? &capacitive.rhs : nullptr; }
    bool projects_controls() const { return coupled && capacitive.projects(); }
    bool projects_voltage() const { return inductive.projects() || projects_controls(); }
    // In stage-adjoint mode a fixed C,V loop can project only independent
    // source currents. None enter a device law or carry stored charge.
    bool isolated_currents() const {
        return complete && !coupled && !prescribed_rate() && inductive.outputs.empty() &&
               !capacitive.outputs.empty() && capacitive.moving.empty() &&
               capacitive.junctions.empty() && capacitive.laws.empty();
    }
    bool replayable() const { return coupled || isolated_currents(); }
    const auto& projected_outputs() const { return capacitive.outputs; }
    void project_tangents(const System&, vector<Vec>&, Stats&);
    bool restart_outputs(Vec&, Stats&);
    bool can_pull_back_outputs() const;
    bool output_pullback(int positive, int negative, double weight, const System&, double t,
                         Vec& adj, Vec& lambda, Vec& slope, Vec& differentiated, Stats&);
    void project_voltage_error(double t, const Vec& x, const System&, Vec& dx, Vec& df, Stats&);
    void project(double t, Vec& x, const System&, Stats&, const Vec* stage_f = nullptr);
};

// Recover instantaneous capacitor currents from the same derivative
// equations as the algebraic corner projection. Allocate only on demand.
class CapacitorCurrents {
    vector<int> node;
    SlopeCorners slopes;
    System system;
    std::unique_ptr<struct DCBalance> balance;
    Stats* stats;
public:
    // Populated only when the integrator retains contact voltage tails.
    Vec contact_tail;
    void rc_trial(double t, const Vec& x, const Vec& f);
    CapacitorCurrents(const Circuit&, Stats*);
    ~CapacitorCurrents();
    void sample(const Circuit&, const Vec&, double begin, double t, bool jump);
    double current(const Device&, const Vec&) const;
};

void check_open_motion(const Circuit&);
} // namespace mirch
