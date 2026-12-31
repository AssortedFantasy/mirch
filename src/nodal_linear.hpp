#pragma once

#include "circuit.hpp"
#include "linear.hpp"

namespace mirch {

// Representative per electrical node, or empty for ineligible circuits.
// By default keep groups with an R, V or L path to ground unchanged.
// AC can group contacts in a mixed network and recheck every raw stamp.
enum class ContactMode { Bias, AC, ACWithCapacitors, DCCut, Flying, Winding };
vector<int> contact_groups(const Circuit&, bool floating_only = true, ContactMode = ContactMode::Bias);

void select_weak_contacts(vector<int>&, const System&, double alpha);

// Recover weak electrical returns in differential coordinates.
// resolve() must use the same coordinates as the saved factor.
class NodalLinear {
    Linear factor;
    vector<int> root;
    bool gauge = false;
    struct DiodeCuts;
    std::unique_ptr<DiodeCuts> cuts;
    struct Transform;
    std::unique_ptr<Transform> transform;
    struct Plate { int node, group; double alpha; };
    vector<Plate> flying;
    bool sum_flying = false, linear_stages = false;
    double lower = 0, upper = infinity;
    void select_floating(int nodes, double alpha);
    bool screen = false;
    bool ready = false;
public:
    NodalLinear();
    ~NodalLinear();
    // The linear SDIRK shortcut reuses the endpoint's static drive.
    // Newton and defect corrections always supply a fresh right hand side.
    void prepare_floating(const Circuit&, bool linear_sdirk = false);
    bool has_plates() const { return !flying.empty(); }
    void balance_floating(Vec& history) const;
    void prepare(const Circuit&, bool diode_cuts = false);
    bool needs_stamps() const { return cuts || !root.empty(); }
    void solve(const Circuit&, const System&, double alpha, Vec& rhs,
               Stats&, const Vec& state, double time, bool tangent = false);
    // Share the same cut equations with the DC rail coordinate transform.
    const System& cut_equations(const System&, Vec&, const Vec&, const vector<int>&,
                                const vector<bool>*& replaced);
    void resolve(Vec& rhs, Stats&, const Vec* iterate = nullptr);
};

} // namespace mirch
