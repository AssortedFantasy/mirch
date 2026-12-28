#pragma once

#include "circuit.hpp"
#include "linear.hpp"

namespace mirch {

// Representative per electrical node, or empty for ineligible circuits.
// By default keep groups with an R, V or L path to ground unchanged.
// AC can group contacts in a mixed network and recheck every raw stamp.
enum class ContactMode { Bias, AC, ACWithCapacitors, DCCut };
vector<int> contact_groups(const Circuit&, bool floating_only = true, ContactMode = ContactMode::Bias);

void select_weak_contacts(vector<int>&, const System&, double alpha);

// Recover weak electrical returns in differential coordinates.
// resolve() must use the same coordinates as the saved factor.
class NodalLinear {
    Linear factor;
    vector<int> root;
    bool gauge = false;
    struct Transform;
    std::unique_ptr<Transform> transform;
    bool screen = false;
    bool ready = false;
public:
    NodalLinear();
    ~NodalLinear();
    void prepare(const Circuit&);
    bool needs_stamps() const { return !root.empty(); }
    void solve(const Circuit&, const System&, double alpha, Vec& rhs,
               Stats&, const Vec& state, double time);
    void resolve(Vec& rhs, Stats&);
};

} // namespace mirch
