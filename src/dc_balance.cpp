#include "dc_balance.hpp"
#include "nodal_linear.hpp"
#include "physics_models.hpp"
#include <algorithm>
#include <cmath>

namespace mirch {

std::unique_ptr<DCBalance> DCBalance::node_sums(int nodes) {
    auto sum = std::make_unique<DCBalance>();
    sum->low.resize(nodes);
    return sum;
}

std::unique_ptr<DCBalance> DCBalance::currents(const Circuit& c) {
    int independent = 0;
    bool controlled = false;
    for (const auto& d : c.devices) {
        if (d.pin[0] == d.pin[1]) continue;
        if (d.kind == Kind::I) ++independent;
        if (d.kind == Kind::G && d.value && d.pin[2] != d.pin[3]) controlled = true;
    }
    if (!independent && !controlled) return {};
    auto sum = node_sums(c.nodes);
    sum->refine_linear = controlled;
    sum->multiple_drives = independent>1;
    return sum;
}

std::unique_ptr<DCBalance> DCBalance::make(const Circuit& c, bool contrast, bool current_drive) {
    // A weak return can hide in the diagonal of a much stronger wire.
    // Even a single current drive can be lost between opposing loads.
    if (!contrast && !current_drive) return {};
    // Cuts require every device to contribute its terminal currents.
    // Preserve a small independent drive even on a mixed-model row.
    if (!contrast) return node_sums(c.nodes);
    for (const auto& d : c.devices) {
        switch (d.kind) {
        case Kind::R: case Kind::C: case Kind::L: case Kind::K:
        case Kind::V: case Kind::I: case Kind::E: case Kind::G:
        case Kind::D: case Kind::F: case Kind::H: break;
        case Kind::NMOS: case Kind::PMOS:
            if (!d.physics && (d.model.level == 1 || d.model.level == 54 || d.model.uses_osdi())) break;
            return current_drive ? node_sums(c.nodes) : nullptr;
        case Kind::Physics:
            if (d.physics && d.physics->behavior) break;
            [[fallthrough]];
        default: return current_drive ? node_sums(c.nodes) : nullptr;
        }
    }
    auto dc = std::make_unique<DCBalance>();
    // Stop at ideal rails and direct low impedance returns. The first
    // Jacobian screens groups against the actual conductance of the load.
    dc->group = contact_groups(c,false,ContactMode::DCCut);
    if (dc->group.empty() && !current_drive) return {};
    dc->low.resize(c.nodes);
    dc->screen = !dc->group.empty();
    return dc;
}

// The winding network was screened across all switch states. The
// instantaneous Jacobian alone can miss cancellation on commutation.
std::unique_ptr<DCBalance> DCBalance::held_windings(const Circuit& c) {
    auto dc = node_sums(c.nodes);
    dc->group = contact_groups(c,false,ContactMode::AC);
    dc->set_roots();
    return dc;
}

void DCBalance::set_roots() {
    vector<bool> used(group.size());
    for (size_t i=0; i<group.size(); ++i) {
        int k = group[i];
        if (k != int(i) && !used[k]) {
            roots.push_back(k);
            used[k] = true;
        }
    }
    if (!roots.empty()) factor = std::make_unique<Linear>();
}

void DCBalance::begin() {
    reset_nodes();
    external.assign(group.size(),0);
    tail.assign(group.size(),0);
    magnitude.assign(group.size(),0);
}

void DCBalance::finish(System& s) {
    finish_nodes(s.f);
    if (screen) {
        select_weak_contacts(group,s,0);
        screen = false;
        set_roots();
    }
    for (int k : roots) external[k] += tail[k];
}

// x_i = y_root + y_i, except x_root = y_root. At each root replace its
// KCL row by the sum of the group's KCL rows. Assemble T' J T directly
// from terminal stamps. In the RHS the same operation was done on flows,
// before any large internal current was added to a small external one.
void DCBalance::solve(const System& s, Vec& dx, Vec& rest, Stats& stats,
                      NodalLinear& linear, const Vec& x) const {
    const vector<bool>* replaced = nullptr;
    const auto& df = linear.cut_equations(s,dx,x,group,replaced).df;
    auto sum = [&](int k) { return !replaced || !(*replaced)[k]; };
    Entries matrix;
    matrix.reserve(2*df.size());
    auto root = [&](int i) { return i < int(group.size()) ? group[i] : i; };
    for (auto [i,j,v] : df) {
        auto row = [&](int r) {
            matrix.push_back({r,j,v});
            if (root(j) != j) matrix.push_back({r,root(j),v});
        };
        row(i);
        if (root(i) != i && sum(root(i))) row(root(i));
    }
    for (int k : roots) if (sum(k)) dx[k] = -external[k];
    factor->solve(matrix,dx,stats);
    rest.assign(group.size(),0);
    for (size_t i=0; i<group.size(); ++i) if (group[i] != int(i)) {
        double a = dx[group[i]], b = dx[i];
        dx[i] = a+b;
        rest[i] = std::abs(a) >= std::abs(b) ? (a-dx[i])+b : (b-dx[i])+a;
    }
}

} // namespace mirch
