#include "dc_balance.hpp"
#include "nodal_linear.hpp"
#include <algorithm>
#include <cmath>

namespace mirch {

std::unique_ptr<DCBalance> DCBalance::node_sums(int nodes) {
    auto sum = std::make_unique<DCBalance>();
    sum->low.resize(nodes);
    return sum;
}

std::unique_ptr<DCBalance> DCBalance::currents(const Circuit& c) {
    bool independent = false, controlled = false;
    for (const auto& d : c.devices) {
        if (d.pin[0] == d.pin[1]) continue;
        if (d.kind == Kind::I) independent = true;
        if (d.kind == Kind::G && d.value && d.pin[2] != d.pin[3]) controlled = true;
    }
    if (!independent && !controlled) return {};
    auto sum = node_sums(c.nodes);
    sum->refine_linear = controlled;
    return sum;
}

std::unique_ptr<DCBalance> DCBalance::make(const Circuit& c, double rmin, double rmax, bool current_drive) {
    // A weak return can hide in the diagonal of a much stronger wire.
    // Even a single current drive can be lost between opposing loads.
    bool contrast = rmin < std::sqrt(std::numeric_limits<double>::epsilon()) * rmax;
    if (!contrast && !current_drive) return {};
    // Only cuts require the entire circuit to use two-terminal flows.
    // Preserve a small independent drive even on a mixed-model row.
    if (!contrast) return node_sums(c.nodes);
    for (const auto& d : c.devices) {
        switch (d.kind) {
        case Kind::R: case Kind::C: case Kind::L: case Kind::K:
        case Kind::V: case Kind::I: case Kind::E: case Kind::G:
        case Kind::D: case Kind::F: case Kind::H: break;
        case Kind::NMOS: case Kind::PMOS:
            if (d.model.level == 1 && !d.physics) break;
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
    for (int k : roots) external[k] += tail[k];
}

// x_i = y_root + y_i, except x_root = y_root. At each root replace its
// KCL row by the sum of the group's KCL rows. Assemble T' J T directly
// from terminal stamps. In the RHS the same operation was done on flows,
// before any large internal current was added to a small external one.
void DCBalance::solve(const Entries& df, Vec& dx, Vec& rest, Stats& stats) const {
    Entries matrix;
    matrix.reserve(2*df.size());
    auto root = [&](int i) { return i < int(group.size()) ? group[i] : i; };
    for (auto [i,j,v] : df) {
        auto row = [&](int r) {
            matrix.push_back({r,j,v});
            if (root(j) != j) matrix.push_back({r,root(j),v});
        };
        row(i);
        if (root(i) != i) row(root(i));
    }
    for (int k : roots) dx[k] = -external[k];
    factor->solve(matrix,dx,stats);
    rest.assign(group.size(),0);
    for (size_t i=0; i<group.size(); ++i) if (group[i] != int(i)) {
        double a = dx[group[i]], b = dx[i];
        dx[i] = a+b;
        rest[i] = std::abs(a) >= std::abs(b) ? (a-dx[i])+b : (b-dx[i])+a;
    }
}

} // namespace mirch
