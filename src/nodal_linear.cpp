#include "nodal_linear.hpp"
#include "stamp.hpp"
#include "diagnose.hpp"
#include "physics_models.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>

namespace mirch {

// Join ungrounded series contacts and ideal voltage constraints. Their
// internal currents depend only on differences, as do their branch rows.
// Keep private temperature nodes and all branch currents independent.
vector<int> contact_groups(const Circuit& c, bool floating_only, ContactMode mode) {
    bool separated = mode != ContactMode::Bias;
    vector<int> parent(c.nodes+1);
    std::iota(parent.begin(),parent.end(),0);
    // In AC a fixed reference may terminate even a very weak return
    // (e.g. a 100 GOhm bias resistor). Cutting the group there exposes
    // the common voltage of the sensor without moving the reference.
    Vec ground_path, contact;
    if (mode == ContactMode::DCCut) contact.assign(c.nodes,infinity);
    if (separated) {
        ground_path.assign(c.nodes,infinity);
        for (const auto& d : c.devices) if (d.kind == Kind::V || d.kind == Kind::R) {
            int a = d.pin[0], b = d.pin[1];
            if (a < 0) std::swap(a,b);
            if (!contact.empty() && a >= 0 && b >= 0 && d.kind == Kind::R && a != b) {
                contact[a] = std::min(contact[a], d.value);
                contact[b] = std::min(contact[b], d.value);
            }
            if (a >= 0 && b < 0)
                ground_path[a] = std::min(ground_path[a], d.kind == Kind::V ? 0. : d.value);
        }
    }
    auto find = [&](int i) {
        while (parent[i] != i) {
            parent[i] = parent[parent[i]];
            i = parent[i];
        }
        return i;
    };
    for (const auto& d : c.devices) {
        switch (d.kind) {
        case Kind::E: {
            if (!separated) return {};
            if (mode == ContactMode::DCCut || std::abs(d.value) != 1) break;
            // An ideal follower referenced to the same node at both
            // ports enforces equal voltages, but carries its own current.
            // Only suggest a common coordinate. Retain every branch row.
            auto [p,n,cp,cn] = d.pin;
            if (d.value < 0) std::swap(cp,cn);
            if (p == cp) {
                std::swap(p,n);
                std::swap(cp,cn);
            }
            if (n == cn && p >= 0 && cp >= 0) parent[find(p)] = find(cp);
            break;
        }
        case Kind::C:
            if (mode != ContactMode::ACWithCapacitors || !d.value) break;
            [[fallthrough]];
        case Kind::V: case Kind::R: case Kind::L: {
            int a = d.pin[0], b = d.pin[1];
            if (separated) {
                if (a < 0 || b < 0) break;
                double path = std::min(ground_path[a],ground_path[b]);
                // A leakage bridge between two biased islands can be
                // stronger than either ground return, yet far weaker
                // than both islands' internal conductances. Keep their
                // common voltages independent in the cut equations.
                if (!contact.empty() && d.kind == Kind::R &&
                    d.value * std::sqrt(std::numeric_limits<double>::epsilon()) >
                    std::min(contact[a],contact[b])) break;
                if (path == 0 || (d.kind == Kind::R && d.value >= path)) break;
            }
            if (floating_only || (a >= 0 && b >= 0))
                parent[find(b < 0 ? c.nodes : b)] = find(a < 0 ? c.nodes : a);
            break;
        }
        case Kind::I: case Kind::D: case Kind::K:
            break;
        case Kind::Physics:
            if (separated) break;
            if (thermal_sink_pin(d) < 0) return {};
            break;
        default: if (!separated) return {};
        }
    }
    int ground = find(c.nodes);
    for (int i=0; i<c.nodes; ++i) parent[i] = find(i);
    bool changed = false;
    for (int i=0; i<c.nodes; ++i) {
        if (parent[i] == ground) parent[i] = i;
        changed |= parent[i] != i;
    }
    if (!changed) return {};
    parent.pop_back();
    return parent;
}

// For each contact group test its common voltage against the original
// electrical rows. A small ||A*1|| compared with || |A|*1 || predicts
// cancellation even when elimination rounds a zero pivot up. Switch
// bases when the subtraction threatens half the significand. This only
// selects coordinates, it never changes the solve's error allowance.
void select_weak_contacts(vector<int>& root, const System& s, double alpha) {
    const int n = int(root.size());
    Vec row(n), scale(n), anchor(n), total(n);
    auto add = [&](Entry e, double weight) {
        if (e.row >= n || e.col >= n || root[e.row] != root[e.col]) return;
        row[e.row] += weight * e.value;
        scale[e.row] += std::abs(weight * e.value);
    };
    for (auto e : s.df) add(e,1);
    if (alpha) for (auto e : s.dq) add(e,alpha);
    for (int i=0; i<n; ++i) {
        anchor[root[i]] += std::abs(row[i]);
        total[root[i]] += scale[i];
    }
    bool change = false;
    const double threshold = std::sqrt(std::numeric_limits<double>::epsilon());
    for (int i=0; i<n; ++i) {
        if (anchor[root[i]] > threshold * total[root[i]]) root[i] = i;
        change |= root[i] != i;
    }
    if (!change) root.clear();
}

// Check the actual solution in the original coordinates as well as the
// solver's check of the transformed equations. Preserve the original RHS
// on every failed solve, including a failed repeated solve.
void NodalLinear::restore(Vec& solution, const Vec& rhs, Stats& stats) const {
    for (size_t i=0; i<root.size(); ++i)
        if (root[i] != int(i)) solution[i] += solution[root[i]];
    size_t k = 0;
    for (int i=0; i<int(rhs.size()); ++i) {
        long double residual = rhs[i], scale = std::abs(residual);
        while (k<original.size() && original[k].row==i) {
            int col = original[k].col;
            long double coefficient = 0;
            do {
                coefficient += original[k++].value;
            } while (k<original.size() && original[k].row==i && original[k].col==col);
            long double term = coefficient*solution[col];
            residual -= term;
            scale += std::abs(term);
        }
        if (!std::isfinite(scale) || std::abs(residual) > 1e-10L*scale)
            throw LinearFailure("E_BACKWARD", "Unresolved original balance after changing voltage coordinates", i);
        if (scale) stats.worst_backward_error = std::max(stats.worst_backward_error,
                                                         double(std::abs(residual)/scale));
    }
}

void NodalLinear::solve(const Circuit& c, const System& s, double alpha, Vec& rhs,
                        Stats& stats, const Vec& state, double time) {
    // A direct CSC slot can have already lost a weak current. Recover
    // the triplets from the same devices at this linearization state.
    System raw;
    if (!root.empty() && s.csc) stamp(c,state,time,raw);
    if (screen) {
        screen = false;
        select_weak_contacts(root,s.csc ? raw : s,alpha);
    }
    if (root.empty()) {
        try {
            if (alpha == 0 && !s.csc) factor.solve(s.df,rhs,stats);
            else factor.solve(s,alpha,rhs,stats);
            return;
        } catch (const LinearFailure& e) {
            if (e.code != "E_SINGULAR") throw;
            root = contact_groups(c,false);
            if (root.empty()) throw;
            if (s.csc) stamp(c,state,time,raw);
        }
    }

    // x_i = y_i + y_root for each non-root node. In A*T the root
    // column is the sum of the original columns. Form it from individual
    // stamps, before rounding can erase a weak shunt in g_wire + g_leak.
    const System& unassembled = s.csc ? raw : s;
    original.clear();
    Entries transformed;
    auto add = [&](Entry e) {
        original.push_back(e);
        transformed.push_back(e);
        if (e.col < int(root.size()) && root[e.col] != e.col)
            transformed.push_back({e.row,root[e.col],e.value});
    };
    for (auto e : unassembled.df) add(e);
    if (alpha) for (auto e : unassembled.dq) add({e.row,e.col,alpha*e.value});
    std::stable_sort(original.begin(),original.end(),[](Entry a, Entry b) {
        return a.row < b.row || (a.row == b.row && a.col < b.col);
    });
    Vec solution = rhs;
    factor.solve(transformed,solution,stats);
    restore(solution,rhs,stats);
    rhs.swap(solution);
}

void NodalLinear::resolve(Vec& rhs, Stats& stats) {
    if (root.empty()) return factor.resolve(rhs,stats);
    Vec solution = rhs;
    factor.resolve(solution,stats);
    restore(solution,rhs,stats);
    rhs.swap(solution);
}

} // namespace mirch
