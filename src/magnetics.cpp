#include "magnetics.hpp"
#include "physics_models.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <numeric>
#include <set>

namespace mirch {
namespace {
using Real = long double;

// Carry normalized terminal incidences through the same elimination as
// K. Each null row then expresses a voltage constraint. If the constraints
// lose rank after contracting ideal voltage sources, a zero-flux current
// can circulate through the windings and sources without affecting KCL.
struct Constraint {
    std::map<int,Real> terms;
    Real scale = 0;

    void subtract(Real factor, const Constraint& from) {
        if (!factor) return;
        for (auto [node,value] : from.terms) terms[node] -= factor*value;
        scale += std::abs(factor)*from.scale;
    }

    bool independent(std::map<int,Constraint>& basis) {
        // Each saved equation omits all earlier pivots. Eliminate
        // previously constrained terminals before choosing a new one.
        for (;;) {
            auto it = std::find_if(terms.begin(),terms.end(),
                [&](auto e) {return basis.contains(e.first);});
            if (it == terms.end()) break;
            auto [node,value] = *it;
            const auto& row = basis.at(node);
            subtract(value/row.terms.at(node),row);
            terms.erase(node);
        }
        auto best = std::max_element(terms.begin(),terms.end(),
            [](auto a,auto b) {return std::abs(a.second) < std::abs(b.second);});
        if (best == terms.end() || std::abs(best->second) <=
            32*std::numeric_limits<Real>::epsilon()*scale) return false;
        basis.emplace(best->first,std::move(*this));
        return true;
    }
};

struct Row {
    Constraint voltage;
    Real diagonal = 1, volts = 0, tolerance = 0;
    std::map<int,Real> other;
    const Device* pair = nullptr;
    auto key(int i) const { return std::tuple{-diagonal,other.size(),i}; }
};

[[noreturn]] void invalid(const Device& pair, const string& why) {
    throw Error("E_COUPLING",pair.origin + " " + pair.name + " " + why);
}

// The magnetic energy is i' D K D i / 2, with D = diag(sqrt(L)).
// Test K directly. This ignores turns-ratio scaling and includes every
// unlisted pair as zero. A PSD Schur complement has nonnegative diagonal
// and |Kij| <= sqrt(Kii Kjj), including after its last positive pivot.
// Work on the sparse graph, so independent transformers never share fill.
bool factor(const Circuit& c, bool solving, const Vec* initial) {
    std::map<int,Row> rows;
    for (const auto& d : c.devices) if (d.kind == Kind::K) {
        auto [i,j] = d.windings;
        if (i == j) invalid(d,"requires two distinct windings.");
        if (!(std::abs(d.value) <= 1)) invalid(d,"requires a signed coefficient in [-1, 1].");
        if (!rows[i].other.emplace(j,d.value).second)
            invalid(d,"duplicates the coupling between " + c.devices[i].name + " and " + c.devices[j].name + ".");
        rows[j].other[i] = d.value;
        rows[i].pair = rows[j].pair = &d;
        mutual_inductance(c,d);
    }

    if (rows.empty()) return true;
    bool full_rank = true;
    vector<int> parent;
    auto root = [&](int i) {
        while (i != parent[i]) i = parent[i] = parent[parent[i]];
        return i;
    };
    std::map<int,Constraint> basis;
    if (solving) {
        parent.resize(c.nodes+1);
        std::iota(parent.begin(),parent.end(),0);
        // A circulating current through a sensed branch changes other
        // equations. Only contract paths whose current is unobserved.
        std::set<int> sensed;
        for (const auto& d : c.devices) {
            if (d.control >= 0 && d.value) sensed.insert(d.control);
            if (d.physics) for (auto [port,branch] : d.physics->current_inputs) sensed.insert(branch);
        }
        for (const auto& d : c.devices) {
            bool voltage_law = d.physics && d.physics->behavior && d.branch >= 0;
            if (d.kind != Kind::V && d.kind != Kind::E && d.kind != Kind::H && !voltage_law) continue;
            if (sensed.contains(d.branch)) continue;
            int p = root(d.pin[0]+1), n = root(d.pin[1]+1);
            parent[std::max(p,n)] = std::min(p,n);
        }
    }

    // Eliminate the largest remaining diagonal, preferring sparse rows
    // on ties. For prescribed currents also test v = L i' for consistency.
    std::set<std::tuple<Real,size_t,int>> pivots;
    for (auto& [i,r] : rows) {
        pivots.insert(r.key(i));
        if (!solving) continue;
        const auto& d = c.devices[i];
        Real scale = std::sqrt(Real(d.value));
        int p = root(d.pin[0]+1), n = root(d.pin[1]+1);
        if (p != n) {
            if (p) r.voltage.terms[p] = 1/scale;
            if (n) r.voltage.terms[n] = -1/scale;
            r.voltage.scale = 1/scale;
        }
        if (!initial) continue;
        Real a = get(*initial,d.pin[0]), b = get(*initial,d.pin[1]);
        r.volts = (a-b)/scale;
        r.tolerance = (1e-12L + 1e-10L*(std::abs(a)+std::abs(b)))/scale;
    }
    // A decimal right triangle (0.6, 0.8) can miss rank deficiency
    // by a fraction of a binary64 ulp. Retain resolvable positive pivots.
    constexpr Real roundoff = std::numeric_limits<double>::epsilon();
    auto indefinite = [&](const Row& r, int i) {
        invalid(*r.pair,"cannot realize a positive semidefinite inductance matrix near " +
                c.devices[i].name + ". Check winding polarity and missing pair coefficients.");
    };
    while (!pivots.empty()) {
        int i = std::get<2>(*pivots.begin());
        pivots.erase(pivots.begin());
        auto& r = rows.at(i);
        if (r.diagonal <= roundoff/2) {
            full_rank = false;
            if (std::any_of(r.other.begin(),r.other.end(),
                    [](auto e) { return std::abs(e.second) > roundoff; })) indefinite(r,i);
            if (solving && !r.voltage.independent(basis))
                throw Error("E_SINGULAR",r.pair->origin + " " + r.pair->name +
                            " admits a zero-flux current loop near " + c.devices[i].name +
                            ". Check ideal voltage constraints and winding resistance.");
            if (std::abs(r.volts) > r.tolerance)
                throw Error("E_IC",r.pair->origin + " " + r.pair->name +
                            " is rank deficient. Initial voltages violate the winding ratio near " +
                            c.devices[i].name + ". Check initial currents or use init=op.");
            continue;
        }
        for (auto [j,k] : r.other) {
            auto& next = rows.at(j);
            pivots.erase(next.key(j));
            next.other.erase(i);
            Real f = k / r.diagonal;
            next.diagonal -= f*k;
            if (next.diagonal < -roundoff) indefinite(next,j);
            if (solving) next.voltage.subtract(f,r.voltage);
            next.volts -= f*r.volts;
            next.tolerance += std::abs(f)*r.tolerance;
            for (auto [l,m] : r.other)
                if (l != j && f && m) next.other[l] -= k*m / r.diagonal;
            pivots.insert(next.key(j));
        }
        rows.erase(i);
    }
    return full_rank;
}
} // namespace

bool validate_couplings(const Circuit& c) {
    return factor(c,false,nullptr);
}

void check_winding_constraints(const Circuit& c, const Vec* initial) {
    factor(c,true,initial);
}
} // namespace mirch
