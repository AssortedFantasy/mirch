#include "ac_null.hpp"
#include "dc.hpp"
#include "stamp.hpp"
#include "switches.hpp"
#include "wide_float.hpp"
#ifdef MIRCH_BSIM4
#include "../models/bsim4/bsim4.h"
#include <map>
#include <string_view>
#endif

#include <algorithm>
#include <array>
#include <cmath>
#include <numeric>

namespace mirch {
namespace {

Result quantity(const string& unit, double value) {
    if (!std::isfinite(value)) return {unit,0,"out_of_range"};
    return {unit,value};
}

Result resistance(double slope, bool conductance) {
    // Source current points *out* of the network and into the source.
    if (conductance && slope == 0) return {"Ohm",0,"zero_conductance"};
    return quantity("Ohm",conductance ? -1/slope : -slope);
}

// At a bridge null, rounding the four conductances before solving can
// turn a tiny imbalance into zero or even reverse its sign. Recompute a
// small passive transfer as a ratio of sums of products of resistances.
// Reduce all four port conventions to a unit voltage test.
double passive_gain(const Circuit& c, const Device& source, const Query& output,
                    double gain, const Result& rin, const Result& rout) {
    if (c.nodes > AcNull::max_nodes || !c.cascades.empty()) return gain;
    const bool voltage = source.kind == Kind::V;
    // V/I uses the voltage developed across the input. For I/V, lift
    // the ammeter and divide its open-circuit voltage by its resistance.
    // I/I follows by interchanging drive and sense (reciprocity).
    double scale = voltage ? 1 : -1;
    if (voltage && output.current) {
        if (!(rout.value > 0)) return gain;
        scale = 1/rout.value;
    } else if (!voltage && !output.current) scale = -rin.value;
    if (!std::isfinite(scale) || !scale ||
        std::abs(gain) > AcNull::relative_limit*std::abs(scale)) return gain;
    int p = source.pin[0], n = source.pin[1], a = output.index, b = output.negative;
    std::array<int,AcNull::max_nodes+1> label;
    std::iota(label.begin(),label.end(),-1);
    auto net = [&](int i) { return label[i+1]; };
    // The passive network is invariant to a shift of the ground. Short
    // other independent voltage sources, open other current sources.
    for (const auto& d : c.devices) {
        if (&d == &source) {
            if (output.current && d.branch == output.index) return gain;
        } else if (d.kind == Kind::V || d.kind == Kind::L) {
            if (output.current && d.branch == output.index) {
                a = d.pin[0];
                b = d.pin[1];
                if (!voltage) { std::swap(a,p); std::swap(b,n); }
            } else {
                int from = net(d.pin[0]), to = net(d.pin[1]);
                for (int& id : label) if (id == from) id = to;
            }
        } else if (d.kind != Kind::R && d.kind != Kind::C && d.kind != Kind::I) return gain;
    }
    if (a >= c.nodes || net(p) == net(n)) return gain;
    Circuit test;
    test.opt.analysis = Analysis::TF;
    std::array<int,AcNull::max_nodes+1> remap;
    remap.fill(-2);
    remap[net(n)+1] = -1;
    auto pin = [&](int i) {
        int& k = remap[net(i)+1];
        if (k == -2) k = test.nodes++;
        return k;
    };
    test.devices.reserve(std::min(c.devices.size(),size_t(AcNull::max_dc_edges+1)));
    auto& drive = test.devices.emplace_back();
    drive.kind = Kind::V;
    drive.pin[0] = pin(p);
    drive.source.ac = 1;
    for (const auto& d : c.devices) if (d.kind == Kind::R) {
        if (net(d.pin[0]) == net(d.pin[1])) continue;
        if (test.devices.size() > AcNull::max_dc_edges) return gain; // unit drive plus R
        auto& r = test.devices.emplace_back();
        r.kind = Kind::R;
        r.pin[0] = pin(d.pin[0]);
        r.pin[1] = pin(d.pin[1]);
        r.value = d.value;
    }
    int hi = pin(a), lo = pin(b);
    if (hi == lo) return 0;
    double base = gain/scale;
    double ratio = AcNull(test).voltage(hi,lo,base).real();
    return ratio == base ? gain : ratio*scale;
}

struct Balance {
    int anchor = -1;
    vector<bool> inside;
};

bool nearby(double v, double ref) {
    return std::abs(v-ref) <= 16*std::numeric_limits<double>::epsilon()*std::abs(ref);
}

// The load of a balanced bridge can contain many resistors. Even after
// refinement, a one-bit voltage difference inside this idle mesh can
// fail its local current balance. A common voltage satisfies every row
// if all nonempty external rows are proportional. Test the *resistances*
// exactly before proposing that voltage to the ordinary KCL check.
Balance balance(const Circuit& c, int a, int b, int seed, const Vec& x) {
    if (seed < 0 || seed >= c.nodes || !c.cascades.empty()) return {};
    // Voltage proximity only selects candidates. It cannot prove balance.
    vector<bool> inside(c.nodes);
    for (int i=0; i<c.nodes; ++i)
        inside[i] = i != a && i != b && nearby(x[i],x[seed]);
    for (const auto& d : c.devices) {
        if (d.kind == Kind::V || d.kind == Kind::L) {
            if (d.pin[0] >= 0) inside[d.pin[0]] = false;
            if (d.pin[1] >= 0) inside[d.pin[1]] = false;
        } else if (d.kind != Kind::R && d.kind != Kind::I && d.kind != Kind::C) return {};
    }
    if (!inside[seed]) return {};
    vector<vector<std::pair<int,double>>> contacts(c.nodes);
    auto member = [&](int i) { return i >= 0 && inside[i]; };
    for (const auto& d : c.devices) if (d.kind == Kind::R) {
        int i = d.pin[0], j = d.pin[1];
        if (member(i) == member(j)) continue;
        if (member(j)) std::swap(i,j);
        contacts[i].emplace_back(j,d.value);
    }
    int anchor = -1, boundaries = 0;
    for (int i=0; i<c.nodes; ++i) if (!contacts[i].empty()) {
        ++boundaries;
        auto& row = contacts[i];
        if (row.size() < 2) return {};
        std::sort(row.begin(),row.end());
        if (anchor < 0) { anchor = i; continue; }
        const auto& ref = contacts[anchor];
        if (ref.size() != row.size()) return {};
        for (size_t k=0; k<row.size(); ++k) {
            if (row[k].first != ref[k].first) return {};
            detail::Expansion diff;
            if (!diff.product(row[k].second,ref[0].second) ||
                !diff.product(-ref[k].second,row[0].second) || diff.value() != 0)
                return {};
        }
    }
    if (boundaries < 2) return {};
    return {anchor,std::move(inside)};
}

#ifdef MIRCH_BSIM4
// With rgatemod=3 the private midpoint diagonal is a rounded sum
// of two series conductances. One lost bit looks like a DC gate leak.
// Restore the two separate terms only for a pure series row whose
// original diagonal is exactly that rounded sum.
void split_midgate(const Circuit& c, Entries& matrix) {
    struct Row { int diagonal = -1, count = 0; double g[2]{}; };
    std::map<int,Row> rows;
    for (const auto& d : c.devices) if (d.bsim_count && !d.bsim_gate_current && d.pin[1] >= 0)
        for (int j=0; j<d.bsim_count; ++j)
            if (std::string_view(mirch_bsim4_suffix(d.bsim.get(),j+4)) == "midgate")
                rows.try_emplace(d.bsim_start+j);
    if (rows.empty()) return;
    for (size_t i=0; i<matrix.size(); ++i) {
        auto [r,j,v] = matrix[i];
        auto it = rows.find(r);
        if (it == rows.end() || !v) continue;
        auto& row = it->second;
        if (r == j && row.diagonal < 0) row.diagonal = i;
        else if (r != j && v < 0 && row.count < 2) row.g[row.count++] = -v;
        else rows.erase(it);
    }
    for (const auto& [r,row] : rows)
        if (row.diagonal >= 0 && row.count == 2 && matrix[row.diagonal].value == row.g[0]+row.g[1]) {
            matrix[row.diagonal].value = row.g[0];
            matrix.push_back({r,r,row.g[1]});
        }
}
#endif

Results at_bias(const Circuit& c, const Vec& x, const DCNodes& wide, Stats& stats) {
    const auto& source = c.devices.at(c.opt.tf_source);
    const auto& output = c.queries.at(0);
    System jac;
    if (wide.v.empty()) stamp(c,x,0,jac);
    else {
        Vec currents;
        stamp_refined(c,x,wide,jac,currents);
    }

    // Differentiate the drive at the DC bias. All other independent
    // sources have zero increment regardless of any AC fields.
    const bool voltage = source.kind == Kind::V;
    int p = source.pin[0], n = source.pin[1];
    Vec rhs(c.size());
    if (voltage) rhs[source.branch] = 1;
    else {
        if (p >= 0) rhs[p] -= 1;
        if (n >= 0) rhs[n] += 1;
    }
    // Check both drives against the individual device stamps. Preserve
    // the low parts for drops that vanish if both ends round to one rail.
#ifdef MIRCH_BSIM4
    split_midgate(c,jac.df);
#endif
    retain_ac_reciprocals(c,jac);
    Linear factor;
    AcDrives drives(c,jac.df,factor,true);
    auto solve = [&](int a, int b) {
        return drives.solve(rhs,stats,false,[&](int bad, Vec& hi, Vec& low) {
            auto group = balance(c,a,b,bad,hi);
            int ref = group.anchor;
            if (ref < 0) return false;
            for (int i=0; i<c.nodes; ++i) if (group.inside[i]) {
                hi[i] = hi[ref];
                if (!low.empty()) low[i] = low[ref];
            }
            return true;
        });
    };
    auto tail = solve(p,n);
    auto drop = [&](int a, int b = -1) {
        return (get(rhs,a)-get(rhs,b)) + (tail.empty() ? 0 : get(tail,a)-get(tail,b));
    };
    int hi = output.index, lo = output.negative;
    double gain = drop(hi,lo);
    // A converged solution can retain a tiny differential even when
    // both nodes share an exact potential. Use the same topology proof
    // as the failed-row correction before reporting a signed transfer.
    if (!output.current && hi >= 0 && lo >= 0 && gain && nearby(rhs[lo],rhs[hi])) {
        auto group = balance(c,p,n,hi,rhs);
        if (group.anchor >= 0 && group.inside[lo]) gain = 0;
    }
    Result rin = resistance(voltage ? drop(source.branch) : drop(p,n),voltage);

    // For a voltage output inject a test ampere from negative to
    // positive. A current output already has a sensing voltage source.
    // Drive it by a test volt and measure the current it supplies.
    rhs.assign(c.size(),0);
    if (output.index >= 0) rhs[output.index] += 1;
    if (output.negative >= 0) rhs[output.negative] -= 1;
    tail = solve(output.index,output.negative);
    double response = drop(output.index,output.negative);
    Result rout = output.current ? resistance(response,true) : quantity("Ohm",response);
    if (std::isfinite(gain)) gain = passive_gain(c,source,output,gain,rin,rout);
    stats.method = "tf";
    return {quantity(unit(output),gain),rin,rout};
}
} // namespace

Results transfer(const Circuit& c, Stats& stats) {
    if (auto bias = behavior_bias(c)) return transfer(*bias,stats);
    DCNodes wide;
    if (has_switches(c)) {
        Switches switches(c);
        Vec x = switches.start(stats,&wide);
        return at_bias(switches.network,x,wide,stats);
    }
    Vec x = op_refined(c,stats,wide);
    return at_bias(c,x,wide,stats);
}

} // namespace mirch
