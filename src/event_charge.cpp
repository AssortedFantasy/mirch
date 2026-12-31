#include "event_charge.hpp"
#include "bipolar.hpp"
#include "compiled_plan.hpp"
#include "device_plan.hpp"
#include "junction_diode.hpp"
#include "storage.hpp"

#include <algorithm>
#include <cmath>

namespace mirch {
namespace {

constexpr double eps = std::numeric_limits<double>::epsilon();

bool charged(const Device& d) {
    switch (d.kind) {
    case Kind::NMOS: case Kind::PMOS: return d.model.level != 1;
    case Kind::OSDI: return true;
    case Kind::NPN: case Kind::PNP: return d.model.bipolar->stores_charge();
    case Kind::Physics:
        if (capacitor_device(d) || nonlinear_coil(d)) return false;
        if (junction_diode(d)) return junction_storage(d);
        return d.physics && physics_model_props(*d.physics->model).has_charge;
    default: return false;
    }
}

// Stamp individually. Otherwise a large load capacitance can hide a
// lost junction charge, or two terminals can cancel in the same row.
struct Snapshot {
    System s;
    vector<int> rows;
    explicit Snapshot(int n) {
        s.f.resize(n);
        s.q.resize(n);
    }
    void read(const Circuit& c, const Device& d, const Vec& x) {
        for (int i : rows) s.f[i] = s.q[i] = 0;
        s.df.clear();
        s.dq.clear();
        rows.clear();
        event_stamp(c,d,x,s);
        for (auto e : s.df) rows.push_back(e.row);
        for (auto e : s.dq) rows.push_back(e.row);
        for (int p : d.pin) if (p >= 0) rows.push_back(p);
        for (int k=0; k<d.physics_count; ++k) rows.push_back(d.physics_start+k);
        std::sort(rows.begin(),rows.end());
        rows.erase(std::unique(rows.begin(),rows.end()),rows.end());
    }
};

} // namespace

EventCharge::EventCharge(const Circuit& c, const Vec& x) : left(x) {
    Snapshot snapshot(c.size());
    for (const auto& d : c.devices) if (charged(d)) {
        snapshot.read(c,d,x);
        auto& s = snapshot.s;
        const bool junction = junction_diode(d) && junction_resistance(d,c.opt.temp_c+273.15) == 0;
        for (int row : snapshot.rows) {
            // Form each terminal row in difference coordinates. Local
            // charge laws are invariant to translation of all voltages
            // except when a ground column was omitted or the state is
            // absolute (e.g. a temperature or private junction drop).
            long double sum = 0, norm = 0;
            double magnitude = std::abs(s.q[row]), largest = 0;
            int ref = -1;
            for (auto [i,j,g] : s.dq) if (i == row && g != 0) {
                if (i >= c.nodes || j >= c.nodes || !std::isfinite(g))
                    throw Error("E_SWITCH",d.name + " unsupported charge coordinate in event solve.");
                sum += g;
                norm += std::abs(g);
                magnitude += std::abs(g*x[j]);
                if (std::abs(g) > largest) {
                    largest = std::abs(g);
                    ref = j;
                }
            }
            if (!std::isfinite(magnitude))
                throw Error("E_SWITCH",d.name + " nonfinite arriving charge.");
            terminals.push_back({&d,row,s.q[row],magnitude});
            if (std::abs(sum) > 32*eps*norm) ref = -1;
            for (auto [i,j,g] : s.dq) if (i == row && g != 0 && j != ref) {
                // At zero RS, KVL already fixes vj = vp-vn. Share the
                // same slope coordinates with any parallel C or V.
                // At nonzero RS, only vj is continuous across the edge.
                int p = junction ? d.pin[0] : j, m = junction ? d.pin[1] : ref;
                if (p != m) flows.push_back({row,p,m,g,&d});
            }
        }
    }
}

void EventCharge::verify(const Circuit& c, const Vec& x) const {
    if (terminals.empty()) return;
    Snapshot snapshot(c.size());
    const Device* previous = nullptr;
    for (auto [d,row,q,scale] : terminals) {
        if (d != previous) {
            snapshot.read(c,*d,x);
            previous = d;
        }
        double right = snapshot.s.q[row];
#ifdef MIRCH_OSDI
        // As in DevicePlan::add_cmg107_charge_scale, CMG 107 derives
        // one intrinsic charge by conservation (source and drain swap
        // in reverse). Include its operands, even at a tiny net charge.
        if (d->model.level == 107 && d->osdi_count == 4 &&
            (row == d->osdi_start || row == d->osdi_start+1)) {
            double total = 0;
            for (int i : snapshot.rows) {
                scale += std::abs(snapshot.s.q[i]);
                total += snapshot.s.q[i];
            }
            scale += std::abs(total); // omitted ground
        }
#endif
        // A common-mode translation can cost a rounding unit at each
        // input. Bound its effect in coulombs with the terminal tangent.
        for (auto [i,j,g] : snapshot.s.dq)
            if (i == row) scale += std::abs(g*x[j]);
        double allowance = 256*eps*scale;
#ifdef MIRCH_BSIM4
        // BSIM4 swaps source and drain at Vds=0. On reversal a different
        // terminal gets its charge by conservation. Include the rounding
        // of those sums even when the resulting charge nearly cancels.
        if (d->bsim && std::abs(right-q) > allowance) {
            auto pins = bsim_intrinsic_pins(*d);
            auto reversed = [&](const Vec& state) {
                double vds = get(state,pins[0]) - get(state,pins[2]);
                return d->kind == Kind::PMOS ? vds > 0 : vds < 0;
            };
            if ((row == pins[0] || row == pins[2]) && reversed(left) != reversed(x)) {
                double total = 0, norm = 0;
                for (int i : snapshot.rows) {
                    total += snapshot.s.q[i];
                    norm += std::abs(snapshot.s.q[i]);
                }
                allowance += 8*eps*(norm + std::abs(total)); // include omitted ground
            }
        }
#endif
        if (!std::isfinite(allowance) || !(std::abs(right-q) <= allowance))
            throw Error("E_SWITCH",d->name + " cannot preserve stored charge at " + c.names[row] +
                        ". Check ideal jumps and storage constraints.");
    }
}

} // namespace mirch
