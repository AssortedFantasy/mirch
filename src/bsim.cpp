#ifdef MIRCH_BSIM4
#include "device_plan.hpp"
#include "dc.hpp"
#include "stamp.hpp"
#include "private_nodes.hpp"
#include "bsim_workspace.hpp"
#include "bsim_team.hpp"
#include "../models/bsim4/bsim4.h"

#include <algorithm>
#include <cmath>
#include <bit>
#include <bitset>
#include <cstdint>
#include <map>
#include <set>
#include <string_view>
#include <tuple>

namespace mirch {
namespace {

using Parameters = BsimWorkspace::Fields;
using Bits = std::uint64_t;
Bits bits(double x) { return std::bit_cast<Bits>(x); }
using Compiled = vector<MirchBsim4Param>;

int revision(const Model& m) {
    const string& v = m.bsim_version;
    if (v == "4.5" || v == "4.5.0") return 45;
    if (v == "4.6" || v == "4.6.5") return 46;
    if (v == "4.7" || v == "4.7.0") return 47;
    if (v.empty() || v == "4.8" || v == "4.8.3") return 483;
    throw Error("E_MODEL", m.name + " uses unsupported BSIM4 version " + v +
                ". Select 4.5, 4.6.5, 4.7.0 or 4.8.3.");
}

int selector_max(const string& key, int rev) {
    if (key == "trnqsmod" || key == "acnqsmod" || key == "wnflag") return 0;
    if (key == "geomod") return 10;
    if (key == "mobmod") return rev == 45 ? 2 : rev == 483 ? 6 : 3;
    if (key == "tempmod") return rev == 45 ? 2 : 3;
    if (key == "rgatemod") return 3;
    if (key == "rbodymod" || key == "binunit" || key == "igcmod" ||
        key == "diomod" || key == "capmod" || (key == "tnoimod" && rev >= 47)) return 2;
    return 1;
}

Compiled compile(const string& name, int rev, bool model, const Parameters& params) {
    Compiled result;
    result.reserve(params.size());
    // A name and its alias can share a revision-specific parameter ID.
    // Keep the common range inline and accept arbitrary other table IDs.
    std::bitset<2048> ids;
    std::set<int> overflow;
    for (auto& [key,x] : params) {
        auto fail = [&](const string& reason) {
            throw Error("E_MODEL", name + " BSIM4 " + key + " " + reason);
        };
        MirchBsim4Param p;
        if (auto err = mirch_bsim4_param(rev, model, key.c_str(), x, &p)) fail(err);
        if (static_cast<unsigned>(p.id) < ids.size()) {
            if (ids.test(p.id)) fail("duplicates another parameter or alias.");
            ids.set(p.id);
        } else if (!overflow.insert(p.id).second) fail("duplicates another parameter or alias.");
        if (p.integer || key == "wpemod") {
            const int lo = key == "binunit" ? 1 : 0, hi = selector_max(key, rev);
            if (x < lo || x > hi || x != std::trunc(x))
                fail(hi == 0 ? "must be zero. Only quasi-static models and total-width bins are supported."
                             : "expects an integer in [" + std::to_string(lo) + "," + std::to_string(hi) + "].");
        }
        // Reject layout choices the evaluator would silently disable or
        // reset during setup. NGCON can come from the card or the device.
        if (key == "ngcon" && x != 1 && x != 2)
            fail("expects one or two gate contacts.");
        if (model) {
            if (key == "tnom" && x <= -273.15) fail("must exceed absolute zero.");
            if (key == "xpart" && x < 0) fail("must retain terminal charge.");
        } else {
            if (key == "dtemp") fail("is unused by this evaluator. Set .temp for the deck.");
            if (key.starts_with("ic") || key.starts_with("mult_"))
                fail("is unsupported.");
            if (key == "nf" && (x < 1 || x > std::numeric_limits<int>::max() || x != std::trunc(x)))
                fail("expects a positive integer finger count.");
            if (key == "m" && x <= 0) fail("expects a positive multiplier.");
            if ((key == "ad" || key == "as" || key == "pd" || key == "ps" ||
                 key == "nrd" || key == "nrs" || key == "sa" || key == "sb" ||
                 key == "sd" || key == "sc" || key == "sca" || key == "scb" ||
                 key == "scc") && x < 0) fail("cannot be negative.");
        }
        result.push_back(p);
    }
    return result;
}

Compiled card(const Model& m) {
    if (m.bsim_params) return compile(m.name, revision(m), true, *m.bsim_params);
    Parameters legacy;
    if (!std::isnan(m.vth0)) legacy.emplace_back("vth0", m.vth0);
    if (!std::isnan(m.u0)) legacy.emplace_back("u0", m.u0);
    return compile(m.name, revision(m), true, legacy);
}

// Parsed model objects can be new on every bind. Pointer equality is
// sufficient only while ownership of the original immutable card is held.
bool same_card(const std::shared_ptr<const Parameters>& a,
               const std::shared_ptr<const Parameters>& b) {
    if (a == b) return true;
    return a && b && std::equal(a->begin(), a->end(), b->begin(), b->end(),
        [](const auto& x, const auto& y) {
            return x.first == y.first && bits(x.second) == bits(y.second);
        });
}

} // namespace

void validate_bsim(const Model& m) { card(m); }

void prepare_bsim(Circuit& c) { prepare_bsim(c, nullptr); }

void prepare_bsim(Circuit& c, BsimWorkspace* workspace) {
    const size_t n = std::count_if(c.devices.begin(), c.devices.end(),
                                    [](const Device& d) { return d.model.level == 54; });
    if (n == 0) return;
    const unsigned lanes = BsimTeam::width(c,n);
    size_t ordinal = 0;
    auto lane = [&](size_t index) { return index * lanes / n; };
    // One setup per geometry, card, instance data, temperature and lane.
    using ModelKey = std::tuple<int, const Parameters*, Bits, Bits>;
    using Key = std::tuple<const Parameters*, BsimWorkspace::Scalars, BsimWorkspace::Instance>;
    struct Local { std::shared_ptr<MirchBsim4> handle; unsigned count = 0; };
    std::map<ModelKey, Compiled> cards;
    std::map<Key, Local> handles;
    vector<string> names;
    for (auto& d : c.devices) {
        if (d.model.level != 54) continue;
        const auto& m = d.model;
        int rev = revision(m);
        bool pmos = d.kind == Kind::PMOS;
        ModelKey key{rev, m.bsim_params.get(), bits(m.vth0), bits(m.u0)};
        BsimWorkspace::Scalars scalars{static_cast<Bits>(rev), pmos, bits(d.w), bits(d.l),
                                       bits(c.opt.temp_c), bits(m.vth0), bits(m.u0), lane(ordinal++)};
        BsimWorkspace::Instance instance;
        instance.reserve(d.bsim_params.size() + (d.delvto != 0));
        for (const auto& [name,x] : d.bsim_params) instance.emplace_back(name, bits(x));
        if (d.delvto != 0) instance.emplace_back("delvto", bits(d.delvto));
        auto [local, first] = handles.try_emplace(Key{m.bsim_params.get(), scalars, std::move(instance)});
        ++local->second.count;
        auto& handle = local->second.handle;
        const auto& fields = std::get<2>(local->first);
        if (workspace && first) {
            for (const auto& old : workspace->saved) {
                if (old.scalars == scalars && old.instance == fields && same_card(old.card, m.bsim_params)) {
                    handle = old.handle;
                    break;
                }
            }
        }
        if (!handle) {
            auto [it, added] = cards.try_emplace(key);
            if (added) it->second = card(m);
            const auto& model = it->second;
            Parameters shifted;
            if (d.delvto != 0) {
                shifted = d.bsim_params;
                shifted.emplace_back("delvto", d.delvto);
            }
            const auto inst = compile(d.origin + " " + d.name, rev, false,
                                      d.delvto == 0 ? d.bsim_params : shifted);
            auto* device = mirch_bsim4_build(rev, pmos, d.w, d.l, c.opt.temp_c,
                                              model.data(), model.size(), inst.data(), inst.size());
            if (!device)
                throw Error("E_MODEL", d.origin + " " + d.name +
                            " could not initialize BSIM4. Check geometry and model parameters.");
            handle.reset(device, mirch_bsim4_destroy);
            if (workspace) {
                BsimWorkspace::Saved entry{scalars, m.bsim_params, fields, handle};
                auto& saved = workspace->saved;
                if (saved.size() < 32) saved.push_back(std::move(entry));
                else {
                    saved[workspace->next] = std::move(entry);
                    workspace->next = (workspace->next+1) % saved.size();
                }
            }
        }
        d.bsim = handle;
        d.bsim_gate_current = mirch_bsim4_gate_current(handle.get());
        const int count = mirch_bsim4_nodes(handle.get()) - 4;
        if (d.bsim_start >= 0) {
            if (d.bsim_count != count)
                throw Error("E_MODEL", d.name + " internal node count changed. Re-elaborate the circuit.");
            continue;
        }
        if (!count) continue;
        d.bsim_start = c.nodes + static_cast<int>(names.size());
        d.bsim_count = count;
        for (int j = 0; j < count; ++j)
            names.push_back("@" + d.name + "[" + mirch_bsim4_suffix(handle.get(), j+4) + "]");
    }
    for (const auto& [key, local] : handles)
        mirch_bsim4_reserve(local.handle.get(), local.count);
    append_private_nodes(c, names);
}

[[noreturn]] static void load_error(const Device& d) {
    throw Error("E_DEVICE", d.origin + " " + d.name +
                " BSIM4 evaluation failed. Check terminal biases.");
}

void bind_bsim(std::shared_ptr<BsimTeam>& team, const Device& d,
               const Vec& x, const System& s, size_t df, size_t dq) {
    if (!team) team = std::make_shared<BsimTeam>();
    auto& t = team->tasks.emplace_back();
    t.handle = d.bsim;
    t.pins(d, 0, d.bsim_start, d.bsim_count);
    t.pmos = d.kind == Kind::PMOS;
    for (int k = 4; k < t.n; ++k) {
        std::string_view suffix = mirch_bsim4_suffix(t.handle.get(), k);
        if (suffix == "drain") t.drain = k;
        if (suffix == "source") t.source = k;
    }
    double v[MIRCH_BSIM_MAX];
    for (int j = 0; j < t.n; ++j) v[j] = get(x,t.node[j]);
    // The stamp just filled this cache slot at exactly x. Snapshot
    // terminal charges for roundoff diagnostics. Matrix support and
    // destinations are independent of bias.
    const auto* e = mirch_bsim4_load(t.handle.get(), v);
    if (!e) load_error(d);
    std::copy_n(e->q, t.n, t.q);
    t.bind(d, team->pairs, e->columns, s, df, dq);
}

void start_bsim(BsimTeam& team, const Circuit& c) { team.start(c); }

void evaluate_bsim(BsimTeam& team, const Vec& x, System& s) { team.run(x,s); }

// BSIM forms a terminal charge by conservation, for example
// qs = -(qg + qb + qd). Its magnitude alone cannot bound the
// rounding of that sum near exact cancellation. Include grounded
// terminals in the operands, and leave purely resistive contacts out.
void DevicePlan::bsim_charge_scale(Vec& scale) const {
    scale.assign(circuit.nodes, 0);
    if (!bsim) return;
    for (const auto& t : bsim->tasks) {
        double norm = 0;
        for (int j = 0; j < t.n; ++j) norm += std::abs(t.q[j]);
        for (int j = 0; j < t.n; ++j) {
            if (t.node[j] >= 0 && t.q[j] != 0) scale[t.node[j]] += norm;
        }
    }
}

// BSIM interchanges intrinsic source and drain at Vds=0. A continuous
// piecewise-smooth Q can have a jump in dQ/dx only normal to that plane.
// Split the short-step integral there, preserving the tangent agreement
// check for changes along the plane and the sampled charge check for all
// directions. Work per device so multiple reversals and tied pins retain
// distinct knot locations. The derivative entries omit grounded columns.
void DevicePlan::bsim_reversal(const Vec& x, const Vec& state, const Vec& dx,
                               const System& accepted, const System& trial,
                               Vec& left, Vec& right) const {
    if (!bsim) return;
    for (const auto& t : bsim->tasks) {
        int d = t.node[t.drain], s = t.node[t.source];
        double v = get(x,d) - get(x,s), end = get(state,d) - get(state,s);
        auto reverse = [&](double z) { return t.pmos ? z > 0 : z < 0; };
        if (reverse(v) == reverse(end)) continue;
        double dv = get(dx,d) - get(dx,s);
        if (dv == 0) continue;
        double theta = -v/dv;
        if (!(theta >= 0 && theta <= 1)) continue;
        if (left.empty()) {
            left.resize(circuit.nodes);
            right.resize(circuit.nodes);
        }
        // Projection onto (1,-1), or onto the sole ungrounded pin.
        double normal = (d < 0 || s < 0) ? dv : .5*dv;
        for (unsigned j = 0; j < t.count; ++j) {
            auto col = bsim->pairs[t.first+j].col;
            if (col != t.drain && col != t.source) continue;
            const auto& a = accepted.dq[t.dq+j];
            const auto& b = trial.dq[t.dq+j];
            double jump = (b.value-a.value)*(col == t.drain ? normal : -normal);
            // Replace the two projections by their piecewise integral:
            // theta * before + (1-theta) * after, for a pure kink.
            left[a.row] += (1-theta)*jump;
            right[a.row] -= theta*jump;
        }
    }
}

void collect_bsim(const BsimTeam& team, size_t index, const Device& d,
                  DeviceOutput& s, Vec* currents) {
    const auto& t = team.tasks[index];
    if (t.failed) load_error(d);
    t.collect(s,currents);
}

void stamp_bsim(const Device& d, const Vec& x, DeviceOutput& s, Vec* currents, const DCNodes* wide) {
    int nodes[MIRCH_BSIM_MAX];
    double v[MIRCH_BSIM_MAX]{};
    int n = d.bsim_count + 4;
    for (int k = 0; k < n; ++k) {
        nodes[k] = k < 4 ? d.pin[k] : d.bsim_start + k - 4;
        // Center the evaluator on the source for wide DC retries. Even a
        // large common voltage then leaves only device-scale rounding.
        v[k] = wide ? wide->drop(nodes[k],d.pin[2]) : get(x, nodes[k]);
    }
    auto* e = mirch_bsim4_load(d.bsim.get(), v);
    if (!e) load_error(d);
    for (int j = 0; j < n; ++j) {
        int r = nodes[j];
        if (r < 0) continue;
        double current = e->i[j];
        if (wide) {
            // The cached Norton current used binary64 drops. Apply this
            // very same stamp to the drops rounded *after* subtraction.
            // A sub-ulp change at a low-ohm contact can carry several fA.
            for (unsigned bits = e->columns[j]; bits; bits &= bits - 1) {
                int k = std::countr_zero(bits);
                double dv = wide->drop(nodes[k],r) - (v[k] - v[j]);
                current += e->g[j][k] * dv;
            }
        }
        s.f[r] += current;
        if (currents) (*currents)[r] += std::abs(current);
        s.q[r] += e->q[j];
        for (unsigned bits = e->columns[j]; bits; bits &= bits - 1) {
            int k = std::countr_zero(bits);
            int col = nodes[k];
            if (col < 0) continue;
            s.df.push_back({r, col, e->g[j][k]});
            s.dq.push_back({r, col, e->c[j][k]});
        }
    }
}
} // namespace mirch
#endif
