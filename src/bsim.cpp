#ifdef MIRCH_BSIM4
#include "device_plan.hpp"
#include "bsim_stall.hpp"
#include "compact_noise.hpp"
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
#include <iomanip>
#include <limits>
#include <map>
#include <set>
#include <sstream>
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
    // In ngspice 47 b4set.c tests the 4.8 prefix before its older patch
    // branches. Match just the released spellings and retain the card text.
    if (v.empty() || v == "4.8" || v == "4.8.0" || v == "4.8.1" ||
        v == "4.8.2" || v == "4.8.3") return 483;
    throw Error("E_MODEL", m.name + " uses unsupported BSIM4 version " + v +
                ". Select 4.5, 4.6.5, 4.7.0 or 4.8.0 through 4.8.3 (evaluated as 4.8.3).");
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

static vector<string> prepare_bsim_impl(Circuit& c, BsimWorkspace* workspace, bool noise) {
    auto build = noise ? mirch_bsim4_build_noise : mirch_bsim4_build;
    const size_t n = std::count_if(c.devices.begin(), c.devices.end(),
                                    [](const Device& d) { return d.model.level == 54; });
    if (n == 0) return {};
    const unsigned lanes = BsimTeam::width(c,n);
    size_t ordinal = 0;
    auto lane = [&](size_t index) { return BsimTeam::lane(index,n,lanes); };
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
            auto* device = build(rev, pmos, d.w, d.l, c.opt.temp_c,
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
    return names;
}

void prepare_bsim(Circuit& c, BsimWorkspace* workspace) {
    append_private_nodes(c, prepare_bsim_impl(c, workspace, false));
}

[[noreturn]] static void load_error(const Device& d) {
    throw Error("E_DEVICE", d.origin + " " + d.name +
                " BSIM4 evaluation failed. Check terminal biases.");
}

// The current through a series resistance cancels when its KCL rows
// are summed. Include each internal charge once at its external port,
// including both gate sections and all three body junction nodes.
std::array<int,4> bsim_intrinsic_pins(const Device& d, vector<std::pair<int,int>>* contacts) {
    auto inner = d.pin;
    for (int j = 0; j < d.bsim_count; ++j) {
        std::string_view suffix = mirch_bsim4_suffix(d.bsim.get(), j+4);
        int pin;
        if (suffix == "drain") pin = 0;
        else if (suffix == "source") pin = 2;
        else if (suffix == "gate" || suffix == "midgate") pin = 1;
        else if (suffix == "body" || suffix == "dbody" || suffix == "sbody") pin = 3;
        else continue;
        if (suffix != "midgate" && suffix != "dbody" && suffix != "sbody")
            inner[pin] = d.bsim_start+j;
        if (contacts && d.pin[pin] >= 0) contacts->emplace_back(d.pin[pin], d.bsim_start+j);
    }
    return inner;
}

// A finite change in C across an infinitesimal bias step gives a
// current jump at fixed V'. Q itself must be continuous. Check every
// terminal before summing KCL, so even opposing gaps cannot cancel.
// An actual gap can require an impulse and must not take this path.
Vec bsim_kink(const Circuit& c, const Vec& left, const Vec& right, const Vec& rate, const Vec& f) {
    constexpr double roundoff = 64*std::numeric_limits<double>::epsilon();
    Vec incoming;
    for (const auto& d : c.devices) if (d.bsim) {
        if (d.bsim_count) return {};
        double a[4], b[4];
        for (int j=0; j<4; ++j) {
            a[j] = get(left,d.pin[j]);
            b[j] = get(right,d.pin[j]);
            if (std::abs(b[j]-a[j]) > roundoff*std::max(1.,std::abs(a[j]))) return {};
        }
        auto* old = mirch_bsim4_load(d.bsim.get(),a);
        if (!old) return {};
        auto start = *old; // the next load may reuse the same slot
        auto* end = mirch_bsim4_load(d.bsim.get(),b);
        if (!end) return {};
        for (int i=0; i<4; ++i) {
            double scale=std::abs(start.q[i])+std::abs(end->q[i]), change=0, current=0;
            for (int j=0; j<4; ++j) {
                double l=start.c[i][j], r=end->c[i][j];
                double slope=get(rate,d.pin[j]);
                scale += (std::abs(l)+std::abs(r))*std::max(1.,std::abs(a[j]));
                change += (l-r)*slope;
                current += (std::abs(l)+std::abs(r))*std::abs(slope);
            }
            if (!(std::abs(start.q[i]-end->q[i]) <= roundoff*scale)) return {};
            if (d.pin[i]<0 || std::abs(change)<=std::sqrt(roundoff)*current) continue;
            if (incoming.empty()) incoming = f;
            incoming[d.pin[i]] += change;
        }
    }
    return incoming;
}

// Only after retries are exhausted. Inspect the device at the accepted
// bias, independently of the failing Newton iterate or stage current.
// Never use the samples to change Q, the integration grid or acceptance.
string bsim_stall_context(const Circuit& c, const Vec& x, int row) {
    std::ostringstream note;
    note << std::setprecision(17);
    for (const auto& d : c.devices) if (d.bsim) {
        const auto pins = bsim_intrinsic_pins(d);
        if (row >= 0 && row >= d.bsim_start && row < d.bsim_start+d.bsim_count) {
            note << " At the last accepted bias " << d.name << " has intrinsic Vds="
                 << get(x,pins[0])-get(x,pins[2]) << " V and Vgs="
                 << get(x,pins[1])-get(x,pins[2]) << " V. Check the BSIM4 bias range.";
            return note.str();
        }
        double v[MIRCH_BSIM_MAX]{};
        for (int i=0; i<4; ++i) v[i]=get(x,d.pin[i]);
        if (d.bsim_count) std::copy_n(x.begin()+d.bsim_start,d.bsim_count,v+4);
        auto inner = [&](int k) { return pins[k]==d.pin[k] ? k : 4+pins[k]-d.bsim_start; };
        const int gate=inner(1), drain=inner(0), source=inner(2);
        auto sample = [&](int k, double h) {
            double old=v[k];
            v[k]+=h;
            auto* eval=mirch_bsim4_load(d.bsim.get(),v);
            v[k]=old;
            return eval;
        };
        // In weak inversion computed PIGCD can change sign near
        // Vdseff = 2*Vgsteff. Check actual neighboring evaluations,
        // including the resistance on a private gate. A derivative
        // alone does not establish that a voltage bit matters here.
        if (d.bsim_gate_current && d.model.bsim_params &&
            std::ranges::any_of(*d.model.bsim_params, [](const auto& p) {
                return p.first=="igcmod" && p.second>0;
            }) && std::ranges::none_of(*d.model.bsim_params, [](const auto& p) {
                return p.first=="pigcd";
            })) {
            if (auto* base=sample(gate,0)) {
                double current=base->i[gate];
                double limit=.001*c.opt.atol + c.opt.rtol*std::abs(current);
                for (int k : {drain,source}) for (double dir : {infinity,-infinity}) {
                    double dv=std::nextafter(v[k],dir)-v[k];
                    auto* next=sample(k,dv);
                    if (!next || std::abs(next->i[gate]-current)<=limit) continue;
                    note << " At the last accepted bias " << d.name
                         << " has intrinsic Vds=" << v[drain]-v[source] << " V. Moving the intrinsic "
                         << (k==drain ? "drain" : "source") << " by one voltage ulp (" << dv
                         << " V) changes its BSIM4 gate equation by " << next->i[gate]-current
                         << " A. Check the gate-current partition (computed PIGCD)."
                            " Setting PIGCD explicitly changes the model.";
                    return note.str();
                }
            }
        }
        // At capMod=0 inversion onset, the two pieces can use different
        // effective bulk voltages. A kink alone still has bounded slopes.
        // Look for a resolved charge gap unchanged by a 10x smaller span
        // and far above the displacement predicted by either tangent.
        if (d.model.bsim_params && std::ranges::any_of(*d.model.bsim_params,
                [](const auto& p) { return p.first=="capmod" && p.second==0; })) {
            double gap=0;
            for (double h : {1e-9,1e-10}) {
                auto* plus=sample(gate,h);
                if (!plus) break;
                double q=plus->q[gate], cap=std::abs(plus->c[gate][gate]);
                auto* minus=sample(gate,-h);
                if (!minus) break;
                double delta=q-minus->q[gate];
                cap=std::max(cap,std::abs(minus->c[gate][gate]));
                double scale=std::max(std::abs(q),std::abs(minus->q[gate]));
                if (!(std::abs(delta)>32*2*h*cap && std::abs(delta)>1e-10*scale)) break;
                if (gap && std::abs(delta-gap)<.05*std::abs(gap)) {
                    note << " Near the last accepted bias " << d.name
                         << " BSIM4 capMod=0 shows a possible gate charge discontinuity."
                            " Sweeping only the intrinsic gate by +/-1 nV and +/-0.1 nV gives"
                            " charge differences " << gap << " C and " << delta
                         << " C. Check the charge model near inversion onset.";
                    return note.str();
                }
                gap=delta;
            }
        }
        // With three private D/G/S contacts, eliminate the two diffusion
        // rates from their charge equations. The remaining coefficient
        // multiplies the gate rate. A sign change nearby with a regular
        // diffusion block is evidence of a local fold in the storage law.
        if (d.bsim_count!=3 || drain<4 || source<4 || gate<4 ||
            std::abs(v[drain]-v[source])<=1e-6) continue;
        auto slope = [&](double h) {
            auto* e=sample(drain,h);
            if (!e) return infinity;
            auto& a=e->c;
            double p=a[drain][drain]*a[source][source];
            double q=a[source][drain]*a[drain][source];
            if (!(p-q>1e-6*(std::abs(p)+std::abs(q)))) return infinity;
            double u=(a[source][source]*a[drain][gate]-a[drain][source]*a[source][gate])/(p-q);
            double w=(a[drain][drain]*a[source][gate]-a[source][drain]*a[drain][gate])/(p-q);
            return a[gate][gate]-a[gate][drain]*u-a[gate][source]*w;
        };
        double mid=slope(0), left=slope(-1e-6), right=slope(1e-6);
        if (std::isfinite(left) && std::isfinite(right) && left*right<0 &&
            std::abs(mid)<.1*std::min(std::abs(left),std::abs(right))) {
            note << " At the last accepted bias " << d.name
                 << " has a nearly singular BSIM4 private charge matrix. Eliminating the"
                    " drain and source rates leaves a gate coefficient " << mid
                 << " F. Shifting only intrinsic drain voltage by -1 and +1 uV gives "
                 << left << " F and " << right << " F. Check body bias and charge fit.";
            return note.str();
        }
    }
    return {};
}

// Inspect only accepted voltages. At high forward body bias the BSIM4
// charge law can have a negative partial slope on a resistively tied
// body. The diagonal alone cannot establish instability of the DAE.
// Confirm its sign from actual terminal charges and require a resolved
// drop and current at this contact before reporting a collapsed solve.
void BsimStall::check(const Circuit& c, const Vec& x, double t, double h,
                      bool exhausted, const Error& error) {
    const double limit = 4096 * std::numeric_limits<double>::epsilon() * t;
    if (error.code != "E_NEWTON" || h > limit || c.opt.maxstep <= limit) return;
    if (!count || t-start > 64*limit) {
        if (std::ranges::none_of(c.devices, [](const Device& d) { return d.bsim_count; })) return;
        start = t;
        count = 0;
        previous = x;
    }
    if (++count < 64 && !exhausted) return;
    int retries = count;
    count = 0;
    double current = 0, slope = 0, drop = 0;
    int body = -1;
    for (const auto& d : c.devices) if (d.bsim_count) {
        int row = bsim_intrinsic_pins(d)[3];
        if (row == d.pin[3]) continue;
        double bias = x[row] - get(x,d.pin[3]);
        double tolerance = c.opt.atol + c.opt.rtol*std::abs(x[row]);
        if (std::abs(bias) <= 10*tolerance) continue;
        // Early termination needs evidence of continuing motion away
        // from the external body. A stationary negative partial in an
        // unrelated transistor must not cut off retries elsewhere.
        double prior = previous[row] - get(previous,d.pin[3]);
        if (!exhausted && std::abs(bias) <= std::abs(prior)+tolerance) continue;
        double v[MIRCH_BSIM_MAX]{};
        for (int j=0; j<4; ++j) v[j]=get(x,d.pin[j]);
        std::copy_n(x.begin()+d.bsim_start,d.bsim_count,v+4);
        int k = 4+row-d.bsim_start;
        auto* base = mirch_bsim4_load(d.bsim.get(),v);
        if (!base || !(base->c[k][k] < 0)) continue;
        double amps = base->i[k];
        double floor = 1e-3*c.opt.atol;
        if (std::abs(amps) <= std::max(std::abs(current),100*floor)) continue;
        // Use a centered voltage perturbation with all other nodes held.
        // Copy each value before the next call can evict its cache slot.
        double dv = 1e-6;
        double upper = x[row]+dv, lower = x[row]-dv;
        if (!(upper > lower)) continue;
        v[k]=upper;
        auto* plus=mirch_bsim4_load(d.bsim.get(),v);
        if (!plus) continue;
        double q=plus->q[k];
        v[k]=lower;
        auto* minus=mirch_bsim4_load(d.bsim.get(),v);
        if (!minus) continue;
        double derivative=(q-minus->q[k])/(upper-lower);
        if (!(derivative<0) || !std::isfinite(derivative)) continue;
        current=amps;
        slope=derivative;
        drop=bias;
        body=row;
    }
    if (body < 0) return;
    std::ostringstream message;
    message << std::setprecision(17);
    if (!exhausted) message << retries << " failed Newton trials in " << t-start << " s. ";
    message << "Newton retries near time resolution at " << t << " s with h=" << h << " s. At the last accepted state " << c.names[body]
            << " has negative BSIM4 body charge slope dQ/dV=" << slope
            << " F with other voltages fixed, body contact drop " << drop
            << " V and static current " << current
            << " A. Check forward body bias, the model's charge fit and source/drain junction geometry"
               " (AD, AS, PD, PS). " << error.what();
    throw Error(error.code,message.str());
}

void bind_bsim(std::shared_ptr<BsimTeam>& team, const Device& d,
               const Vec& x, const System& s, size_t df, size_t dq,
               const CompactPrediction& prediction) {
    if (!team) team = std::make_shared<BsimTeam>();
    auto& t = team->tasks.emplace_back();
    t.prediction = &prediction;
    t.handle = d.bsim;
    t.pins(d, 0, d.bsim_start, d.bsim_count);
    t.pmos = d.kind == Kind::PMOS;
    for (int k = 4; k < t.n; ++k) {
        std::string_view suffix = mirch_bsim4_suffix(t.handle.get(), k);
        if (suffix == "drain") t.drain = k;
        if (suffix == "source") t.source = k;
        if (suffix == "dbody" && revision(d.model) == 45) t.dbody = k;
        if (suffix == "sbody" && revision(d.model) == 45) t.sbody = k;
    }
    double v[MIRCH_BSIM_MAX];
    for (int j = 0; j < t.n; ++j) v[j] = get(x,t.node[j]);
    // The stamp just filled this cache slot at exactly x. Snapshot
    // the tangent origin and terminal charges for roundoff diagnostics.
    const auto* e = mirch_bsim4_load(t.handle.get(), v);
    if (!e) load_error(d);
    std::copy_n(e->q, t.n, t.q);
    std::copy_n(e->i, t.n, t.i);
    std::copy_n(v, t.n, t.bias);
    t.charge_ready = true;
    t.bind(d, team->pairs, e->columns, s, df, dq);
}

void start_bsim(BsimTeam& team, const Circuit& c) { team.start(c); }

void evaluate_bsim(BsimTeam& team, const Vec& x, System& s) { team.run(x,s); }

long long DevicePlan::bsim_predictions() const {
    long long count = 0;
    if (bsim) for (const auto& task : bsim->tasks) count += task.predicted;
    return count;
}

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
        auto reverse = [&](double z) { return t.pmos ? z > 0 : z < 0; };
        // Replace the two projections by their piecewise integral:
        // theta * before + (1-theta) * after, for a pure kink.
        auto correct = [&](int i, double theta, double jump) {
            if (i < 0) return;
            if (left.empty()) {
                left.resize(circuit.nodes);
                right.resize(circuit.nodes);
            }
            left[i] += (1-theta)*jump;
            right[i] -= theta*jump;
        };
        // With PERMOD=1 an explicitly zero perimeter can give BSIM4.5
        // a negative non-gate sidewall. Its reverse branch omits that
        // term while zero and forward bias include it. Q is continuous,
        // but the isolated body junction has two one-sided tangents.
        auto junction = [&](int k, int contact) {
            if (!k) return 0.;
            int body = t.node[k], pin = t.node[contact];
            double v = x[body] - get(x,pin), end = state[body] - get(state,pin);
            if (reverse(v) == reverse(end)) return 0.;
            double dv = dx[body] - get(dx,pin);
            if (dv == 0) return 0.;
            double theta = -v/dv;
            if (!(theta >= 0 && theta <= 1)) return 0.;
            // Only this two-terminal capacitance loads the body contact.
            for (unsigned j = 0; j < t.count; ++j) {
                auto [row,col] = bsim->pairs[t.first+j];
                if (row != k || col != k) continue;
                double dc = trial.dq[t.dq+j].value - accepted.dq[t.dq+j].value;
                correct(body,theta,dc*dv);
                correct(pin,theta,-dc*dv);
                return dc;
            }
            return 0.;
        };
        double dd = junction(t.dbody,t.drain), ds = junction(t.sbody,t.source);
        int d = t.node[t.drain], s = t.node[t.source];
        double v = get(x,d) - get(x,s), end = get(state,d) - get(state,s);
        if (reverse(v) == reverse(end)) continue;
        double dv = get(dx,d) - get(dx,s);
        if (dv == 0) continue;
        double theta = -v/dv;
        if (!(theta >= 0 && theta <= 1)) continue;
        // Projection onto (1,-1), or onto the sole ungrounded pin.
        double normal = (d < 0 || s < 0) ? dv : .5*dv;
        for (unsigned j = 0; j < t.count; ++j) {
            auto [row,col] = bsim->pairs[t.first+j];
            if (col != t.drain && col != t.source) continue;
            const auto& a = accepted.dq[t.dq+j];
            const auto& b = trial.dq[t.dq+j];
            // Remove the junction contribution if both crossings occur.
            double change = b.value-a.value;
            double dc = col == t.drain ? dd : ds;
            if (row == col) change -= dc;
            if (row == (col == t.drain ? t.dbody : t.sbody)) change += dc;
            correct(a.row,theta,change*(col == t.drain ? normal : -normal));
        }
    }
}

void collect_bsim(const BsimTeam& team, size_t index, const Device& d,
                  DeviceOutput& s, Vec* currents) {
    const auto& t = team.tasks[index];
    if (t.failed) load_error(d);
    t.collect(s,currents);
}

// b4set gives tnoiMod=1 two private contacts for noise analysis even
// when ordinary AC has neither. Rebuild the BSIM block on a local copy
// before DC or shooting. Translate request indices and controls
// through contact names and the shift of the trailing rows.
std::optional<std::pair<Circuit,NoiseRequest>>
rebind_bsim_noise(const Circuit& c, const NoiseRequest& req, std::initializer_list<int*> probes) {
    if (req.model || std::ranges::none_of(c.devices, [](const Device& d) {
            return d.bsim && mirch_bsim4_needs_noise_contacts(d.bsim.get());
        })) return std::nullopt;
    int first = c.nodes, count = 0;
    for (const auto& d : c.devices) if (d.bsim_count) {
        first = std::min(first, d.bsim_start);
        count += d.bsim_count;
    }
    std::pair<Circuit,NoiseRequest> result{c,req};
    auto& [bound, request] = result;
    bound.nodes = first;
    bound.names.resize(first);
    for (auto& d : bound.devices) if (d.bsim) {
        d.bsim_start = -1;
        d.bsim_count = 0;
    }
    auto names = prepare_bsim_impl(bound, nullptr, true);
    if (names.size() <= size_t(count) ||
        names.size()-count > size_t(std::numeric_limits<int>::max()-c.size()))
        throw Error("E_NOISE_MODEL", "Cannot allocate BSIM4 noise contacts");
    int end = first + count, shift = int(names.size()) - count;
    bound.names.insert(bound.names.end(), names.begin(), names.end());
    bound.names.insert(bound.names.end(), c.names.begin()+end, c.names.end());
    bound.nodes = c.nodes + shift;
    vector<int> mapped(count,-1);
    for (size_t i = 0; i < c.devices.size(); ++i) {
        const auto& old = c.devices[i];
        const auto& next = bound.devices[i];
        if (next.bsim && mirch_bsim4_needs_noise_contacts(next.bsim.get()))
            throw Error("E_NOISE_MODEL", next.name + " missing BSIM4 noise contacts");
        for (int j = old.bsim_start; j < old.bsim_start + old.bsim_count; ++j) {
            if (j < first || j >= end) throw Error("E_NOISE_MODEL", old.name + " unexpected contact layout");
            for (int k = next.bsim_start; k < next.bsim_start + next.bsim_count; ++k)
                if (bound.names[k] == c.names[j]) mapped[j-first] = k;
            if (mapped[j-first] < 0) throw Error("E_NOISE_MODEL", c.names[j] + " missing after rebind");
        }
    }
    auto move = [&](int k) {
        if (k < first) return k;
        if (k >= c.size()) throw Error("E_NOISE_MODEL", "Invalid node or branch index");
        return k >= end ? k + shift : mapped[k-first];
    };
    for (size_t i = 0; i < c.devices.size(); ++i) {
        const auto& old = c.devices[i];
        auto& d = bound.devices[i];
        d.branch = move(old.branch);
        d.control = move(old.control);
#ifdef MIRCH_OSDI
        if (d.osdi_count) d.osdi_start = move(old.osdi_start);
        if (d.osdi_binding && !d.osdi_binding->flows.empty()) {
            d.osdi_binding = std::make_shared<OsdiBinding>(*old.osdi_binding);
            for (int& row : d.osdi_binding->flows) row = move(row);
        }
#endif
        if (d.physics_count) d.physics_start = move(old.physics_start);
        if (d.physics && !d.physics->current_inputs.empty()) {
            d.physics = std::make_shared<PhysicsDeviceData>(*old.physics);
            for (auto& input : d.physics->current_inputs) input.second = move(input.second);
        }
    }
    // Physics models cache resolved private and branch indices.
    prepare_physics(bound);
    for (int* row : probes) *row = move(*row);
    for (auto* queries : {&bound.queries, &request.observations})
        for (auto& q : *queries) {
            q.index = move(q.index);
            q.negative = move(q.negative);
        }
    for (auto& s : request.injections) for (auto& path : s.branches) {
        path.positive = move(path.positive);
        path.negative = move(path.negative);
    }
    return result;
}

string bsim_noise_law(const Device& d) {
    return string("BSIM4 ") + mirch_bsim4_version(d.bsim.get());
}

namespace {
struct BsimSpectrum {
    const Device& device;
    double volts[MIRCH_BSIM_MAX]{};
    MirchBsim4Source sources[MIRCH_BSIM_NOISE_MAX]{};
    double last = 0;

    int pin(int k) const {
        if (k < 0 || k >= 4 + device.bsim_count)
            throw Error("E_NOISE_MODEL", device.name + " invalid BSIM4 noise terminal");
        return k < 4 ? device.pin[k] : device.bsim_start + k-4;
    }

    const MirchBsim4Source& sample(int index, double hz) {
        if (hz != last) {
            if (mirch_bsim4_noise(device.bsim.get(), volts, hz, sources))
                throw Error("E_NOISE_MODEL", device.name + " invalid BSIM4 spectrum at " +
                            std::to_string(hz) + " Hz");
            last = hz;
        }
        return sources[index];
    }
};
} // namespace

vector<CurrentNoise> bsim_noise(const Device& d, const Vec& bias, const DCNodes* wide, double first_hz) {
    auto spectrum = std::make_shared<BsimSpectrum>(d);
    for (int k = 0; k < d.bsim_count + 4; ++k)
        spectrum->volts[k] = wide ? wide->drop(spectrum->pin(k),d.pin[2]) : get(bias,spectrum->pin(k));
    vector<CurrentNoise> result;
    for (int k = 0; k < MIRCH_BSIM_NOISE_MAX; ++k) {
        const auto& s = spectrum->sample(k, first_hz);
        if (!s.name) continue;
        vector<NoiseBranch> paths;
        int p = spectrum->pin(s.p), n = spectrum->pin(s.n);
        if (p != n) paths.push_back({p, n, s.pair ? std::sqrt(s.g1) : 1.});
        if (s.pair) {
            int p2 = spectrum->pin(s.p2), n2 = spectrum->pin(s.n2);
            if (p2 != n2) paths.push_back({p2,n2,1.,[spectrum,k](double hz) {
                const auto& current = spectrum->sample(k,hz);
                return std::polar(std::sqrt(current.g2), current.phase);
            }});
        }
        if (paths.empty()) continue;
        result.push_back({d.name+"."+s.name,std::move(paths),
                          [spectrum,k](double hz) { return spectrum->sample(k,hz).psd; }});
        // Slot FLNOIZ (checked in revision.c) is stamped between the
        // fixed D' and S' terminals in both channel directions.
        if (k==9 && (d.kind==Kind::PMOS ? 1. : -1.)*(spectrum->volts[s.p]-spectrum->volts[s.n])>0)
            result.back().frozen_orientation = -1;
    }
    return result;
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
        s.terminal_current(r,current);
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
