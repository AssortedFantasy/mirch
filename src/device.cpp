#include "stamp.hpp"
#include "diode.hpp"
#include "magnetics.hpp"
#include "device_plan.hpp"
#include "event_charge.hpp"
#include "storage.hpp"
#include "level1_bias.hpp"
#include "bipolar.hpp"
#include "compiled_plan.hpp"
#include "dc_balance.hpp"

#include <algorithm>
#include <cmath>

namespace mirch {
namespace {

void add(Vec& v, int row, double value) {
    if (row >= 0) v[row] += value;
}

void add(PartialWriter& a, int row, int col, double value) {
    if (row >= 0 && col >= 0) a.push_back({row, col, value});
}

// Incidence of a branch current (or charge) and one of its partials.
// Eliminate ground and leave summation of entries at tied pins to the solver.
void flow(Vec& v, int p, int n, double value) {
    add(v, p, value);
    add(v, n, -value);
}

void current(DeviceOutput& s, Vec* currents, int p, int n, double value,
             DCBalance* dc = nullptr, double remainder = 0) {
    if (dc) dc->flow(s.f,p,n,value,remainder);
    else flow(s.f, p, n, value);
    if (currents) {
        add(*currents, p, std::abs(value));
        add(*currents, n, std::abs(value));
    }
}

void slope(PartialWriter& a, int p, int n, int col, double value) {
    add(a, p, col, value);
    add(a, n, col, -value);
}

void pair(PartialWriter& a, int p, int n, int cp, int cn, double value) {
    slope(a, p, n, cp, value);
    slope(a, p, n, cn, -value);
}

void capacitor(DeviceOutput& s, const Vec& x, int p, int n, double c, const DCNodes* wide = nullptr) {
    if (p == n || c == 0) return;
    if (!s.split_storage) flow(s.q, p, n, c * (wide ? wide->drop(p,n) : get(x,p)-get(x,n)));
    pair(s.dq, p, n, p, n, c);
}

[[noreturn]] void invalid(const Device& d) {
    throw Error("E_DEVICE", d.origin + " " + d.name +
                " produced a nonfinite value. Check parameters, biases and step size.");
}

void diode(DeviceOutput& s, Vec* currents, const Device& d, int p, int n, double v,
           DiodeData<double> data, DCBalance* dc = nullptr) {
    const auto [is, scale] = data;
    const double z = v / scale;
    const double i = diode_current(is,z);
    const double g = (z < -0.5 ? is * std::exp(z) : i + is) / scale;
    if (!std::isfinite(i) || !std::isfinite(g)) invalid(d);
    current(s, currents, p, n, i, dc);
    pair(s.df, p, n, p, n, g);
}

void mos(DeviceOutput& s, Vec* currents, const Device& d, const Vec& x,
         const DCNodes* wide = nullptr, DCBalance* dc = nullptr) {
    const auto [drain, gate, source, body] = d.pin;
    const auto& m = d.model;
    // Overlap capacitors stay attached to the physical pins on reversal.
    capacitor(s, x, gate, source, m.cgs, wide);
    capacitor(s, x, gate, drain, m.cgd, wide);
    if (drain == source) return;

    // Transform to an n-channel device with nonnegative internal Vds.
    const double sign = d.kind == Kind::NMOS ? 1 : -1;
    const auto [v, over, body_factor, threshold] = level1_bias(d,x,wide);
    const double dir = v < 0 ? -1 : 1;
    const double vd = std::abs(v);

    double i = 0, gm = 0, gds = 0;
    if (over > 0) {
        const double beta = m.kp * (d.w / d.l);
        const double channel = std::min(vd, over);
        const double unmodulated = beta * channel * (over - 0.5 * channel);
        const double modulation = 1 + m.lambda * vd;
        i = unmodulated * modulation;
        gm = beta * channel * modulation;
        gds = beta * (over - channel) * modulation + m.lambda * unmodulated;
    }
    const double gmb = gm * body_factor;
    const double gs = -(gds + gm + gmb);
    if (!std::isfinite(i) || !std::isfinite(gs) || !std::isfinite(over)) invalid(d);
    // Use physical pin order even at cutoff to preserve the matrix pattern.
    current(s, currents, drain, source, sign * dir * i, dc);
    slope(s.df, drain, source, drain, v < 0 ? -gs : gds);
    slope(s.df, drain, source, gate, dir * gm);
    slope(s.df, drain, source, source, v < 0 ? -gds : gs);
    slope(s.df, drain, source, body, dir * gmb);
}

// Keep physical balance and derivative signs in one place. Packed
// operations hoist passive coefficients. Only initial binding emits
// constant Jacobian slots, in exactly the same order as ordinary stamping.
template<bool bind, bool packed, class Op>
void apply(const Circuit& c, const Op& op, const Device& d, const Vec& x, double time, double physics_time,
           DeviceOutput& s, Vec* currents, const DCNodes* wide = nullptr, DCBalance* dc = nullptr) {
    const auto [p, n, cp, cn] = op.pin;
    auto drop = [&](int a, int b) {
        if constexpr (!packed) {
            if (wide) return wide->drop(a,b);
        }
        return get(x,a)-get(x,b);
    };
    auto wide_drop = [&](int a, int b) {
        return wide ? wide->wide_drop(a,b) : DCNodes::Wide(get(x,a)) - get(x,b);
    };
    const double v = drop(p,n);
    switch (op.kind) {
    case Kind::K: {
        // Same dots (first terminals) give positive mutual flux for k>0.
        // Add to Q so a K card may precede either of its two L cards.
        auto [a,b] = d.windings;
        int i = c.devices[a].branch, j = c.devices[b].branch;
        double m = packed ? op.value : mutual_inductance(c,d);
        if (!s.split_storage) {
            s.q[i] -= m * x[j];
            s.q[j] -= m * x[i];
        }
        if constexpr (bind) {
            add(s.dq, i, j, -m);
            add(s.dq, j, i, -m);
        }
        break;
    }
    case Kind::Switch:
        throw Error("E_SWITCH", d.name + " requires a switched operating point or transient.");
    case Kind::T:
        throw Error("E_LINE", d.origin + " " + d.name + " requires delayed line analysis.");
    case Kind::R: {
        if (op.branch >= 0) {
            const int k = op.branch;
            current(s,currents,p,n,x[k],dc);
            s.f[k] = v - d.value*x[k];
            if constexpr (bind) {
                slope(s.df,p,n,k,1);
                add(s.df,k,p,1);
                add(s.df,k,n,-1);
                add(s.df,k,k,-d.value);
            }
            break;
        }
        if (p == n) break;
        double g;
        if constexpr (packed) g = op.value;
        else {
            g = 1 / d.value;
            if (!std::isfinite(g)) invalid(d);
        }
        double i = g * v;
        // Divide by the input resistance before rounding the low part.
        // The binary64 reciprocal itself may lose a weak net conductance.
        double rem = dc && dc->refine_linear ? double(wide_drop(p,n) / d.value - i) : 0;
        current(s, currents, p, n, i, dc, rem);
        if constexpr (bind) pair(s.df, p, n, p, n, g);
        break;
    }
    case Kind::C:
        if (d.source.wave != Wave::DC) capacitor(s, x, p, n, storage(d,physics_time), wide);
        else if constexpr (bind) capacitor(s, x, p, n, op.value, wide);
        else if (!s.split_storage && p != n && op.value != 0) flow(s.q, p, n, op.value*v);
        break;
    case Kind::I:
        if (p != n) current(s, currents, p, n, d.source.at(time, op.value), dc);
        break;
    case Kind::F:
        // Only voltages have refined differences. A controlling current
        // is already an independent signed unknown, even at zero burden.
        if (p != n) {
            current(s, currents, p, n, op.value * x[d.control], dc);
            if constexpr (bind) slope(s.df, p, n, d.control, op.value);
        }
        break;
    case Kind::G:
        if (p != n && cp != cn) {
            double i = op.value * drop(cp,cn);
            double rem = dc && dc->refine_linear ? double(op.value * wide_drop(cp,cn) - i) : 0;
            current(s, currents, p, n, i, dc, rem);
            if constexpr (bind) pair(s.df, p, n, cp, cn, op.value);
        }
        break;
    case Kind::V:
    case Kind::E:
    case Kind::H:
    case Kind::L: {
        const int k = op.branch;
        if (p != n) {
            current(s, currents, p, n, x[k], dc);
            if constexpr (bind) {
                slope(s.df, p, n, k, 1);
                add(s.df, k, p, 1);
                add(s.df, k, n, -1);
            }
        }
        s.f[k] = v;
        if (op.kind == Kind::V) {
            s.f[k] -= d.source.at(time, op.value);
        } else if (op.kind == Kind::H) {
            s.f[k] -= op.value * x[d.control];
            if constexpr (bind) add(s.df, k, d.control, -op.value);
        } else if (op.kind == Kind::E) {
            s.f[k] -= op.value * drop(cp,cn);
            if constexpr (bind) {
                add(s.df, k, cp, -op.value);
                add(s.df, k, cn, op.value);
            }
        } else {
            // v - d(L i)/dt = 0
            double l = d.source.wave == Wave::DC ? op.value : storage(d,physics_time);
            if (!s.split_storage) s.q[k] -= l * x[k];
            if (bind || d.source.wave != Wave::DC) add(s.dq, k, k, -l);
        }
        break;
    }
    case Kind::NPN:
    case Kind::PNP:
        stamp_bipolar(d, x, s, currents, wide);
        break;
    case Kind::D:
        if (p != n) {
            if constexpr (packed) diode(s, currents, d, p, n, v, {op.value, op.scale}, dc);
            else diode(s, currents, d, p, n, v, diode_data(d.model, c.opt.temp_c), dc);
        }
        break;
    case Kind::NMOS:
    case Kind::PMOS:
#ifdef MIRCH_OSDI
        if (d.model.uses_osdi()) {
            stamp_osdi(d, x, s, currents, wide);
            break;
        }
#endif
#ifdef MIRCH_BSIM4
        if (d.model.level == 54) {
            stamp_bsim(d, x, s, currents, wide);
            break;
        }
#endif
        if (d.model.level == 2) {
            stamp_physics_device(d, c.opt.temp_c, x, physics_time, s, currents);
            break;
        }
        if (d.model.level != 1)
            throw Error("E_MODEL", d.origin + " " + d.name + " unsupported MOS level " +
                        std::to_string(d.model.level));
        mos(s, currents, d, x, wide, dc);
        break;
    case Kind::OSDI:
#ifdef MIRCH_OSDI
        stamp_descriptor(d, x, s, currents, physics_time, c.opt.analysis);
        break;
#else
        throw Error("E_MODEL", "N devices require OSDI support.");
#endif
    case Kind::Physics:
        stamp_physics_device(d, c.opt.temp_c, x, physics_time, s, currents, wide);
        break;
    }
}

void begin(const Circuit& c, System& s, Vec* currents) {
    if (currents) currents->assign(c.nodes, 0);
    s.f.assign(c.size(), 0);
    s.q.assign(c.size(), 0);
}

void finish(const Circuit& c, const System& s) {
    for (int i = 0; i < c.size(); ++i)
        if (!std::isfinite(s.f[i]) || !std::isfinite(s.q[i]))
            throw Error("E_DEVICE", "Nonfinite balance at " + c.names[i] +
                        ". Check connected devices and biases.");
}

void assemble(const Circuit& c, const Vec& x, double time, System& s, Vec* currents,
              const DCNodes* wide, DCBalance* dc = nullptr, Vec* model_scale = nullptr) {
    s.layout.reset();
    s.csc.reset();
    begin(c,s,currents);
    s.df.clear();
    s.dq.clear();
    DeviceOutput out(s);
    out.balance = dc;
    if (model_scale) model_scale->assign(c.nodes,0);
    for (const auto& d : c.devices) {
        auto first = s.df.size();
        apply<true,false>(c,d,d,x,time,time,out,currents,wide,dc);
        if (model_scale && wide && (d.kind == Kind::NMOS || d.kind == Kind::PMOS) &&
            (d.model.level == 54 || d.model.uses_osdi())) {
            // Only compact-device terms. Counting the much larger 1/R
            // of a supply contact here could conceal its whole load.
            for (size_t k=first; k<s.df.size(); ++k) {
                auto [i,j,g] = s.df[k];
                // Branch unknowns have no entry in the voltage accumulator.
                if (i < 0 || i >= c.nodes || j < 0 || j >= c.nodes) continue;
                // Wide loads center the binary64 compact evaluation
                // on the source. This matters when the external drain
                // is near ground but the PMOS input to the model is not.
                double bias = std::max(std::abs(x[j]),std::abs(wide->drop(j,d.pin[2])));
                (*model_scale)[i] += std::abs(g)*bias;
            }
        }
    }
    finish(c,s);
}

} // namespace

// Reuse the exact transient device stamp for individual charge snapshots.
void event_stamp(const Circuit& c, const Device& d, const Vec& x, System& s) {
    DeviceOutput out(s);
    apply<true,false>(c,d,d,x,0,0,out,nullptr,nullptr,nullptr);
}

void stamp(const Circuit& c, const Vec& x, double time, System& s, Vec* currents) {
    assemble(c,x,time,s,currents,nullptr);
}

void stamp_refined(const Circuit& c, const Vec& x, const DCNodes& wide, System& s, Vec& currents) {
    assemble(c,x,0,s,&currents,&wide);
}

void stamp_currents(const Circuit& c, const Vec& x, double time, System& s, DCBalance* balance) {
    if (balance) balance->reset_nodes();
    assemble(c,x,time,s,nullptr,nullptr,balance);
    if (balance) {
        balance->finish_nodes(s.f);
        finish(c,s);
    }
}

void stamp_dc(const Circuit& c, const Vec& x, const DCNodes* wide, System& s, Vec& currents,
              DCBalance* dc, Vec* model_scale) {
    assemble(c,x,0,s,&currents,wide,dc,model_scale);
}

DevicePlan::DevicePlan(const Circuit& c) : circuit(c) {
#if defined(MIRCH_BSIM4) || defined(MIRCH_OSDI)
    // This radius controls the work spent on initial Newton corrections
    // only. It cannot certify the error of an arbitrary compact law.
    prediction.radius = std::min(1e-5,std::sqrt(1e-4*c.opt.atol));
    // Match nominal second and third order remainders on a 25 mV
    // voltage scale. This is a work heuristic, never an error test.
    prediction.smooth_radius = std::cbrt(.025*prediction.radius*prediction.radius);
#endif
    program.reserve(c.devices.size());
    for (const auto& d : c.devices) {
        double value = d.value;
        if (d.kind == Kind::R && d.pin[0] != d.pin[1]) {
            value = 1 / value;
            if (!std::isfinite(value)) invalid(d);
        }
        if (d.kind == Kind::K) value = mutual_inductance(c,d);
        auto& op = program.emplace_back(d.kind,0,0,d.pin,d.branch,value,0.,&d);
        if (d.kind == Kind::D) {
            auto data = diode_data(d.model, c.opt.temp_c);
            op.value = data.is;
            op.scale = data.scale;
        }
    }
}

void DevicePlan::split_storage() {
    storage.clear();
    mutual_storage.clear();
    if (std::any_of(circuit.devices.begin(), circuit.devices.end(), driven_storage)) return;
    for (const auto& d : circuit.devices) {
        auto [p,n,u,v] = d.pin;
        auto cap = [&](int i, int j, double c) {
            if (i != j && c != 0) storage.push_back({i,j,c});
        };
        if (d.kind == Kind::C) cap(p,n,d.value);
        if (d.kind == Kind::L) storage.push_back({d.branch,-1,-d.value});
        // A very short step can change M*i by less than one ulp of
        // its DC bias. Apply M and L to the same saved increments.
        if (d.kind == Kind::K) {
            auto [a,b] = d.windings;
            int i = circuit.devices[a].branch, j = circuit.devices[b].branch;
            double m = mutual_inductance(circuit,d);
            mutual_storage.push_back({i,j,-m});
            mutual_storage.push_back({j,i,-m});
        }
        if ((d.kind == Kind::NMOS || d.kind == Kind::PMOS) && d.model.level == 1) {
            cap(n,u,d.model.cgs);
            cap(n,p,d.model.cgd);
        }
    }
}

void DevicePlan::add_storage(const Vec& x, Vec& q) const {
    for (auto [p,n,value] : storage)
        flow(q,p,n,value * (get(x,p)-get(x,n)));
    for (auto [i,j,m] : mutual_storage) q[i]+=m*x[j];
}

void stamp_builtin_nonlinear(const Device& d, double temp_c, const Vec& x, DeviceOutput& out, Vec* currents) {
    if (d.kind == Kind::D) {
        const auto [p, n, cp, cn] = d.pin;
        diode(out, currents, d, p, n, get(x,p) - get(x,n), diode_data(d.model, temp_c));
    } else
        mos(out, currents, d, x);
}

DevicePlan::~DevicePlan() = default;

CompiledPlan& DevicePlan::compiled() {
    if (!compiled_) compiled_ = std::make_unique<CompiledPlan>(circuit);
    return *compiled_;
}

void DevicePlan::evaluate_direct(const Vec& x, double source_time, double physics_time,
                                 System& sys, Vec* currents, bool include_dq) {
    compiled().evaluate_direct(x, source_time, physics_time, sys, currents, include_dq);
}

void DevicePlan::evaluate(const Vec& x, double time, double physics_time, System& s,
                          Vec* currents, DCBalance* balance, [[maybe_unused]] const System* predictor) {
    s.csc.reset();
    begin(circuit,s,currents);
#if defined(MIRCH_BSIM4) || defined(MIRCH_OSDI)
    // A rejected step or a clipped observation can leave the task biases
    // at a different point from the accepted derivatives. Match both
    // buffers before reuse and invalidate on any failed or predicted stamp.
    prediction.base = predictor && prediction.radius > 0 && last_df &&
                      predictor->df.data() == last_df && predictor->dq.data() == last_dq &&
                      predictor->layout == layout && predictor->df.size() == template_f.size() &&
                      predictor->dq.size() == template_q.size() ? predictor : nullptr;
    last_df = last_dq = nullptr;
#endif
    if (layout) {
        if (s.layout != layout) {
            s.df = template_f;
            s.dq = template_q;
            s.layout = layout;
        }
#if defined(MIRCH_BSIM4) || defined(MIRCH_OSDI)
        if (s.df.size() != template_f.size() || s.dq.size() != template_q.size())
            throw Error("E_PATTERN", "Prepared derivative storage changed size.");
#endif
#ifdef MIRCH_BSIM4
        size_t slot = 0;
        if (bsim) evaluate_bsim(*bsim, x, s);
#endif
#ifdef MIRCH_OSDI
        size_t cmg_slot = 0;
        if (osdi) evaluate_osdi(*osdi, x, s);
#endif
        DeviceOutput out(s,true);
        out.split_storage = !storage.empty();
        for (const auto& op : program) {
            out.df.advance(op.fixed_f);
            out.dq.advance(op.fixed_q);
#ifdef MIRCH_BSIM4
            if (bsim && (op.kind == Kind::NMOS || op.kind == Kind::PMOS) &&
                op.device->model.level == 54) {
                collect_bsim(*bsim, slot++, *op.device, out, currents);
                continue;
            }
#endif
#ifdef MIRCH_OSDI
            if (osdi && (op.kind == Kind::NMOS || op.kind == Kind::PMOS) &&
                op.device->model.uses_osdi()) {
                collect_osdi(*osdi, cmg_slot++, out, currents);
                continue;
            }
#endif
            apply<false,true>(circuit,op,*op.device,x,time,physics_time,out,currents,nullptr,balance);
        }
        if (out.df.size()!=s.df.size() || out.dq.size()!=s.dq.size())
            throw Error("E_PATTERN","Device evaluation did not visit every derivative.");
    } else {
        // Record at a real operating state. No speculative zero-bias
        // evaluations, and no assumption that a nonzero stays nonzero.
        s.layout.reset();
        s.df.clear();
        s.dq.clear();
        DeviceOutput out(s);
        out.split_storage = !storage.empty();
        auto next = std::make_shared<JacobianLayout>();
#ifdef MIRCH_BSIM4
        bsim.reset();
#endif
#ifdef MIRCH_OSDI
        osdi.reset();
#endif
        for (auto& op : program) {
            const size_t f = s.df.size(), q = s.dq.size();
            apply<true,true>(circuit,op,*op.device,x,time,physics_time,out,currents,nullptr,balance);
#ifdef MIRCH_BSIM4
            if (op.device->model.level == 54) bind_bsim(bsim, *op.device, x, s, f, q, prediction);
#endif
#ifdef MIRCH_OSDI
            if (op.device->osdi) bind_osdi(osdi, *op.device, s, f, q, prediction);
#endif
            bool fixed = op.kind == Kind::R || op.kind == Kind::C || op.kind == Kind::L ||
                         op.kind == Kind::V || op.kind == Kind::E || op.kind == Kind::G ||
                         op.kind == Kind::F || op.kind == Kind::H || op.kind == Kind::K;
            if (fixed) {
                op.fixed_f = s.df.size()-f;
                if (!driven_storage(*op.device)) op.fixed_q = s.dq.size()-q;
            }
            next->fixed_df.resize(s.df.size(),fixed);
            // Level 1 has nonlinear channel current but only fixed
            // gate overlap capacitors, even at source/drain reversal.
            bool overlap = (op.kind == Kind::NMOS || op.kind == Kind::PMOS) &&
                           op.device->model.level == 1;
            next->fixed_dq.resize(s.dq.size(),overlap || (fixed && !driven_storage(*op.device)));
        }
#if defined(MIRCH_BSIM4) && defined(MIRCH_OSDI)
        if (bsim && osdi) start_mixed(*bsim,osdi,circuit);
        else
#endif
        {
#ifdef MIRCH_BSIM4
            if (bsim) start_bsim(*bsim, circuit);
#endif
#ifdef MIRCH_OSDI
            if (osdi) start_osdi(*osdi, circuit);
#endif
        }
        template_f = s.df;
        template_q = s.dq;
        layout = std::move(next);
        s.layout = layout;
    }
    finish(circuit,s);
#if defined(MIRCH_BSIM4) || defined(MIRCH_OSDI)
    if (!prediction.base) {
        last_df = s.df.data();
        last_dq = s.dq.data();
    }
    prediction.base = nullptr;
#endif
}
} // namespace mirch
