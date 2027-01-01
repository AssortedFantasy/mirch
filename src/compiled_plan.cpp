#include "junction_diode.hpp"
#include "compiled_plan.hpp"
#include "wide_float.hpp"
#include "stamp.hpp"
#include "vswitch.hpp"
#include "dc.hpp"
#include "dc_balance.hpp"
#include "magnetics.hpp"
#include "bipolar_base.hpp"
#include "diode.hpp"
#include "device_plan.hpp"
#include "private_nodes.hpp"

#include <algorithm>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstring>
#include <map>
#include <numeric>
#include <unordered_map>

namespace mirch {

bool use_compiled_plan(const Circuit& c) {
    bool any = false;
    for (const auto& d : c.devices) {
        if ((d.kind == Kind::C || d.kind == Kind::L) && d.source.wave != Wave::DC) return false;
        if (d.kind == Kind::OSDI || d.kind == Kind::Switch || d.kind == Kind::T ||
            (d.kind == Kind::R && d.branch >= 0)) return false;
        if ((d.kind == Kind::NMOS || d.kind == Kind::PMOS) &&
            (d.model.level == 54 || d.model.uses_osdi())) return false;
        any |= bool(d.physics);
    }
    return any;
}

int CscPattern::find_slot(int r, int c) const {
    if (r < 0 || c < 0 || c >= n) return -1;
    auto lo = row.begin() + col[c];
    auto hi = row.begin() + col[c + 1];
    auto it = std::lower_bound(lo, hi, r);
    if (it == hi || *it != r) return -1;
    return static_cast<int>(it - row.begin());
}

void resolve_physics_pins(const Device& d, std::vector<int>& pins_out) {
    pins_out.clear();
    if (!d.physics || !d.physics->model) return;
    const auto& m = *d.physics->model;
    int ext_idx = 0;
    int int_idx = 0;
    pins_out.reserve(m.ports.size());
    for (const auto& port : m.ports) {
        if (port.is_branch) {
            pins_out.push_back(d.branch);
        } else if (port.is_internal) {
            pins_out.push_back(d.physics_start >= 0 ? d.physics_start + int_idx++ : -1);
        } else {
            pins_out.push_back(ext_idx < 4 ? d.pin[ext_idx] : d.physics->extra_pins.at(ext_idx - 4));
            ++ext_idx;
        }
    }
    for (auto [port,branch] : d.physics->current_inputs) pins_out.at(port) = branch;
}

// Instance edits and programmatic bindings bypass the deck parser.
// Check the joint constraint before mutating a cached lane.
static bool valid_coil(const Vec& p) {
    return p[0] > 0 && p[1] > 0 && p[2] >= 0 && p[3] >= 0 && p[3] <= p[0] &&
           std::all_of(p.begin(),p.begin()+4,[](double x){return std::isfinite(x);});
}

void prepare_physics(Circuit& c) {
    std::vector<std::string> internal_names;
    const double temp_k = c.opt.temp_c + 273.15;
    for (auto& d : c.devices) {
        if (!d.physics || !d.physics->model) continue;
        if (!d.physics.unique()) d.physics = std::make_shared<PhysicsDeviceData>(*d.physics);
        const auto& m = *d.physics->model;
        if (d.physics->params.size() != m.params.size())
            throw Error("E_MODEL", d.name + " requires the complete parameter vector for " + m.id);
        if (&m == &sat_inductor_model() && !valid_coil(d.physics->params))
            throw Error("E_RANGE", d.name + " requires l0, isat > 0, rser >= 0 and 0 <= lsat <= l0");
        if (m.temp_k_param >= 0)
            d.physics->params[m.temp_k_param] = temp_k;
        if (&m == &jfet_model()) bind_jfet_temperature(d, temp_k);
        const int n_int = m.num_internal_nodes();
        if (n_int > 0 && d.physics_start < 0) {
            d.physics_start = c.nodes + static_cast<int>(internal_names.size());
            d.physics_count = n_int;
            for (const auto& port : m.ports) {
                if (port.is_internal)
                    internal_names.push_back("@" + d.name + "[" + port.name + "]");
            }
        }
    }
    append_private_nodes(c, internal_names);
    for (auto& d : c.devices) {
        if (d.physics && d.physics->model)
            resolve_physics_pins(d, d.physics->resolved_pins);
    }
}

PhysicsDeviceData make_level1_mos_data(const Device& d, double temp_c) {
    const auto& m = level1_mos_model();
    PhysicsDeviceData data;
    data.model = &m;
    data.model_name = d.model.name;
    data.params.resize(m.params.size(), 0.0);
    data.params[0] = (d.kind == Kind::PMOS) ? -1.0 : 1.0;
    data.params[1] = d.model.vto;
    data.params[2] = d.model.kp;
    data.params[3] = d.model.lambda;
    data.params[4] = d.model.gamma;
    data.params[5] = d.model.phi;
    data.params[6] = d.model.cgs;
    data.params[7] = d.model.cgd;
    data.params[8] = d.w;
    data.params[9] = d.l;
    data.params[m.temp_k_param] = temp_c + 273.15;
    data.resolved_pins = {d.pin[0], d.pin[1], d.pin[2], d.pin[3]};
    return data;
}

PhysicsDeviceData make_shockley_diode_data(const Device& d, double temp_c) {
    const auto& m = shockley_diode_model();
    PhysicsDeviceData data;
    data.model = &m;
    data.model_name = d.model.name;
    data.params.resize(m.params.size(), 0.0);
    const auto& card = d.model.diode();
    data.params[0] = card.is;
    data.params[1] = card.n;
    data.params[2] = card.eg;
    data.params[3] = card.xti;
    data.params[4] = card.tnom;
    data.params[m.temp_k_param] = temp_c + 273.15;
    data.resolved_pins = {d.pin[0], d.pin[1]};
    return data;
}

const PhysicsModelProps& physics_model_props(const PhysicsModel& model) {
    static thread_local std::unordered_map<std::string, PhysicsModelProps> cache;
    auto it = cache.find(model.id);
    if (it != cache.end()) return it->second;

    KernelCompileSpec spec;
    const int np = model.num_ports();
    spec.port_class.resize(np);
    std::iota(spec.port_class.begin(), spec.port_class.end(), 0);
    spec.need_row.assign(np, 1);
    spec.need_q = true;
    spec.need_derivatives = true;
    CompiledKernel k = compile_kernel(model, spec);

    PhysicsModelProps props;
    props.is_linear = k.is_linear;
    props.has_charge = k.has_charge;
    props.has_nonlinear_charge = k.has_nonlinear_charge;
    props.has_time_varying_charge = k.has_time_varying_charge;
    props.has_static_gate_path = k.has_static_gate_path;
    for (const auto& o : k.out_df) props.df_sparsity.emplace_back(o.row, o.col);
    for (const auto& o : k.out_dq) props.dq_sparsity.emplace_back(o.row, o.col);
    auto [res, _] = cache.emplace(model.id, std::move(props));
    return res->second;
}

namespace {

// Cached unspecialized full kernel for legacy stamp_physics_device() / AC / checks.
const CompiledKernel& cached_unspecialized_kernel(const PhysicsModel& model) {
    static thread_local std::unordered_map<std::string, CompiledKernel> cache;
    auto it = cache.find(model.id);
    if (it != cache.end()) return it->second;
    KernelCompileSpec spec;
    const int np = model.num_ports();
    spec.port_class.resize(np);
    std::iota(spec.port_class.begin(), spec.port_class.end(), 0);
    spec.need_row.assign(np, 1);
    spec.need_q = true;
    spec.need_derivatives = true;
    auto [res, _] = cache.emplace(model.id, compile_kernel(model, spec));
    return res->second;
}

[[noreturn]] void device_invalid(const Device& d) {
    if (d.physics && d.physics->constitutive)
        throw Error("E_STORAGE", d.origin + " " + d.name +
                    " requires finite Q or Flux with positive finite differential storage.");
    if (d.physics && d.physics->behavior)
        throw Error("E_DEVICE", d.origin + " " + d.name +
                    " produced a nonfinite behavioral value or slope. Check the active branch"
                    " for division by zero, overflow and invalid power or function arguments.");
    throw Error("E_DEVICE", d.origin + " " + d.name +
                " produced a nonfinite value. Check parameters, biases and step size.");
}

// Build a CscPattern from fixed triplets and dynamic coordinate lists.
std::shared_ptr<CscPattern> build_csc_pattern(
    int n,
    const std::vector<Entry>& fixed_f,
    const std::vector<Entry>& fixed_q,
    const std::vector<std::pair<int, int>>& dyn_f_coords,
    const std::vector<std::pair<int, int>>& dyn_q_coords) {
    auto pat = std::make_shared<CscPattern>();
    pat->n = n;
    pat->col.assign(n + 1, 0);

    std::vector<std::vector<int>> col_rows(n);
    auto record = [&](int r, int c) {
        if (r < 0 || c < 0 || r >= n || c >= n)
            throw Error("E_INDEX", "matrix entry outside the linear system");
        col_rows[c].push_back(r);
    };
    for (const auto& e : fixed_f) record(e.row, e.col);
    for (const auto& e : fixed_q) record(e.row, e.col);
    for (auto [r, c] : dyn_f_coords) record(r, c);
    for (auto [r, c] : dyn_q_coords) record(r, c);

    for (int j = 0; j < n; ++j) {
        auto& v = col_rows[j];
        std::sort(v.begin(), v.end());
        v.erase(std::unique(v.begin(), v.end()), v.end());
        pat->col[j] = static_cast<int>(pat->row.size());
        pat->row.insert(pat->row.end(), v.begin(), v.end());
    }
    pat->col[n] = static_cast<int>(pat->row.size());
    const size_t nnz = pat->row.size();

    // Row view & single-coefficient explicit constraints (identical to Linear::Matrix).
    pat->starts.assign(n + 1, 0);
    for (int r : pat->row) ++pat->starts[r + 1];
    std::partial_sum(pat->starts.begin(), pat->starts.end(), pat->starts.begin());
    pat->products.resize(nnz);
    std::vector<int> pos = pat->starts;
    for (int j = 0; j < n; ++j)
        for (int t = pat->col[j]; t < pat->col[j + 1]; ++t)
            pat->products[pos[pat->row[t]]++] = {j, t};

    for (int i = 0; i < n; ++i) {
        if (pat->starts[i + 1] - pat->starts[i] == 1) {
            auto [j, slot] = pat->products[pat->starts[i]];
            pat->constraints.push_back({i, j, slot});
        }
    }

    // Fixed terms scatter in device order. Opposite contributions
    // can cancel both the main coefficient and its compensation.
    // Preserve any bits lost from the second addition until the
    // complete slot is known, without an expansion per matrix entry.
    std::vector<uint32_t> mult_f(nnz, 0), mult_q(nnz, 0);
    auto gather = [&](const auto& entries, Vec& base, Vec& norm, auto& count) {
        base.assign(nnz,0);
        norm.assign(nnz,0);
        Vec low(nnz);
        std::unordered_map<int,detail::Expansion> lost;
        for (const auto& e : entries) {
            int t = pat->find_slot(e.row,e.col);
            double sum = base[t]+e.value;
            double tail = detail::add_tail(base[t],e.value,sum);
            double next = low[t]+tail;
            if (double extra = detail::add_tail(low[t],tail,next)) lost[t].add(extra);
            base[t] = sum;
            low[t] = next;
            norm[t] += std::abs(e.value);
            ++count[t];
        }
        for (auto& [t,extra] : lost) {
            extra.add(low[t]);
            extra.add(base[t]);
            base[t] = extra.value();
            low[t] = 0;
        }
        for (size_t t=0; t<nnz; ++t) base[t] += low[t];
    };
    gather(fixed_f,pat->fixed_f,pat->fixed_f_abs,mult_f);
    gather(fixed_q,pat->fixed_q,pat->fixed_q_abs,mult_q);

    std::vector<uint8_t> is_dyn_f(nnz, 0), is_dyn_q(nnz, 0);
    for (auto [r, c] : dyn_f_coords) {
        int s = pat->find_slot(r, c);
        is_dyn_f[s] = 1;
        ++mult_f[s];
    }
    for (auto [r, c] : dyn_q_coords) {
        int s = pat->find_slot(r, c);
        is_dyn_q[s] = 1;
        ++mult_q[s];
    }

    pat->slot_high_mult.assign(nnz, 0);
    for (int j = 0; j < n; ++j) {
        for (int t = pat->col[j]; t < pat->col[j + 1]; ++t) {
            if (is_dyn_f[t]) pat->dyn_f_slots.push_back(t);
            if (is_dyn_q[t]) pat->dyn_q_slots.push_back(t);
            if (is_dyn_f[t] || is_dyn_q[t]) {
                pat->dynamic.push_back({t, j});
                if (mult_f[t] >= 3 || mult_q[t] >= 3) {
                    pat->slot_high_mult[t] = 1;
                    pat->has_high_mult = true;
                }
            } else if (mult_q[t]) {
                pat->scaled.push_back({t, j});
            }
        }
    }
    return pat;
}

inline void add_vec(Vec& v, int r, double val) {
    if (r >= 0) v[r] += val;
}

inline void flow_vec(Vec& v, int p, int n, double val) {
    if (p >= 0) v[p] += val;
    if (n >= 0) v[n] -= val;
}

inline void flow_current(Vec& f, Vec* currents, DCBalance* balance, int p, int n,
                         double val, double rem = 0) {
    if (balance) balance->flow(f,p,n,val,rem);
    else flow_vec(f,p,n,val);
    if (currents) {
        add_vec(*currents,p,std::abs(val));
        add_vec(*currents,n,std::abs(val));
    }
}

void push_pair(std::vector<Entry>& out, int p, int n, int cp, int cn, double v) {
    if (p >= 0 && cp >= 0) out.push_back({p, cp, v});
    if (n >= 0 && cp >= 0) out.push_back({n, cp, -v});
    if (p >= 0 && cn >= 0) out.push_back({p, cn, -v});
    if (n >= 0 && cn >= 0) out.push_back({n, cn, v});
}

// Kernel grouping key: identical model, identical Stage-1 dead features, identical Stage-2 pin topology & rail values.
struct GroupKey {
    std::string model_id;
    std::vector<uint8_t> fix_param;
    std::vector<uint64_t> fix_param_bits;
    std::vector<int> port_class;
    std::vector<uint64_t> rail_bits;
    std::vector<uint8_t> need_row;
    bool operator<(const GroupKey& o) const {
        return std::tie(model_id, fix_param, fix_param_bits, port_class, rail_bits, need_row) <
               std::tie(o.model_id, o.fix_param, o.fix_param_bits, o.port_class, o.rail_bits, o.need_row);
    }
};

struct KernelGroup {
    const PhysicsModel* model = nullptr;
    CompiledKernel kernel;
    SoaBatchData batch;
    std::vector<size_t> device_indices;
    std::vector<std::vector<int>> inst_pins; // [lane][port] -> global node/branch index
    std::vector<std::vector<double>> inst_params; // [lane][param] -> raw params (for fast Stage 2/3 re-hoisting)

    // Pre-computed flat gather indices: gather_pins[live_var * count + lane]
    std::vector<int> gather_pins;
    // Pre-computed flat scatter indices for F, Q, dQ_dt: [out_idx * count + lane] -> global row
    std::vector<int> scatter_f_row;
    std::vector<int> scatter_q_row;
    std::vector<int> scatter_dqdt_row;
    // Pre-computed Direct-to-CSC scatter slot indices: [out_idx * count + lane] -> CSC slot (-1 if skipped)
    std::vector<int> scatter_df_slot;
    std::vector<int> scatter_dq_slot;
    // Split outputs into dynamic vs hoisted/const for zero-branch scatter.
    std::vector<size_t> dyn_df_indices;
    std::vector<size_t> dyn_dq_indices;

    void bind_csc_slots(const CscPattern& pat) {
        const int M = static_cast<int>(device_indices.size());
        scatter_df_slot.assign(kernel.out_df.size() * M, -1);
        scatter_dq_slot.assign(kernel.out_dq.size() * M, -1);
        dyn_df_indices.clear();
        dyn_dq_indices.clear();
        for (size_t oi = 0; oi < kernel.out_df.size(); ++oi) {
            const auto& o = kernel.out_df[oi];
            if (!o.is_const && !o.is_hoisted) dyn_df_indices.push_back(oi);
            for (int i = 0; i < M; ++i) {
                int r = inst_pins[i][o.row];
                int c = inst_pins[i][o.col];
                if (r >= 0 && c >= 0)
                    scatter_df_slot[oi * M + i] = pat.find_slot(r, c);
            }
        }
        for (size_t oi = 0; oi < kernel.out_dq.size(); ++oi) {
            const auto& o = kernel.out_dq[oi];
            if (!o.is_const && !o.is_hoisted) dyn_dq_indices.push_back(oi);
            for (int i = 0; i < M; ++i) {
                int r = inst_pins[i][o.row];
                int c = inst_pins[i][o.col];
                if (r >= 0 && c >= 0)
                    scatter_dq_slot[oi * M + i] = pat.find_slot(r, c);
            }
        }
    }
};

struct PassiveR { int p, n; double g, resistance; };
struct PassiveC { int p, n; double c; bool split; };
struct PassiveL { int p, n, branch; double l; };
struct PassiveV { int p, n, branch; double value; const Device* d; };
struct PassiveI { int p, n; double value; const Device* d; };
struct PassiveG { int p, n, cp, cn; double gm; };
struct PassiveE { int p, n, cp, cn, branch; double gain; };

struct OpaqueEntry {
    size_t dev_idx;
    const Device* d;
    std::vector<int> df_slots;
    std::vector<int> dq_slots;
};

} // namespace

struct CompiledPlan::Impl {
    const Circuit& circuit;
    CompiledPlanOptions opt;
    SimdBackend backend;

    // Pure DC rails folded into Stage 2 constants (checked O(#rails) on each eval!).
    std::vector<std::pair<int, double>> folded_rails;
    std::unique_ptr<Impl> fallback_unfolded; // Lazily created only if x[rail] != rail_val!

    // Packed linear passives (constant derivatives live exclusively in CscPattern::fixed_f/q!).
    std::vector<PassiveR> resistors;
    std::vector<PassiveC> capacitors;
    std::vector<PassiveL> inductors;
    Entries mutual; // off-diagonal dQ/dI, also used for flux and transpose products
    std::vector<PassiveV> vsources;
    std::vector<PassiveI> isources;
    std::vector<PassiveG> vccs;
    std::vector<PassiveE> vcvs;

    // Compiled IR SIMD groups + map from device index -> (group_idx, lane_idx).
    std::vector<KernelGroup> groups;
    std::vector<std::pair<int, int>> dev_to_group_lane;

    // Opaque / fallback legacy devices (BSIM4, OSDI, Bipolar).
    std::vector<OpaqueEntry> opaques;
    bool csc_ready = false;

    // Pre-extracted fixed triplets (retained if opaque devices delay CscPattern finalization).
    std::vector<Entry> fixed_f_entries, fixed_q_entries;
    size_t passive_f = 0, passive_q = 0;
    std::vector<std::pair<int, int>> dyn_f_coords, dyn_q_coords;

    std::shared_ptr<CscPattern> pattern;
    // Allocated lazily for circuits with potentially weak returns.
    std::shared_ptr<const JacobianLayout> contact_layout;
    vector<int> contact_column;
    SimdWorkspace ws;
    Vec comp_f, comp_q; // Neumaier compensation scratch (only allocated if pattern->has_high_mult)

    bool has_nl = false;
    bool has_nl_q = false;
    bool has_tv_q = false;
    CompilerStats cstats;

    // Damping hints collected across all IR instances.
    struct ResolvedHint {
        DampingHint hint;
        int pin_p = -1;
        int pin_n = -1;
    };
    std::vector<ResolvedHint> damping_hints;

    // Model hints can depend on temperature, e.g. the reverse knee
    // of a junction with nonzero TCV. Read the same lane used for F/Q.
    void refresh_damping() {
        damping_hints.clear();
        std::vector<DampingHint> local;
        for (const auto& g : groups) if (g.model->damping) {
            for (size_t lane = 0; lane < g.inst_params.size(); ++lane) {
                local.clear();
                g.model->damping(g.inst_params[lane],local);
                auto pin = [&](int i) { return i < 0 ? -1 : g.inst_pins[lane].at(i); };
                for (const auto& h : local)
                    damping_hints.push_back({h,pin(h.pin_p),pin(h.pin_n)});
            }
        }
    }

    Impl(const Circuit& c, CompiledPlanOptions options)
        : circuit(c), opt(options),
          backend(select_backend(options.backend)),
          dev_to_group_lane(c.devices.size(), {-1, -1}) {
        using Clock = std::chrono::steady_clock;
        const auto t_start = Clock::now();

        // 1. Detect pure grounded DC voltage rails for circuit-coupled Stage 2 folding.
        std::unordered_map<int, double> rail_map;
        if (opt.fold_dc_rails) {
            std::unordered_map<int, int> rail_count;
            for (const auto& d : c.devices) {
                if (d.kind == Kind::V && d.source.wave == Wave::DC &&
                    (d.pin[0] < 0) != (d.pin[1] < 0)) {
                    int node = std::max(d.pin[0], d.pin[1]);
                    double v = d.pin[0] >= 0 ? d.value : -d.value;
                    if (++rail_count[node] == 1) rail_map[node] = v;
                    else rail_map.erase(node); // Conflicting sources: do not fold!
                }
            }
            // Do not fold a node connected to an inductor (DC short could alter rail during init).
            for (const auto& d : c.devices) {
                if (d.kind == Kind::L ||
                    (d.kind == Kind::Physics && d.physics && d.physics->model &&
                     d.physics->model->num_branches() > 0)) {
                    rail_map.erase(d.pin[0]);
                    rail_map.erase(d.pin[1]);
                }
            }
            for (auto [node, val] : rail_map) folded_rails.emplace_back(node, val);
            std::sort(folded_rails.begin(), folded_rails.end());
        }

        // 2. Partition all circuit devices into passives, IR-compiled groups, and opaques.
        struct PendingInst {
            size_t dev_idx;
            const PhysicsModel* model;
            std::vector<int> pins;
            std::vector<double> params;
            KernelCompileSpec spec;
        };
        std::map<GroupKey, std::vector<PendingInst>> buckets;

        auto enqueue_ir = [&](size_t dev_idx, const PhysicsModel& model,
                              std::vector<int> pins, std::vector<double> params) {
            const int np = model.num_ports();
            if (pins.size() != model.ports.size() || params.size() != model.params.size() ||
                std::any_of(pins.begin(), pins.end(), [&](int pin){ return pin < -1 || pin >= c.size(); }))
                throw Error("E_MODEL", c.devices.at(dev_idx).name + " has an invalid " + model.id + " binding");
            if (&model == &sat_inductor_model() && !valid_coil(params))
                throw Error("E_RANGE", c.devices.at(dev_idx).name + " has invalid saturating inductor parameters");
            for (int i=0; i<np; ++i)
                if (pins[i] == -1 && (model.ports[i].is_internal || model.ports[i].is_branch))
                    throw Error("E_MODEL", c.devices.at(dev_idx).name + " needs private node or branch setup");
            KernelCompileSpec spec;
            spec.fix_param.assign(model.params.size(), 0);
            spec.fix_param_val.assign(model.params.size(), 0.0);
            for (size_t p = 0; p < model.params.size(); ++p) {
                const auto& desc = model.params[p];
                if (desc.name == "sign") {
                    spec.fix_param[p] = 1;
                    spec.fix_param_val[p] = params[p];
                } else if (desc.stage == Stage::Model && params[p] == 0.0) {
                    // Stage 1 dead-feature elimination: zero model params fold away completely!
                    spec.fix_param[p] = 1;
                    spec.fix_param_val[p] = 0.0;
                } else if (desc.name == "rser" && params[p] == 0.0) {
                    spec.fix_param[p] = 1;
                    spec.fix_param_val[p] = 0.0;
                }
            }

            // Stage 2 topology specialization: ground (-1), folded DC rail (-2), tied pins!
            spec.port_class.resize(np);
            spec.rail_val.assign(np, 0.0);
            spec.need_row.assign(np, 0);
            std::unordered_map<int, int> node_to_rep;
            for (int p = 0; p < np; ++p) {
                int gpin = pins[p];
                if (gpin < 0) {
                    spec.port_class[p] = -1;
                    spec.need_row[p] = 0;
                } else {
                    spec.need_row[p] = 1;
                    auto rit = rail_map.find(gpin);
                    if (rit != rail_map.end()) {
                        spec.port_class[p] = -2;
                        spec.rail_val[p] = rit->second;
                    } else {
                        auto [it, ins] = node_to_rep.emplace(gpin, p);
                        spec.port_class[p] = it->second;
                    }
                }
            }
            spec.need_q = true;
            spec.need_derivatives = true;

            GroupKey key;
            key.model_id = model.id;
            key.fix_param = spec.fix_param;
            key.fix_param_bits.resize(spec.fix_param_val.size());
            for (size_t k = 0; k < spec.fix_param_val.size(); ++k)
                key.fix_param_bits[k] = spec.fix_param[k] ? std::bit_cast<uint64_t>(spec.fix_param_val[k]) : 0ULL;
            key.port_class = spec.port_class;
            key.rail_bits.resize(np);
            for (int p = 0; p < np; ++p)
                key.rail_bits[p] = (spec.port_class[p] == -2) ? std::bit_cast<uint64_t>(spec.rail_val[p]) : 0ULL;
            key.need_row = spec.need_row;

            buckets[std::move(key)].push_back(PendingInst{dev_idx, &model, std::move(pins), std::move(params), std::move(spec)});
            ++cstats.ir_devices;
        };

        auto fixed_cap = [&](int p, int n, double value, bool split) {
            if (p == n || value == 0) return;
            capacitors.push_back({p, n, value, split});
            push_pair(fixed_q_entries, p, n, p, n, value);
        };
        for (size_t idx = 0; idx < c.devices.size(); ++idx) {
            const auto& d = c.devices[idx];
            auto [p, n, cp, cn] = d.pin;
            // The compiled linear kernels accept any MNA column. Lower
            // current controls here, keeping branches out of node graphs.
            if (d.control >= 0) cp = d.control;
            if ((d.kind == Kind::C || d.kind == Kind::L) && d.source.wave != Wave::DC)
                throw Error("E_MODEL", d.name + " requires time-dependent storage stamping");
            switch (d.kind) {
            case Kind::Switch:
                throw Error("E_SWITCH", d.name + " requires a switched operating point or transient.");
            case Kind::T:
                throw Error("E_LINE", d.origin + " " + d.name + " requires delayed line analysis.");
            case Kind::R:
                if (p != n) {
                    double g = 1.0 / d.value;
                    if (!std::isfinite(g)) device_invalid(d);
                    resistors.push_back({p, n, g, d.value});
                    push_pair(fixed_f_entries, p, n, p, n, g);
                }
                break;
            case Kind::C:
                fixed_cap(p, n, d.value, opt.split_storage);
                break;
            case Kind::K: {
                auto [a,b] = d.windings;
                int i = c.devices[a].branch, j = c.devices[b].branch;
                double m = mutual_inductance(c,d);
                mutual.push_back({i,j,-m});
                mutual.push_back({j,i,-m});
                break;
            }
            case Kind::L: {
                int k = d.branch;
                inductors.push_back({p, n, k, d.value});
                if (p != n) {
                    if (p >= 0) { fixed_f_entries.push_back({p, k, 1.0}); fixed_f_entries.push_back({k, p, 1.0}); }
                    if (n >= 0) { fixed_f_entries.push_back({n, k, -1.0}); fixed_f_entries.push_back({k, n, -1.0}); }
                }
                fixed_q_entries.push_back({k, k, -d.value});
                break;
            }
            case Kind::V: {
                int k = d.branch;
                vsources.push_back({p, n, k, d.value, &d});
                if (p != n) {
                    if (p >= 0) { fixed_f_entries.push_back({p, k, 1.0}); fixed_f_entries.push_back({k, p, 1.0}); }
                    if (n >= 0) { fixed_f_entries.push_back({n, k, -1.0}); fixed_f_entries.push_back({k, n, -1.0}); }
                }
                break;
            }
            case Kind::I:
                if (p != n) isources.push_back({p, n, d.value, &d});
                break;
            case Kind::F: case Kind::G:
                if (p != n && cp != cn) {
                    vccs.push_back({p, n, cp, cn, d.value});
                    push_pair(fixed_f_entries, p, n, cp, cn, d.value);
                }
                break;
            case Kind::H: case Kind::E: {
                int k = d.branch;
                vcvs.push_back({p, n, cp, cn, k, d.value});
                if (p != n) {
                    if (p >= 0) { fixed_f_entries.push_back({p, k, 1.0}); fixed_f_entries.push_back({k, p, 1.0}); }
                    if (n >= 0) { fixed_f_entries.push_back({n, k, -1.0}); fixed_f_entries.push_back({k, n, -1.0}); }
                }
                if (cp >= 0) fixed_f_entries.push_back({k, cp, -d.value});
                if (cn >= 0) fixed_f_entries.push_back({k, cn, d.value});
                break;
            }
            case Kind::D:
                if (p != n) {
                    has_nl = true;
                    if (opt.compile_builtin_nonlinear) {
                        auto data = make_shockley_diode_data(d, c.opt.temp_c);
                        enqueue_ir(idx, *data.model, std::move(data.resolved_pins), std::move(data.params));
                    } else {
                        opaques.push_back({idx, &d, {}, {}});
                    }
                }
                break;
            case Kind::NMOS:
            case Kind::PMOS:
                has_nl = true;
                if (d.model.level == 2 && d.physics && d.physics->model) {
                    std::vector<int> pins = d.physics->resolved_pins;
                    if (pins.empty()) resolve_physics_pins(d, pins);
                    std::vector<double> params = d.physics->params;
                    if (d.physics->model->temp_k_param >= 0)
                        params.at(d.physics->model->temp_k_param) = c.opt.temp_c + 273.15;
                    enqueue_ir(idx, *d.physics->model, std::move(pins), std::move(params));
                } else if (d.model.level == 1) {
                    if (opt.compile_builtin_nonlinear && !opt.split_storage) {
                        auto data = make_level1_mos_data(d, c.opt.temp_c);
                        enqueue_ir(idx, *data.model, std::move(data.resolved_pins), std::move(data.params));
                    } else {
                        opaques.push_back({idx, &d, {}, {}});
                    }
                } else if (d.model.level == 54 || d.model.uses_osdi()) {
                    // Opaque compact models (BSIM4 level 54, OSDI).
                    has_nl_q = true;
                    opaques.push_back({idx, &d, {}, {}});
                } else {
                    throw Error("E_MODEL", d.name + " needs a prepared MOS model");
                }
                break;
            case Kind::Physics:
                if (!d.physics || !d.physics->model)
                    throw Error("E_MODEL", d.origin + " " + d.name + " missing Physics IR model.");
                // Equal endpoints give Q=C0*V and zero partial Q/partial t
                // at every time. Keep the declared fields for inspection
                // and derivatives. This fixed stamp has no editable lane,
                // so an endpoint edit must rebuild the plan.
                if (d.physics->model == &moving_cap_model()) {
                    const auto& a = d.physics->params;
                    if (a.size() == d.physics->model->params.size() && a[0] == a[1] &&
                        a[0] > 0 && a[2] >= 0 && a[3] > a[2]) {
                        // This remains a Physics device in the split plan.
                        // Only native C is accounted for by add_storage().
                        fixed_cap(p, n, a[0], false);
                        break;
                    }
                }
                {
                    std::vector<int> pins = d.physics->resolved_pins;
                    if (pins.empty()) resolve_physics_pins(d, pins);
                    std::vector<double> params = d.physics->params;
                    if (d.physics->model->temp_k_param >= 0)
                        params.at(d.physics->model->temp_k_param) = c.opt.temp_c + 273.15;
                    enqueue_ir(idx, *d.physics->model, std::move(pins), std::move(params));
                }
                break;
            case Kind::NPN:
            case Kind::PNP:
                has_nl = true;
                if (d.model.bipolar && d.model.bipolar->stores_charge()) has_nl_q = true;
                opaques.push_back({idx, &d, {}, {}});
                break;
            default:
                throw Error("E_MODEL", d.name + " is unsupported by the direct compiler");
            }
        }

        fixed_q_entries.insert(fixed_q_entries.end(),mutual.begin(),mutual.end());

        passive_f = fixed_f_entries.size();
        passive_q = fixed_q_entries.size();
        // 3. Compile one specialized kernel per structural bucket & pack SoA lanes.
        int max_regs = 1, max_vars = 1;
        groups.reserve(buckets.size());
        for (auto& [key, list] : buckets) {
            KernelGroup g;
            g.model = list.front().model;
            g.kernel = compile_kernel(*g.model, list.front().spec);
            const int M = static_cast<int>(list.size());
            const int g_idx = static_cast<int>(groups.size());

            has_nl |= !g.kernel.is_linear;
            has_nl_q |= g.kernel.has_nonlinear_charge;
            has_tv_q |= g.kernel.has_time_varying_charge;

            cstats.total_primal_nodes += g.kernel.primal_ir_nodes;
            cstats.total_specialized_nodes += g.kernel.specialized_ir_nodes;
            cstats.total_bias_ops += g.kernel.bias_ops.size();
            cstats.total_hoisted_constants += g.kernel.num_hoisted;

            max_regs = std::max(max_regs, g.kernel.num_regs);
            max_vars = std::max(max_vars, g.kernel.num_live_vars);

            g.device_indices.resize(M);
            g.inst_pins.resize(M);
            g.inst_params.resize(M);
            std::vector<std::vector<double>> per_inst_hoisted(M);
            for (int i = 0; i < M; ++i) {
                g.device_indices[i] = list[i].dev_idx;
                dev_to_group_lane[list[i].dev_idx] = {g_idx, i};
                g.inst_pins[i] = std::move(list[i].pins);
                g.inst_params[i] = std::move(list[i].params);
                g.kernel.eval_setup(g.inst_params[i], per_inst_hoisted[i]);
            }
            g.batch.build(g.kernel, per_inst_hoisted);

            // Precompute flat gather/scatter index tables.
            g.gather_pins.resize(static_cast<size_t>(g.kernel.num_live_vars) * M);
            for (int lv = 0; lv < g.kernel.num_live_vars; ++lv) {
                int port = g.kernel.live_var_to_port[lv];
                for (int i = 0; i < M; ++i)
                    g.gather_pins[lv * M + i] = g.inst_pins[i][port];
            }
            g.scatter_f_row.resize(g.kernel.out_f.size() * M);
            for (size_t oi = 0; oi < g.kernel.out_f.size(); ++oi)
                for (int i = 0; i < M; ++i)
                    g.scatter_f_row[oi * M + i] = g.inst_pins[i][g.kernel.out_f[oi].row];
            g.scatter_q_row.resize(g.kernel.out_q.size() * M);
            for (size_t oi = 0; oi < g.kernel.out_q.size(); ++oi)
                for (int i = 0; i < M; ++i)
                    g.scatter_q_row[oi * M + i] = g.inst_pins[i][g.kernel.out_q[oi].row];
            g.scatter_dqdt_row.resize(g.kernel.out_dq_dt.size() * M);
            for (size_t oi = 0; oi < g.kernel.out_dq_dt.size(); ++oi)
                for (int i = 0; i < M; ++i)
                    g.scatter_dqdt_row[oi * M + i] = g.inst_pins[i][g.kernel.out_dq_dt[oi].row];

            // Record fixed vs dynamic Jacobian coordinates into CSC builder lists.
            for (size_t oi = 0; oi < g.kernel.out_df.size(); ++oi) {
                const auto& o = g.kernel.out_df[oi];
                for (int i = 0; i < M; ++i) {
                    int r = g.inst_pins[i][o.row];
                    int col = g.inst_pins[i][o.col];
                    if (r < 0 || col < 0) continue;
                    if (o.is_const) fixed_f_entries.push_back({r, col, o.const_val});
                    else if (o.is_hoisted) fixed_f_entries.push_back({r, col, per_inst_hoisted[i][o.slot]});
                    else dyn_f_coords.emplace_back(r, col);
                }
            }
            for (size_t oi = 0; oi < g.kernel.out_dq.size(); ++oi) {
                const auto& o = g.kernel.out_dq[oi];
                for (int i = 0; i < M; ++i) {
                    int r = g.inst_pins[i][o.row];
                    int col = g.inst_pins[i][o.col];
                    if (r < 0 || col < 0) continue;
                    if (o.is_const) fixed_q_entries.push_back({r, col, o.const_val});
                    else if (o.is_hoisted) fixed_q_entries.push_back({r, col, per_inst_hoisted[i][o.slot]});
                    else dyn_q_coords.emplace_back(r, col);
                }
            }
            groups.push_back(std::move(g));
        }

        refresh_damping();
        ws.ensure(max_regs, max_vars);

        // If no opaque devices exist, finalize CscPattern statically right now!
        if (opaques.empty()) finalize_csc();

        cstats.kernel_groups = groups.size();
        cstats.folded_dc_rails = folded_rails.size();
        cstats.backend = backend;
        cstats.compile_seconds = std::chrono::duration<double>(Clock::now() - t_start).count();
    }

    void finalize_csc() {
        contact_layout.reset();
        pattern = build_csc_pattern(circuit.size(), fixed_f_entries, fixed_q_entries,
                                    dyn_f_coords, dyn_q_coords);
        for (auto& g : groups) g.bind_csc_slots(*pattern);
        if (pattern->has_high_mult) {
            comp_f.assign(pattern->row.size(), 0.0);
            comp_q.assign(pattern->row.size(), 0.0);
        }
        csc_ready = true;
        cstats.csc_nnz = pattern->row.size();
        cstats.csc_dynamic_slots = pattern->dynamic.size();
    }

    // Keep the passive prefix intact. A fresh pattern identity invalidates
    // the solver's constant-value cache, even if all coordinates are equal.
    void rebuild_fixed_and_pattern() {
        fixed_f_entries.resize(passive_f);
        fixed_q_entries.resize(passive_q);
        for (const auto& g : groups) {
            auto append = [&](const auto& outputs, Entries& entries) {
                for (const auto& o : outputs) {
                    if (!o.is_const && !o.is_hoisted) continue;
                    for (int i=0; i<g.batch.count; ++i) {
                        int row = g.inst_pins[i][o.row], col = g.inst_pins[i][o.col];
                        if (row < 0 || col < 0) continue;
                        double value = o.is_const ? o.const_val :
                            g.batch.hoisted_lanes[size_t(o.slot)*g.batch.padded + i];
                        entries.push_back({row,col,value});
                    }
                }
            };
            append(g.kernel.out_df, fixed_f_entries);
            append(g.kernel.out_dq, fixed_q_entries);
        }
        if (csc_ready) finalize_csc();
    }

    Impl& unfolded() {
        if (!fallback_unfolded) {
            auto options = opt;
            options.fold_dc_rails = false;
            fallback_unfolded = std::make_unique<Impl>(circuit, options);
        }
        return *fallback_unfolded;
    }

    bool rails_match(const Vec& x) const {
        for (auto [node, val] : folded_rails) {
            if (x[node] != val) return false;
        }
        return true;
    }

    void stamp_one_opaque(const Device& d, const Vec& x, DeviceOutput& out, Vec* currents) const {
        switch (d.kind) {
        case Kind::NPN:
        case Kind::PNP:
            stamp_bipolar(d, x, out, currents);
            break;
        case Kind::NMOS:
        case Kind::PMOS:
#ifdef MIRCH_OSDI
            if (d.model.uses_osdi()) { stamp_osdi(d, x, out, currents); break; }
#endif
#ifdef MIRCH_BSIM4
            if (d.model.level == 54) { stamp_bsim(d, x, out, currents); break; }
#endif
            if (d.model.level != 1)
                throw Error("E_MODEL", d.name + " requires a prepared compact model");
            [[fallthrough]];
        case Kind::D:
            stamp_builtin_nonlinear(d, circuit.opt.temp_c, x, out, currents);
            break;
        default:
            throw Error("E_MODEL", d.name + " has no fallback stamp");
        }
    }

    void evaluate_direct(const Vec& x, double source_time, double physics_time,
                         System& sys, Vec* currents, bool include_dq, DCBalance* balance, bool retain_stamps) {
        // Guard DC rail folding: if any folded rail differs from its DC value, use unfolded plan!
        if (!folded_rails.empty() && !rails_match(x)) {
            unfolded().evaluate_direct(x, source_time, physics_time, sys, currents, include_dq, balance, retain_stamps);
            return;
        }

        const int n = circuit.size();
        if (currents) currents->assign(circuit.nodes, 0.0);
        sys.f.assign(n, 0.0);
        sys.q.assign(n, 0.0);

        // First-time lazy CSC binding when opaque devices (BSIM4/OSDI/Bipolar) are present.
        System opaque_tmp;
        if (!opaques.empty() && !csc_ready) {
            opaque_tmp.f.assign(n, 0.0);
            opaque_tmp.q.assign(n, 0.0);
            DeviceOutput out(opaque_tmp, false);
            out.split_storage = opt.split_storage;
            std::vector<std::pair<size_t, size_t>> f_ranges, q_ranges;
            for (auto& oe : opaques) {
                size_t f0 = opaque_tmp.df.size(), q0 = opaque_tmp.dq.size();
                stamp_one_opaque(*oe.d, x, out, nullptr);
                f_ranges.emplace_back(f0, opaque_tmp.df.size());
                q_ranges.emplace_back(q0, opaque_tmp.dq.size());
                for (size_t k = f0; k < opaque_tmp.df.size(); ++k)
                    dyn_f_coords.emplace_back(opaque_tmp.df[k].row, opaque_tmp.df[k].col);
                for (size_t k = q0; k < opaque_tmp.dq.size(); ++k)
                    dyn_q_coords.emplace_back(opaque_tmp.dq[k].row, opaque_tmp.dq[k].col);
            }
            finalize_csc();
            for (size_t idx = 0; idx < opaques.size(); ++idx) {
                auto& oe = opaques[idx];
                oe.df_slots.clear();
                for (size_t k = f_ranges[idx].first; k < f_ranges[idx].second; ++k)
                    oe.df_slots.push_back(pattern->find_slot(opaque_tmp.df[k].row, opaque_tmp.df[k].col));
                oe.dq_slots.clear();
                for (size_t k = q_ranges[idx].first; k < q_ranges[idx].second; ++k)
                    oe.dq_slots.push_back(pattern->find_slot(opaque_tmp.dq[k].row, opaque_tmp.dq[k].col));
            }
        }

        // A tiny shunt can disappear in one rounded CSC slot. Preserve
        // each contribution in parallel with direct scatter only when
        // requested, sharing fixed prefixes and checked dynamic order
        // across alternating stage buffers. Re-hoisting drops the token.
        if (retain_stamps && (!contact_layout || contact_layout->fixed_dq.size() !=
                              (include_dq ? fixed_q_entries.size()+dyn_q_coords.size() : 0))) {
            auto layout = std::make_shared<JacobianLayout>();
            layout->fixed_df.assign(fixed_f_entries.size(),1);
            layout->fixed_df.resize(fixed_f_entries.size()+dyn_f_coords.size());
            if (include_dq) {
                layout->fixed_dq.assign(fixed_q_entries.size(),1);
                layout->fixed_dq.resize(fixed_q_entries.size()+dyn_q_coords.size());
            }
            contact_column.resize(pattern->row.size());
            for (auto [slot,col] : pattern->dynamic) contact_column[slot] = col;
            contact_layout = std::move(layout);
        }
        bool updating = retain_stamps && sys.layout == contact_layout;
        sys.layout.reset();
        if (!updating) {
            sys.df.clear();
            sys.dq.clear();
            if (retain_stamps) {
                sys.df = fixed_f_entries;
                if (include_dq) sys.dq = fixed_q_entries;
            }
        }
        PartialWriter raw_f(sys.df,updating), raw_q(sys.dq,updating);
        raw_f.advance(fixed_f_entries.size());
        if (include_dq) raw_q.advance(fixed_q_entries.size());

        // Prepare target CompiledCsc storage on System (reused across iterations!).
        if (!sys.csc || sys.csc->pattern != pattern || !sys.csc.unique()) {
            sys.csc = std::make_shared<CompiledCsc>();
            sys.csc->pattern = pattern;
            sys.csc->df_val = pattern->fixed_f;
            sys.csc->dq_val = pattern->fixed_q;
            sys.csc->df_abs = pattern->fixed_f_abs;
            sys.csc->dq_abs = pattern->fixed_q_abs;
        } else {
            // Reset ONLY dynamic CSC slots to their pre-summed fixed bases!
            double* dfv = sys.csc->df_val.data();
            double* dfa = sys.csc->df_abs.data();
            const double* fbase = pattern->fixed_f.data();
            const double* fabse = pattern->fixed_f_abs.data();
            for (int t : pattern->dyn_f_slots) {
                dfv[t] = fbase[t];
                dfa[t] = fabse[t];
            }
            if (include_dq) {
                double* dqv = sys.csc->dq_val.data();
                double* dqa = sys.csc->dq_abs.data();
                const double* qbase = pattern->fixed_q.data();
                const double* qabse = pattern->fixed_q_abs.data();
                for (int t : pattern->dyn_q_slots) {
                    dqv[t] = qbase[t];
                    dqa[t] = qabse[t];
                }
            }
        }

        const bool use_comp = pattern->has_high_mult;
        if (use_comp) {
            for (int t : pattern->dyn_f_slots) comp_f[t] = 0.0;
            if (include_dq) for (int t : pattern->dyn_q_slots) comp_q[t] = 0.0;
        }
        double* df_val = sys.csc->df_val.data();
        double* dq_val = sys.csc->dq_val.data();
        double* df_abs = sys.csc->df_abs.data();
        double* dq_abs = sys.csc->dq_abs.data();
        const uint8_t* hi_mult = pattern->slot_high_mult.data();

        auto scatter_jac = [&](double* dst, double* dst_abs, double* comp, int slot, double v) {
            if (slot < 0) return;
            if (retain_stamps)
                (dst == df_val ? raw_f : raw_q).push_back({pattern->row[slot],contact_column[slot],v});
            dst_abs[slot] += std::abs(v);
            if (use_comp && hi_mult[slot]) {
                double sum = dst[slot] + v;
                comp[slot] += std::abs(dst[slot]) >= std::abs(v)
                              ? (dst[slot] - sum) + v : (v - sum) + dst[slot];
                dst[slot] = sum;
            } else {
                dst[slot] += v;
            }
        };

        // 1. Evaluate packed linear passives (zero Jacobian writes!).
        const bool refine = balance && balance->refine_linear;
        auto drop = [&](int p,int n) { return DCNodes::Wide(get(x,p)) - get(x,n); };
        for (const auto& r : resistors) {
            double i = r.g * (get(x, r.p) - get(x, r.n));
            double rem = refine ? double(drop(r.p,r.n) / r.resistance - i) : 0;
            flow_current(sys.f, currents, balance, r.p, r.n, i, rem);
        }
        if (include_dq) {
            for (const auto& cap : capacitors)
                if (!cap.split) flow_vec(sys.q, cap.p, cap.n, cap.c * (get(x, cap.p) - get(x, cap.n)));
        }
        for (const auto& l : inductors) {
            if (l.p != l.n) flow_current(sys.f, currents, balance, l.p, l.n, x[l.branch]);
            sys.f[l.branch] = get(x, l.p) - get(x, l.n);
            if (include_dq && !opt.split_storage) sys.q[l.branch] = -l.l * x[l.branch];
        }
        if (include_dq && !opt.split_storage)
            for (auto [i,j,m] : mutual) sys.q[i] += m * x[j];
        for (const auto& v : vsources) {
            if (v.p != v.n) flow_current(sys.f, currents, balance, v.p, v.n, x[v.branch]);
            sys.f[v.branch] = (get(x, v.p) - get(x, v.n)) - v.d->source.at(source_time, v.value);
        }
        for (const auto& isrc : isources) {
            auto i=current_value(*isrc.d,isrc.value,source_time,balance);
            flow_current(sys.f,currents,balance,isrc.p,isrc.n,i.hi,i.lo);
        }
        for (const auto& g : vccs) {
            double i = g.gm * (get(x, g.cp) - get(x, g.cn));
            double rem = refine ? double(g.gm * drop(g.cp,g.cn) - i) : 0;
            flow_current(sys.f, currents, balance, g.p, g.n, i, rem);
        }
        for (const auto& e : vcvs) {
            if (e.p != e.n) flow_current(sys.f, currents, balance, e.p, e.n, x[e.branch]);
            sys.f[e.branch] = (get(x, e.p) - get(x, e.n)) - e.gain * (get(x, e.cp) - get(x, e.cn));
        }

        // 2. Evaluate all compiled Physics IR SIMD groups in L1-resident tiles!
        double* f_out = sys.f.data();
        double* q_out = sys.q.data();
        double* c_out = currents ? currents->data() : nullptr;
        const int n_nodes = circuit.nodes;

        for (const auto& g : groups) {
            const int M = g.batch.count;
            const int n_vars = g.kernel.num_live_vars;
            for (int base = 0; base < M; base += kSimdTileWidth) {
                const int tc = std::min(kSimdTileWidth, M - base);
                const int padded_tc = ((tc + 7) / 8) * 8;

                // Gather live input variables into aligned tile buffer (pad tail lanes with lane 0).
                for (int lv = 0; lv < n_vars; ++lv) {
                    double* dst = ws.vars.data() + static_cast<size_t>(lv) * kSimdTileWidth;
                    const int* pins = g.gather_pins.data() + static_cast<size_t>(lv) * M + base;
                    for (int i = 0; i < tc; ++i) {
                        int p = pins[i];
                        dst[i] = p >= 0 ? x[p] : 0.0;
                    }
                    double pad = tc > 0 ? dst[0] : 0.0;
                    for (int i = tc; i < padded_tc; ++i) dst[i] = pad;
                }

                // Execute straight-line Stage-4 SIMD kernel over the tile!
                execute_tile(g.batch, base, tc, physics_time, ws, backend);

                // Direct scatter F (and physical |I| currents for KCL guard).
                for (size_t oi = 0; oi < g.kernel.out_f.size(); ++oi) {
                    const auto& o = g.kernel.out_f[oi];
                    const int* rows = g.scatter_f_row.data() + oi * M + base;
                    if (o.is_const) {
                        const double v = o.const_val;
                        for (int i = 0; i < tc; ++i) {
                            int r = rows[i];
                            if (r >= 0) {
                                f_out[r] += v;
                                if (c_out && r < n_nodes) c_out[r] += std::abs(v);
                            }
                        }
                    } else if (o.is_hoisted) {
                        const double* src = g.batch.hoisted_lanes.data() +
                                            static_cast<size_t>(o.slot) * g.batch.padded + base;
                        for (int i = 0; i < tc; ++i) {
                            double v = src[i];
                            if (__builtin_expect(!std::isfinite(v), 0))
                                device_invalid(circuit.devices[g.device_indices[base + i]]);
                            int r = rows[i];
                            if (r >= 0) {
                                f_out[r] += v;
                                if (c_out && r < n_nodes) c_out[r] += std::abs(v);
                            }
                        }
                    } else {
                        const double* src = ws.regs.data() + static_cast<size_t>(o.slot) * kSimdTileWidth;
                        for (int i = 0; i < tc; ++i) {
                            double v = src[i];
                            if (__builtin_expect(!std::isfinite(v), 0))
                                device_invalid(circuit.devices[g.device_indices[base + i]]);
                            int r = rows[i];
                            if (r >= 0) {
                                f_out[r] += v;
                                if (c_out && r < n_nodes) c_out[r] += std::abs(v);
                            }
                        }
                    }
                }

                // A local diode row is F = Ijunction - Iterminal.
                // Its relative KCL scale uses the two opposing currents.
                if (c_out && junction_model(g.model))
                    for (int i = 0; i < tc; ++i) {
                        const auto& d = circuit.devices[g.device_indices[base+i]];
                        double terminal = x[d.branch];
                        int r = d.physics_start;
                        c_out[r] = std::abs(terminal) + std::abs(f_out[r]+terminal);
                    }

                // Direct scatter Q.
                if (include_dq) {
                    for (size_t oi = 0; oi < g.kernel.out_q.size(); ++oi) {
                        const auto& o = g.kernel.out_q[oi];
                        const int* rows = g.scatter_q_row.data() + oi * M + base;
                        const double* src = o.is_const ? nullptr :
                            (o.is_hoisted
                                ? g.batch.hoisted_lanes.data() + static_cast<size_t>(o.slot) * g.batch.padded + base
                                : ws.regs.data() + static_cast<size_t>(o.slot) * kSimdTileWidth);
                        for (int i = 0; i < tc; ++i) {
                            double v = o.is_const ? o.const_val : src[i];
                            if (__builtin_expect(!std::isfinite(v), 0))
                                device_invalid(circuit.devices[g.device_indices[base + i]]);
                            int r = rows[i];
                            if (r >= 0) q_out[r] += v;
                        }
                    }
                }

                // Direct-to-CSC scatter dynamic dF/dx!
                for (size_t oi : g.dyn_df_indices) {
                    const auto& o = g.kernel.out_df[oi];
                    const double* src = ws.regs.data() + static_cast<size_t>(o.slot) * kSimdTileWidth;
                    const int* slots = g.scatter_df_slot.data() + oi * M + base;
                    for (int i = 0; i < tc; ++i) {
                        double v = src[i];
                        if (__builtin_expect(!std::isfinite(v), 0))
                            device_invalid(circuit.devices[g.device_indices[base + i]]);
                        scatter_jac(df_val, df_abs, comp_f.data(), slots[i], v);
                    }
                }

                // Direct-to-CSC scatter dynamic dQ/dx!
                if (include_dq) {
                    for (size_t oi : g.dyn_dq_indices) {
                        const auto& o = g.kernel.out_dq[oi];
                        const double* src = ws.regs.data() + static_cast<size_t>(o.slot) * kSimdTileWidth;
                        const int* slots = g.scatter_dq_slot.data() + oi * M + base;
                        for (int i = 0; i < tc; ++i) {
                            double v = src[i];
                            if (__builtin_expect(!std::isfinite(v), 0))
                                device_invalid(circuit.devices[g.device_indices[base + i]]);
                            scatter_jac(dq_val, dq_abs, comp_q.data(), slots[i], v);
                        }
                    }
                }
            }
        }

        // 3. Honest fallback for opaque devices (BSIM4, OSDI, Bipolar), scattering into same CSC!
        if (!opaques.empty()) {
            opaque_tmp.f.assign(n, 0.0);
            opaque_tmp.q.assign(n, 0.0);
            opaque_tmp.df.clear();
            opaque_tmp.dq.clear();
            DeviceOutput out(opaque_tmp, false);
            out.split_storage = opt.split_storage;
            for (const auto& oe : opaques) {
                size_t f0 = opaque_tmp.df.size(), q0 = opaque_tmp.dq.size();
                stamp_one_opaque(*oe.d, x, out, currents);
                if (opaque_tmp.df.size() - f0 != oe.df_slots.size() ||
                    opaque_tmp.dq.size() - q0 != oe.dq_slots.size())
                    throw Error("E_PATTERN", "An opaque device changed its derivative pattern during evaluation.");
                for (size_t k = 0; k < oe.df_slots.size(); ++k)
                    scatter_jac(df_val, df_abs, comp_f.data(), oe.df_slots[k], opaque_tmp.df[f0 + k].value);
                if (include_dq) {
                    for (size_t k = 0; k < oe.dq_slots.size(); ++k)
                        scatter_jac(dq_val, dq_abs, comp_q.data(), oe.dq_slots[k], opaque_tmp.dq[q0 + k].value);
                }
            }
            for (int i = 0; i < n; ++i) {
                sys.f[i] += opaque_tmp.f[i];
                if (include_dq) sys.q[i] += opaque_tmp.q[i];
            }
        }

        if (retain_stamps) {
            if (raw_f.size() != contact_layout->fixed_df.size() || raw_q.size() != contact_layout->fixed_dq.size())
                throw Error("E_PATTERN","Unexpected derivative count in weak contact assembly");
            sys.layout = contact_layout;
        }

        // Finalize Neumaier compensations for high-multiplicity CSC slots.
        if (use_comp) {
            for (int t : pattern->dyn_f_slots)
                if (hi_mult[t]) df_val[t] += comp_f[t];
            if (include_dq) {
                for (int t : pattern->dyn_q_slots)
                    if (hi_mult[t]) dq_val[t] += comp_q[t];
            }
        }

        for (int i = 0; i < n; ++i) {
            if (__builtin_expect(!std::isfinite(sys.f[i]) || !std::isfinite(sys.q[i]), 0))
                throw Error("E_DEVICE", "Nonfinite balance at " + circuit.names[i] +
                            ". Check connected devices and biases.");
        }
    }

    void evaluate_dq_dt(const Vec& x, double time, Vec& dq_dt_out) {
        if (!rails_match(x)) return unfolded().evaluate_dq_dt(x, time, dq_dt_out);
        dq_dt_out.assign(circuit.size(), 0.0);
        if (!has_tv_q) return;
        for (const auto& g : groups) {
            if (g.kernel.out_dq_dt.empty()) continue;
            const int M = g.batch.count;
            const int n_vars = g.kernel.num_live_vars;
            for (int base = 0; base < M; base += kSimdTileWidth) {
                const int tc = std::min(kSimdTileWidth, M - base);
                const int padded_tc = ((tc + 7) / 8) * 8;
                for (int lv = 0; lv < n_vars; ++lv) {
                    double* dst = ws.vars.data() + static_cast<size_t>(lv) * kSimdTileWidth;
                    const int* pins = g.gather_pins.data() + static_cast<size_t>(lv) * M + base;
                    for (int i = 0; i < tc; ++i) {
                        int p = pins[i];
                        dst[i] = p >= 0 ? x[p] : 0.0;
                    }
                    double pad = tc > 0 ? dst[0] : 0.0;
                    for (int i = tc; i < padded_tc; ++i) dst[i] = pad;
                }
                execute_tile(g.batch, base, tc, time, ws, backend);
                for (size_t oi = 0; oi < g.kernel.out_dq_dt.size(); ++oi) {
                    const auto& o = g.kernel.out_dq_dt[oi];
                    const int* rows = g.scatter_dqdt_row.data() + oi * M + base;
                    const double* src = o.is_const ? nullptr :
                        (o.is_hoisted
                            ? g.batch.hoisted_lanes.data() + static_cast<size_t>(o.slot) * g.batch.padded + base
                            : ws.regs.data() + static_cast<size_t>(o.slot) * kSimdTileWidth);
                    for (int i = 0; i < tc; ++i) {
                        double v = o.is_const ? o.const_val : src[i];
                        int r = rows[i];
                        if (r >= 0) dq_dt_out[r] += v;
                    }
                }
            }
        }
    }

    void update_temperature(double temp_c) {
        if (!std::isfinite(temp_c) || temp_c <= -273.15)
            throw Error("E_RANGE", "Temperature must be finite and exceed absolute zero");
        if (!opaques.empty())
            throw Error("E_MODEL", "Temperature edits with opaque models require rebinding");
        for (const auto& d : circuit.devices)
            if ((d.kind == Kind::R || d.kind == Kind::C) && d.model.basic().passive.nominal)
                throw Error("E_MODEL", d.name + " temperature edits require rebinding its linear stamp");
        const double temp_k = temp_c + 273.15;
        // Check every lane before changing any cached values. Instance
        // parameter edits may have changed the card since compilation.
        for (const auto& g : groups) if (g.model == &shockley_diode_model()) {
            for (size_t i = 0; i < g.inst_params.size(); ++i) {
                const auto& p = g.inst_params[i];
                validate_diode(circuit.devices[g.device_indices[i]],
                               diode_data(p[0], p[1], p[2], p[3], p[4], temp_k));
            }
        }
        for (const auto& g : groups) if (junction_model(g.model))
            for (size_t i = 0; i < g.inst_params.size(); ++i)
                validate_junction(circuit.devices[g.device_indices[i]],g.inst_params[i],temp_k);
        if (!folded_rails.empty()) unfolded().update_temperature(temp_c);
        for (auto& g : groups) {
            int tp = g.model->temp_k_param;
            if (tp < 0) continue;
            const int M = g.batch.count;
            std::vector<std::vector<double>> per_inst(M);
            for (int i = 0; i < M; ++i) {
                g.inst_params[i][tp] = temp_k;
                g.kernel.eval_setup(g.inst_params[i], per_inst[i]);
            }
            g.batch.build(g.kernel, per_inst);
        }
        refresh_damping();
        rebuild_fixed_and_pattern();
    }

    bool update_instance_params(size_t dev_idx, const std::vector<double>& params) {
        if (dev_idx >= dev_to_group_lane.size()) return false;
        auto [gi, lane] = dev_to_group_lane[dev_idx];
        if (gi < 0) return false;
        auto& g = groups[gi];
        if (params.size() != g.inst_params[lane].size()) return false;
        // Verify Stage-1 fixed features did not turn on/off (which requires recompile).
        for (size_t p = 0; p < g.model->params.size(); ++p) {
            const auto& desc = g.model->params[p];
            double old = g.inst_params[lane][p], value = params[p];
            if (!std::isfinite(value) || (desc.positive && value <= 0) ||
                (desc.nonnegative && value < 0)) return false;
            if ((desc.stage == Stage::Model || desc.name == "rser") &&
                ((old == 0) != (value == 0))) return false;
            if ((desc.stage == Stage::Temperature || desc.name == "sign") && old != value)
                return false;
            if (desc.name == "tnom" && value <= -273.15) return false;
            if (desc.name == "n" && g.model->damping && old != value) return false;
        }
        if (g.model == &shockley_diode_model() &&
            !valid_diode(diode_data(params[0], params[1], params[2], params[3], params[4], params[5])))
            return false;
        if (junction_model(g.model) &&
            !valid_junction(params,params[g.model->temp_k_param])) return false;
        if (g.model == &sat_inductor_model() && !valid_coil(params)) return false;
        if (g.model == &voltage_cap_model() && !positive_capacitance(params[1], params[2])) return false;
        if (g.model->id == "moving_cap" && !(params[3] > params[2])) return false;
        if (!folded_rails.empty() && !unfolded().update_instance_params(dev_idx,params)) return false;
        g.inst_params[lane] = params;
        std::vector<double> hoisted;
        g.kernel.eval_setup(params, hoisted);
        g.batch.update_lane(lane, hoisted);
        if (junction_model(g.model)) refresh_damping();
        rebuild_fixed_and_pattern();
        return true;
    }

    double compute_damping(const Vec& x, const Vec& dx) const {
        double gain = 1.0;
        for (const auto& rh : damping_hints) {
            if (rh.hint.kind == DampingHint::Kind::Junction) {
                double v = get(x, rh.pin_p) - get(x, rh.pin_n);
                double dv = get(dx, rh.pin_p) - get(dx, rh.pin_n);
                double allowed = std::max(rh.hint.scale, rh.hint.knee - v);
                if (dv > allowed) gain = std::min(gain, allowed / dv);
            } else if (rh.hint.kind == DampingHint::Kind::DeltaCap) {
                double dv = std::abs(get(dx, rh.pin_p) - get(dx, rh.pin_n));
                if (dv > rh.hint.scale) gain = std::min(gain, rh.hint.scale / dv);
            }
        }
        return gain;
    }

    void collect_breakpoints(std::vector<double>& out) const {
        for (const auto& g : groups) {
            if (!g.model->breakpoints) continue;
            for (const auto& params : g.inst_params)
                g.model->breakpoints(params, out);
        }
    }

    void evaluate_vjp_x(const Vec& x, double time, const Vec& u_f, const Vec& u_q, Vec& out) const {
        out.assign(circuit.size(), 0.0);
        // Linear passives: exact transpose-vector product.
        for (const auto& r : resistors) {
            double uf = get(u_f, r.p) - get(u_f, r.n);
            flow_vec(out, r.p, r.n, r.g * uf);
        }
        for (const auto& cap : capacitors) {
            double uq = get(u_q, cap.p) - get(u_q, cap.n);
            flow_vec(out, cap.p, cap.n, cap.c * uq);
        }
        for (const auto& l : inductors) {
            if (l.p != l.n) {
                out[l.branch] += get(u_f, l.p) - get(u_f, l.n);
                flow_vec(out, l.p, l.n, u_f[l.branch]);
            }
            out[l.branch] -= l.l * u_q[l.branch];
        }
        for (auto [i,j,m] : mutual) out[j] += m * u_q[i];
        for (const auto& v : vsources) {
            if (v.p != v.n) {
                out[v.branch] += get(u_f, v.p) - get(u_f, v.n);
                flow_vec(out, v.p, v.n, u_f[v.branch]);
            }
        }
        for (const auto& g : vccs) {
            double uf = get(u_f, g.p) - get(u_f, g.n);
            flow_vec(out, g.cp, g.cn, g.gm * uf);
        }
        for (const auto& e : vcvs) {
            if (e.p != e.n) {
                out[e.branch] += get(u_f, e.p) - get(u_f, e.n);
                flow_vec(out, e.p, e.n, u_f[e.branch]);
            }
            flow_vec(out, e.cp, e.cn, -e.gain * u_f[e.branch]);
        }
        if (!opaques.empty()) {
            System tmp;
            tmp.f.resize(circuit.size());
            tmp.q.resize(circuit.size());
            DeviceOutput writer(tmp);
            for (const auto& entry : opaques) stamp_one_opaque(*entry.d, x, writer, nullptr);
            for (auto e : tmp.df) out[e.col] += u_f[e.row] * e.value;
            for (auto e : tmp.dq) out[e.col] += u_q[e.row] * e.value;
        }
        // Reverse-mode products for IR devices.
        std::vector<double> lx, lf, lq, vf, vq;
        for (const auto& g : groups) {
            const auto& ak = cached_adjoint_kernel(*g.model);
            const int np = g.model->num_ports();
            lx.resize(np); lf.resize(np); lq.resize(np);
            for (int i = 0; i < g.batch.count; ++i) {
                for (int p = 0; p < np; ++p) {
                    int gp = g.inst_pins[i][p];
                    lx[p] = get(x, gp);
                    lf[p] = get(u_f, gp);
                    lq[p] = get(u_q, gp);
                }
                ak.evaluate(lx, time, g.inst_params[i], lf, lq, &vf, &vq, nullptr, nullptr);
                for (int p = 0; p < np; ++p)
                    add_vec(out, g.inst_pins[i][p], vf[p] + vq[p]);
            }
        }
    }
};

// --- CompiledPlan Public Wrappers ---

CompiledPlan::CompiledPlan(const Circuit& c, CompiledPlanOptions opt)
    : impl_(std::make_unique<Impl>(c, opt)) {}
CompiledPlan::~CompiledPlan() = default;
CompiledPlan::CompiledPlan(CompiledPlan&&) noexcept = default;
CompiledPlan& CompiledPlan::operator=(CompiledPlan&&) noexcept = default;

bool CompiledPlan::has_nonlinear() const { return impl_->has_nl; }
bool CompiledPlan::has_nonlinear_charge() const { return impl_->has_nl_q; }
bool CompiledPlan::has_time_varying_charge() const { return impl_->has_tv_q; }
bool CompiledPlan::has_opaque_devices() const { return !impl_->opaques.empty(); }
bool CompiledPlan::uses_folded_rails() const { return !impl_->folded_rails.empty(); }

void CompiledPlan::breakpoints(std::vector<double>& out) const { impl_->collect_breakpoints(out); }
double CompiledPlan::damping(const Vec& x, const Vec& dx) const { return impl_->compute_damping(x, dx); }
void CompiledPlan::evaluate_direct(const Vec& x, double source_time, double physics_time,
                                   System& sys, Vec* currents, bool include_dq, DCBalance* balance, bool retain_stamps) {
    impl_->evaluate_direct(x, source_time, physics_time, sys, currents, include_dq, balance, retain_stamps);
}
void CompiledPlan::evaluate_dq_dt(const Vec& x, double time, Vec& dq_dt_out) {
    impl_->evaluate_dq_dt(x, time, dq_dt_out);
}
void CompiledPlan::evaluate_vjp_x(const Vec& x, double time, const Vec& u_f, const Vec& u_q, Vec& out) const {
    impl_->evaluate_vjp_x(x, time, u_f, u_q, out);
}
void CompiledPlan::refresh_drives() {
    if (impl_->opt.fold_dc_rails)
        throw Error("E_OPTION","Cannot change drives on a plan with DC rail folding enabled.");
    for (auto& v : impl_->vsources) v.value = v.d->value;
    for (auto& i : impl_->isources) i.value = i.d->value;
}
void CompiledPlan::update_temperature(double temp_c) { impl_->update_temperature(temp_c); }
bool CompiledPlan::update_instance_params(size_t device_index, const std::vector<double>& params) {
    return impl_->update_instance_params(device_index, params);
}
CompilerStats CompiledPlan::stats() const { return impl_->cstats; }

// --- Standalone single-device Physics IR stamping (used by stamp(), AC, tests) ---

void stamp_physics_device(const Device& d, double temp_c, const Vec& x, double time,
                          DeviceOutput& s, Vec* currents, const DCNodes* wide) {
    const PhysicsDeviceData* data = d.physics.get();
    if (!data || !data->model)
        throw Error("E_MODEL", d.origin + " " + d.name + " missing Physics IR model.");
    const auto& model = *data->model;
    const auto& kernel = cached_unspecialized_kernel(model);
    std::vector<int> pins = data->resolved_pins;
    if (pins.empty()) resolve_physics_pins(d, pins);
    std::vector<double> params = data->params;
    if (model.temp_k_param >= 0) params[model.temp_k_param] = temp_c + 273.15;

    std::vector<double> hoisted;
    kernel.eval_setup(params, hoisted);

    SoaBatchData batch;
    batch.build(kernel, {hoisted});
    SimdWorkspace ws;
    ws.ensure(kernel.num_regs, kernel.num_live_vars);
    // A nearly isothermal contact can lose its heat flow when both
    // temperatures round to the same double. On a refined bias evaluation,
    // zero that branch in the kernel and restore its flux below. Only
    // (Tbody - Tparent) / Rth uses Tparent, so all Jacobian entries, body
    // temperatures and charges remain valid with Tparent set to Tbody.
    int sink = wide ? thermal_sink_pin(d) : -1;
    int parent = sink >= 0 ? d.pin[sink] : -1;
    double heat = parent >= 0
        ? wide->drop(d.physics_start,parent) / params[model.find_param("rth")] : 0.0;
    for (int lv = 0; lv < kernel.num_live_vars; ++lv) {
        int port = kernel.live_var_to_port[lv];
        double v = get(x,pins[port]);
        if (parent >= 0 && pins[port] == parent) v = x[d.physics_start];
        // A base contact senses both junctions relative to the same
        // intrinsic base. Shift the whole device to that reference.
        else if (wide && spreading_contact(d)) v = wide->drop(pins[port],pins[1]);
        // Each V(a,b) occupies its own consecutive port pair. Take
        // differences before rounding. Preserve branch current inputs.
        else if (wide && &model != &thermal_case_model() && !model.ports[port].is_branch &&
                 !model.ports[port].is_internal &&
                 pins[port] < int(wide->v.size()) &&
                 (port < 2 || data->behavior || continuous_switch(d)))
            v = port % 2 ? 0.0 : wide->drop(pins[port],pins[port+1]);
        ws.vars[static_cast<size_t>(lv) * kSimdTileWidth] = v;
    }
    execute_tile(batch, 0, 1, time, ws, SimdBackend::Scalar);

    auto read_out = [&](const OutputSlot& o) -> double {
        double v = o.is_const ? o.const_val :
                   (o.is_hoisted ? hoisted[o.slot] : ws.regs[static_cast<size_t>(o.slot) * kSimdTileWidth]);
        if (!std::isfinite(v)) device_invalid(d);
        return v;
    };

    const int n_nodes = currents ? static_cast<int>(currents->size()) : 0;
    for (const auto& o : kernel.out_f) {
        int r = pins[o.row];
        double v = read_out(o);
        // A behavioral law or a base contact stamps a single branch
        // on ports 0 and 1. Keep that flow paired so a current internal to a
        // contact group never enters its external sum or scale.
        if (s.balance && (data->behavior || spreading_contact(d)) && o.row < 2) {
            if (o.row == 0) flow_current(s.f,currents,s.balance,pins[0],pins[1],v);
            continue;
        }
        if (parent >= 0) {
            if (r == d.physics_start) v += heat;
            if (r == parent) v -= heat;
        }
        if (r >= 0) {
            s.f[r] += v;
            if (currents && r < n_nodes) {
                if (r == d.physics_start && junction_diode(d)) {
                    double terminal = x[d.branch];
                    (*currents)[r] += std::abs(terminal) + std::abs(v+terminal);
                } else (*currents)[r] += std::abs(v);
            }
        }
    }
    for (const auto& o : kernel.out_q) {
        int r = pins[o.row];
        double v = read_out(o);
        if (r >= 0) s.q[r] += v;
    }
    for (const auto& o : kernel.out_df) {
        int r = pins[o.row], c = pins[o.col];
        double v = read_out(o);
        if (r >= 0 && c >= 0) s.df.push_back({r, c, v});
    }
    for (const auto& o : kernel.out_dq) {
        int r = pins[o.row], c = pins[o.col];
        double v = read_out(o);
        if (r >= 0 && c >= 0) s.dq.push_back({r, c, v});
    }
}

void physics_device_dq_dt(const Device& d, double temp_c, const Vec& x, double time, Vec& dq_dt) {
    if (!d.physics || !d.physics->model) return;
    const auto& model = *d.physics->model;
    const auto& kernel = cached_unspecialized_kernel(model);
    if (kernel.out_dq_dt.empty()) return;
    std::vector<int> pins = d.physics->resolved_pins;
    if (pins.empty()) resolve_physics_pins(d, pins);
    std::vector<double> params = d.physics->params;
    if (model.temp_k_param >= 0) params[model.temp_k_param] = temp_c + 273.15;
    std::vector<double> hoisted;
    kernel.eval_setup(params, hoisted);
    SoaBatchData batch;
    batch.build(kernel, {hoisted});
    SimdWorkspace ws;
    ws.ensure(kernel.num_regs, kernel.num_live_vars);
    for (int lv = 0; lv < kernel.num_live_vars; ++lv) {
        int gp = pins[kernel.live_var_to_port[lv]];
        ws.vars[static_cast<size_t>(lv) * kSimdTileWidth] = get(x, gp);
    }
    execute_tile(batch, 0, 1, time, ws, SimdBackend::Scalar);
    for (const auto& o : kernel.out_dq_dt) {
        int r = pins[o.row];
        if (r < 0) continue;
        double v = o.is_const ? o.const_val :
                   (o.is_hoisted ? hoisted[o.slot] : ws.regs[static_cast<size_t>(o.slot) * kSimdTileWidth]);
        if (!std::isfinite(v)) device_invalid(d);
        dq_dt[r] += v;
    }
}

} // namespace mirch
