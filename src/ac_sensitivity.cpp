#include "ac_sensitivity.hpp"
#include "ac_ports.hpp"
#include "bipolar.hpp"
#include "compiled_plan.hpp"
#include "dc.hpp"
#include "diode.hpp"
#include "experiment_gradient.hpp"
#include "geometry_partials.hpp"
#include "level1_bias.hpp"
#include "magnetics.hpp"
#include "physics_models.hpp"
#include "storage.hpp"

#include <cmath>
#include <map>
#include <numbers>

namespace mirch {
namespace {

void check(bool valid, const string& message) {
    if (!valid) throw Error("E_SENSITIVITY", message);
}

bool needs_bias(const Device& d) {
    switch (d.kind) {
    case Kind::R: case Kind::L: case Kind::K: case Kind::C:
    case Kind::G: case Kind::E: case Kind::T:
        return false;
    case Kind::V: case Kind::I:
        return d.source.at(0, d.value) != 0;
    default:
        return true;
    }
}

bool is_nonlinear_device(const Device& d) {
    switch (d.kind) {
    case Kind::D: case Kind::NMOS: case Kind::PMOS:
    case Kind::NPN: case Kind::PNP: case Kind::Physics:
        return true;
    default:
        return false;
    }
}

double read_re(const Vec& v, int k) { return k < 0 ? 0.0 : v[2*k]; }
double read_im(const Vec& v, int k) { return k < 0 ? 0.0 : v[2*k+1]; }

Phasor read_phasor(const Vec& v, int k) {
    return k < 0 ? Phasor{} : Phasor{v[2*k], v[2*k+1]};
}

Phasor probe_phasor(const Vec& x, const Vec& tail, const Query& q) {
    auto diff = [&](const Vec& v) {
        return read_phasor(v, q.index) - read_phasor(v, q.negative);
    };
    Phasor p = diff(x);
    if (!tail.empty()) p += diff(tail);
    return p;
}

double drop_dc(const Vec& x, const DCNodes& wide, int p, int n) {
    if (!wide.v.empty()) return wide.drop(p, n);
    return get(x, p) - get(x, n);
}

struct LineSlot {
    const Device* device;
    int a, b;       // complex unknown indices in [c.size(), unknowns)
    Phasor t;       // exp(-j omega td)
    size_t z0_col;  // column in out.parameters (td is z0_col + 1)
};

// Exact analytical Level-1 MOS second-order contraction for AC bias-shift
// adjoint, plus direct AC and DC W/L terms. Handles NMOS/PMOS, triode,
// saturation, cutoff, lambda, nonlinear body bias (including forward-bias
// tangent continuation and clip) and source-drain reversal.
struct Level1Ac {
    double i_dc = 0;      // signed drain current into physical drain pin
    double i_ac_r = 0;    // linear AC channel current into active drain (real)
    double i_ac_i = 0;    // linear AC channel current into active drain (imag)
    int active_drain = -1;
    int active_source = -1;
};

Level1Ac eval_level1_ac(const Device& d, const Vec& x_dc, const Vec& lam_ac,
                        const Vec& x_ac, Vec* dc_rhs) {
    Level1Ac res;
    const auto [drain, gate, source, body] = d.pin;
    if (drain == source) return res;
    const auto& m = d.model;
    const double sign = d.kind == Kind::NMOS ? 1.0 : -1.0;
    const double v = sign * (get(x_dc, drain) - get(x_dc, source));
    const bool rev = v < 0;
    const int a = rev ? source : drain;
    const int s = rev ? drain : source;
    res.active_drain = a;
    res.active_source = s;
    const double vd = std::abs(v);

    const double vs = get(x_dc, s);
    const double vg = sign * (get(x_dc, gate) - vs);
    double shift = 0, b1 = 0, b2 = 0;
    if (m.gamma != 0) {
        const double vsb = sign * (vs - get(x_dc, body));
        const double root = std::sqrt(m.phi);
        if (vsb >= 0) {
            const double r = std::sqrt(m.phi + vsb);
            shift = m.gamma * vsb / (root + r);
            b1 = m.gamma / (2 * r);
            b2 = -m.gamma / (4 * r * r * r);
        } else {
            shift = m.gamma * std::max(-root, vsb / (2 * root));
            if (vsb > -2 * m.phi) b1 = m.gamma / (2 * root);
        }
    }
    const double over = vg - sign * m.vto - shift;
    if (!(over > 0)) return res;

    const double beta = m.kp * (d.w / d.l);
    const double mod = 1.0 + m.lambda * vd;
    double id_mag = 0, io = 0, id = 0, ioo = 0, iod = 0, idd = 0;
    if (vd < over) {
        const double u = beta * vd * (over - 0.5 * vd);
        id_mag = u * mod;
        io = beta * vd * mod;
        id = beta * (over - vd) * mod + m.lambda * u;
        ioo = 0.0;
        iod = beta * (1.0 + 2.0 * m.lambda * vd);
        idd = beta * (2.0 * m.lambda * over - 1.0 - 3.0 * m.lambda * vd);
    } else {
        const double u = 0.5 * beta * over * over;
        id_mag = u * mod;
        io = beta * over * mod;
        id = m.lambda * u;
        ioo = beta * mod;
        iod = m.lambda * beta * over;
        idd = 0.0;
    }
    res.i_dc = sign * (rev ? -1.0 : 1.0) * id_mag;

    const double dxd_r = read_re(x_ac, a) - read_re(x_ac, s);
    const double dxd_i = read_im(x_ac, a) - read_im(x_ac, s);
    const double dxg_r = read_re(x_ac, gate) - read_re(x_ac, s);
    const double dxg_i = read_im(x_ac, gate) - read_im(x_ac, s);
    const double dxsb_r = read_re(x_ac, s) - read_re(x_ac, body);
    const double dxsb_i = read_im(x_ac, s) - read_im(x_ac, body);

    const double dxo_r = dxg_r - b1 * dxsb_r;
    const double dxo_i = dxg_i - b1 * dxsb_i;
    res.i_ac_r = id * dxd_r + io * dxo_r;
    res.i_ac_i = id * dxd_i + io * dxo_i;

    if (dc_rhs) {
        const double lr = read_re(lam_ac, a) - read_re(lam_ac, s);
        const double li = read_im(lam_ac, a) - read_im(lam_ac, s);
        auto push = [&](double u, double dxd, double dxo, double dxsb) {
            if (!u) return;
            const double d_vd = idd * dxd + iod * dxo;
            const double d_vg = iod * dxd + ioo * dxo;
            const double d_vsb = -b1 * d_vg - io * b2 * dxsb;
            const double scale = sign * u;
            if (a >= 0) (*dc_rhs)[a] -= scale * d_vd;
            if (gate >= 0) (*dc_rhs)[gate] -= scale * d_vg;
            if (body >= 0) (*dc_rhs)[body] += scale * d_vsb;
            if (s >= 0) (*dc_rhs)[s] -= scale * (-d_vd - d_vg + d_vsb);
        };
        push(lr, dxd_r, dxo_r, dxsb_r);
        push(li, dxd_i, dxo_i, dxsb_i);
    }
    return res;
}

// Physics IR device helper for coupled AC sensitivity: evaluates both
// exact second-order contractions (HessianKernel) and DC first-order
// parameter partials (AdjointKernel).
struct PhysicsAc {
    const AdjointKernel& adjoint;
    const HessianKernel& hessian;
    vector<int> pins;
    Vec params;
    size_t first = 0;
    vector<size_t> adj_fields;
    vector<size_t> hess_fields;
    bool contributes_dc_rhs = true;
    Vec values, uf, vf, uq, vq, hxf, hxq, hpf, hpq, df;

    PhysicsAc(const Device& d, const PhysicsDeviceData& data, double temp_c,
              size_t first_col, bool dc_rhs)
        : adjoint(cached_adjoint_kernel(*data.model)),
          hessian(cached_hessian_kernel(*data.model)),
          pins(data.resolved_pins), params(data.params),
          first(first_col), contributes_dc_rhs(dc_rhs) {
        const auto& law = *data.model;
        if (pins.empty()) resolve_physics_pins(d, pins);
        params.at(law.temp_k_param) = temp_c + 273.15;
        values.resize(pins.size());
        uf.resize(pins.size());
        vf.resize(pins.size());
        uq.resize(pins.size());
        vq.resize(pins.size());
        auto bind_fields = [&](const vector<int>& diff_params, vector<size_t>& out) {
            for (const auto& [name, index] : data.exposed_params) {
                auto it = std::find(diff_params.begin(), diff_params.end(), index);
                if (it == diff_params.end())
                    throw Error("E_SENSITIVITY", d.name + "." + name + " has no parameter derivative.");
                out.push_back(static_cast<size_t>(it - diff_params.begin()));
            }
            if (out.empty())
                for (size_t i = 0; i < diff_params.size(); ++i) out.push_back(i);
        };
        bind_fields(adjoint.diff_params, adj_fields);
        bind_fields(hessian.diff_params, hess_fields);
    }

    void bind_state(const Vec& x_dc) {
        for (size_t i = 0; i < pins.size(); ++i) values[i] = get(x_dc, pins[i]);
    }

    // Add AC second-order contraction to dc_rhs (if contributes_dc_rhs) and
    // direct AC parameter derivatives to gradient.
    void ac_contract(const Vec& lam_ac, const Vec& x_ac, double omega,
                     Vec* dc_rhs, Vec& gradient, bool emit_params) {
        auto pass = [&](bool imag_pass) {
            for (size_t i = 0; i < pins.size(); ++i) {
                int p = pins[i];
                double lr = read_re(lam_ac, p), li = read_im(lam_ac, p);
                double xr = read_re(x_ac, p), xi = read_im(x_ac, p);
                if (!imag_pass) {
                    uf[i] = lr;
                    vf[i] = xr;
                    uq[i] = omega * li;
                    vq[i] = xr;
                } else {
                    uf[i] = li;
                    vf[i] = xi;
                    uq[i] = -omega * lr;
                    vq[i] = xi;
                }
            }
            hessian.evaluate(values, 0.0, params, uf, vf, uq, vq,
                             contributes_dc_rhs && dc_rhs ? &hxf : nullptr,
                             contributes_dc_rhs && dc_rhs ? &hxq : nullptr,
                             emit_params ? &hpf : nullptr,
                             emit_params ? &hpq : nullptr);
            if (contributes_dc_rhs && dc_rhs) {
                for (size_t m = 0; m < pins.size(); ++m) {
                    if (pins[m] >= 0) (*dc_rhs)[pins[m]] -= (hxf[m] + hxq[m]);
                }
            }
            if (emit_params) {
                for (size_t i = 0; i < hess_fields.size(); ++i)
                    gradient[first + i] -= (hpf[hess_fields[i]] + hpq[hess_fields[i]]);
            }
        };
        pass(false);
        pass(true);
    }

    void dc_params(const Vec& lam_dc, Vec& gradient) {
        for (size_t i = 0; i < pins.size(); ++i) {
            uf[i] = -get(lam_dc, pins[i]);
            uq[i] = 0.0;
        }
        adjoint.evaluate(values, 0.0, params, uf, uq, nullptr, nullptr, &df, nullptr);
        for (size_t i = 0; i < adj_fields.size(); ++i)
            gradient[first + i] += df[adj_fields[i]];
    }
};

#if defined(MIRCH_BSIM4) || defined(MIRCH_OSDI)
// Local centered-difference Hessian of (G, C) with respect to each local
// pin voltage for opaque compact models (BSIM4 / OSDI). Computed once per
// compact device at the converged DC point and shared across all AC queries.
struct CompactAcHessian {
    static constexpr double dv = 1e-5;
    vector<int> index;
    struct PinSlope {
        int node;
        Entries dg, dc;
    };
    vector<PinSlope> slopes;

    CompactAcHessian(const Circuit& c, const Device& d, const Vec& x_dc)
        : index(d.pin.begin(), d.pin.end()) {
        int start = -1, count = 0;
#ifdef MIRCH_BSIM4
        if (d.model.level == 54) { start = d.bsim_start; count = d.bsim_count; }
#endif
#ifdef MIRCH_OSDI
        if (d.model.uses_osdi()) { start = d.osdi_start; count = d.osdi_count; }
#endif
        for (int k = 0; k < count; ++k) index.push_back(start + k);
        Circuit cell;
        cell.opt = c.opt;
        cell.nodes = static_cast<int>(index.size());
        cell.names.resize(index.size());
        Device local_dev = d;
        local_dev.pin = {0, 1, 2, 3};
#ifdef MIRCH_BSIM4
        if (d.model.level == 54) local_dev.bsim_start = count ? 4 : -1;
#endif
#ifdef MIRCH_OSDI
        if (d.model.uses_osdi()) local_dev.osdi_start = count ? 4 : -1;
#endif
        cell.devices.push_back(std::move(local_dev));
        Vec v(index.size());
        for (size_t i = 0; i < index.size(); ++i) v[i] = get(x_dc, index[i]);
        System sp, sm;
        for (size_t m = 0; m < index.size(); ++m) {
            if (index[m] < 0) continue;
            const double base = v[m];
            v[m] = base + dv;
            stamp(cell, v, 0.0, sp);
            v[m] = base - dv;
            stamp(cell, v, 0.0, sm);
            v[m] = base;
            auto diff_entries = [&](const Entries& a, const Entries& b) {
                std::map<std::pair<int,int>, double> acc;
                for (auto e : a) acc[{e.row, e.col}] += e.value;
                for (auto e : b) acc[{e.row, e.col}] -= e.value;
                Entries out;
                out.reserve(acc.size());
                for (auto& [rc, val] : acc)
                    if (val != 0.0) out.push_back({rc.first, rc.second, val / (2 * dv)});
                return out;
            };
            slopes.push_back({index[m], diff_entries(sp.df, sm.df), diff_entries(sp.dq, sm.dq)});
        }
    }

    void contract(const Vec& lam_ac, const Vec& x_ac, double omega, Vec& dc_rhs) const {
        for (const auto& pin : slopes) {
            double sum = 0.0;
            for (auto [r, col, g] : pin.dg) {
                int nr = index[r], nc = index[col];
                sum += g * (read_re(lam_ac, nr) * read_re(x_ac, nc)
                          + read_im(lam_ac, nr) * read_im(x_ac, nc));
            }
            for (auto [r, col, q] : pin.dc) {
                int nr = index[r], nc = index[col];
                sum += omega * q * (read_im(lam_ac, nr) * read_re(x_ac, nc)
                                  - read_re(lam_ac, nr) * read_im(x_ac, nc));
            }
            dc_rhs[pin.node] -= sum;
        }
    }
};
#endif

struct AcDesign {
    Sensitivity out;
    detail::ExperimentGradient experiment;
    struct Part {
        const Device* device;
        size_t column;
        bool is_ac_amp = false; // true for V.ac / I.ac checked bindings
    };
    vector<Part> parts;
    vector<PhysicsAc> physics;
    vector<bool> physics_emit;
    vector<bool> is_log;
    vector<detail::Geometry> geometry;
    std::map<size_t, size_t> inductor_col; // device index -> column in out.parameters
    std::map<const Device*, size_t> line_col;

    AcDesign(const Circuit& c, bool compact_geometry, const CheckedEdit* edit) {
        if (edit) out.edit = *edit;
        check(c.cascades.empty(), "Expected explicit devices for AC sensitivity.");
        check(!c.queries.empty(), "Request at least one measurement.");
        for (const auto& q : c.queries)
            check(q.metric == Metric::Real || q.metric == Metric::Imag ||
                  q.metric == Metric::Mag || q.metric == Metric::Phase,
                  q.name + " needs real, imag, mag or phase in AC sensitivity.");
        for (size_t idx = 0; idx < c.devices.size(); ++idx) {
            const auto& d = c.devices[idx];
            if (moving_storage(d))
                throw Error("E_SENSITIVITY", d.name + " has time-varying storage. AC requires a time-invariant bias.");
            size_t first = out.parameters.size();
            auto add = [&](const string& field, double value, bool log_coord = true) {
                out.parameters.push_back(d.name + "." + field);
                out.nominal.push_back(value);
                is_log.push_back(log_coord);
            };
            auto ir_fields = [&](const PhysicsDeviceData& data, bool dc_rhs, bool emit) {
                const auto& m = *data.model;
                if (emit) {
                    for (const auto& [name, index] : data.exposed_params)
                        add(name, data.params.at(index), false);
                    if (data.exposed_params.empty())
                        for (size_t p = 0; p < m.params.size(); ++p)
                            if (m.params[p].differentiable) add(m.params[p].name, data.params.at(p), false);
                }
                physics.emplace_back(d, data, c.opt.temp_c, first, dc_rhs);
                physics_emit.push_back(emit);
            };
            switch (d.kind) {
            case Kind::R:
                if (d.name.starts_with("r(")) continue;
                add("r", d.value);
                parts.push_back({&d, first, false});
                break;
            case Kind::C:
                check(d.source.wave == Wave::DC, d.name + " has no single storage parameter.");
                add("c", d.value);
                parts.push_back({&d, first, false});
                break;
            case Kind::L:
                check(d.source.wave == Wave::DC, d.name + " has no single storage parameter.");
                inductor_col.emplace(idx, first);
                add("l", d.value);
                parts.push_back({&d, first, false});
                break;
            case Kind::K:
                add("k", d.value, false);
                parts.push_back({&d, first, false});
                break;
            case Kind::T:
                line_col.emplace(&d, first);
                add("z0", d.value);
                add("td", d.td);
                parts.push_back({&d, first, false});
                break;
            case Kind::NMOS: case Kind::PMOS:
                if (d.model.level == 2 && d.physics && d.physics->model) {
                    ir_fields(*d.physics, true, true);
                    continue;
                }
                if (d.model.level != 1) {
#ifdef MIRCH_BSIM4
                    if (d.model.level == 54 && d.bsim) continue;
#endif
#ifdef MIRCH_OSDI
                    if (d.model.uses_osdi() && d.osdi) continue;
#endif
                    throw Error("E_SENSITIVITY", d.name + " requires a prepared compact model.");
                }
                add("w", d.w);
                add("l", d.l);
                parts.push_back({&d, first, false});
                break;
            case Kind::Physics:
                if (d.physics && d.physics->model) {
                    ir_fields(*d.physics, true, true);
                    continue;
                }
                throw Error("E_SENSITIVITY", d.name + " needs a prepared physics model.");
            case Kind::V: case Kind::I:
                if (edit && edit->fields.contains(d.name + ".value")) {
                    check(d.source.wave == Wave::DC, "Expected a constant source for " + d.name);
                    size_t col = out.parameters.size();
                    add("value", 1.0, false);
                    parts.push_back({&d, col, false});
                }
                if (edit && edit->fields.contains(d.name + ".ac")) {
                    size_t col = out.parameters.size();
                    add("ac", 1.0, false);
                    parts.push_back({&d, col, true});
                }
                continue;
            case Kind::E: case Kind::G:
                if (!edit || !edit->fields.contains(d.name + ".value")) continue;
                add("value", 1.0, false);
                parts.push_back({&d, first, false});
                break;
            case Kind::D: {
                if (!edit) continue;
                auto data = make_shockley_diode_data(d, c.opt.temp_c);
                for (int i = 0; i < data.model->temp_k_param; ++i) {
                    string key = data.model->params[i].name;
                    if (key == "n") key = "ideality";
                    if (edit->fields.contains(d.name + "." + key))
                        data.exposed_params.emplace_back(key, i);
                }
                if (!data.exposed_params.empty()) ir_fields(data, false, true);
                continue;
            }
            case Kind::NPN: case Kind::PNP:
                continue;
            default:
                throw Error("E_SENSITIVITY", "Unsupported device " + d.name);
            }
        }
        if (compact_geometry) {
            detail::Geometry::Cache cache;
            check(!c.has_parallel, "Compact geometry requires explicit independent devices.");
            for (const auto& d : c.devices) {
                if (d.kind != Kind::NMOS && d.kind != Kind::PMOS) continue;
                if (d.model.level == 1 || d.physics) continue;
                auto append = [&](bool width) {
                    string field = d.name + (width ? ".w" : ".l");
                    if (edit && !edit->fields.contains(field)) return;
                    geometry.emplace_back(c, d, width, cache);
                    out.parameters.push_back(field);
                    out.nominal.push_back(width ? d.w : d.l);
                    is_log.push_back(true);
                };
                if (d.model.level == 54) append(true);
                append(false);
            }
            check(!geometry.empty(), "No compact MOS geometry to differentiate. Omit --compact-geometry.");
            if (edit) out.compact_error.resize(c.queries.size());
        }
        check(edit || !out.parameters.empty(),
              "No independent R, L, C, K, T or level 1 geometry. "
              "Use --compact-geometry to request numerical compact MOS partials.");
        out.gradients.resize(c.queries.size());
    }
};

} // namespace

Sensitivity ac_sensitivity(const Circuit& c, bool compact_geometry,
                           const ExperimentLinks* links, const CheckedEdit* edit) {
    const double omega = (2.0 * std::numbers::pi) * c.opt.freq;
    if (!(omega > 0) || !std::isfinite(omega))
        throw Error("E_AC_FREQ", "AC requires a positive finite angular frequency");

    AcDesign design(c, compact_geometry, edit);
    auto& out = design.out;
    InitialTangent unused_tangent;
    design.experiment.bind(c, links, out, false, unused_tangent);

    size_t lines = 0;
    bool coupled = false;
    bool biased = false;
    bool has_nonlinear = false;
    for (const auto& d : c.devices) {
        lines += d.kind == Kind::T;
        coupled |= d.kind == Kind::K;
        biased |= needs_bias(d);
        has_nonlinear |= is_nonlinear_device(d);
    }
    const size_t unknowns = c.names.size() + 2 * lines;
    if (unknowns > std::numeric_limits<int>::max() / 2)
        throw Error("E_AC_SIZE", "AC system exceeds the matrix index range");
    if (coupled) check_winding_constraints(c);

    // 1. Solve DC operating point (matching ac.cpp) and retain DC Jacobian.
    Vec x_dc(c.size(), 0.0);
    DCNodes wide;
    System ac_sys, dc_sys_owned;
    const System* dc_sys = &ac_sys;
    size_t dc_unknowns = c.size();
    if (!lines) {
        if (biased) {
            x_dc = op_refined(c, out.forward, wide);
            if (wide.v.empty()) {
                stamp(c, x_dc, 0.0, ac_sys);
            } else {
                Vec currents;
                stamp_refined(c, x_dc, wide, ac_sys, currents);
            }
        } else {
            stamp(c, x_dc, 0.0, ac_sys);
        }
    } else {
        Circuit local = c;
        if (biased) {
            // Exact DC transmission-line model matching line.cpp::bias().
            Circuit dc_net = c;
            for (size_t k = 0; k < c.devices.size(); ++k) {
                if (c.devices[k].kind != Kind::T) continue;
                auto& e = dc_net.devices[k];
                e.kind = Kind::E;
                e.value = 1.0;
                e.branch = dc_net.size();
                dc_net.names.push_back("i(" + e.name + ")");
                Device g;
                g.kind = Kind::G;
                g.value = -1.0;
                g.pin = {e.pin[2], e.pin[3], e.branch, -1};
                g.name = e.name;
                g.origin = e.origin;
                dc_net.devices.push_back(std::move(g));
            }
            Vec x_dc_full = op(dc_net, out.forward);
            stamp(dc_net, x_dc_full, 0.0, dc_sys_owned);
            dc_sys = &dc_sys_owned;
            dc_unknowns = dc_net.size();
            x_dc.assign(x_dc_full.begin(), x_dc_full.begin() + c.size());
        }
        filter_devices(local, [](const Device& d) { return d.kind == Kind::T; });
        stamp(local, x_dc, 0.0, ac_sys);
    }

    // 2. Assemble forward AC matrix (real 2N x 2N block form) and T-line slots.
    Entries ac_mat;
    append_ac_matrix(ac_sys, omega, ac_mat, false);
    vector<LineSlot> line_slots;
    if (lines) {
        auto add_complex = [&](int row, int col, Phasor x) {
            if (row < 0 || col < 0) return;
            if (x.real()) {
                ac_mat.push_back({2*row, 2*col, x.real()});
                ac_mat.push_back({2*row+1, 2*col+1, x.real()});
            }
            if (x.imag()) {
                ac_mat.push_back({2*row, 2*col+1, -x.imag()});
                ac_mat.push_back({2*row+1, 2*col, x.imag()});
            }
        };
        int next = c.size();
        for (const auto& d : c.devices) {
            if (d.kind != Kind::T) continue;
            int a = next++, b = next++;
            auto [p, n, q, m] = d.pin;
            long double cycles = static_cast<long double>(c.opt.freq) * d.td;
            double angle = -2.0 * std::numbers::pi * std::remainder(cycles, 1.0L);
            Phasor t = std::polar(1.0, angle);
            auto stamp_end = [&](int i, int j, int u, int v, int w, int z) {
                add_complex(u, i, 1);
                add_complex(v, i, -1);
                add_complex(i, u, 1);
                add_complex(i, v, -1);
                add_complex(i, i, -d.value);
                add_complex(i, w, -t);
                add_complex(i, z, t);
                add_complex(i, j, -d.value * t);
            };
            stamp_end(a, b, p, n, q, m);
            stamp_end(b, a, q, m, p, n);
            line_slots.push_back({&d, a, b, t, design.line_col.at(&d)});
        }
    }

    // 3. Forward AC solve (matching ac.cpp compensated drive & refinement).
    Vec x_ac(2 * unknowns, 0.0), correction;
    auto inject = [&](int node, double value) {
        if (node < 0) return;
        double& prior = x_ac[2*node];
        double sum = prior + value;
        double low = std::abs(prior) >= std::abs(value) ? (prior - sum) + value : (value - sum) + prior;
        if (low) {
            if (correction.empty()) correction.resize(c.nodes);
            correction[node] += low;
        }
        prior = sum;
    };
    for (const auto& d : c.devices) {
        if (d.kind == Kind::V) x_ac[2*d.branch] = d.source.ac;
        else if (d.kind == Kind::I) {
            inject(d.pin[0], -d.source.ac);
            inject(d.pin[1], d.source.ac);
        }
    }
    for (size_t j = 0; j < correction.size(); ++j) x_ac[2*j] += correction[j];

    Linear ac_factor;
    Vec x_tail = solve_ac_linear(c, ac_mat, ac_factor, x_ac, out.forward);
    out.forward.method = lines ? "ac-line" : "ac";
    out.records = 1;

    out.values.reserve(c.queries.size());
    for (const auto& q : c.queries)
        out.values.push_back(measure_phasor(probe_phasor(x_ac, x_tail, q), q));

    // Prepare per-device DC state evaluations once (shared across all queries).
    for (auto& p : design.physics) p.bind_state(x_dc);
    for (auto& g : design.geometry) g.evaluate(x_dc);
#if defined(MIRCH_BSIM4) || defined(MIRCH_OSDI)
    vector<CompactAcHessian> compact_hessians;
    for (const auto& d : c.devices) {
        if ((d.kind != Kind::NMOS && d.kind != Kind::PMOS) || d.model.level == 1 || d.physics)
            continue;
        compact_hessians.emplace_back(c, d, x_dc);
    }
#endif

    // 4. Build real transpose of AC matrix and DC Jacobian (factored once,
    //    reused across all queries).
    Entries ac_mat_t;
    ac_mat_t.reserve(ac_mat.size());
    for (auto e : ac_mat) ac_mat_t.push_back({e.col, e.row, e.value});
    Linear ac_adj_factor;
    AcDrives ac_adj_drives(c, ac_mat_t, ac_adj_factor);

    Entries dc_mat_t;
    Linear dc_adj_factor;
    bool dc_factored = false;
    if (has_nonlinear) {
        dc_mat_t.reserve(dc_sys->df.size());
        for (auto e : dc_sys->df) dc_mat_t.push_back({e.col, e.row, e.value});
    }

    const size_t geom_base = out.nominal.size() - design.geometry.size();
    constexpr double rad_to_deg = 180.0 / std::numbers::pi;

    // 5. Coupled DC+AC double-adjoint per query.
    for (size_t qi = 0; qi < c.queries.size(); ++qi) {
        const auto& q = c.queries[qi];
        auto& result = out.values[qi];
        if (result.status != "ok") continue;

        const Phasor v = probe_phasor(x_ac, x_tail, q);
        double wr = 0.0, wi = 0.0;
        switch (q.metric) {
        case Metric::Real:
            wr = 1.0;
            break;
        case Metric::Imag:
            wi = 1.0;
            break;
        case Metric::Mag: {
            const double r = std::hypot(v.real(), v.imag());
            if (!(r > 0.0)) {
                // |v| has a conical singularity at v = 0; refuse to invent a slope.
                result.status = "singular_magnitude";
                continue;
            }
            wr = v.real() / r;
            wi = v.imag() / r;
            break;
        }
        case Metric::Phase: {
            const double r = std::hypot(v.real(), v.imag());
            if (!(r > 0.0)) {
                result.status = "undefined_phase";
                continue;
            }
            const double scale = rad_to_deg / r;
            wr = -scale * (v.imag() / r);
            wi = scale * (v.real() / r);
            if (!std::isfinite(wr) || !std::isfinite(wi)) {
                result.status = "undefined_phase";
                continue;
            }
            break;
        }
        default:
            continue;
        }

        Vec lam_ac(2 * unknowns, 0.0);
        if (q.index >= 0) {
            lam_ac[2*q.index] += wr;
            lam_ac[2*q.index+1] += wi;
        }
        if (q.negative >= 0) {
            lam_ac[2*q.negative] -= wr;
            lam_ac[2*q.negative+1] -= wi;
        }
        ac_adj_drives.solve(lam_ac, out.reverse);

        auto& grad = out.gradients[qi];
        grad.assign(out.nominal.size(), 0.0);

        // Compute DC-bias-shift coupling RHS from all nonlinear devices, and
        // solve G^T lam_dc = dc_rhs when nonzero.
        Vec lam_dc;
        bool has_dc_adj = false;
        if (has_nonlinear) {
            Vec dc_rhs(dc_unknowns, 0.0);
            for (const auto& d : c.devices) {
                switch (d.kind) {
                case Kind::D: {
                    int p = d.pin[0], n = d.pin[1];
                    if (p == n) break;
                    auto [is, scale] = diode_data(d.model, c.opt.temp_c);
                    double vd = drop_dc(x_dc, wide, p, n);
                    double z = vd / scale;
                    double id = z < 700 ? is * std::expm1(z) : std::exp(z + std::log(is)) - is;
                    double g = (z < -0.5 ? is * std::exp(z) : id + is) / scale;
                    double dlr = read_re(lam_ac, p) - read_re(lam_ac, n);
                    double dli = read_im(lam_ac, p) - read_im(lam_ac, n);
                    double dxr = read_re(x_ac, p) - read_re(x_ac, n);
                    double dxi = read_im(x_ac, p) - read_im(x_ac, n);
                    double delta = (g / scale) * (dlr * dxr + dli * dxi);
                    if (!std::isfinite(delta))
                        throw Error("E_SENSITIVITY", d.name + " nonfinite diode second derivative.");
                    if (p >= 0) dc_rhs[p] -= delta;
                    if (n >= 0) dc_rhs[n] += delta;
                    break;
                }
                case Kind::NMOS: case Kind::PMOS:
                    if (d.model.level == 1)
                        eval_level1_ac(d, x_dc, lam_ac, x_ac, &dc_rhs);
                    break;
                case Kind::NPN: case Kind::PNP:
                    bipolar_ac_hessian(d, x_dc, lam_ac, x_ac, omega, dc_rhs);
                    break;
                default:
                    break;
                }
            }
            for (size_t k = 0; k < design.physics.size(); ++k)
                design.physics[k].ac_contract(lam_ac, x_ac, omega, &dc_rhs, grad, design.physics_emit[k]);
#if defined(MIRCH_BSIM4) || defined(MIRCH_OSDI)
            for (const auto& ch : compact_hessians)
                ch.contract(lam_ac, x_ac, omega, dc_rhs);
#endif
            has_dc_adj = std::any_of(dc_rhs.begin(), dc_rhs.end(), [](double val) { return val != 0.0; });
            if (has_dc_adj) {
                lam_dc = std::move(dc_rhs);
                if (dc_factored) dc_adj_factor.resolve(lam_dc, out.reverse);
                else {
                    dc_adj_factor.solve(dc_mat_t, lam_dc, out.reverse);
                    dc_factored = true;
                }
            }
        } else {
            for (size_t k = 0; k < design.physics.size(); ++k)
                design.physics[k].ac_contract(lam_ac, x_ac, omega, nullptr, grad, design.physics_emit[k]);
        }

        if (has_dc_adj) {
            for (size_t k = 0; k < design.physics.size(); ++k)
                if (design.physics_emit[k]) design.physics[k].dc_params(lam_dc, grad);
        }

        // Direct AC + DC parameter sensitivities for all explicit parts.
        auto wc_unit = [&](int r, int col) {
            return read_im(lam_ac, r) * read_re(x_ac, col)
                 - read_re(lam_ac, r) * read_im(x_ac, col);
        };
        for (const auto& [d, col, is_ac_amp] : design.parts) {
            const int p = d->pin[0], n = d->pin[1];
            const double dlr = read_re(lam_ac, p) - read_re(lam_ac, n);
            const double dli = read_im(lam_ac, p) - read_im(lam_ac, n);
            const double dxr = read_re(x_ac, p) - read_re(x_ac, n);
            const double dxi = read_im(x_ac, p) - read_im(x_ac, n);

            switch (d->kind) {
            case Kind::R:
                if (p == n) break;
                grad[col] += (dlr * dxr + dli * dxi) / d->value;
                if (has_dc_adj) {
                    double fl = get(lam_dc, p) - get(lam_dc, n);
                    grad[col] += fl * (drop_dc(x_dc, wide, p, n) / d->value);
                }
                break;
            case Kind::C:
                if (p == n) break;
                grad[col] -= omega * d->value * (dli * dxr - dlr * dxi);
                break;
            case Kind::L: {
                int b = d->branch;
                grad[col] += omega * d->value * wc_unit(b, b);
                break;
            }
            case Kind::K: {
                auto [ia, ib] = d->windings;
                int ba = c.devices[ia].branch, bb = c.devices[ib].branch;
                double root_ab = static_cast<double>(
                    std::sqrt(static_cast<long double>(c.devices[ia].value)) *
                    std::sqrt(static_cast<long double>(c.devices[ib].value)));
                double cross = wc_unit(ba, bb) + wc_unit(bb, ba);
                // dM/dk = sqrt(La * Lb)
                grad[col] += omega * root_ab * cross;
                // dM/d(log La) = dM/d(log Lb) = 0.5 * M
                double m_val = mutual_inductance(c, *d);
                double half_m = 0.5 * omega * m_val * cross;
                grad[design.inductor_col.at(ia)] += half_m;
                grad[design.inductor_col.at(ib)] += half_m;
                break;
            }
            case Kind::V:
                if (is_ac_amp) grad[col] += read_re(lam_ac, d->branch);
                else if (has_dc_adj) grad[col] += lam_dc[d->branch];
                break;
            case Kind::I:
                if (is_ac_amp) grad[col] += read_re(lam_ac, n) - read_re(lam_ac, p);
                else if (has_dc_adj) grad[col] -= (get(lam_dc, p) - get(lam_dc, n));
                break;
            case Kind::E: {
                double cr = read_re(x_ac, d->pin[2]) - read_re(x_ac, d->pin[3]);
                double ci = read_im(x_ac, d->pin[2]) - read_im(x_ac, d->pin[3]);
                grad[col] += read_re(lam_ac, d->branch) * cr + read_im(lam_ac, d->branch) * ci;
                if (has_dc_adj)
                    grad[col] += lam_dc[d->branch] * drop_dc(x_dc, wide, d->pin[2], d->pin[3]);
                break;
            }
            case Kind::G: {
                double cr = read_re(x_ac, d->pin[2]) - read_re(x_ac, d->pin[3]);
                double ci = read_im(x_ac, d->pin[2]) - read_im(x_ac, d->pin[3]);
                grad[col] -= (dlr * cr + dli * ci);
                if (has_dc_adj)
                    grad[col] -= (get(lam_dc, p) - get(lam_dc, n)) *
                                 drop_dc(x_dc, wide, d->pin[2], d->pin[3]);
                break;
            }
            case Kind::NMOS: case Kind::PMOS: {
                auto lv = eval_level1_ac(*d, x_dc, lam_ac, x_ac, nullptr);
                if (lv.active_drain >= 0 || lv.active_source >= 0) {
                    double fl_r = read_re(lam_ac, lv.active_drain) - read_re(lam_ac, lv.active_source);
                    double fl_i = read_im(lam_ac, lv.active_drain) - read_im(lam_ac, lv.active_source);
                    double term = fl_r * lv.i_ac_r + fl_i * lv.i_ac_i;
                    if (has_dc_adj)
                        term += (get(lam_dc, d->pin[0]) - get(lam_dc, d->pin[2])) * lv.i_dc;
                    grad[col] -= term;
                    grad[col + 1] += term;
                }
                break;
            }
            case Kind::T:
                // Handled below via line_slots.
                break;
            default:
                break;
            }
        }

        // Lossless transmission line derivatives w.r.t. log(Z0) and log(td).
        long double dphi_df = 0.0L;
        for (const auto& ls : line_slots) {
            const auto& d = *ls.device;
            auto [p, n, q_pin, m] = d.pin;
            auto end_deriv = [&](int i, int j, int w, int z) {
                Phasor li = read_phasor(lam_ac, i);
                Phasor ii = read_phasor(x_ac, i);
                Phasor ij = read_phasor(x_ac, j);
                Phasor vw = read_phasor(x_ac, w) - read_phasor(x_ac, z);
                Phasor pz = d.value * (ii + ls.t * ij);
                grad[ls.z0_col] += li.real() * pz.real() + li.imag() * pz.imag();
                Phasor qwave = ls.t * (vw + d.value * ij);
                double phase_dot = li.real() * qwave.imag() - li.imag() * qwave.real();
                grad[ls.z0_col + 1] += (omega * d.td) * phase_dot;
                if (design.experiment.moving_frequency())
                    dphi_df += static_cast<long double>(2.0 * std::numbers::pi * d.td) * phase_dot;
            };
            end_deriv(ls.a, ls.b, q_pin, m);
            end_deriv(ls.b, ls.a, p, n);
        }

        // Compact model W/L numerical stencil (--compact-geometry).
        for (size_t k = 0; k < design.geometry.size(); ++k) {
            detail::Estimate est;
            design.geometry[k].project_ac(est, lam_ac, x_ac, omega, has_dc_adj ? &lam_dc : nullptr);
            grad[geom_base + k] = design.geometry[k].checked(est, q.name, result.value);
            if (!out.compact_error.empty()) {
                long double gain = std::abs(out.edit.fields.at(out.parameters[geom_base + k])) /
                                   out.nominal[geom_base + k];
                out.fractional_gain = std::max(out.fractional_gain, gain);
                out.compact_error[qi] += gain * est.disagreement;
            }
        }

        // Exact frequency derivative (dphi/df) for --wrt tone.freq / ac.freq
        // or any checked parameter linked to ac(freq=...).
        if (design.experiment.moving_frequency()) {
            for (auto [r, col, qval] : ac_sys.dq)
                dphi_df -= static_cast<long double>(2.0 * std::numbers::pi) * qval * wc_unit(r, col);
            if (!std::isfinite(static_cast<double>(dphi_df)))
                throw Error("E_SENSITIVITY", "Nonfinite frequency derivative for " + q.name);
            design.experiment.frequency_contribution(qi, dphi_df);
        }

        for (size_t k = 0; k < grad.size(); ++k) {
            if (design.is_log[k]) grad[k] /= out.nominal[k];
            check(std::isfinite(grad[k]), "Nonfinite derivative for " + out.parameters[k]);
        }
    }

    design.experiment.complete(out);
    if (!out.compact_error.empty())
        for (size_t i = 0; i < c.queries.size(); ++i) out.check_projection(i, c.queries[i].name);
    return std::move(out);
}

} // namespace mirch
