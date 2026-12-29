#include "ac_null.hpp"
#include "ac_sensitivity.hpp"
#include "ac_gradient_grid.hpp"
#include "analysis.hpp"
#include "stamp.hpp"
#include "ac_ports.hpp"
#include "bipolar.hpp"
#include "compiled_plan.hpp"
#include "compact_ac.hpp"
#include "dc.hpp"
#include "diode.hpp"
#include "experiment_gradient.hpp"
#include "level1_bias.hpp"
#include "line_phasor.hpp"
#include "magnetics.hpp"
#include "physics_models.hpp"
#include "storage.hpp"

#include <algorithm>
#include <complex>
#include <cmath>
#include <limits>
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
    case Kind::G: case Kind::E: case Kind::F: case Kind::H: case Kind::T:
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
    case Kind::OSDI: case Kind::NPN: case Kind::PNP: case Kind::Physics:
        return true;
    default:
        return false;
    }
}

bool has_nonlinear_storage_device(const Device& d) {
    return d.kind == Kind::OSDI || d.kind == Kind::NPN || d.kind == Kind::PNP || d.kind == Kind::Physics ||
           ((d.kind == Kind::NMOS || d.kind == Kind::PMOS) && d.model.level != 1);
}

long double comp_val(const Vec& v, const Vec& tail, int k, int part) {
    if (k < 0) return 0.0L;
    long double hi = static_cast<long double>(v[2*k + part]);
    if (!tail.empty()) hi += static_cast<long double>(tail[2*k + part]);
    return hi;
}

// Subtract high parts before adding tail differences so huge common-mode
// voltages (e.g. 1e18 V or 1e-30 ohm contact drops) never cancel.
long double comp_diff(const Vec& v, const Vec& tail, int p, int n, int part) {
    long double d = (p < 0 ? 0.0L : static_cast<long double>(v[2*p + part]))
                  - (n < 0 ? 0.0L : static_cast<long double>(v[2*n + part]));
    if (!tail.empty())
        d += (p < 0 ? 0.0L : static_cast<long double>(tail[2*p + part]))
           - (n < 0 ? 0.0L : static_cast<long double>(tail[2*n + part]));
    return d;
}

long double comp_dc_val(const Vec& v, const Vec& tail, int k) {
    if (k < 0) return 0.0L;
    long double hi = static_cast<long double>(v[k]);
    if (!tail.empty()) hi += static_cast<long double>(tail[k]);
    return hi;
}

long double comp_dc_diff(const Vec& v, const Vec& tail, int p, int n) {
    long double d = (p < 0 ? 0.0L : static_cast<long double>(v[p]))
                  - (n < 0 ? 0.0L : static_cast<long double>(v[n]));
    if (!tail.empty())
        d += (p < 0 ? 0.0L : static_cast<long double>(tail[p]))
           - (n < 0 ? 0.0L : static_cast<long double>(tail[n]));
    return d;
}

std::complex<long double> comp_phasor(const Vec& v, const Vec& tail, int k) {
    return {comp_val(v, tail, k, 0), comp_val(v, tail, k, 1)};
}

std::complex<long double> comp_phasor_diff(const Vec& v, const Vec& tail, int p, int n) {
    return {comp_diff(v, tail, p, n, 0), comp_diff(v, tail, p, n, 1)};
}

Phasor probe_phasor(const Vec& x, const Vec& tail, const Query& q) {
    return {static_cast<double>(comp_diff(x, tail, q.index, q.negative, 0)),
            static_cast<double>(comp_diff(x, tail, q.index, q.negative, 1))};
}

double drop_dc(const Vec& x, const DCNodes* wide, int p, int n) {
    if (wide) return wide->drop(p, n);
    return get(x, p) - get(x, n);
}

struct LineSlot {
    const Device* device;
    int a, b;                    // complex unknown indices in [c.size(), unknowns)
    std::complex<long double> t; // exact quarter-turn phasor exp(-j omega td)
    size_t z0_col;               // column in out.parameters (td is z0_col + 1)
};

// Exact analytical Level-1 MOS second-order contraction for AC bias-shift
// adjoint, plus direct AC and DC W/L terms. Shares refined DC terminal drops
// with level1_bias.hpp and uses compensated AC/adjoint terminal differences.
struct Level1Ac {
    double d_dc_shift = 0; // signed threshold derivative of DC drain current
    long double direct_shift = 0; // direct AC gradient at fixed operating point
    double i_dc = 0;        // signed drain current into physical drain pin
    long double i_ac_r = 0; // linear AC channel current into active drain (real)
    long double i_ac_i = 0; // linear AC channel current into active drain (imag)
    int active_drain = -1;
    int active_source = -1;
};

struct Level1Kink {
    Vec rhs;
    const Device* device;
    long double direct_shift;
};

Level1Ac eval_level1_ac(const Device& d, const Vec& x_dc, const DCNodes* wide,
                        const Vec& lam_ac, const Vec& lam_tail,
                        const Vec& x_ac, const Vec& x_tail, Vec* dc_rhs,
                        vector<Level1Kink>* kink_rhss = nullptr) {
    Level1Ac res;
    const auto [drain, gate, source, body] = d.pin;
    if (drain == source) return res;
    const auto& m = d.model;
    const double sign = d.kind == Kind::NMOS ? 1.0 : -1.0;
    // Use exactly the same branches and terminal drops as the forward stamp.
    // A representable small overdrive can carry a real width derivative.
    const auto bias = level1_bias(d, x_dc, wide);
    const bool rev = bias.vds < 0;
    const int a = rev ? source : drain;
    const int s = rev ? drain : source;
    res.active_drain = a;
    res.active_source = s;
    const double vd = std::abs(bias.vds);
    const double over = bias.over, b1 = bias.body_factor;
    const double vsb = sign * drop_dc(x_dc, wide, s, body);
    const double b2 = vsb >= 0 && m.gamma != 0 ? -0.5 * b1 / (m.phi + vsb) : 0;
    const double beta = m.kp * (d.w / d.l);

    const long double dxd_r = comp_diff(x_ac, x_tail, a, s, 0);
    const long double dxd_i = comp_diff(x_ac, x_tail, a, s, 1);
    const long double dxg_r = comp_diff(x_ac, x_tail, gate, s, 0);
    const long double dxg_i = comp_diff(x_ac, x_tail, gate, s, 1);
    const long double dxsb_r = comp_diff(x_ac, x_tail, s, body, 0);
    const long double dxsb_i = comp_diff(x_ac, x_tail, s, body, 1);
    const long double dxo_r = dxg_r - b1 * dxsb_r;
    const long double dxo_i = dxg_i - b1 * dxsb_i;

    auto push_hess = [&](Vec& target, double io_v, double ioo_v, double iod_v, double idd_v,
                         double b1_v, double b2_v) {
        const long double lr = comp_diff(lam_ac, lam_tail, a, s, 0);
        const long double li = comp_diff(lam_ac, lam_tail, a, s, 1);
        // A signed VTO increment acts like the opposite gate increment.
        // Keep the direct term separate even when the gate is tied.
        long double direct = 0;
        auto push = [&](long double u, long double dxd, long double dxo, long double dxsb) {
            if (!u) return;
            const long double d_vd = idd_v * dxd + iod_v * dxo;
            const long double d_vg = iod_v * dxd + ioo_v * dxo;
            const long double d_vsb = -b1_v * d_vg - io_v * b2_v * dxsb;
            const long double scale = sign * u;
            if (a >= 0) target[a] -= static_cast<double>(scale * d_vd);
            direct += scale * d_vg;
            if (gate >= 0) target[gate] -= static_cast<double>(scale * d_vg);
            if (body >= 0) target[body] += static_cast<double>(scale * d_vsb);
            if (s >= 0) target[s] -= static_cast<double>(scale * (-d_vd - d_vg + d_vsb));
        };
        push(lr, dxd_r, dxo_r, dxsb_r);
        push(li, dxd_i, dxo_i, dxsb_i);
        return direct;
    };
    auto record_kink = [&](Vec&& krhs, long double direct = 0) {
        if (direct || std::any_of(krhs.begin(), krhs.end(), [](double val) { return val != 0.0; }))
            kink_rhss->push_back({std::move(krhs),&d,direct});
    };

    if (over == 0) {
        // Exact threshold boundary (over = 0): channel current and AC transconductance
        // vanish, but d(gm)/d(over) (or d(gds)/d(over) at vd = 0) jumps across over = 0.
        if (dc_rhs && kink_rhss) {
            Vec krhs(dc_rhs->size(), 0.0);
            auto direct = vd > 0
                ? push_hess(krhs, 0.0, beta * (1.0 + m.lambda * vd), 0.0, 0.0, b1, 0.0)
                : push_hess(krhs, 0.0, 0.0, beta, -beta, b1, 0.0);
            record_kink(std::move(krhs),direct);
        }
        return res;
    }
    if (!(over > 0)) return res;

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
    res.d_dc_shift = rev ? io : -io;
    res.i_dc = sign * (rev ? -1.0 : 1.0) * id_mag;
    res.i_ac_r = id * dxd_r + io * dxo_r;
    res.i_ac_i = id * dxd_i + io * dxo_i;

    if (dc_rhs) {
        res.direct_shift = push_hess(*dc_rhs, io, ioo, iod, idd, b1, b2);
        if (kink_rhss) {
            // Pinch-off boundary (vd == over > 0): second derivatives jump by +/- beta*(1+lambda*vd).
            if (vd == over) {
                Vec krhs(dc_rhs->size(), 0.0);
                const double jump = beta * mod;
                auto direct = push_hess(krhs, 0.0, jump, -jump, jump, b1, 0.0);
                record_kink(std::move(krhs),direct);
            }
            // For signed v = Vds, swapping the active source changes the
            // reverse overdrive by -(1+b1)*v to first order. Thus the v²
            // coefficients of Id/beta are λ*over - 1/2 and
            // -λ*over - 1/2 - b1. Without modulation or body effect the
            // two triode laws are the same polynomial through reversal.
            if (vd == 0 && (m.lambda != 0 || b1 != 0)) {
                Vec krhs(dc_rhs->size(), 0.0);
                const double jump_idd = 2.0 * beta * (2.0 * m.lambda * over + b1);
                push_hess(krhs, 0.0, 0.0, 0.0, jump_idd, 0.0, 0.0);
                record_kink(std::move(krhs));
            }
            // The forward-bias tangent joins the square root with equal
            // first derivatives but zero curvature on the tangent side.
            if (b2 != 0 && vsb == 0 && s != body) {
                Vec krhs(dc_rhs->size(), 0.0);
                push_hess(krhs, io, 0.0, 0.0, 0.0, b1, b2);
                record_kink(std::move(krhs));
            }
            if (m.gamma != 0 && s != body && vsb == -2 * m.phi) {
                Vec krhs(dc_rhs->size(), 0.0);
                const double db1 = m.gamma / (2.0 * std::sqrt(m.phi));
                const long double lr = comp_diff(lam_ac, lam_tail, a, s, 0);
                const long double li = comp_diff(lam_ac, lam_tail, a, s, 1);
                const long double jump_vsb = -io * db1 * (lr * dxsb_r + li * dxsb_i);
                if (s >= 0) krhs[s] -= static_cast<double>(sign * jump_vsb);
                if (body >= 0) krhs[body] += static_cast<double>(sign * jump_vsb);
                record_kink(std::move(krhs));
            }
        }
    }
    return res;
}

// Physics IR device helper for coupled AC sensitivity: evaluates both
// exact second-order contractions (HessianKernel) and DC first-order
// parameter partials (AdjointKernel), matching compiled_plan.cpp refined
// terminal drops and using compensated AC/adjoint terminal differences.
struct PhysicsAc {
    const Device* device;
    const PhysicsModel* model;
    const AdjointKernel& adjoint;
    const HessianKernel& hessian;
    vector<int> pins;
    Vec params;
    size_t first = 0;
    vector<size_t> adj_fields;
    vector<size_t> hess_fields;
    bool contributes_dc_rhs = true;
    int rth_param = -1;
    int rth_adj_col = -1;
    bool two_elec_pins = false;
    bool four_elec_mos = false;
    Vec values, uf, vf, uq, vq, hxf, hxq, hpf, hpq, df;

    PhysicsAc(const Device& d, const PhysicsDeviceData& data, double temp_c,
              size_t first_col, bool dc_rhs)
        : device(&d), model(data.model),
          adjoint(cached_adjoint_kernel(*data.model)),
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
        two_elec_pins = (model != &thermal_case_model() &&
                         (thermal_sink_pin(d) >= 0 || law.num_external_ports() == 2) &&
                         pins.size() >= 2);
        four_elec_mos = (model == &ekv_mos_model() || model == &level1_mos_model()) &&
                        pins.size() >= 4;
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
        if (thermal_sink_pin(d) >= 0) {
            rth_param = law.find_param("rth");
            if (rth_param >= 0) {
                for (size_t i = 0; i < adj_fields.size(); ++i) {
                    if (adjoint.diff_params[adj_fields[i]] == rth_param) {
                        rth_adj_col = static_cast<int>(i);
                        break;
                    }
                }
            }
        }
    }

    void bind_state(const Vec& x_dc, const DCNodes* wide) {
        // Match compiled_plan.cpp::stamp_physics_device refined drops identically.
        int sink = wide ? thermal_sink_pin(*device) : -1;
        int parent = sink >= 0 ? device->pin[sink] : -1;
        for (size_t i = 0; i < pins.size(); ++i) {
            double v = get(x_dc, pins[i]);
            if (parent >= 0 && pins[i] == parent) v = x_dc[device->physics_start];
            else if (wide && model != &thermal_case_model() && i < 2)
                v = i ? 0.0 : wide->drop(pins[0], pins[1]);
            values[i] = v;
        }
    }

    // Add AC second-order contraction to dc_rhs (if contributes_dc_rhs) and
    // direct AC parameter derivatives to lgrad.
    void ac_contract(const Vec& lam_ac, const Vec& lam_tail,
                     const Vec& x_ac, const Vec& x_tail, double omega,
                     Vec* dc_rhs, vector<long double>& lgrad, bool emit_params) {
        auto read_pin = [&](const Vec& v, const Vec& tail, size_t i, int part) -> double {
            if (two_elec_pins && i < 2)
                return i == 0 ? static_cast<double>(comp_diff(v, tail, pins[0], pins[1], part)) : 0.0;
            if (four_elec_mos && i < 4)
                return i == 2 ? 0.0 : static_cast<double>(comp_diff(v, tail, pins[i], pins[2], part));
            return static_cast<double>(comp_val(v, tail, pins[i], part));
        };
        auto pass = [&](bool imag_pass) {
            for (size_t i = 0; i < pins.size(); ++i) {
                double lr = read_pin(lam_ac, lam_tail, i, 0);
                double li = read_pin(lam_ac, lam_tail, i, 1);
                double xr = read_pin(x_ac, x_tail, i, 0);
                double xi = read_pin(x_ac, x_tail, i, 1);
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
                    lgrad[first + i] -= static_cast<long double>(hpf[hess_fields[i]])
                                      + static_cast<long double>(hpq[hess_fields[i]]);
            }
        };
        pass(false);
        pass(true);
    }

    void dc_params(const Vec& lam_dc, const Vec& lam_dc_tail, const DCNodes* wide,
                   vector<long double>& lgrad) {
        for (size_t i = 0; i < pins.size(); ++i) {
            if (two_elec_pins && i < 2)
                uf[i] = i == 0 ? -static_cast<double>(comp_dc_diff(lam_dc, lam_dc_tail, pins[0], pins[1])) : 0.0;
            else if (four_elec_mos && i < 4)
                uf[i] = i == 2 ? 0.0 : -static_cast<double>(comp_dc_diff(lam_dc, lam_dc_tail, pins[i], pins[2]));
            else
                uf[i] = -static_cast<double>(comp_dc_val(lam_dc, lam_dc_tail, pins[i]));
            uq[i] = 0.0;
        }
        adjoint.evaluate(values, 0.0, params, uf, uq, nullptr, nullptr, &df, nullptr);
        for (size_t i = 0; i < adj_fields.size(); ++i)
            lgrad[first + i] += df[adj_fields[i]];
        // When bind_state zeroed the nearly-isothermal sink branch (Tbody - Tparent)/Rth
        // to match stamp_refined, restore its exact d/d(rth) contribution here.
        if (wide && rth_adj_col >= 0 && rth_param >= 0) {
            int sink = thermal_sink_pin(*device);
            int parent = sink >= 0 ? device->pin[sink] : -1;
            if (parent >= 0) {
                double rth = params[rth_param];
                double heat = wide->drop(device->physics_start, parent) / rth;
                long double dlam = comp_dc_diff(lam_dc, lam_dc_tail, device->physics_start, parent);
                lgrad[first + rth_adj_col] += dlam * (static_cast<long double>(heat) / rth);
            }
        }
    }
};

struct AcDesign {
    vector<string> numerical_geometry;
    std::map<string,string> refused_geometry;
    bool available = false;
    vector<string> parameters;
    Vec nominal;
    struct Part {
        const Device* device;
        size_t column;
        bool is_ac_amp = false; // true for V.ac / I.ac checked bindings
    };
    vector<Part> parts;
    vector<PhysicsAc> physics;
    vector<detail::CompactAc> compact;
    std::map<const Device*,size_t> shift_col; // Level 1, signed volts
    vector<bool> physics_emit;
    vector<bool> is_log;
    std::map<size_t, size_t> inductor_col; // device index -> column in parameters
    std::map<const Device*, size_t> line_col;
    size_t lines = 0;
    bool coupled = false;
    bool biased = false;
    bool has_nonlinear = false;
    bool has_nl_storage = false;
    size_t unknowns = 0;

    AcDesign(const Circuit& c, std::optional<bool> compact_geometry, const CheckedEdit* edit, bool delvto) {
        check(c.cascades.empty(), "Expected explicit devices for AC sensitivity.");
        check(!c.queries.empty(), "Request at least one measurement.");
        for (const auto& q : c.queries) {
            check(q.band == Metric::Value, q.name + " is a band measurement. Request a phasor at each frequency for AC sensitivity.");
            check(q.device_current < 0, q.name + " needs an AC device current derivative. "
                  "Use a series 0 V source and probe its branch.");
            check(q.metric == Metric::Real || q.metric == Metric::Imag ||
                  q.metric == Metric::Mag || q.metric == Metric::Phase || q.metric == Metric::Decibels,
                  q.name + " needs real, imag, mag, db or phase in AC sensitivity.");
        }
        available = !compact_geometry && !edit;
        bool any_shift = false;
        for (size_t idx = 0; idx < c.devices.size(); ++idx) {
            const auto& d = c.devices[idx];
            if (moving_storage(d))
                throw Error("E_SENSITIVITY", d.name + " has time-varying storage. AC requires a time-invariant bias.");
            lines += d.kind == Kind::T;
            coupled |= d.kind == Kind::K;
            biased |= needs_bias(d);
            has_nonlinear |= is_nonlinear_device(d);
            has_nl_storage |= has_nonlinear_storage_device(d);

            size_t first = parameters.size();
            auto add = [&](const string& field, double value, bool log_coord = true) {
                parameters.push_back(d.name + "." + field);
                nominal.push_back(value);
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
            const bool shift = delvto && (!edit || edit->fields.contains(d.name+".delvto"));
            switch (d.kind) {
            case Kind::R:
                if (d.name.starts_with("r(")) continue;
                add("r", edit ? d.value : d.nominal_value());
                parts.push_back({&d, first, false});
                break;
            case Kind::C:
                check(d.source.wave == Wave::DC, d.name + " has no single storage parameter.");
                add("c", edit ? d.value : d.nominal_value());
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
#ifdef MIRCH_OSDI
            case Kind::OSDI: {
                auto& device = compact.emplace_back(d);
                const auto& params = d.osdi_binding->parameters;
                if (compact_geometry.value_or(true)) for (size_t j=0; j<params.size(); ++j) {
                    const auto& [key,value] = params[j];
                    if ((edit && !edit->fields.contains(d.name+"."+key)) || !osdi_real_parameter(d,key)) continue;
                    device.add_descriptor(j,parameters.size());
                    add(key,value,value != 0);
                    numerical_geometry.push_back(parameters.back());
                }
                continue;
            }
#endif
            case Kind::NMOS: case Kind::PMOS:
                if (shift) {
                    check(!c.has_parallel, "Threshold sensitivity requires explicit independent devices.");
                    check(d.model.level != 2, d.name + " has no delvto on this model.");
                    any_shift = true;
                }
                if (d.model.level == 2 && d.physics && d.physics->model) {
                    ir_fields(*d.physics, true, true);
                    continue;
                }
                if (d.model.level != 1) {
                    auto& device = compact.emplace_back(d);
                    using Field = detail::Geometry::Field;
                    auto append = [&](Field field, const string& name, double nominal) {
                        if (edit && !edit->fields.contains(d.name+"."+name)) return;
                        if (c.has_parallel) {
                            string key = d.name+"."+name;
                            string why = key+" requires explicit independent devices.";
                            if (!available) throw Error("E_SENSITIVITY",why);
                            refused_geometry.emplace(key,why);
                            return;
                        }
                        device.add(field,parameters.size());
                        add(name,nominal);
                        numerical_geometry.push_back(parameters.back());
                    };
                    if (compact_geometry.value_or(true)) {
                        if (!d.model.cmg()) append(Field::Width,"w",d.w);
                        append(Field::Length,"l",d.l);
#ifdef MIRCH_OSDI
                        if (d.model.cmg()) append(Field::Fins,"nfin",d.nfin);
#endif
                        if (edit && d.model.level == 54) detail::Geometry::diffusion_fields(d,append);
                    }
                    if (shift) {
                        device.add(Field::Delvto,parameters.size());
                        add("delvto",d.delvto,false);
                    }
                    continue;
                }
                add("w", d.w);
                add("l", d.l);
                if (shift) {
                    shift_col.emplace(&d,parameters.size());
                    add("delvto",d.delvto,false);
                }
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
                    size_t col = parameters.size();
                    add("value", 1.0, false);
                    parts.push_back({&d, col, false});
                }
                if (edit && edit->fields.contains(d.name + ".ac")) {
                    size_t col = parameters.size();
                    add("ac", 1.0, false);
                    parts.push_back({&d, col, true});
                }
                continue;
            // Controlled sources, including the linear terms of an
            // affine POLY, remain in both Jacobians. Only an explicit
            // gain edit needs a parameter column.
            case Kind::F: case Kind::H: case Kind::E: case Kind::G:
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
        check(!delvto || any_shift,"No MOS threshold shift to differentiate. Omit --delvto.");
        if (compact_geometry.value_or(false) && numerical_geometry.empty())
            throw Error("E_SENSITIVITY", "No compact MOS geometry to differentiate. Omit --compact-geometry.");
        if (!edit && parameters.empty())
            throw Error("E_SENSITIVITY",refused_geometry.empty() ?
                        "No independent fields to differentiate." : refused_geometry.begin()->second);
        unknowns = c.names.size() + 2 * lines;
        if (unknowns > std::numeric_limits<int>::max() / 2)
            throw Error("E_AC_SIZE", "AC system exceeds the matrix index range");
    }
};

} // namespace

// Frequency-independent bias, linearization and DC adjoint factorization.
// Safe to reuse across multiple frequencies whenever only c.opt.freq changes.
struct AcSensitivityCache {
    const Circuit* circuit = nullptr;
    const Device* devices_data = nullptr;
    size_t devices_size = 0;
    std::optional<bool> compact_geometry;
    bool threshold = false;
    AcDesign design;
    Vec x_dc;
    DCNodes wide;
    System ac_sys;
    System dc_sys_owned;
    bool use_dc_sys_owned = false;
    size_t dc_unknowns = 0;
    Entries nl_dq;
    Entries dc_mat_t;
    std::unique_ptr<Linear> dc_adj_factor = std::make_unique<Linear>();
    std::unique_ptr<AcDrives> dc_adj_drives;
    std::unique_ptr<Linear> ac_factor = std::make_unique<Linear>();
    std::unique_ptr<Linear> ac_adj_factor = std::make_unique<Linear>();

    AcSensitivityCache(const Circuit& c, std::optional<bool> compact_geo, const CheckedEdit* edit, Stats& forward_stats,
                       bool delvto)
        : circuit(&c), devices_data(c.devices.data()), devices_size(c.devices.size()),
          compact_geometry(compact_geo), threshold(delvto), design(c, compact_geo, edit, delvto),
          x_dc(c.size(), 0.0), dc_unknowns(c.size()) {
        if (design.coupled) check_winding_constraints(c);

        // 1. Solve DC operating point (matching ac.cpp) and retain DC Jacobian.
        if (!design.lines) {
            if (design.biased) {
                x_dc = op_refined(c, forward_stats, wide);
                if (auto bias = behavior_bias(c)) {
                    if (wide.v.empty()) stamp(*bias,x_dc,0,dc_sys_owned);
                    else {
                        Vec currents;
                        stamp_refined(*bias,x_dc,wide,dc_sys_owned,currents);
                    }
                    use_dc_sys_owned = true;
                }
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
            if (design.biased) {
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
                Vec x_dc_full = op(dc_net, forward_stats);
                auto bias = behavior_bias(dc_net);
                stamp(bias ? *bias : dc_net, x_dc_full, 0.0, dc_sys_owned);
                use_dc_sys_owned = true;
                dc_unknowns = dc_net.size();
                x_dc.assign(x_dc_full.begin(), x_dc_full.begin() + c.size());
            }
            filter_devices(local, [](const Device& d) { return d.kind == Kind::T; });
            stamp(local, x_dc, 0.0, ac_sys);
        }

        const DCNodes* wide_ptr = wide.v.empty() ? nullptr : &wide;
        for (auto& p : design.physics) p.bind_state(x_dc, wide_ptr);
        detail::Geometry::Cache geometry;
        for (auto& p : design.compact)
            p.bind(c,x_dc,wide_ptr,geometry,[&](size_t col, const Error& e) {
                if (!design.available || e.code != "E_SENSITIVITY") throw;
                design.refused_geometry.emplace(design.parameters[col],e.what());
            });

        // Separate nonlinear storage dq entries (BJT, Physics) so frequency
        // derivatives for C/L/K use compensated per-device formulas without
        // double-counting.
        if (design.has_nl_storage) {
            Circuit nl_only = c;
            filter_devices(nl_only, [](const Device& d) { return !has_nonlinear_storage_device(d); });
            System nl_sys;
            if (wide_ptr) {
                Vec currents;
                stamp_refined(nl_only, x_dc, *wide_ptr, nl_sys, currents);
            } else {
                stamp(nl_only, x_dc, 0.0, nl_sys);
            }
            nl_dq = std::move(nl_sys.dq);
        }

        if (design.has_nonlinear) {
            const System& dc_sys = use_dc_sys_owned ? dc_sys_owned : ac_sys;
            dc_mat_t.reserve(dc_sys.df.size());
            for (auto e : dc_sys.df) dc_mat_t.push_back({e.col, e.row, e.value});
        }
        retain_ac_reciprocals(c, ac_sys);
    }

    bool matches(const Circuit& c, std::optional<bool> compact_geo, bool delvto) const {
        return circuit == &c && devices_data == c.devices.data() &&
               devices_size == c.devices.size() && compact_geometry == compact_geo && threshold == delvto;
    }
};

void AcSensitivityCacheDeleter::operator()(AcSensitivityCache* p) const { delete p; }

namespace {

Sensitivity evaluate_ac_sensitivity(const Circuit& c, AcSensitivityCache& cache,
                                    const ExperimentLinks* links, const CheckedEdit* edit,
                                    Stats init_forward, const AcFunctional* functional=nullptr) {
    const double omega = (2.0 * std::numbers::pi) * c.opt.freq;
    if (!(omega > 0) || !std::isfinite(omega))
        throw Error("E_AC_FREQ", "AC requires a positive finite angular frequency");

    auto& design = cache.design;
    Sensitivity out;
    out.forward = init_forward;
    out.parameters = design.parameters;
    out.numerical_geometry = design.numerical_geometry;
    out.refused_geometry = design.refused_geometry;
    out.nominal = design.nominal;
    if (edit) {
        out.edit = *edit;
        if (!design.compact.empty()) out.compact_error.resize(c.queries.size());
    }
    out.gradients.resize(c.queries.size());
    out.freq_gradients.assign(c.queries.size(), std::numeric_limits<double>::quiet_NaN());

    detail::ExperimentGradient experiment;
    InitialTangent unused_tangent;
    experiment.bind(c, links, out, false, unused_tangent);

    const size_t unknowns = design.unknowns;
    const DCNodes* wide_ptr = cache.wide.v.empty() ? nullptr : &cache.wide;

    // 2. Assemble forward AC matrix matching ac.cpp (including line_phasor & PoleCheck).
    Entries ac_mat;
    append_ac_matrix(cache.ac_sys, omega, ac_mat, false);
    vector<LineSlot> line_slots;
    if (design.lines) {
        PoleCheck pole;
        PhasorStamp add{ac_mat, 0, false, &pole};
        int next = c.size();
        for (const auto& d : c.devices) {
            if (d.kind != Kind::T) continue;
            int a = next++, b = next++;
            const long double turns = flight_turns(c.opt.freq, d.td);
            line_phasor(d, a, b, turns, add);
            const int quarter = int(std::round(4 * turns));
            const double angle = -2.0 * std::numbers::pi * (turns - 0.25L * quarter);
            const Phasor t = quarter_phasor(-quarter, angle);
            line_slots.push_back({&d, a, b, {t.real(), t.imag()}, design.line_col.at(&d)});
        }
        pole.verify(ac_mat, 2 * static_cast<int>(unknowns), out.forward);
    }

    // 3. Forward AC solve (matching ac.cpp split weak-drive & refinement).
    auto [x_ac,residual_drive,weak,common] = AcExcitation(c,unknowns);
    if (functional) {
        check(functional->rhs.size()==2*unknowns && functional->rows.size()==c.queries.size(),
              "Wrong AC functional dimensions.");
        x_ac = functional->rhs;
        residual_drive.clear();
        weak.clear();
    }
    Vec x_tail;
    try {
        AcDrives fwd_drives(c, ac_mat, *cache.ac_factor);
        x_tail = fwd_drives.solve(x_ac, out.forward);
        auto accum_split = [&](Vec& part, const Vec& part_tail) {
            if (x_tail.empty()) x_tail.resize(x_ac.size(), 0.0);
            for (size_t i = 0; i < x_ac.size(); ++i) {
                double a = x_ac[i], b = part[i];
                double sum = a + b, d = sum - a;
                double low = (a - (sum - d)) + (b - d);
                x_ac[i] = sum;
                x_tail[i] += low + (part_tail.empty() ? 0.0 : part_tail[i]);
            }
        };
        if (!residual_drive.empty()) {
            Vec rtail = fwd_drives.solve(residual_drive, out.forward);
            accum_split(residual_drive, rtail);
        }
        if (!weak.empty()) {
            Vec wtail = fwd_drives.solve(weak, out.forward);
            accum_split(weak, wtail);
        }
    } catch (...) {
        cache.ac_factor = std::make_unique<Linear>();
        throw;
    }
    out.forward.method = design.lines ? "ac-line" : "ac";
    out.records = 1;

    AcNull null(c);
    auto response = [&](const Query& q) {
        Phasor v = probe_phasor(x_ac, x_tail, q);
        if (functional) return v;
        if (common && !q.current) v += common*((q.index >= 0) - (q.negative >= 0));
        return null.voltage(q.index,q.negative,v);
    };
    out.values.reserve(c.queries.size());
    for (const auto& q : c.queries) {
        if (!functional) out.values.push_back(measure_phasor(response(q), q));
        else {
            const auto& row=functional->rows.at(out.values.size());
            check(row.size()==2*unknowns && q.metric==Metric::Real,"Invalid AC functional row.");
            long double sum=0;
            for (size_t i=0; i<row.size(); ++i)
                sum+=row[i]*(static_cast<long double>(x_ac[i]) + (x_tail.empty() ? 0 : x_tail[i]));
            check(std::isfinite(static_cast<double>(sum)),"Nonfinite AC projection.");
            out.values.push_back({"1",static_cast<double>(sum)});
        }
    }

    // 4. Build real transpose of AC matrix (factored once at this frequency,
    //    reused across all queries).
    Entries ac_mat_t;
    ac_mat_t.reserve(ac_mat.size());
    for (auto e : ac_mat) ac_mat_t.push_back({e.col, e.row, e.value});
    AcDrives ac_adj_drives(c, ac_mat_t, *cache.ac_adj_factor);

    constexpr double rad_to_deg = 180.0 / std::numbers::pi;
    constexpr long double two_pi = 2.0L * std::numbers::pi_v<long double>;

    // 5. Coupled DC+AC double-adjoint per query.
    for (size_t qi = 0; qi < c.queries.size(); ++qi) {
        const auto& q = c.queries[qi];
        auto& result = out.values[qi];
        if (result.status != "ok") continue;

        const Phasor v = response(q);
        double wr = 0.0, wi = 0.0;
        switch (q.metric) {
        case Metric::Real:
            wr = 1.0;
            break;
        case Metric::Imag:
            wi = 1.0;
            break;
        case Metric::Decibels: {
            // d[20 log10 |v|] = 20/ln(10) Re[dv/v]. Scale both components
            // before forming the squared norm.
            double scale = std::max(std::abs(v.real()),std::abs(v.imag()));
            Phasor normal = v/scale; // zero already returned undefined_db
            Phasor w = (20/std::numbers::ln10/std::norm(normal)) * normal/scale;
            if (!std::isfinite(w.real()) || !std::isfinite(w.imag())) {
                result.status = "singular_magnitude";
                continue;
            }
            wr = w.real();
            wi = w.imag();
            break;
        }
        case Metric::Mag: {
            const double r = std::hypot(v.real(), v.imag());
            if (!(r > 0.0)) {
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
        if (functional) lam_ac=functional->rows[qi];
        Vec lam_tail;
        try {
            lam_tail = ac_adj_drives.solve(lam_ac, out.reverse);
        } catch (...) {
            cache.ac_adj_factor = std::make_unique<Linear>();
            throw;
        }

        vector<long double> lgrad(out.nominal.size(), 0.0L);
        vector<long double> error(design.compact.empty() ? 0 : out.nominal.size());

        // Helper to solve G_dc^T v = rhs with full contact-group reduction,
        // factorization reuse across queries/frequencies, and compensated tail.
        // An undriven dangling DC stub (e.g. a Miller nulling resistor whose
        // capacitor is open at DC) has exact identity v[leaf] = v[parent];
        // even 1 ulp difference produces relative residual 1 in defect<1>.
        auto solve_dc_adj = [&](Vec& rhs_io) -> Vec {
            if (!cache.dc_adj_drives)
                cache.dc_adj_drives = std::make_unique<AcDrives>(c, cache.dc_mat_t, *cache.dc_adj_factor, true);
            const Vec drive_copy = rhs_io;
            AcProjection project_stubs = [&](int, Vec& x, Vec& tail) -> bool {
                const int n = static_cast<int>(x.size());
                vector<std::map<int, long double>> rows(n);
                for (auto [r, col, val] : cache.dc_mat_t)
                    if (r >= 0 && r < n && col >= 0 && col < n) rows[r][col] += val;
                vector<std::pair<int, int>> ties;
                vector<bool> tied(n, false);
                bool progress = true;
                while (progress) {
                    progress = false;
                    for (int r = 0; r < c.nodes && r < n; ++r) {
                        if (tied[r] || drive_copy[r] != 0.0) continue;
                        int parent = -1;
                        long double diag = 0.0L, off = 0.0L;
                        bool ok_stub = true;
                        for (const auto& [col, val] : rows[r]) {
                            if (val == 0.0L) continue;
                            if (col == r) diag += val;
                            else if (parent < 0) { parent = col; off = val; }
                            else { ok_stub = false; break; }
                        }
                        if (ok_stub && parent >= 0 && diag != 0.0L &&
                            std::abs(diag + off) <= 1e-14L * std::abs(diag)) {
                            ties.emplace_back(r, parent);
                            tied[r] = true;
                            // Collapse leaf into parent so chains of stubs peel cleanly.
                            for (int k = 0; k < n; ++k) {
                                auto it = rows[k].find(r);
                                if (it == rows[k].end()) continue;
                                rows[k][parent] += it->second;
                                rows[k].erase(it);
                            }
                            progress = true;
                        }
                    }
                }

                for (auto it = ties.rbegin(); it != ties.rend(); ++it) {
                    auto [leaf, parent] = *it;
                    x[leaf] = x[parent];
                    if (!tail.empty()) tail[leaf] = tail[parent];
                }
                // A zero-volt current sensor can have an exactly idle
                // adjoint branch. Its row G*(a-b)+k*i=0 then fails with
                // relative residual one for arbitrarily tiny rounded i.
                // Recover each such current from the original row after
                // restoring ties. The solver rechecks every equation.
                rows.assign(n,{});
                for (auto [r,col,val] : cache.dc_mat_t)
                    if (r >= 0 && r < c.nodes && col >= 0 && col < n) rows[r][col] += val;
                bool projected = false;
                for (int r=0; r<c.nodes; ++r) {
                    if (drive_copy[r]) continue;
                    auto& row = rows[r];
                    std::erase_if(row, [](const auto& term){ return !term.second; });
                    if (row.size() != 3 || !row.contains(r)) continue;
                    int neighbor = -1, branch = -1;
                    for (auto [j,coeff] : row) if (j != r) {
                        if (j >= c.nodes) branch = j;
                        else neighbor = j;
                    }
                    if (branch < 0 || neighbor < 0 || row[r] != -row[neighbor]) continue;
                    long double target = -row[r]*comp_dc_diff(x,tail,r,neighbor)/row[branch];
                    if (!std::isfinite(double(target))) continue;
                    x[branch] = double(target);
                    if (!tail.empty()) tail[branch] = double(target-x[branch]);
                    projected = true;
                }
                return projected || !ties.empty();
            };
            try {
                return cache.dc_adj_drives->solve(rhs_io, out.reverse, false, project_stubs);
            } catch (...) {
                cache.dc_adj_drives.reset();
                cache.dc_adj_factor = std::make_unique<Linear>();
                throw;
            }
        };

        // Helper to contract a DC adjoint vector (lam + tail) into a parameter
        // gradient vector (in log/linear coordinates matching design.parts).
        auto accumulate_dc_params = [&](const Vec& lam, const Vec& tail, vector<long double>& target,
                                        vector<long double>* discrepancy = nullptr) {
            for (const auto& device : design.compact) device.project_dc(lam,tail,target,discrepancy);
            for (size_t k = 0; k < design.physics.size(); ++k)
                if (design.physics_emit[k]) design.physics[k].dc_params(lam, tail, wide_ptr, target);
            for (const auto& [d, col, is_ac_amp] : design.parts) {
                const int p = d->pin[0], n = d->pin[1];
                switch (d->kind) {
                case Kind::R:
                    if (p == n) break;
                    target[col] += comp_dc_diff(lam, tail, p, n)
                                 * (static_cast<long double>(drop_dc(cache.x_dc, wide_ptr, p, n))
                                  / static_cast<long double>(d->value));
                    break;
                case Kind::V:
                    if (!is_ac_amp) target[col] += comp_dc_val(lam, tail, d->branch);
                    break;
                case Kind::I:
                    if (!is_ac_amp) target[col] -= comp_dc_diff(lam, tail, p, n);
                    break;
                case Kind::F:
                    target[col] -= comp_dc_diff(lam,tail,p,n) * cache.x_dc.at(d->control);
                    break;
                case Kind::H:
                    target[col] += comp_dc_val(lam,tail,d->branch) * cache.x_dc.at(d->control);
                    break;
                case Kind::E:
                    target[col] += comp_dc_val(lam, tail, d->branch)
                                 * drop_dc(cache.x_dc, wide_ptr, d->pin[2], d->pin[3]);
                    break;
                case Kind::G:
                    target[col] -= comp_dc_diff(lam, tail, p, n)
                                 * drop_dc(cache.x_dc, wide_ptr, d->pin[2], d->pin[3]);
                    break;
                case Kind::NMOS: case Kind::PMOS: {
                    auto lv = eval_level1_ac(*d, cache.x_dc, wide_ptr, lam_ac, lam_tail, x_ac, x_tail, nullptr);
                    if (auto it = design.shift_col.find(d); it != design.shift_col.end())
                        target[it->second] -= comp_dc_diff(lam,tail,d->pin[0],d->pin[2]) * lv.d_dc_shift;
                    if (lv.i_dc != 0.0) {
                        long double term = comp_dc_diff(lam, tail, d->pin[0], d->pin[2]) * lv.i_dc;
                        target[col] -= term;
                        target[col + 1] += term;
                    }
                    break;
                }
                default:
                    break;
                }
            }
        };

        // Compute DC-bias-shift coupling RHS from all nonlinear devices, and
        // solve G^T lam_dc = dc_rhs when nonzero (reusing cached DC factor).
        Vec lam_dc, lam_dc_tail;
        vector<Level1Kink> kink_rhss;
        bool has_dc_adj = false;
        Vec correction, split;
        if (design.has_nonlinear) {
            Vec dc_rhs(cache.dc_unknowns, 0.0);
            for (const auto& d : c.devices) {
                switch (d.kind) {
                case Kind::D: {
                    int p = d.pin[0], n = d.pin[1];
                    if (p == n) break;
                    auto [is, scale] = diode_data(d.model, c.opt.temp_c);
                    double vd = drop_dc(cache.x_dc, wide_ptr, p, n);
                    double z = vd / scale;
                    double id = z < 700 ? is * std::expm1(z) : std::exp(z + std::log(is)) - is;
                    double g = (z < -0.5 ? is * std::exp(z) : id + is) / scale;
                    long double dlr = comp_diff(lam_ac, lam_tail, p, n, 0);
                    long double dli = comp_diff(lam_ac, lam_tail, p, n, 1);
                    long double dxr = comp_diff(x_ac, x_tail, p, n, 0);
                    long double dxi = comp_diff(x_ac, x_tail, p, n, 1);
                    double delta = static_cast<double>((static_cast<long double>(g) / scale) *
                                                       (dlr * dxr + dli * dxi));
                    if (!std::isfinite(delta))
                        throw Error("E_SENSITIVITY", d.name + " nonfinite diode second derivative.");
                    if (p >= 0) dc_rhs[p] -= delta;
                    if (n >= 0) dc_rhs[n] += delta;
                    break;
                }
                case Kind::NMOS: case Kind::PMOS:
                    if (d.model.level == 1) {
                        auto lv = eval_level1_ac(d, cache.x_dc, wide_ptr, lam_ac, lam_tail, x_ac, x_tail,
                                                 &dc_rhs, &kink_rhss);
                        if (auto it = design.shift_col.find(&d); it != design.shift_col.end())
                            lgrad[it->second] += lv.direct_shift;
                    }
                    break;
                case Kind::NPN: case Kind::PNP:
                    bipolar_ac_hessian(d, cache.x_dc, lam_ac, x_ac, omega, dc_rhs,
                                       wide_ptr, &lam_tail, &x_tail);
                    break;
                default:
                    break;
                }
            }
            for (size_t k = 0; k < design.physics.size(); ++k)
                design.physics[k].ac_contract(lam_ac, lam_tail, x_ac, x_tail, omega,
                                              &dc_rhs, lgrad, design.physics_emit[k]);
            if (!design.compact.empty()) {
                correction.resize(cache.dc_unknowns);
                split.resize(cache.dc_unknowns);
                for (const auto& device : design.compact)
                    device.project_ac(lam_ac,lam_tail,x_ac,x_tail,omega,dc_rhs,correction,split,lgrad,error);
            }
            has_dc_adj = std::any_of(dc_rhs.begin(), dc_rhs.end(), [](double val) { return val != 0.0; });
            if (has_dc_adj) {
                lam_dc = std::move(dc_rhs);
                lam_dc_tail = solve_dc_adj(lam_dc);
            }
        } else {
            for (size_t k = 0; k < design.physics.size(); ++k)
                design.physics[k].ac_contract(lam_ac, lam_tail, x_ac, x_tail, omega,
                                              nullptr, lgrad, design.physics_emit[k]);
        }

        if (has_dc_adj) accumulate_dc_params(lam_dc, lam_dc_tail, lgrad, &error);

        // Validate the bias stencil in the requested observations. A jump
        // on a clamped gate cannot change the slope of a load resistor.
        // Both error drives reuse the DC factor, independent of field count.
        for (auto drive : {&correction,&split}) {
            if (std::none_of(drive->begin(),drive->end(),[](double x) { return x != 0; })) continue;
            Vec tail = solve_dc_adj(*drive);
            vector<long double> projected(lgrad.size());
            accumulate_dc_params(*drive,tail,projected);
            for (size_t k=0; k<error.size(); ++k) error[k] += std::abs(projected[k]);
        }

        // Direct AC parameter sensitivities and exact compensated d(phi)/df.
        auto wc_unit = [&](int r, int col) -> long double {
            return comp_val(lam_ac, lam_tail, r, 1) * comp_val(x_ac, x_tail, col, 0)
                 - comp_val(lam_ac, lam_tail, r, 0) * comp_val(x_ac, x_tail, col, 1);
        };
        long double dphi_df = 0.0L;
        auto slopes = null.gradient(q.index,q.negative,v);
        auto project = [&](Phasor z) {
            return static_cast<long double>(wr)*z.real() + static_cast<long double>(wi)*z.imag();
        };
        if (!slopes.empty()) dphi_df = project(slopes.back())/c.opt.freq;
        for (const auto& [d, col, is_ac_amp] : design.parts) {
            if (!slopes.empty()) {
                if (d->kind != Kind::V || is_ac_amp)
                    lgrad[col] += project(slopes.at(d - c.devices.data()));
                continue;
            }
            const int p = d->pin[0], n = d->pin[1];
            const long double dlr = comp_diff(lam_ac, lam_tail, p, n, 0);
            const long double dli = comp_diff(lam_ac, lam_tail, p, n, 1);
            const long double dxr = comp_diff(x_ac, x_tail, p, n, 0);
            const long double dxi = comp_diff(x_ac, x_tail, p, n, 1);

            switch (d->kind) {
            case Kind::R:
                if (p == n) break;
                lgrad[col] += (dlr * dxr + dli * dxi) / static_cast<long double>(d->value);
                break;
            case Kind::C:
                if (p == n) break;
                {
                    long double reactive = static_cast<long double>(d->value) * (dli * dxr - dlr * dxi);
                    lgrad[col] -= static_cast<long double>(omega) * reactive;
                    dphi_df -= two_pi * reactive;
                }
                break;
            case Kind::L: {
                int b = d->branch;
                long double reactive = static_cast<long double>(d->value) * wc_unit(b, b);
                lgrad[col] += static_cast<long double>(omega) * reactive;
                dphi_df += two_pi * reactive;
                break;
            }
            case Kind::K: {
                auto [ia, ib] = d->windings;
                int ba = c.devices[ia].branch, bb = c.devices[ib].branch;
                long double root_ab =
                    std::sqrt(static_cast<long double>(c.devices[ia].value)) *
                    std::sqrt(static_cast<long double>(c.devices[ib].value));
                long double cross = wc_unit(ba, bb) + wc_unit(bb, ba);
                // dM/dk = sqrt(La * Lb)
                lgrad[col] += static_cast<long double>(omega) * root_ab * cross;
                // dM/d(log La) = dM/d(log Lb) = 0.5 * M
                long double m_val = mutual_inductance(c, *d);
                long double half_m = 0.5L * static_cast<long double>(omega) * m_val * cross;
                lgrad[design.inductor_col.at(ia)] += half_m;
                lgrad[design.inductor_col.at(ib)] += half_m;
                dphi_df += two_pi * m_val * cross;
                break;
            }
            case Kind::V:
                if (is_ac_amp) lgrad[col] += comp_val(lam_ac, lam_tail, d->branch, 0);
                break;
            case Kind::I:
                if (is_ac_amp) lgrad[col] += comp_diff(lam_ac, lam_tail, n, p, 0);
                break;
            case Kind::F:
                lgrad[col] -= dlr*comp_val(x_ac,x_tail,d->control,0)
                            + dli*comp_val(x_ac,x_tail,d->control,1);
                break;
            case Kind::H:
                lgrad[col] += comp_val(lam_ac,lam_tail,d->branch,0)*comp_val(x_ac,x_tail,d->control,0)
                            + comp_val(lam_ac,lam_tail,d->branch,1)*comp_val(x_ac,x_tail,d->control,1);
                break;
            case Kind::E: {
                long double cr = comp_diff(x_ac, x_tail, d->pin[2], d->pin[3], 0);
                long double ci = comp_diff(x_ac, x_tail, d->pin[2], d->pin[3], 1);
                lgrad[col] += comp_val(lam_ac, lam_tail, d->branch, 0) * cr
                            + comp_val(lam_ac, lam_tail, d->branch, 1) * ci;
                break;
            }
            case Kind::G: {
                long double cr = comp_diff(x_ac, x_tail, d->pin[2], d->pin[3], 0);
                long double ci = comp_diff(x_ac, x_tail, d->pin[2], d->pin[3], 1);
                lgrad[col] -= (dlr * cr + dli * ci);
                break;
            }
            case Kind::NMOS: case Kind::PMOS: {
                auto add_cap_df = [&](int cp, int cn, double cap) {
                    if (cp == cn || cap == 0.0) return;
                    long double clr = comp_diff(lam_ac, lam_tail, cp, cn, 0);
                    long double cli = comp_diff(lam_ac, lam_tail, cp, cn, 1);
                    long double cxr = comp_diff(x_ac, x_tail, cp, cn, 0);
                    long double cxi = comp_diff(x_ac, x_tail, cp, cn, 1);
                    dphi_df -= two_pi * static_cast<long double>(cap) * (cli * cxr - clr * cxi);
                };
                add_cap_df(d->pin[1], d->pin[2], d->model.cgs);
                add_cap_df(d->pin[1], d->pin[0], d->model.cgd);
                auto lv = eval_level1_ac(*d, cache.x_dc, wide_ptr, lam_ac, lam_tail, x_ac, x_tail, nullptr);
                if (lv.active_drain >= 0 || lv.active_source >= 0) {
                    long double fl_r = comp_diff(lam_ac, lam_tail, lv.active_drain, lv.active_source, 0);
                    long double fl_i = comp_diff(lam_ac, lam_tail, lv.active_drain, lv.active_source, 1);
                    long double term = fl_r * lv.i_ac_r + fl_i * lv.i_ac_i;
                    lgrad[col] -= term;
                    lgrad[col + 1] += term;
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

        // Lossless transmission line derivatives w.r.t. log(Z0), log(td), and frequency.
        for (const auto& ls : line_slots) {
            const auto& d = *ls.device;
            auto [p, n, q_pin, m] = d.pin;
            const long double z0 = d.value;
            auto end_deriv = [&](int i, int j, int w, int z) {
                auto li = comp_phasor(lam_ac, lam_tail, i);
                auto ii = comp_phasor(x_ac, x_tail, i);
                auto ij = comp_phasor(x_ac, x_tail, j);
                auto vw = comp_phasor_diff(x_ac, x_tail, w, z);
                auto pz = z0 * (ii + ls.t * ij);
                lgrad[ls.z0_col] += li.real() * pz.real() + li.imag() * pz.imag();
                auto qwave = ls.t * (vw + z0 * ij);
                long double phase_dot = li.real() * qwave.imag() - li.imag() * qwave.real();
                lgrad[ls.z0_col + 1] += static_cast<long double>(omega) * d.td * phase_dot;
                dphi_df += two_pi * static_cast<long double>(d.td) * phase_dot;
            };
            end_deriv(ls.a, ls.b, q_pin, m);
            end_deriv(ls.b, ls.a, p, n);
        }

        // Nonlinear storage frequency derivative (BJT junction/diffusion caps, Physics IR).
        for (auto [r, col, qval] : cache.nl_dq)
            dphi_df -= two_pi * static_cast<long double>(qval) * wc_unit(r, col);

        for (size_t k=0; k<error.size(); ++k) {
            const auto& name = out.parameters[k];
            if (edit) {
                auto it = edit->fields.find(name);
                if (it == edit->fields.end()) {
                    auto dot = name.rfind('.');
                    if (dot == string::npos) continue;
                    it = edit->fields.find(name.substr(0,dot)+".value");
                    if (it == edit->fields.end()) continue;
                }
                long double gain = std::abs(it->second)/(design.is_log[k] ? out.nominal[k] : 1);
                out.fractional_gain = std::max(out.fractional_gain,gain);
                out.compact_error[qi] += gain*error[k];
            }
            if (error[k] <= .002L*std::abs(lgrad[k]) + 1e-10L*std::abs(result.value)) continue;
            string reason = "Inconsistent compact AC derivatives for " + q.name + " with respect to " + name +
                            ". Check for a model discontinuity or cancellation at this bias.";
            if (!design.available || std::find(out.numerical_geometry.begin(),out.numerical_geometry.end(),name)
                                     == out.numerical_geometry.end()) throw Error("E_SENSITIVITY",reason);
            out.refused_geometry.emplace(name,reason);
        }

        // Convert to SI units before kink verification so directions match physical units.
        vector<long double> grad_si(lgrad.size(), 0.0L);
        for (size_t k = 0; k < lgrad.size(); ++k)
            grad_si[k] = design.is_log[k] ? (lgrad[k] / static_cast<long double>(out.nominal[k])) : lgrad[k];

        // Refuse to certify a slope when any requested parameter direction crosses
        // an active piecewise kink (distinct left/right AC derivatives).
        if (!kink_rhss.empty()) {
            bool crossed = false;
            for (auto& [krhs,device,direct] : kink_rhss) {
                vector<long double> dgrad(out.nominal.size(), 0.0L);
                if (std::any_of(krhs.begin(),krhs.end(),[](double x){ return x != 0; })) {
                    Vec ktail = solve_dc_adj(krhs);
                    accumulate_dc_params(krhs, ktail, dgrad);
                }
                if (auto it = design.shift_col.find(device); it != design.shift_col.end())
                    dgrad[it->second] += direct;
                for (size_t k = 0; k < dgrad.size(); ++k)
                    if (design.is_log[k]) dgrad[k] /= static_cast<long double>(out.nominal[k]);
                if (!out.edit.name.empty()) {
                    if (experiment.has_direction()) {
                        auto [jump, abs_sum] = experiment.project_direction(dgrad);
                        if (jump != 0.0L && std::abs(jump) > 1e-11L * abs_sum) {
                            crossed = true;
                            break;
                        }
                    }
                } else {
                    for (size_t k = 0; k < dgrad.size(); ++k) {
                        if (dgrad[k] != 0.0L && std::abs(dgrad[k]) > 1e-12L * std::abs(grad_si[k])) {
                            crossed = true;
                            break;
                        }
                    }
                    if (crossed) break;
                }
            }
            if (crossed) {
                result.status = "nonsmooth_operating_point";
                out.gradients[qi].clear();
                continue;
            }
        }

        const double df_val = static_cast<double>(dphi_df);
        if (std::isfinite(df_val)) out.freq_gradients[qi] = df_val;
        if (experiment.moving_frequency()) {
            if (!std::isfinite(df_val))
                throw Error("E_SENSITIVITY", "Nonfinite frequency derivative for " + q.name);
            experiment.frequency_contribution(qi, dphi_df);
        }

        auto& grad = out.gradients[qi];
        grad.resize(grad_si.size());
        for (size_t k = 0; k < grad_si.size(); ++k) {
            grad[k] = static_cast<double>(grad_si[k]);
            check(std::isfinite(grad[k]), "Nonfinite derivative for " + out.parameters[k]);
        }
    }

    experiment.complete(out);
    out.remove_refused();
    for (size_t i=0; i<c.queries.size(); ++i) out.check_projection(i,c.queries[i].name);
    return out;
}

} // namespace

// Unlike a cache shared by different stream requests, this cache belongs
// to one bound direction and one immutable experiment. Only omega moves.
AcGradientGrid ac_gradient_grid(Circuit& c, std::optional<bool> geometry, const ExperimentLinks* links,
                                 const CheckedEdit* edit, bool delvto) {
    check(c.opt.analysis == Analysis::AC && c.opt.band.count, "Expected an AC frequency grid.");
    check(c.derived.empty(),"AC sensitivity requires phasor observations.");
    if (links) for (const auto& link : *links)
        check(link.use != ExperimentUse::Frequency,
              "An AC grid fixes its axis. Use frequency_derivative at each point or select scalar AC.");
    AcGradientGrid grid;
    grid.hz = c.opt.band.frequencies();
    struct Restore {
        double& freq;
        double original;
        ~Restore() { freq = original; }
    } restore{c.opt.freq,c.opt.freq};
    Stats initial;
    AcSensitivityCache cache(c, geometry, edit, initial, delvto);
    for (double hz : grid.hz) {
        c.opt.freq = hz;
        try {
            auto point = evaluate_ac_sensitivity(c, cache, links, edit, std::move(initial));
            initial = {};
            if (grid.points.empty()) {
                check(point.parameters.size() <= 1000000u / grid.hz.size() / c.queries.size(),
                      "AC sensitivity exceeds one million derivatives. Reduce the grid or use --wrt.");
            } else {
                const auto& first = grid.points.front();
                check(point.parameters == first.parameters && point.nominal == first.nominal &&
                      point.refused_geometry == first.refused_geometry,
                      "Available parameter directions changed during AC sweep.");
            }
            grid.newton += point.forward.newton;
            grid.reverse_solves += point.reverse.solves;
            grid.reverse_factors += point.reverse.factors;
            grid.points.push_back(std::move(point));
        } catch (const Error& e) {
            if (grid.points.empty()) throw;
            grid.failure = e;
            break;
        }
    }
    return grid;
}

Sensitivity ac_sensitivity_cached(const Circuit& c, AcSensitivityCachePtr& cache,
                                  std::optional<bool> compact_geometry, const ExperimentLinks* links,
                                  const CheckedEdit* edit, bool delvto) {
    check(!c.opt.band.count,"AC sensitivity requires a single frequency.");
    // Only reuse cached DC bias/factor when there are no per-call edit bindings.
    const bool cacheable = (!links || links->empty()) && !edit;
    if (!cacheable) {
        Stats init_forward;
        AcSensitivityCache fresh(c, compact_geometry, edit, init_forward, delvto);
        return evaluate_ac_sensitivity(c, fresh, links, edit, init_forward);
    }
    Stats init_forward;
    if (!cache || !cache->matches(c, compact_geometry, delvto))
        cache.reset(new AcSensitivityCache(c, compact_geometry, nullptr, init_forward, delvto));
    return evaluate_ac_sensitivity(c, *cache, links, edit, init_forward);
}

Sensitivity ac_sensitivity(const Circuit& c, std::optional<bool> compact_geometry,
                           const ExperimentLinks* links, const CheckedEdit* edit, bool delvto) {
    check(!c.opt.band.count,"AC sensitivity requires a single frequency.");
    Stats init_forward;
    AcSensitivityCache fresh(c, compact_geometry, edit, init_forward, delvto);
    return evaluate_ac_sensitivity(c, fresh, links, edit, init_forward);
}

Sensitivity ac_functional_sensitivity(const Circuit& c, AcSensitivityCachePtr& cache,
                                      bool geometry, const AcFunctional& functional) {
    Stats init_forward;
    if (!cache || !cache->matches(c,geometry,false))
        cache.reset(new AcSensitivityCache(c,geometry,nullptr,init_forward,false));
    return evaluate_ac_sensitivity(c,*cache,nullptr,nullptr,init_forward,&functional);
}

} // namespace mirch
