#include "probe.hpp"
#include "dc_output.hpp"
#include "dc.hpp"
#include "sensitivity.hpp"
#include "analysis.hpp"
#include "linear.hpp"
#include "meter.hpp"
#include "magnetics.hpp"
#include "parameter_stencil.hpp"
#include "corner.hpp"
#include "stamp.hpp"
#include "ac_sensitivity.hpp"
#include "physics_partials.hpp"
#include "feed_internal.hpp"
#include "device_plan.hpp"
#include "initial_tangent.hpp"
#include "geometry_partials.hpp"
#include "experiment_gradient.hpp"

#include <algorithm>
#include <cmath>

namespace mirch {
namespace {
// The accepted SDIRK2 equations use increments in Q, with both Jacobians
// of form G(x) + C(x)/(gamma*h). Charge gradients may vary at every stage.
constexpr double gamma = 1 - 0.7071067811865475244;
constexpr double ratio = (1 - gamma)/gamma;

void check(bool valid, const string& message) {
    if (!valid) throw Error("E_SENSITIVITY", message);
}

struct Design {
    Sensitivity out;
    detail::ExperimentGradient experiment;
    struct Part { const Device* device; size_t column; };
    vector<Part> parts;
    struct Mutual {
        size_t k, la, lb;
        int a, b; // winding branch rows
        double m;
        long double root;
        // Both off-diagonal flux terms share M = k sqrt(La Lb).
        // Keep k in SI coordinates, including at zero coupling.
        void project(Vec& gradient, long double weight) const {
            gradient[k] += root*weight;
            gradient[la] += .5L*m*weight;
            gradient[lb] += .5L*m*weight;
        }
    };
    vector<Mutual> mutual;
    vector<detail::PhysicsPartials> physics;
    vector<int> coils;
    vector<bool> is_log;
    bool has_tv_charge = false, lines = false;
    vector<detail::Geometry> geometry;
    const bool delvto, available;
    Design(const Circuit& c, std::optional<bool> compact_geometry, const CheckedEdit* edit, bool delvto)
        : delvto(delvto), available(!compact_geometry && !edit) {
        bool have_shift = false;
        if (delvto) check(!c.has_parallel, "--delvto requires explicit independent devices.");
        if (edit) out.edit = *edit;
        check(c.cascades.empty() && (c.opt.analysis == Analysis::Op || c.opt.analysis == Analysis::Tran),
              "Expected .op or .tran on explicit devices.");
        check(!c.queries.empty(), "Request at least one measurement.");
        for (const auto& q : c.queries)
            check(q.metric == Metric::Value || q.metric == Metric::Integral ||
                  q.metric == Metric::Rise || q.metric == Metric::Fall ||
                  q.metric == Metric::Min || q.metric == Metric::Max || q.metric == Metric::PeakToPeak ||
                  q.metric == Metric::Settled,
                  q.name + " needs a sample, integral, extremum, peak-to-peak, settling time or directional crossing.");
        std::map<int,size_t> inductors;
        vector<Part> pairs;
        for (auto& d : c.devices) {
            size_t first = out.parameters.size();
            auto add = [&](const string& field, double value, bool log_coord = true) {
                out.parameters.push_back(d.name + "." + field);
                out.nominal.push_back(value);
                is_log.push_back(log_coord);
            };
            auto ir_fields = [&](const PhysicsDeviceData& data) {
                const auto& m = *data.model;
                for (const auto& [name, index] : data.exposed_params)
                    add(name, data.params.at(index), false);
                if (data.exposed_params.empty())
                    for (size_t p=0; p<m.params.size(); ++p)
                        if (m.params[p].differentiable) add(m.params[p].name, data.params.at(p), false);
                physics.emplace_back(d,data,c.opt.temp_c,first);
            };
            switch (d.kind) {
            case Kind::R:
                // Bipolar model series resistances are internal unknowns,
                // not independent component fields in the input.
                if (d.name.starts_with("r(")) continue;
                // At fixed temperature d log(Xeff) = d log(Xnom). Checked
                // edits project the physical derivative through their own map.
                add("r", edit ? d.value : d.nominal_value());
                break;
            case Kind::T:
                check(c.opt.analysis == Analysis::Tran, d.name+" needs transient or AC sensitivity.");
                lines = true;
                add("z0",d.value);
                add("td",d.td);
                break;
            case Kind::K:
                add("k",d.value,false);
                pairs.push_back({&d,first});
                continue;
            case Kind::C: case Kind::L:
                if (d.kind == Kind::L) inductors.emplace(d.branch,first);
                check(d.source.wave == Wave::DC, d.name + " has no single storage parameter.");
                add(d.kind == Kind::C ? "c" : "l", edit ? d.value : d.nominal_value());
                break;
            case Kind::NMOS: case Kind::PMOS:
                if (d.model.level == 2 && d.physics && d.physics->model) {
                    check(!delvto || (edit && !edit->fields.contains(d.name+".delvto")),
                          d.name + " has no signed threshold shift. Omit --delvto.");
                    ir_fields(*d.physics);
                    continue;
                }
                // Opaque models contribute all terminal and internal node
                // derivatives through the circuit Jacobians. Only level 1
                // exposes an analytic independent W/L partial here.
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
                if (delvto) {
                    add("delvto", d.delvto, false);
                    have_shift |= !edit || edit->fields.contains(d.name+".delvto");
                }
                break;
            case Kind::Physics:
                if (d.physics && d.physics->model) {
                    const auto& m = *d.physics->model;
                    if (physics_model_props(m).has_time_varying_charge) {
                        check(!c.opt.given, d.name + " needs init=op for moving storage derivatives.");
                        has_tv_charge = true;
                    }
                    ir_fields(*d.physics);
                    if (nonlinear_coil(d)) coils.push_back(d.branch);
                    continue;
                }
                throw Error("E_SENSITIVITY",d.name+" needs a prepared physics model.");
            case Kind::F: case Kind::H:
            case Kind::V: case Kind::I: case Kind::E: case Kind::G:
                // A checked edit may change an independent DC source or
                // controlled gain. Use SI coordinates, even at zero bias.
                if (!edit || !edit->fields.contains(d.name+".value")) continue;
                check(d.source.wave == Wave::DC, "Expected a constant source for "+d.name);
                add("value",1);
                break;
            case Kind::D: {
                if (!edit) continue;
                auto data = make_shockley_diode_data(d, c.opt.temp_c);
                for (int i = 0; i < data.model->temp_k_param; ++i) {
                    string key = data.model->params[i].name;
                    if (key == "n") key = "ideality";
                    if (edit->fields.contains(d.name+"."+key)) data.exposed_params.emplace_back(key, i);
                }
                // TNOM changes one degree Celsius per kelvin. The public
                // nominal value comes from the original checked binding.
                if (!data.exposed_params.empty()) ir_fields(data);
                continue;
            }
            case Kind::OSDI: case Kind::NPN: case Kind::PNP: continue;
            default: throw Error("E_SENSITIVITY", "Unsupported device " + d.name);
            }
            parts.push_back({&d,first});
        }
        // K may precede either L card. A singular energy matrix can
        // gain a state after an arbitrarily small coupling edit.
        if (!pairs.empty()) {
            check(validate_couplings(c), "Coupling derivatives require a positive definite inductance matrix.");
            for (auto [d,k] : pairs) {
                auto [i,j] = d->windings;
                const auto& a = c.devices[i];
                const auto& b = c.devices[j];
                long double root = std::sqrt(static_cast<long double>(a.value)) *
                                   std::sqrt(static_cast<long double>(b.value));
                mutual.push_back({k,inductors.at(a.branch),inductors.at(b.branch),
                                  a.branch,b.branch,mutual_inductance(c,*d),root});
            }
        }
        if (compact_geometry.value_or(true) || delvto) {
            using Field = detail::Geometry::Field;
            detail::Geometry::Cache cache;
            bool have_geometry = false;
            for (const auto& d : c.devices) {
#ifdef MIRCH_OSDI
                if (d.osdi_binding && compact_geometry.value_or(true)) {
                    const auto& params = d.osdi_binding->parameters;
                    for (size_t j = 0; j < params.size(); ++j) {
                        const auto& [key,value] = params[j];
                        string field = d.name+"."+key;
                        if ((edit && !edit->fields.contains(field)) || !osdi_real_parameter(d,key)) continue;
                        try { geometry.emplace_back(c,d,j); }
                        catch (const Error& e) {
                            if (!available || e.code != "E_SENSITIVITY") throw;
                            out.refused_geometry.emplace(field,e.what());
                            continue;
                        }
                        out.parameters.push_back(field);
                        out.nominal.push_back(value);
                        is_log.push_back(value != 0);
                        out.numerical_geometry.push_back(field);
                        have_geometry = true;
                    }
                    continue;
                }
#endif
                if (d.kind != Kind::NMOS && d.kind != Kind::PMOS) continue;
                if (d.model.level == 1 || d.physics) continue;
                auto append = [&](Field key, const string& name, double nominal) {
                    string field = d.name + name;
                    if (edit && !edit->fields.contains(field)) return;
                    try {
                        check(!c.has_parallel, field+" requires explicit independent devices.");
                        geometry.emplace_back(c,d,key,cache);
                    } catch (const Error& e) {
                        if (!available || key == Field::Delvto || e.code != "E_SENSITIVITY") throw;
                        out.refused_geometry.emplace(field,e.what());
                        return;
                    }
                    out.parameters.push_back(field);
                    out.nominal.push_back(nominal);
                    is_log.push_back(key != Field::Delvto);
                    if (key == Field::Delvto) have_shift = true;
                    else {
                        have_geometry = true;
                        out.numerical_geometry.push_back(field);
                    }
                };
                if (compact_geometry.value_or(true)) {
                    if (!d.model.cmg()) append(Field::Width,".w",d.w);
                    append(Field::Length,".l",d.l);
#ifdef MIRCH_OSDI
                    if (d.model.cmg()) append(Field::Fins,".nfin",d.nfin);
#endif
                    if (edit && d.model.level == 54)
                        detail::Geometry::diffusion_fields(d, [&](Field key, const string& name, double value) {
                            append(key, "."+name, value);
                        });
                }
                if (delvto) append(Field::Delvto,".delvto",d.delvto);
            }
            check(!compact_geometry.value_or(false) || have_geometry,
                  "No compact MOS geometry to differentiate. Omit --compact-geometry.");
            check(!delvto || have_shift, "No MOS threshold shift to differentiate. Omit --delvto.");
            if (edit && !geometry.empty()) out.compact_error.resize(c.queries.size());
        }
        if (!edit && out.parameters.empty())
            throw Error("E_SENSITIVITY", out.refused_geometry.empty() ?
                        "No independent fields to differentiate." : out.refused_geometry.begin()->second);
        out.gradients.resize(c.queries.size());
    }
};

// Flight-time edits move the entire event calendar, including echoes.
// Regenerate it on each arm, even if the nominal line is exactly matched
// and the perturbed reflection has no counterpart on the nominal grid.
void line_gradients(const Circuit& c, Design& design) {
    auto& out = design.out;
    check(c.opt.method == TranMethod::Auto && !c.opt.given && out.links.empty(),
          "Transient line derivatives need method=auto, init=op and fixed measurements.");
    for (const auto& q : c.queries)
        check(q.metric == Metric::Value || q.metric == Metric::Integral,
              q.name+" needs a fixed sample or integral for transient line derivatives.");
    for (const auto& d : c.devices)
        check((d.kind == Kind::R || d.kind == Kind::E || d.kind == Kind::G ||
               d.kind == Kind::T || d.kind == Kind::V || d.kind == Kind::I) &&
              (d.source.wave == Wave::DC || d.source.wave == Wave::PWL || d.source.wave == Wave::Pulse),
              d.name+" requires a delayed history derivative. Use linear R/E/G terminations and DC, PWL or PULSE drives.");
    Circuit trial = c;
    Vec knots;
    auto solve = [&]() {
        Meter meter(trial);
        Stats work;
        line(trial,[&](double t, const Vec& x) {
            if (!out.line_runs) knots.push_back(t);
            meter.sample(t,x);
        },work,LineMode::Auto);
        check(work.method == "line-pwl","Expected piecewise-linear delayed waves.");
        ++out.line_runs;
        out.forward.method = work.method;
        out.forward.steps += work.steps;
        out.forward.newton += work.newton;
        out.forward.solves += work.solves;
        out.forward.factors += work.factors;
        return meter.finish();
    };
    out.values = solve();

    // A sampled zero crossing can look flat if both radii step over
    // the entire pulse. Limit the motion of every echo near each sample
    // and integration endpoint. A path reaching time t can traverse
    // this line at most t/(td-h) times. Keep the two sides of a knot
    // distinct for the one-sided slope test, even at rounded arrivals.
    double launch = infinity;
    for (const auto& d : c.devices) {
        const auto& args = d.source.args;
        if (d.source.wave == Wave::PWL) {
            for (size_t i=2; i<args.size(); i+=2) launch = std::min(launch,args[i]-args[i-2]);
        } else if (d.source.wave == Wave::Pulse) {
            launch = std::min({launch,args[3],args[4]});
        }
    }
    auto delay_radius = [&](double td) {
        const double outer = td*detail::compact_step;
        double h = outer, latest = 0;
        auto bound = [&](double t) {
            if (t < td-outer) return;
            latest = std::max(latest,t);
            double gap = launch;
            double rounding = 8*std::numeric_limits<double>::epsilon()*t;
            auto left = std::lower_bound(knots.begin(),knots.end(),t-rounding);
            auto right = std::upper_bound(knots.begin(),knots.end(),t+rounding);
            if (left != knots.begin()) gap = std::min(gap,t-*std::prev(left));
            if (right != knots.end()) gap = std::min(gap,*right-t);
            h = std::min(h,.25*gap/std::ceil(t/(td-outer)));
        };
        for (const auto& q : c.queries) {
            if (q.metric == Metric::Value) bound(q.at);
            else { bound(q.from); bound(q.to); }
        }
        // A sub-tick movement can leave every perturbed sample unchanged.
        check(h > 128*std::numeric_limits<double>::epsilon()*latest,
              "The local line feature is too narrow to resolve a delay derivative.");
        return 2*((td+h/2)-td);
    };
    for (auto& row : out.gradients) row.resize(out.nominal.size());
    vector<stencil::Samples> samples(c.queries.size());
    auto column = [&](size_t k, double& field, const string& key, double scale = 1) {
        if (!out.edit.name.empty() && !out.edit.fields.contains(key)) return;
        const double base = field;
        const double h = key.ends_with(".td") ? delay_radius(base) : std::abs(base)*detail::compact_step;
        check(base+h/2 != base && std::isfinite(std::abs(base)+h),
              key+" needs a representable nonzero nominal for a line stencil.");
        for (int arm : {0,1,3,4}) {
            field = base+(arm-2)*(h/2);
            auto values = solve();
            for (size_t i=0; i<values.size(); ++i) {
                auto& result = out.values[i];
                if (result.status == "ok" && values[i].status != "ok")
                    result.status = "stencil_"+values[i].status;
                samples[i][arm] = values[i].value;
            }
        }
        field = base;
        for (size_t i=0; i<samples.size(); ++i) {
            auto& r = out.values[i];
            if (r.status != "ok") continue;
            samples[i][2] = r.value;
            auto g = stencil::slope(samples[i],h);
            if (!g.resolved || !std::isfinite(g.value*scale)) r.status = "inconsistent_parameter_slopes";
            else out.gradients[i][k] = g.value*scale;
        }
    };
    for (auto [part,k] : design.parts) {
        auto& d = trial.devices.at(part-c.devices.data());
        if (d.kind == Kind::T) {
            column(k,d.value,d.name+".z0");
            column(k+1,d.td,d.name+".td");
        } else {
            double scale = d.kind == Kind::R ? d.value/out.nominal[k] : 1;
            column(k,d.value,d.name+".value",scale);
        }
    }
    for (size_t i=0; i<out.values.size(); ++i)
        if (out.values[i].status != "ok") out.gradients[i].clear();
    design.experiment.complete(out);
}

struct Point {
    double t;
    Vec x, delta1, charge_step, jumps;
};

// A successful affected integral used both SDIRK stages on this complete
// interval. Clipped unresolved intervals have no value to differentiate.
bool stage_integral(const Point& start, const Point& end, const Query& q, bool prescribed) {
    return q.metric == Metric::Integral &&
           ((prescribed && Meter::stage_segment(q,start.t,end.t)) ||
            (!end.jumps.empty() && read(end.jumps,q) != 0));
}

// Meter chooses a knot on a piecewise linear trace. For a unique interior
// winner its height derivative is exactly that knot's derivative on the
// accepted grid. At a smooth stationary peak this approaches the envelope
// derivative, since motion of the peak multiplies a zero time slope.
std::optional<size_t> extremum_index(const Circuit& c, const vector<Point>& points, const Query& q,
                                     Result& r, bool high) {
    auto refuse = [&](const string& status) -> std::optional<size_t> {
        r.status = status;
        return {};
    };
    // For PP, Meter keeps the first segment that attained each height.
    // A unique interior winner can only be its right endpoint. A left
    // endpoint has already competed, except at a clipped window start.
    const bool swing = q.metric == Metric::PeakToPeak;
    auto& span = r.sampling[swing && high];
    double t = swing ? span.end : r.extremum_at;
    if (!(q.from < t && t < q.to)) return refuse("extremum_on_window_boundary");
    auto p = std::lower_bound(points.begin(),points.end(),t,
                              [](const auto& p, double t){return p.t < t;});
    if (p == points.begin() || p == points.end() || p+1 == points.end() || p->t != t)
        return refuse("unresolved_extremum");
    const double sign = high ? 1 : -1;
    const double height = read(p->x,q);
    if (!swing && height != r.value) return refuse("unresolved_extremum");
    if (swing && span.begin <= q.from && sign*(height-read((p-1)->x,q)) <= 0)
        return refuse("extremum_on_window_boundary");

    // Check clipped window endpoints too. A competing lobe inside the
    // requested error scale can exchange rank on the next refinement.
    const double tol = c.opt.atol*(q.current ? 1e-3 : 1) + c.opt.rtol*std::abs(height);
    bool near = false, seen = false, before = false, after = false;
    auto competing = [&](double time, double value) {
        double gap = sign*(height-value);
        if (time != t && gap <= 32*std::numeric_limits<double>::epsilon()*
                                     std::max(std::abs(value),std::abs(height))) return true;
        if (gap <= tol) {
            if (!near && seen) return true;
            near = seen = true;
        } else {
            before |= time < t;
            after |= time > t;
            if (gap > 4*tol) near = false;
        }
        return false;
    };
    for (size_t i=1; i<points.size(); ++i) {
        const auto& a = points[i-1];
        const auto& b = points[i];
        if (b.t < q.from || a.t >= q.to) continue;
        auto at = [&](double time) {
            return std::lerp(read(a.x,q),read(b.x,q),(time-a.t)/(b.t-a.t));
        };
        if (a.t <= q.from && competing(q.from,at(q.from))) return refuse("ambiguous_extremum");
        if (b.t <= q.to ? competing(b.t,read(b.x,q)) : competing(q.to,at(q.to)))
            return refuse("ambiguous_extremum");
    }
    if (!before || !after) return refuse("unresolved_extremum");
    auto jump = [&](const Point& b) { return !b.jumps.empty() && read(b.jumps,q) != 0; };
    if (jump(*p) || jump(*(p+1))) return refuse("nonsmooth_extremum");
    for (const auto& d : c.devices)
        if (d.source.wave != Wave::DC && d.source.next((p-1)->t) == t)
            return refuse("nonsmooth_extremum");
    span = {(p-1)->t,(p+1)->t};
    return p-points.begin();
}

// Differentiate Meter's observation on the frozen accepted time grid.
// Sign and selection were resolved in the forward run.
Vec weights(const Circuit& c, const vector<Point>& points, const Query& q, Result& r, bool prescribed) {
    if (r.status != "ok") return {};
    Vec w(points.size());
    if (q.metric == Metric::Min || q.metric == Metric::Max) {
        auto i = extremum_index(c,points,q,r,q.metric == Metric::Max);
        if (!i) return {};
        w[*i] = 1;
        return w;
    }
    if (q.metric == Metric::PeakToPeak) {
        auto lo = extremum_index(c,points,q,r,false);
        if (!lo) return {};
        auto hi = extremum_index(c,points,q,r,true);
        if (!hi) return {};
        if (read(points[*hi].x,q) - read(points[*lo].x,q) != r.value) {
            r.status = "unresolved_extremum";
            return {};
        }
        w[*lo] = -1;
        w[*hi] = 1;
        return w;
    }
    if (r.flux_winding >= 0) {
        // The meter used the signed change in total flux linkage.
        const auto& d = c.devices[r.flux_winding];
        double sign = q.index == d.pin[0] ? 1 : -1;
        for (size_t i=0; i<points.size(); ++i) {
            if (points[i].t == q.from) w[i] = -sign;
            if (points[i].t == q.to) w[i] = sign;
        }
        return w;
    }
    if (q.metric == Metric::Value && q.at == 0) {
        w[0] = 1;
        return w;
    }
    const bool settling = q.metric == Metric::Settled;
    const bool crossing = settling || q.metric == Metric::Rise || q.metric == Metric::Fall;
    if (crossing && (r.value == q.from || r.value == q.to)) {
        r.status = settling ? "settling_on_window_boundary" : "crossing_on_window_boundary";
        return {};
    }
    for (size_t i = 1; i < points.size(); ++i) {
        auto& a = points[i-1];
        auto& b = points[i];
        double h = b.t-a.t;
        if (q.metric == Metric::Integral) {
            double lo = std::max(a.t, q.from), hi = std::min(b.t, q.to);
            if (hi <= lo) continue;
            if (stage_integral(a,b,q,prescribed)) {
                w[i] += gamma*h;
                continue;
            }
            double s = ((lo-a.t)+(hi-a.t))/(2*h);
            w[i-1] += (hi-lo)*(1-s);
            w[i] += (hi-lo)*s;
            continue;
        }
        if (crossing && !settling && q.from < b.t) {
            // At a previous touch, a tiny edit can create or remove an
            // arrival and thus change which event an ordinal selects.
            double y = read(a.x,q);
            if (a.t < q.from) y = std::lerp(y,read(b.x,q),(q.from-a.t)/h);
            if (y == q.level) {
                r.status = "ambiguous_crossing";
                return {};
            }
        }
        double t = crossing ? r.value : q.at;
        if (t > b.t) continue;
        double s = (t-a.t)/h;
        double gain = 1;
        if (crossing) {
            double y = read(a.x,q), z = read(b.x,q);
            // Meter has already established a clear in-band suffix. Its
            // final entry erases earlier touches. Require this same open
            // bracket to straddle the active limit with no hidden jump.
            if (settling && (a.t != r.sampling[0].begin || b.t != r.sampling[0].end ||
                (!b.jumps.empty() && read(b.jumps,q) != 0) ||
                !((y < q.lower && z > q.lower) || (y > q.upper && z < q.upper)))) {
                r.status = "ambiguous_settling";
                return {};
            }
            if (s == 0 || s == 1 || z == y) {
                r.status = settling ? "ambiguous_settling" : "ambiguous_crossing";
                return {};
            }
            gain = -h/(z-y);
        }
        w[i-1] = gain*(1-s);
        w[i] = gain*s;
        break;
    }
    return w;
}

class Reverse {
    const Circuit& c;
    Design& design;
    const bool prescribed;
    DevicePlan plan{c};
    System sys, single;
    Linear linear;
    Entries jac;
    Vec terminals = Vec(4);
    Circuit channel;
    Vec drain, gm;
    std::optional<SlopeCorners> outputs;
    Vec lambda, slope, differentiated;

    // The level 1 channel current is proportional to W/L, even through
    // reversal. Reuse the production device equation on isolated terminals.
    double drain_current(const Device& d, const Vec& x) {
        auto& dev = channel.devices[0];
        dev.kind = d.kind;
        dev.model = d.model;
        dev.w = d.w;
        dev.l = d.l;
        for (int j=0; j<4; ++j) terminals[j] = get(x,d.pin[j]);
        stamp(channel, terminals, 0, single);
        if (design.delvto) {
            // Signed VTO enters as Vg - VTO even on reversal. Read the
            // independent gate column before summing any tied terminals.
            // The level 1 overlap capacitors are threshold-independent.
            double slope = 0;
            for (auto e : single.df) if (e.row == 0 && e.col == 1) slope += e.value;
            gm.push_back(slope);
        }
        return single.f[0];
    }

    void scatter(Vec& gradient, const Vec& x, const Vec& lambda, double alpha,
                 const Vec& cap_delta, const Vec* initial_currents = nullptr,
                 const detail::DcOutput& output = {}, bool rate = false) {
        if (alpha) for (const auto& m : design.mutual) {
            long double cross = static_cast<long double>(lambda[m.a])*cap_delta[m.b]
                              + static_cast<long double>(lambda[m.b])*cap_delta[m.a];
            m.project(gradient,alpha*cross);
        }
        size_t cap = 0, mos = 0;
        for (auto [d,k] : design.parts) {
            int p = d->pin[0], n = d->pin[1];
            double flow = get(lambda,p) - get(lambda,n) - output.direct(d,0);
            if (d->kind == Kind::R) {
                gradient[k] += flow * ((get(x,p)-get(x,n))/d->value);
            } else if (d->kind == Kind::C) {
                if (initial_currents) gradient[k] -= flow * initial_currents->at(cap++);
                else if (alpha)
                    gradient[k] -= flow * alpha * d->value * (get(cap_delta,p)-get(cap_delta,n));
            } else if (d->kind == Kind::L) {
                if (alpha) gradient[k] += lambda[d->branch]*alpha*d->value*cap_delta[d->branch];
            } else if (d->kind == Kind::V || d->kind == Kind::I) {
                if (!rate) gradient[k] += d->kind == Kind::V ? lambda[d->branch] : -flow;
            } else if (d->kind == Kind::E || d->kind == Kind::G) {
                double control = get(x,d->pin[2]) - get(x,d->pin[3]);
                gradient[k] += (d->kind == Kind::E ? lambda[d->branch] : -flow)*control;
            } else if (d->kind == Kind::F || d->kind == Kind::H) {
                gradient[k] += (d->kind == Kind::H ? lambda[d->branch] : -flow)*x.at(d->control);
            } else if ((d->kind == Kind::NMOS || d->kind == Kind::PMOS) && d->model.level == 1) {
                double weight = get(lambda,p)-get(lambda,d->pin[2])-output.direct(d,0);
                if (design.delvto) gradient[k+2] += weight * gm[mos];
                double term = weight * drain[mos++];
                gradient[k] -= term;
                gradient[k+1] += term;
            }
        }
    }

    void prepare(const Vec& x, double t, double alpha, const InitialTangent* initial = nullptr) {
        // Re-evaluate the two physical stage states once per block of
        // observations. Retain duplicate entries and hidden node equations.
        if (!initial || design.experiment.moving_initial()) plan.evaluate(x,t,sys);
        // Pull the very first state back through the startup constraints.
        // The first step still uses the true charge Jacobian at that state.
        System startup;
        const auto* df = initial ? &initial->jacobian : &sys.df;
        if (!alpha && !initial) {
            if (auto bias = behavior_bias(c)) {
                stamp(*bias,x,0,startup);
                df = &startup.df;
            }
        }
        jac.clear();
        for (auto e : *df)
            jac.push_back({e.col,e.row,e.value});
        if (alpha)
            for (auto e : sys.dq) jac.push_back({e.col,e.row,alpha*e.value});
        for (auto& g : design.geometry) g.evaluate(x,t);
        drain.clear();
        gm.clear();
        for (auto [d,k] : design.parts)
            if ((d->kind == Kind::NMOS || d->kind == Kind::PMOS) && d->model.level == 1)
                drain.push_back(drain_current(*d,x));
    }

    // Carry the multiplier of Q(x), not of x. Only the NEXT reverse
    // iteration has the charge Jacobian at the right physical endpoint.
    struct Objective {
        size_t index;
        Vec weights, first, second;
        bool active = false;
        vector<detail::Estimate> partials;
        double stage_weight = 0;
    };

    void block(const vector<Point>& points, const InitialTangent& tangent,
               vector<Objective>& rows) {
        auto& out = design.out;
        Vec x1(c.size());
        double next_alpha = 0;
        for (size_t j = points.size(); j-- > 0;) {
            // A fixed initial state annihilates the implicit Q pullback.
            // For a linked initial value, carry it through the constrained
            // initial Jacobian to the defining voltage or current instead.
            const auto* initial = !j && c.opt.given ? &tangent : nullptr;
            const bool history = !initial || design.experiment.moving_initial();
            if (std::none_of(rows.begin(),rows.end(),[&](const Objective& r) {
                return r.weights[j] != 0 || (r.active && history);
            })) continue;
            const auto& end = points[j];
            double alpha = j ? 1/(gamma*(end.t - points[j-1].t)) : 0;
            prepare(end.x,end.t,alpha,initial);
            bool factored = false;
            auto solve = [&](Vec& rhs) {
                if (factored) linear.resolve(rhs,out.reverse);
                else linear.solve(jac,rhs,out.reverse);
                factored = true;
            };
            for (auto& r : rows) {
                if (!r.active && !r.weights[j]) continue;
                auto& adj = r.second;
                adj.assign(initial ? initial->size : c.size(),0.);
                if (r.active && history)
                    for (auto e : sys.dq) adj[e.col] += next_alpha * e.value * r.first[e.row];
                const auto& q = c.queries[r.index];
                detail::DcOutput output;
                int winding = out.values[r.index].flux_winding;
                if (winding >= 0) {
                    if (r.weights[j]) {
                        const auto& d = c.devices[winding];
                        adj[d.branch] += d.value*r.weights[j];
                        for (const auto& m : design.mutual) {
                            if (m.a == d.branch) adj[m.b] += m.m*r.weights[j];
                            if (m.b == d.branch) adj[m.a] += m.m*r.weights[j];
                        }
                    }
                } else if (q.device_current >= 0) output = detail::dc_output(c,q,end.x,r.weights[j],adj);
                else if (outputs && r.weights[j] && !(q.metric == Metric::Value && q.at == 0) &&
                         outputs->output_pullback(q.index,q.negative,r.weights[j],sys,end.t,
                                                  adj,lambda,slope,differentiated,out.reverse)) {
                    scatter(out.gradients[r.index],end.x,lambda,1,slope);
                    // The differentiated algebraic equations also read
                    // resistor and controlled-source gains, but no DC terms.
                    if (!differentiated.empty())
                        scatter(out.gradients[r.index],slope,differentiated,0,{},nullptr,{},true);
                    for (auto& p : design.physics)
                        p.project(out.gradients[r.index],end.x,end.t,lambda,0,{},0,end.x,{},false);
                } else {
                    if (q.index >= 0) adj[q.index] += r.weights[j];
                    if (q.negative >= 0) adj[q.negative] -= r.weights[j];
                }
                double gain = r.active ? next_alpha : 0;
                r.stage_weight = winding < 0 && j && stage_integral(points[j-1],end,q,prescribed) &&
                                 end.t > q.from && end.t <= q.to
                               ? (1-gamma)*(end.t-points[j-1].t) : 0;
                r.active = r.stage_weight != 0 ||
                           std::any_of(adj.begin(),adj.end(),[](double v){ return v != 0; });
                if (r.active) solve(adj);
                // Include the next step's Q0 partial even if its state
                // projection vanishes at a fixed-voltage terminal.
                for (size_t k=0; k<design.geometry.size(); ++k)
                    design.geometry[k].project(r.partials[k],adj,alpha,r.first,gain,output);
                for (auto& p : design.physics)
                    p.project(out.gradients[r.index],end.x,end.t,adj,alpha,r.first,gain,
                              j ? points[j-1].x : end.x,end.charge_step,false,output);
                if (!r.active && !output.device) continue;
                if (initial) design.experiment.initial_contribution(r.index,adj,tangent);
                scatter(out.gradients[r.index],end.x,adj,alpha,end.charge_step,
                        initial ? &initial->capacitor_currents : nullptr,output);
            }
            if (!j || !factored) continue;

            // Differentiate Q1-Q0 and (Q2-Q0) - ratio*(Q1-Q0).
            // A1^T lambda1 = dJ/dx1 + ratio*alpha*C1^T lambda2,
            // where C1 is evaluated at stage one (t1 = t_prev + gamma*h for Q(x,t)).
            for (int i=0; i<c.size(); ++i) x1[i] = points[j-1].x[i] + end.delta1[i];
            double t1 = design.has_tv_charge ? (points[j-1].t + gamma*(end.t - points[j-1].t)) : end.t;
            prepare(x1,t1,alpha);
            factored = false;
            for (auto& r : rows) if (r.active) {
                auto& first = r.first;
                first.assign(c.size(),0.);
                const auto& q = c.queries[r.index];
                if (q.index >= 0) first[q.index] += r.stage_weight;
                if (q.negative >= 0) first[q.negative] -= r.stage_weight;
                for (auto e : sys.dq)
                    first[e.col] += ratio*alpha*e.value*r.second[e.row];
                solve(first);
                for (size_t k=0; k<design.geometry.size(); ++k)
                    design.geometry[k].project(r.partials[k],first,alpha,r.second,ratio*alpha);
                for (auto& p : design.physics)
                    p.project(out.gradients[r.index],x1,t1,first,alpha,r.second,ratio*alpha,
                              points[j-1].x,end.delta1,true);
                scatter(out.gradients[r.index],x1,first,alpha,end.delta1);
                for (int i=0; i<c.size(); ++i) first[i] += (1-ratio)*r.second[i];
            }
            next_alpha = alpha;
        }
        size_t col = out.nominal.size() - design.geometry.size();
        for (const auto& r : rows) for (size_t k=0; k<design.geometry.size(); ++k) {
            try {
                out.gradients[r.index][col+k] = design.geometry[k].checked(
                    r.partials[k], c.queries[r.index].name, out.values[r.index].value);
            } catch (const Error& e) {
                const auto& field = out.parameters[col+k];
                if (!design.available || field.ends_with(".delvto") || e.code != "E_SENSITIVITY") throw;
                out.refused_geometry.emplace(field,e.what());
            }
            if (!out.compact_error.empty()) {
                double scale = design.is_log[col+k] ? out.nominal[col+k] : 1;
                long double gain = std::abs(out.edit.fields.at(out.parameters[col+k])) / scale;
                out.fractional_gain = std::max(out.fractional_gain,gain);
                out.compact_error[r.index] += gain * r.partials[k].disagreement;
            }
        }
    }

public:
    Reverse(const Circuit& circuit, Design& vars, bool stages) : c(circuit), design(vars), prescribed(stages) {
        channel.nodes = 4;
        channel.names.resize(4);
        channel.devices.emplace_back().pin = {0,1,2,3};
    }

    void solve(const vector<Point>& points, const InitialTangent& tangent) {
        auto& out = design.out;
        if (c.opt.analysis == Analysis::Tran) {
            outputs.emplace(c,SlopeCorners::Use::Adjoint);
            if (!outputs->can_pull_back_outputs()) outputs.reset();
        }
        vector<Objective> rows;
        // Limit additional weight and state storage for large query lists.
        constexpr size_t batch = 16;
        for (size_t i=0; i<c.queries.size(); ++i) {
            Vec w = weights(c,points,c.queries[i],out.values[i],prescribed);
            if (w.empty()) continue;
            design.experiment.observation(i,points,c.queries[i],out.values[i]);
            out.gradients[i].assign(out.nominal.size(),0.);
            // Differentiate the flux coefficients directly as well as
            // the endpoint currents pulled back through the two solves.
            if (int winding = out.values[i].flux_winding; winding >= 0) {
                const auto& d = c.devices[winding];
                const auto& q = c.queries[i];
                auto at = [&](double t) -> const Vec& {
                    return std::lower_bound(points.begin(),points.end(),t,
                        [](const Point& p, double t){ return p.t < t; })->x;
                };
                const auto& from = at(q.from);
                const auto& to = at(q.to);
                auto delta = [&](int branch) {
                    long double change = static_cast<long double>(to[branch])-from[branch];
                    return d.pin[0] == q.index ? change : -change;
                };
                for (auto [part,column] : design.parts)
                    if (part == &d) out.gradients[i][column] += d.value*delta(d.branch);
                for (const auto& m : design.mutual) {
                    if (m.a == d.branch) m.project(out.gradients[i],delta(m.b));
                    if (m.b == d.branch) m.project(out.gradients[i],delta(m.a));
                }
            }
            rows.push_back({i,std::move(w),{},{},false,vector<detail::Estimate>(design.geometry.size())});
            if (rows.size() == batch) {
                block(points,tangent,rows);
                rows.clear();
            }
        }
        if (!rows.empty()) block(points,tangent,rows);
        for (auto& gradient : out.gradients) for (size_t i=0; i<gradient.size(); ++i) {
            if (design.is_log[i]) gradient[i] /= out.nominal[i];
            check(std::isfinite(gradient[i]), "Nonfinite derivative for " + out.parameters[i]);
        }
    }
};

// The active wave of a feed-forward gate carries four different RK stage
// voltages on every tick. A child can contribute to any of those stages.
// Constant continuation past the final tick depends on the final voltage.
struct DualStep {
    double y[4]{};
    double slope = 0;
};
struct Channel {
    feed_detail::Mos mos{};
    size_t width = 0;
};

struct Gate {
    Channel n, p;
    double cap = 0;
    vector<std::pair<size_t,double>> loads;
    vector<DualStep> dual; // includes the terminal sample
};

class FeedReverse {
    const FeedTape& tape;
    const FeedGrid& grid;
    Sensitivity& out;
    vector<int> by_pin;
    vector<Gate> gates;
    int supply = -1;

    // Pull a voltage sample or an event time back through the monotone
    // cubic used by feed_tape. Account for the secant limiter if active.
    bool seed(int pin, double t, double sign, bool edge) {
        if (pin < 0 || by_pin[pin] < 0) return true; // ideal source
        int j = by_pin[pin];
        auto& w = tape.gates[j].wave;
        auto& y = gates[j].dual;
        if (t <= grid.time(w.first)) return !edge;
        if (t >= grid.time(w.end())) {
            y.back().y[0] += sign;
            return !edge;
        }
        int k = w.first, hi = w.end();
        while (hi-k > 1) {
            int m = k+(hi-k)/2;
            if (t < grid.time(m)) hi = m;
            else k = m;
        }
        auto a = w.at(k), b = w.at(k+1);
        double h = grid.time(k+1)-grid.time(k);
        double u = (t-grid.time(k))/h;
        double v = 1-u, dy = b.y[0]-a.y[0];
        double ratio0 = dy ? h*a.slope/dy : 0;
        double ratio1 = dy ? h*b.slope/dy : 0;
        if (edge) {
            double slope = dy*(6*u*v + v*(1-3*u)*std::clamp(ratio0,0.,3.) +
                               u*(3*u-2)*std::clamp(ratio1,0.,3.));
            if (slope == 0 || u <= 0 || u >= 1) return false;
            sign *= -h/slope;
        }
        double c0 = sign*u*v*v, c1 = -sign*u*u*v;
        double b1 = sign*u*u*(3-2*u);
        if (ratio0 >= 3) b1 += 3*c0;
        else if (ratio0 > 0) y[k-w.first].slope += h*c0;
        if (ratio1 >= 3) b1 += 3*c1;
        else if (ratio1 > 0) y[k+1-w.first].slope += h*c1;
        y[k-w.first].y[0] += sign-b1;
        y[k+1-w.first].y[0] += b1;
        return true;
    }

    void pull_gate(int j, Vec& grad, double charge) {
        auto& gate = gates[j];
        auto& entry = tape.gates[j];
        auto& wave = entry.wave;
        auto& drive = entry.parent < 0 ? tape.input : tape.gates[entry.parent].wave;
        double pn = 0, pp = 0, pc = 0;
        // One scalar balance f = (Ip-In)/C. The current entering the
        // supply is -Ip. Track log derivatives for W, L and the total C.
        auto local = [&](int k, int s, double u, double y, double df, double dq) {
            auto p = gate.p.mos.eval(grid.rail-u,grid.rail-y);
            auto n = gate.n.mos.eval(u,y);
            double dp = df/gate.cap - dq, dn = -df/gate.cap;
            pp += dp*p.current;
            pn += dn*n.current;
            pc -= (df/gate.cap)*(p.current-n.current);
            if (entry.parent >= 0 && k >= drive.first) {
                auto& parent = gates[entry.parent].dual;
                double du = dn*n.gm-dp*p.gm;
                if (k < drive.end()) parent[k-drive.first].y[s] += du;
                else parent.back().y[0] += du;
            }
            return dn*n.gds-dp*p.gds;
        };
        const auto& terminal = gate.dual.back();
        double adj = terminal.y[0];
        if (terminal.slope)
            adj += local(wave.end(),0,drive.at(wave.end()).y[0],wave.final,terminal.slope,0);
        for (int k=wave.end()-1; k>=wave.first; --k) {
            const auto& stage = wave.steps[k-wave.first];
            const auto& dual = gate.dual[k-wave.first];
            const auto input = drive.at(k);
            double h = grid.time(k+1)-grid.time(k);
            double next = adj, carry = 0;
            for (int s=3; s>=0; --s) {
                double weight = (s == 0 || s == 3) ? h/6 : h/3;
                double df = weight*next + carry + (s == 0 ? dual.slope : 0);
                double dy = dual.y[s] + local(k,s,input.y[s],stage.y[s],df,weight*charge);
                adj += dy;
                carry = dy * (s == 3 ? h : h/2);
            }
        }
        grad[gate.n.width] = pn;
        grad[gate.n.width+1] = -pn;
        grad[gate.p.width] = pp;
        grad[gate.p.width+1] = -pp;
        for (auto [k,cap] : gate.loads) grad[k] = pc*(cap/gate.cap);
    }

public:
    FeedReverse(const Circuit& c, const FeedTape& tape, Sensitivity& answer)
        : tape(tape), grid(tape.grid), out(answer), by_pin(c.nodes,-1), gates(tape.gates.size()) {
        for (size_t j=0; j<gates.size(); ++j) {
            by_pin[tape.gates[j].out] = int(j);
            out.records += tape.gates[j].wave.steps.size();
        }
        size_t k = 0;
        for (auto& d : c.devices) {
            if (d.kind == Kind::V) {
                if (d.pin[0] == tape.supply) supply = d.branch;
            } else if (d.kind == Kind::C) {
                Gate& g = gates.at(by_pin.at(std::max(d.pin[0],d.pin[1])));
                g.cap += d.value;
                g.loads.emplace_back(k++, d.value);
            } else {
                Gate& g = gates.at(by_pin.at(d.pin[0]));
                bool nmos = d.kind == Kind::NMOS;
                (nmos ? g.n : g.p) = {{d.model.kp*(d.w/d.l),nmos ? d.model.vto : -d.model.vto,
                                      d.model.lambda},k};
                k += 2;
            }
        }
        check(k == out.nominal.size() && supply >= 0, "Invalid feed tape parameter map.");
    }

    void solve(size_t i, const Query& q) {
        auto& r = out.values[i];
        if (r.status != "ok") return;
        for (size_t j=0; j<gates.size(); ++j)
            gates[j].dual.assign(tape.gates[j].wave.steps.size()+1,{});
        if (!q.current) {
            bool edge = q.metric == Metric::Rise || q.metric == Metric::Fall;
            double t = edge ? r.value : q.at;
            if (edge && (t == q.from || t == q.to)) {
                r.status = "crossing_on_window_boundary";
                return;
            }
            // A directed crossing has one moving pin. Reversing polarity
            // negates both the parameter derivative and the time slope.
            if (!seed(q.index,t,1,edge) || !seed(q.negative,t,edge ? 1 : -1,edge)) {
                r.status = "ambiguous_crossing";
                return;
            }
        }
        Vec& grad = out.gradients[i];
        grad.assign(out.nominal.size(),0);
        double charge = q.current && q.index == supply ? 1 : 0;
        for (size_t j=gates.size(); j-- > 0;) pull_gate(int(j),grad,charge);
        for (size_t k=0;k<grad.size();++k) {
            grad[k] /= out.nominal[k];
            check(std::isfinite(grad[k]), "Nonfinite derivative for " + out.parameters[k]);
        }
    }
};
} // namespace

// Refusing a compact stencil must never leave a zero in a returned row.
// Remove its column from all observations, including linked experiments.
void Sensitivity::remove_refused() {
    if (refused_geometry.empty()) return;
    auto rejected = [&](const string& key) { return refused_geometry.contains(key); };
    auto prune = [&](Vec& row) {
        size_t write = 0;
        for (size_t i=0; i<row.size(); ++i)
            if (!rejected(parameters[i])) row[write++] = row[i];
        row.resize(write);
    };
    prune(nominal);
    for (auto& row : gradients) prune(row);
    for (auto& row : fixed_gradients) prune(row);
    std::erase_if(parameters,rejected);
    std::erase_if(numerical_geometry,rejected);
    std::erase_if(links,[&](const auto& link){ return rejected(link.field); });
    if (parameters.empty()) throw Error("E_SENSITIVITY",refused_geometry.begin()->second);
}

void Sensitivity::check_projection(size_t result, const string& observation) const {
    if (compact_error.empty() || values.at(result).status != "ok") return;
    auto accept = [&](const vector<Vec>& rows) {
        return compact_error.at(result) <= .002L*std::abs(rows.at(result).at(0))
             + 1e-10L*std::abs(values.at(result).value)*fractional_gain;
    };
    if (!accept(gradients) || (!fixed_gradients.empty() && !accept(fixed_gradients)))
        throw Error("E_SENSITIVITY",edit.name+" has inconsistent combined compact derivatives for "+observation);
}

Sensitivity sensitivity(const Circuit& c, bool directed, std::optional<bool> compact_geometry,
                        const ExperimentLinks* links, const CheckedEdit* edit, bool delvto) {
    check(!c.prebias, "Prebias needs derivatives of the solved clamp currents.");
    check(!has_device_current(c) || (!directed && c.opt.analysis == Analysis::Op),
          "Device current and power derivatives require a general .op solve. "
          "For other current derivatives use a series 0 V source and probe its branch.");
    check(!directed || !delvto,"--delvto requires general sensitivity. Retry without --feed.");
    check(!directed || !compact_geometry.value_or(false),"Compact geometry requires general sensitivity.");
    check(!edit || links, "A binding direction requires a checked experiment.");
    if (c.opt.analysis == Analysis::AC) {
        check(!directed, "Directed gate analysis requires transient .tran.");
        return ac_sensitivity(c, compact_geometry, links, edit, delvto);
    }
    Design design(c, compact_geometry, edit, delvto);
    auto& out = design.out;
    InitialTangent tangent;
    design.experiment.bind(c,links,out,directed,tangent);
    if (design.lines) {
        check(!directed,"Transmission lines require general sensitivity. Omit --feed.");
        line_gradients(c,design);
        return std::move(out);
    }
    if (directed && c.opt.analysis == Analysis::Tran) {
        for (const auto& q : c.queries)
            check(q.metric != Metric::Min && q.metric != Metric::Max && q.metric != Metric::PeakToPeak &&
                  q.metric != Metric::Settled,
                  q.name + " needs the general solver for this derivative. Retry without --feed.");
        FeedTape tape;
        check(feed_tape(c,out.values,out.forward,tape),
              "Directed gate analysis unavailable for this deck or step limit. Use the general path.");
        FeedReverse reverse(c,tape,out);
        for (size_t i=0; i<c.queries.size(); ++i) reverse.solve(i,c.queries[i]);
        design.experiment.complete(out);
        return std::move(out);
    }
    Meter meter(c);
    vector<Point> points;
    // At prescribed compact terminals the forward solver can reconstruct
    // instantaneous current from F and dQ/dt. The adjoint retains raw stage
    // currents instead. Integrate both stages so each step contributes
    // the actual change in Q, including the first and last ramp steps.
    const bool prescribed = c.opt.analysis == Analysis::Tran &&
        std::any_of(c.queries.begin(),c.queries.end(),[](const Query& q) {
            return q.current && q.area() && q.device_current < 0;
        }) && SlopeCorners::prescribed_terminals(c);
    Vec delta, charge_step, jumps, mean(prescribed ? c.size() : 0);
    auto observe = [&](double t, const Vec& x) {
        if (prescribed && t > 0)
            for (int i=c.nodes; i<c.size(); ++i)
                mean[i] = std::lerp(points.back().x[i]+delta[i],x[i],gamma);
        meter.sample(t,x,prescribed ? &mean : nullptr);
        points.push_back({t,x,std::move(delta),std::move(charge_step),std::move(jumps)});
        jumps.clear();
    };
    if (c.opt.analysis == Analysis::Op) {
        observe(0, op(c,out.forward));
        out.forward.method = "op";
    } else {
        transient_stages(c,observe,out.forward,
            [&](double, const Vec& last, const Vec& first) {
                // Subtracting stored endpoints loses charge increments below
                // one ulp of the bias even when their derivative is resolvable.
                delta = first;
                charge_step.resize(c.size());
                for (int i=0; i<c.size(); ++i) charge_step[i] = last[i] - ratio*first[i];
                // For nonlinear windings form both flux differences
                // before combining stages. Their branch rows are private.
                for (int i : design.coils) charge_step[i] = last[i];
            }, &tangent, [&](double t, const Vec& changes, const Vec& mean) {
                jumps = changes;
                meter.unresolved(t,changes,mean);
            }, [&](double t, const Vec& right) {
                // Meter keeps the DC sample for at=0. All interpolated
                // values and integrals start from the departing current.
                meter.jump(t,right);
                points.back().x = right;
            });
    }
    out.values = meter.finish();
    out.records = points.size();
    detail::PhysicsPartials::Cache bindings;
    if (points.size() >= 128)
        for (auto& p : design.physics) p.bind(bindings);
    Reverse reverse(c, design, prescribed);
    reverse.solve(points,tangent);
    design.experiment.complete(out);
    out.remove_refused();
    if (!out.compact_error.empty())
        for (size_t i=0; i<c.queries.size(); ++i) out.check_projection(i,c.queries[i].name);
    return std::move(out);
}
} // namespace mirch
