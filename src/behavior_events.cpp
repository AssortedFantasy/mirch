#include "behavior_events.hpp"
#include "transient_feedback.hpp"
#include "sine.hpp"
#include "storage.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace mirch {

void BehaviorLaw::operator()(PhysicsBuilder& b) const {
    auto& dst = *b.var(0).graph();
    PhysicsGraph::Specialization spec;
    spec.hoist_recip = false;
    vector<ExprId> roots{root};
    for (const auto& s : states) roots.push_back(initializing ? s.initial : s.input);
    for (const auto& s : states) if (s.scale >= 0) roots.push_back(s.scale);
    auto values = graph.specialize_into(dst,spec,roots);
    size_t next_scale = states.size()+1;
    Expr output(&dst,values[0]);
    for (size_t i = 0; i < states.size(); ++i) {
        int row = first_state + int(i);
        Expr z = b.var(row), u(&dst,values[i+1]);
        // F(z,x) + dQ(z,x)/dt = 0. The integrator owns the history,
        // step retries and error control, including in feedback loops.
        if (initializing) b.add_F(row,z-u);
        else if (states[i].scale >= 0) {
            b.add_F(row,Expr(&dst,values[next_scale++])*z);
            b.add_Q(row,-u);
        } else if (states[i].differentiate) {
            b.add_F(row,z);
            if (!states[i].prescribed) b.add_Q(row,-u);
        } else {
            b.add_F(row,-u);
            b.add_Q(row,z);
        }
    }
    if (branch < 0) {
        b.add_branch_F(0,1,output);
    } else {
        b.add_branch_F(0,1,b.var(branch));
        b.add_F(branch,b.var(0)-b.var(1)-output);
    }
}

double BehaviorRate::at(double t, bool right) const {
    if (!right && !t) return 0; // stationary prehistory
    if (!source) return 1; // ddt(time)
    if (source->wave == Wave::Sin)
        return sign * (right ? source->sin_slope(t) : sine::arriving_slope(*source,t));
    return sign * source->right_slope(right ? t : std::nextafter(t,0.));
}

// Differentiate directly in the coordinate the integrator advances.
// C(V) z = dQ(V)/dt and L(I) z = dPhi(I)/dt are equivalent to z = V'
// and z = I' for positive differential storage. Discretizing the latter
// separately can disagree with the storage stencil by O(h) in feedback.
static void storage_rate(PhysicsModel& model, Vec& added, const Device& element,
                         size_t i, bool reverse) {
    auto& law = *model.build.target<BehaviorLaw>();
    auto& state = law.states[i];
    auto& storage = *element.physics->model;
    PhysicsGraph primal;
    PhysicsBuilder b(primal,storage.num_ports(),storage.params,storage.temp_k_param);
    storage.build(b);
    bool flux = flux_coil(element);
    int row = flux ? 2 : 0;
    Expr quantity(&primal,b.Q()[row]);
    if (flux) quantity = -quantity;
    auto slope = primal.diff_forward_var(row)[quantity.id()];
    PhysicsGraph::Specialization spec;
    spec.hoist_recip = false;
    auto& input = law.graph.node(state.input);
    if (flux) {
        auto current = Expr(&law.graph,state.input);
        spec.var_expr = {kInvalidExpr,kInvalidExpr,reverse ? (-current).id() : current.id()};
    } else {
        spec.var_remap = {law.graph.node(input.a).index,law.graph.node(input.b).index};
        if (reverse) std::swap(spec.var_remap[0],spec.var_remap[1]);
    }
    spec.param_offset = int(model.params.size());
    auto terms = primal.specialize_into(law.graph,spec,{quantity.id(),slope});
    state.input = reverse ? (-Expr(&law.graph,terms[0])).id() : terms[0];
    state.scale = terms[1];
    auto suffix = " rate" + std::to_string(i);
    model.id += suffix + (reverse ? "-" : "+") + storage.id;
    for (auto param : storage.params) {
        param.name = suffix + "." + param.name;
        model.params.push_back(std::move(param));
    }
    added.insert(added.end(),element.physics->params.begin(),element.physics->params.end());
}

// A current control refers to a voltage source. At a two-terminal
// junction, KCL supplies the signed series current of the flux coil.
static const Device* series_coil(const Circuit& c, int branch, bool& reverse) {
    if (c.has_parallel || !c.cascades.empty()) return nullptr;
    for (const auto& sense : c.devices) if (sense.kind == Kind::V && sense.branch == branch) {
        for (int i : {0,1}) {
            int node = sense.pin[i];
            if (node < 0) continue;
            const Device* coil = nullptr;
            for (const auto& d : c.devices) {
                if (&d == &sense) continue;
                if (std::find(d.pin.begin(),d.pin.end(),node) == d.pin.end() &&
                    (!d.physics || std::find(d.physics->extra_pins.begin(),d.physics->extra_pins.end(),node)
                                    == d.physics->extra_pins.end())) continue;
                if (!flux_coil(d) || coil) {
                    coil = nullptr;
                    break;
                }
                coil = &d;
                reverse = d.pin[i] == node;
            }
            if (coil) return coil;
        }
    }
    return nullptr;
}

vector<BehaviorRate> BehaviorRate::prepare(const Circuit& original,
                                           std::unique_ptr<Circuit>& copy, Mode mode) {
    vector<BehaviorRate> rates;
    for (size_t k = 0; k < original.devices.size(); ++k) {
        const auto& d = original.devices[k];
        if (!d.physics_count || !d.physics || !d.physics->behavior) continue;
        const auto& data = *d.physics;
        auto law = data.model->build.target<BehaviorLaw>();
        if (!law) continue;
        std::shared_ptr<PhysicsModel> model;
        Vec added;
        for (size_t i=0; i<law->states.size(); ++i) {
            const auto& s = law->states[i];
            if (!s.differentiate) continue;
            auto& n = law->graph.node(s.input);
            BehaviorRate rate{d.physics_start+int(i),nullptr,1};
            if (n.op == IrOp::Sub && law->graph.node(n.a).op == IrOp::Var &&
                law->graph.node(n.b).op == IrOp::Var) {
                int p = data.resolved_pins[law->graph.node(n.a).index];
                int q = data.resolved_pins[law->graph.node(n.b).index];
                for (const auto& drive : original.devices) {
                    if (drive.kind != Kind::V || (drive.source.wave != Wave::Sin &&
                        drive.source.wave != Wave::PWL && drive.source.wave != Wave::Pulse)) continue;
                    if (drive.pin[0] == p && drive.pin[1] == q) rate.sign = 1;
                    else if (drive.pin[0] == q && drive.pin[1] == p) rate.sign = -1;
                    else continue;
                    rate.source = &drive.source;
                    break;
                }
                if (!rate.source) {
                    if (mode == Mode::Replay) continue;
                    for (const auto& cap : original.devices) {
                        if (!voltage_cap(cap)) continue;
                        bool reverse = cap.pin[0] == q && cap.pin[1] == p;
                        if (!reverse && (cap.pin[0] != p || cap.pin[1] != q)) continue;
                        if (!model) model = std::make_shared<PhysicsModel>(*data.model);
                        storage_rate(*model,added,cap,i,reverse);
                        break;
                    }
                    continue;
                }
            } else if (n.op == IrOp::Var && n.index < law->first_state && mode != Mode::Replay) {
                bool reverse = false;
                if (auto coil = series_coil(original,data.resolved_pins[n.index],reverse)) {
                    if (!model) model = std::make_shared<PhysicsModel>(*data.model);
                    storage_rate(*model,added,*coil,i,reverse);
                }
                continue;
            } else if (n.op != IrOp::Time) continue;
            if (mode == Mode::Multistep) continue;
            if (!model) model = std::make_shared<PhysicsModel>(*data.model);
            model->build.target<BehaviorLaw>()->states[i].prescribed = true;
            model->id += " rate" + std::to_string(i);
            rates.push_back(rate);
        }
        if (!model) continue;
        if (!copy) copy = std::make_unique<Circuit>(original);
        auto& binding = copy->devices[k].physics;
        binding = std::make_shared<PhysicsDeviceData>(*binding);
        binding->params.insert(binding->params.end(),added.begin(),added.end());
        binding->behavior = model;
        binding->model = model.get();
    }
    return rates;
}

// Moving a threshold by one timestamp can perturb the value of an
// analog arm, but it cannot perturb a constant level. Follow only the
// value paths of selects. The nonfinite fallback in Expression::checked
// cannot be selected on a valid trajectory.
bool BehaviorLaw::piecewise_constant() const {
    vector<bool> varies(graph.size());
    auto moving = [&](int i) { return i >= 0 && varies[i]; };
    for (int i=0; i<=root; ++i) {
        const auto& n = graph.node(i);
        if (n.stage < Stage::Time) continue;
        switch (n.op) {
        case IrOp::Var: case IrOp::Time: varies[i] = true; break;
        case IrOp::CmpLt: case IrOp::CmpLe: case IrOp::CmpGt: case IrOp::CmpGe:
        case IrOp::Floor: break;
        case IrOp::Select: {
            const auto& test = graph.node(n.a);
            double bound;
            bool check = test.op == IrOp::CmpLt && graph.is_const(test.b,&bound) && bound == infinity;
            varies[i] = moving(n.b) || (!check && moving(n.c));
            break;
        }
        default: varies[i] = moving(n.a) || moving(n.b) || moving(n.c); break;
        }
    }
    return !varies[root];
}

// The guard and compiled stamp use the same parsed graph and parameter
// slots. Only the selected side of each comparison is fixed during a
// trial. Its arguments still follow the solved electrical trajectory.
static void evaluate_law(const PhysicsGraph& graph, const PhysicsDeviceData& data,
                         const Vec& x, const Vec* dx, double t, Vec& v) {
    v.resize(graph.size());
    auto read = [&](int j) { return j < 0 ? 0. : v[j]; };
    int i = 0;
    for (const auto& n : graph.nodes()) {
        switch (n.op) {
        case IrOp::Const: v[i] = n.value; break;
        case IrOp::Param: v[i] = data.params[n.index]; break;
        case IrOp::Time: v[i] = t; break;
        case IrOp::Var: {
            int j = data.resolved_pins[n.index];
            v[i] = get(x,j) + (dx ? get(*dx,j) : 0.);
            break;
        }
        default: v[i] = eval_scalar_op(n.op,read(n.a),read(n.b),read(n.c)); break;
        }
        ++i;
    }
}

BehaviorSlope::BehaviorSlope(const Device& d) {
    const auto& law = *d.physics->model->build.target<BehaviorLaw>();
    graph = law.graph;
    // Differentiate each V(p,n) once on the primal graph. Forward
    // Select discards invalid derivatives of the inactive IF arm.
    // Import only the resulting column to avoid mixed derivatives.
    clock = d.physics->reads_time ? graph.diff_forward_time()[law.root] : graph.constant(0.).id();
    PhysicsGraph::Specialization spec;
    spec.hoist_recip = false;
    for (int i=2; i<law.branch; i+=2) {
        auto primal = law.graph;
        auto column = primal.diff_forward_var(i)[law.root];
        auto gain = primal.specialize_into(graph,spec,{column})[0];
        partial.push_back(gain);
        partial.push_back((-Expr(&graph,gain)).id());
    }
}

void BehaviorSlope::evaluate(const Device& d, const Vec& x, double t) {
    evaluate_law(graph,*d.physics,x,nullptr,t,value);
}

double BehaviorLaw::sample(const PhysicsDeviceData& data, const Vec& x, const Vec* dx,
                         double t, Vec& v, Vec& distances) const {
    evaluate_law(graph,data,x,dx,t,v);
    distances.clear();
    for (const auto& g : boundaries) distances.push_back(v[g.positive] - v[g.negative]);
    return v[root];
}

static const BehaviorLaw* guards(const Device& d) {
    if (!d.physics || !d.physics->guarded) return nullptr;
    return d.physics->model->build.target<BehaviorLaw>();
}

bool BehaviorEvents::latched(const Circuit& c) {
    for (const auto& d : c.devices)
        if (auto law = guards(d))
            for (const auto& g : law->boundaries) if (g.slot >= 0) return true;
    return false;
}

void BehaviorEvents::start(const Circuit& c, const Vec& x) {
    for (const auto& d : c.devices) if (auto law = guards(d)) {
        auto& data = *d.physics;
        auto& m = monitors.emplace_back(Monitor{&data,law,{},{},{}});
        law->sample(data,x,nullptr,0,scratch,m.start);
        for (size_t j=0; j<m.start.size(); ++j) {
            const auto& g = law->boundaries[j];
            if (g.slot < 0) continue;
            if (g.surface == BehaviorLaw::Surface::Bin) {
                data.params[g.slot] = 1.;
                data.params[g.state()] = std::isfinite(m.start[j]) ? std::floor(m.start[j]) : 0.;
                continue;
            }
            data.params[g.slot] = m.start[j] > 0 || (g.inclusive && m.start[j] == 0) ? 1. : -1.;
        }
    }
}

// Look for the first positive excursion, including an interior maximum
// of the quadratic through the incoming, SDIRK stage and endpoint values.
// A candidate costs a new nonlinear solve. Never interpolate the state
// across a jump, or change a predicate from a speculative endpoint.
static double probe(double a, double b, double z, double t, double end, bool discrete) {
    constexpr double g = sdirk::gamma;
    if (!std::isfinite(a) || !std::isfinite(b) || !std::isfinite(z)) return end;
    if (discrete && (a > 0 || (a == 0 && (b > 0 || (b == 0 && z > 0))))) return t;
    if (a == 0 && b >= 0 && z >= 0) return end;
    double scale = std::max({std::abs(a),std::abs(b),std::abs(z)});
    if (!scale) return end;
    a /= scale;
    b /= scale;
    z /= scale;
    const double bend = (b - std::lerp(a,z,g))/(g*(1-g));
    const double slope = z-a+bend;
    double u;
    if (b <= 0 && z <= 0) {
        if (bend <= std::abs(z-a)) return end;
        const double peak = .5*slope/bend;
        if (a+bend*peak*peak < -g*(1-g)*bend) return end;
        u = peak > g ? .5*peak : peak;
    } else {
        u = b > 0 ? g*(-a/(b-a)) : std::lerp(g,1.,-b/(z-b));
        const double disc = slope*slope + 4*bend*a;
        if (disc > 0) {
            const double root = slope >= 0 ? -2*a/(slope+std::sqrt(disc)) :
                                              (slope-std::sqrt(disc))/(2*bend);
            if (root > 0 && root < 1) u = root;
        }
    }
    // The quadratic through a long interval can badly overestimate
    // the slope near a flat endpoint. A root very close to that end
    // then shrinks the interval by only a few ULPs on every retry.
    // Re-solve a shorter prefix to condition the next interpolation.
    // On the other side, a near-zero estimate from a curved guard
    // keeps accepting tiny intervals and retrying the original span.
    // Reprobe inside the bracket before trusting such an estimate.
    if (discrete && b > 0 && u < .1 && std::abs(bend) > .1*std::abs(z-a))
        u = .1;
    if (discrete && z > 0 && b <= 0 && u > .9 && std::abs(bend) > .1*std::abs(z-a))
        u = .75;
    double estimate = std::lerp(t,end,std::clamp(u,0.,1.));
    if (discrete) return std::nextafter(estimate,end);
    // For a continuous knot stop on the approaching side. Even a
    // one-tick overshoot amplifies the stage defect of a high-gain
    // clamp. Once the root is between adjacent timestamps, let the
    // full error tests check the departure from the nearer left point.
    double left = std::nextafter(estimate,t);
    return left > t ? left : end;
}

// Return the earliest exit from this smooth region. In particular,
// never jump to the endpoint bin of a speculative step. For a genuine
// discontinuity in the input at the accepted start, several boundaries
// can coincide. Resolve them in one projection at the same timestamp.
static double crossing(const BehaviorLaw::Boundary& g, const Vec& params,
                       double a, double b, double z, double t, double end,
                       double* next = nullptr) {
    if (g.surface == BehaviorLaw::Surface::Phase) {
        // Partition at quarter turns, including extrema for narrow
        // pulses. A root can round one timestamp to the left, so also
        // probe the next quarter in case the first is already behind us.
        constexpr double scale = 2/std::numbers::pi;
        a *= scale;
        b *= scale;
        z *= scale;
        double target = end;
        for (double sign : {-1.,1.}) {
            double k = std::floor(sign*a)+1;
            for (int i=0; i<2; ++i, ++k)
                target = std::min(target,probe(sign*a-k,sign*b-k,sign*z-k,t,end,false));
        }
        return target;
    }
    if (g.surface == BehaviorLaw::Surface::Bin) {
        double k = params[g.state()];
        if (a == b && b == z && a == k) return end;
        if (k+1 == k || k-1 == k)
            throw Error("E_SWITCH","Behavioral floor/ceil input exceeds unit resolution. Rescale the control.");
        double low = probe(k-a,k-b,k-z,t,end,true);
        double high = a == b && b == z && a == k+1 ? t :
                      probe(a-(k+1),b-(k+1),z-(k+1),t,end,true);
        if (next) *next = a < k || a > k+1 ? std::floor(a) : k + (low < high ? -1. : 1.);
        return std::min(low,high);
    }
    const double sign = g.slot >= 0 ? -params[g.slot] :
                        (a > 0 || (a == 0 && b > 0) ? -1. : 1.);
    if (next) *next = sign;
    // A control can arrive at a threshold and stay there. Select
    // the equality value for that interval, preserving the left limit
    // at the edge itself.
    if (g.slot >= 0 && a == 0 && b == 0 && z == 0 && g.inclusive != (sign < 0)) return t;
    return probe(sign*a,sign*b,sign*z,t,end,g.slot >= 0);
}

double BehaviorEvents::boundary(const Vec& x, const Vec& first, const Vec& last,
                                bool absolute, double t, double end, bool accepted) {
    double target = end;
    for (auto& m : monitors) {
        const double mid = t + sdirk::gamma*(end-t);
        m.law->sample(*m.data,x,nullptr,t,scratch,m.start);
        m.law->sample(*m.data,absolute ? first : x,absolute ? nullptr : &first,mid,scratch,m.mid);
        m.law->sample(*m.data,absolute ? last : x,absolute ? nullptr : &last,end,scratch,m.end);
        for (size_t j=0; j<m.start.size(); ++j) {
            const auto& g = m.law->boundaries[j];
            if (g.slot >= 0 && !accepted) continue;
            target = std::min(target,crossing(g,m.data->params,m.start[j],m.mid[j],m.end[j],t,end));
        }
    }
    return target;
}

bool BehaviorEvents::depart() {
    bool changed = false;
    for (auto& m : monitors) for (size_t j=0; j<m.start.size(); ++j) {
        const auto& g = m.law->boundaries[j];
        if (g.slot < 0) continue;
        double next = 0.;
        if (crossing(g,m.data->params,m.start[j],m.mid[j],m.end[j],0,1,&next) == 0) {
            m.data->params[g.state()] = next;
            changed = true;
        }
    }
    return changed;
}

} // namespace mirch
