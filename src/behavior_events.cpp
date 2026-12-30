#include "behavior_events.hpp"
#include "transient_feedback.hpp"
#include "sine.hpp"
#include "storage.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <numeric>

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
    if (clock) return sign * clock(t,right);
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

// Follow only exact differential copies. A hidden controller state can
// read a copy of a measured voltage while the rest of the law still
// uses the solved voltage. Stop at storage, feedback or a switching law.
static const Device* voltage_drive(const Circuit& c, int& p, int& q, int& sign,
                                   BehaviorRate::Mode mode) {
    vector<const Device*> seen;
    for (;;) {
        bool alias = false;
        for (const auto& d : c.devices) {
            if (d.branch < 0) continue;
            if (d.pin[0]==p && d.pin[1]==q) sign = 1;
            else if (d.pin[0]==q && d.pin[1]==p) sign = -1;
            else continue;
            if (d.kind==Kind::V) {
                // A copied drive can use its underlying voltage increments
                // even when analytic rates are unavailable during replay
                // or switch projection.
                if ((mode==BehaviorRate::Mode::Adjoint || mode==BehaviorRate::Mode::Switched) &&
                    !seen.empty()) return nullptr;
                return &d;
            }
            if (mode==BehaviorRate::Mode::Replay) continue;
            if (d.kind==Kind::E && std::abs(d.value)==1) {
                p = d.pin[2];
                q = d.pin[3];
                if (d.value<0) std::swap(p,q);
            } else {
                if (!d.physics || !d.physics->behavior || d.physics->guarded ||
                    !d.physics->current_inputs.empty()) continue;
                auto law = d.physics->model->build.target<BehaviorLaw>();
                if (!law || law->dynamic_condition) continue;
                if (law->branch==2 || !law->states.empty()) return &d;
                auto& g = law->graph;
                const auto& root = g.node(law->root);
                if (root.op!=IrOp::Sub || g.node(root.a).op!=IrOp::Var ||
                    g.node(root.b).op!=IrOp::Var) continue;
                p = d.physics->resolved_pins[g.node(root.a).index];
                q = d.physics->resolved_pins[g.node(root.b).index];
            }
            if (std::find(seen.begin(),seen.end(),&d)!=seen.end()) return nullptr;
            seen.push_back(&d);
            if (sign<0) std::swap(p,q);
            alias = true;
            break;
        }
        if (!alias) return nullptr;
    }
}

static bool voltage_rate(const Circuit&, int& p, int& q, BehaviorRate&, BehaviorRate::Mode);

// V(x) = V(p,q) is an algebraic identity. Differentiate the two
// underlying voltage increments, before they are rounded to an absolute
// sample of V(x). Preserve the original control for the rest of the law.
// Insert the taps before private states without changing the MNA layout.
static void tap_rate(PhysicsModel& model, size_t index) {
    auto& law = *model.build.target<BehaviorLaw>();
    const int first = law.first_state;
    PhysicsGraph::Specialization spec;
    spec.hoist_recip = false;
    for (int i=0; i<model.num_ports(); ++i)
        spec.var_remap.push_back(i<first ? i : i+2);
    vector<ExprId> ids(law.graph.size());
    std::iota(ids.begin(),ids.end(),0);
    PhysicsGraph dst;
    auto map = law.graph.specialize_into(dst,spec,ids);
    law.root = map[law.root];
    for (auto& s : law.states) {
        s.input = map[s.input];
        s.initial = map[s.initial];
        if (s.scale >= 0) s.scale = map[s.scale];
    }
    for (auto& b : law.boundaries) {
        b.positive = map[b.positive];
        b.negative = map[b.negative];
    }
    law.states[index].input = (dst.var(first)-dst.var(first+1)).id();
    law.graph = std::move(dst);
    law.first_state += 2;
    if (law.branch>=0) law.branch += 2;
    model.id += " tap" + std::to_string(index);
    model.ports.insert(model.ports.begin()+first,
                       {{"tap"+std::to_string(first)},{"tap"+std::to_string(first+1)}});
}

vector<BehaviorRate> BehaviorRate::prepare(const Circuit& original,
                                           std::unique_ptr<Circuit>& copy, Mode mode,
                                           vector<BehaviorRate>* mixed) {
    vector<BehaviorRate> rates;
    for (size_t k = 0; k < original.devices.size(); ++k) {
        const auto& d = original.devices[k];
        if (!d.physics_count || !d.physics || !d.physics->behavior) continue;
        const auto& data = *d.physics;
        auto law = data.model->build.target<BehaviorLaw>();
        if (!law) continue;
        std::shared_ptr<PhysicsModel> model;
        Vec added;
        vector<int> taps;
        for (size_t i=0; i<law->states.size(); ++i) {
            const auto& s = law->states[i];
            if (!s.differentiate) continue;
            auto& n = law->graph.node(s.input);
            BehaviorRate rate{d.physics_start+int(i),nullptr,1,{}};
            if (n.op == IrOp::Sub && law->graph.node(n.a).op == IrOp::Var &&
                law->graph.node(n.b).op == IrOp::Var) {
                int p = data.resolved_pins[law->graph.node(n.a).index];
                int q = data.resolved_pins[law->graph.node(n.b).index];
                const int a=p,b=q;
                if (!voltage_rate(original,p,q,rate,mode)) {
                    if (mode == Mode::Replay) continue;
                    if (a!=p || b!=q) {
                        if (!model) model = std::make_shared<PhysicsModel>(*data.model);
                        tap_rate(*model,i);
                        taps.insert(taps.end(),{p,q});
                    }
                    if (mode==Mode::Adjoint) continue;
                    // ddt(V(cmd,y)) must keep the solved rate of y
                    // in the stage equations. A corner on cmd still
                    // needs an instantaneous solve for the new rate.
                    if (mixed) for (const auto& v : original.devices) {
                        if (v.kind != Kind::V || v.source.wave == Wave::DC) continue;
                        auto [u,w,cp,cn] = v.pin;
                        if (w < 0) std::swap(u,w);
                        if (u < 0 && w >= 0 && (w == p || w == q))
                            mixed->push_back({rate.row,&v.source,1,{}});
                    }
                    if (mode==Mode::Switched) continue;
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
            } else if (n.op == IrOp::Var && n.index < law->first_state && mode == Mode::Direct) {
                bool reverse = false;
                if (auto coil = series_coil(original,data.resolved_pins[n.index],reverse)) {
                    if (!model) model = std::make_shared<PhysicsModel>(*data.model);
                    storage_rate(*model,added,*coil,i,reverse);
                }
                continue;
            } else if (n.op != IrOp::Time) continue;
            if (!model) model = std::make_shared<PhysicsModel>(*data.model);
            model->build.target<BehaviorLaw>()->states[i].prescribed = true;
            model->id += " rate" + std::to_string(i);
            rates.push_back(std::move(rate));
        }
        if (!model) continue;
        if (!copy) copy = std::make_unique<Circuit>(original);
        auto& binding = copy->devices[k].physics;
        binding = std::make_shared<PhysicsDeviceData>(*binding);
        binding->extra_pins.insert(binding->extra_pins.end(),taps.begin(),taps.end());
        binding->resolved_pins.insert(binding->resolved_pins.begin()+law->first_state,taps.begin(),taps.end());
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

// A second meter must read the derivative of the first voltage law,
// including the rates in its private coordinates. Differencing that
// voltage would hold its stationary value at startup, even when the
// first derivative has a different right limit. Propagate drivers
// with known value, slope and curvature on each smooth interval.
using Motion = std::array<double,3>;
using Drive = std::function<Motion(double,bool)>;

static Drive known_motion(const Circuit& c, int p, int q, bool differentiated) {
    int sign;
    auto d = voltage_drive(c,p,q,sign,BehaviorRate::Mode::Direct);
    if (!d) return {};
    if (d->kind==Kind::V) {
        return [d,sign,differentiated](double t, bool right) {
            const auto& s = d->source;
            // Screen the primitive rate before adding a DC offset can
            // hide an impulse. A curvature jump alone is a finite step.
            if (differentiated && right && t>0) {
                bool jump = s.wave==Wave::Sin ? t==sine::delay(s.args) && s.sin_slope(t)!=0 :
                            s.right_slope(t)!=s.right_slope(std::nextafter(t,0.));
                if (jump)
                    throw Error("E_BEHAVIOR",d->name + " changes slope inside a chained ddt. "
                                "Use a smooth source to avoid a derivative impulse.");
            }
            if (s.wave==Wave::Sin && (right ? t>=sine::delay(s.args) : t>sine::delay(s.args))) {
                auto m = sine::motion(s,t);
                if (sign<0) for (auto& v : m) v = -v;
                return m;
            }
            double slope = s.right_slope(right ? t : std::nextafter(t,0.));
            return Motion{sign*s.at(t,d->value),sign*slope,0.};
        };
    }
    auto law = d->physics->model->build.target<BehaviorLaw>();
    if (law->branch!=2) return {};
    auto g = law->graph;
    auto first = g.diff_forward_time()[law->root];
    auto second = g.diff_forward_time()[first];
    return [=,graph=std::move(g),scratch=Vec{}](double t, bool) mutable {
        evaluate_law(graph,*d->physics,{},nullptr,t,scratch);
        return Motion{sign*scratch[law->root],sign*scratch[first],sign*scratch[second]};
    };
}

static bool voltage_rate(const Circuit& c, int& p, int& q, BehaviorRate& rate,
                         BehaviorRate::Mode mode) {
    auto d = voltage_drive(c,p,q,rate.sign,mode);
    if (!d) return false;
    if (d->kind==Kind::V) {
        auto wave = d->source.wave;
        if (wave!=Wave::Sin && wave!=Wave::PWL && wave!=Wave::Pulse) return false;
        rate.source = &d->source;
        return true;
    }
    if (mode!=BehaviorRate::Mode::Direct) return false;
    auto law = d->physics->model->build.target<BehaviorLaw>();
    // An ordinary time-only drive has no inputs and uses just the
    // explicit time partial. An integrator needs the trajectory.
    vector<int> inputs;
    for (const auto& state : law->states) {
        if (!state.differentiate) return false;
        auto& n = law->graph.node(state.input);
        if (n.op==IrOp::Time) inputs.push_back(-1);
        else {
            if (n.op!=IrOp::Sub) return false;
            auto& a = law->graph.node(n.a);
            auto& b = law->graph.node(n.b);
            if (a.op!=IrOp::Var || b.op!=IrOp::Var || b.index!=a.index+1 ||
                b.index>=law->first_state) return false;
            inputs.push_back(a.index);
        }
    }
    vector<Drive> drives;
    auto data = *d->physics;
    for (int i=2; i<law->first_state; i+=2) {
        bool differentiated = std::ranges::find(inputs,i)!=inputs.end();
        auto drive = known_motion(c,data.resolved_pins[i],data.resolved_pins[i+1],differentiated);
        if (!drive) return false;
        drives.push_back(std::move(drive));
    }
    // Evaluate the original partials on local differential pairs (v,0).
    // This also works for overlapping inputs and a floating reference.
    std::iota(data.resolved_pins.begin(),data.resolved_pins.end(),0);
    rate.clock = [d,law,slope=BehaviorSlope(*d),data=std::move(data),inputs=std::move(inputs),
                  drives=std::move(drives),x=Vec(law->branch),dx=Vec(law->branch),
                  ddx=Vec(law->first_state)](double t, bool right) mutable {
        for (int i=2; i<law->first_state; i+=2) {
            auto m = drives[i/2-1](t,right);
            x[i] = m[0];
            dx[i] = m[1];
            ddx[i] = m[2];
        }
        int j = law->first_state;
        for (int i : inputs) {
            x[j] = i<0 ? 1 : dx[i];
            dx[j] = i<0 ? 0 : ddx[i];
            ++j;
        }
        evaluate_law(slope.graph,data,x,nullptr,t,slope.value);
        double v = slope.value[slope.clock];
        for (int i=2; i<law->branch; ++i) v += slope.value[slope.partial[i-2]]*dx[i];
        if (!std::isfinite(v))
            throw Error("E_DEVICE",d->name + " has nonfinite voltage slope.");
        return v;
    };
    return true;
}

bool BehaviorSlope::constrained(const Device& d, const std::function<bool(int,int)>& fixed) {
    const auto& data = *d.physics;
    if (!data.current_inputs.empty()) return false;
    const auto& law = *data.model->build.target<BehaviorLaw>();
    // Each idt state has its own arriving value and rate. A ddt
    // state can jump and supplies no such constraint.
    if (std::ranges::any_of(law.states,[](auto& s) { return s.differentiate; })) return false;
    // Inputs used only by integrands need no voltage slope. Follow
    // the output expression through both arms and all guards, even
    // where its local gain vanishes.
    auto pinned = [&](int i) { return fixed(data.resolved_pins[i],data.resolved_pins[i+1]); };
    if (law.states.empty()) {
        for (int i=2; i<law.first_state; i+=2)
            if (!pinned(i)) return false;
        return true;
    }
    vector<bool> needed(law.root+1);
    needed[law.root] = true;
    for (int i=law.root; i>=0; --i) if (needed[i]) {
        const auto& n = law.graph.node(i);
        if (n.op == IrOp::Var && n.index < law.first_state && !pinned(n.index & ~1)) return false;
        for (int k : {n.a,n.b,n.c}) if (k >= 0) needed[k] = true;
    }
    return true;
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
    for (int i=2; i<law.branch; ++i) {
        auto primal = law.graph;
        auto column = primal.diff_forward_var(i)[law.root];
        auto gain = primal.specialize_into(graph,spec,{column})[0];
        partial.push_back(gain);
        // Voltage controls contribute a pair of opposite partials.
        // Each subsequent integral has one scalar rate coordinate.
        if (i < law.first_state) {
            partial.push_back((-Expr(&graph,gain)).id());
            ++i;
        }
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

bool BehaviorEvents::latched(const Circuit& c, bool knots) {
    for (const auto& d : c.devices)
        if (auto law = guards(d))
            for (const auto& g : law->boundaries)
                if (g.latched(knots)) return true;
    return false;
}

void BehaviorEvents::start(const Circuit& c, const Vec& x, bool knots) {
    project_knots = knots;
    for (const auto& d : c.devices) if (auto law = guards(d)) {
        auto& data = *d.physics;
        auto& m = monitors.emplace_back(Monitor{&data,law,{},{},{}});
        law->sample(data,x,nullptr,0,scratch,m.start);
        for (size_t j=0; j<m.start.size(); ++j) {
            const auto& g = law->boundaries[j];
            if (!g.latched(project_knots)) continue;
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
    Bracket next;
    for (auto& m : monitors) {
        const double mid = t + sdirk::gamma*(end-t);
        m.law->sample(*m.data,x,nullptr,t,scratch,m.start);
        m.law->sample(*m.data,absolute ? first : x,absolute ? nullptr : &first,mid,scratch,m.mid);
        m.law->sample(*m.data,absolute ? last : x,absolute ? nullptr : &last,end,scratch,m.end);
        for (size_t j=0; j<m.start.size(); ++j) {
            auto g = m.law->boundaries[j];
            if (!g.latched(project_knots)) g.slot = -1;
            if (g.slot >= 0 && !accepted) continue;
            double event = crossing(g,m.data->params,m.start[j],m.mid[j],m.end[j],t,end);
            if (event >= target) continue;
            Bracket candidate;
            if (g.slot >= 0 && event > t && g.surface == BehaviorLaw::Surface::Knot) {
                double left = t;
                if (bracket.monitor == &m && bracket.index == j && bracket.begin == t &&
                    bracket.left < end) left = bracket.left;
                if (event <= left) event = std::nextafter(left,end);
                candidate = {&m,j,t,left,event,end};
            }
            if (event < target) {
                target = event;
                next = candidate;
            }
        }
    }
    // A solved voltage can round to the same value over many clock ticks.
    // Committing a clipped trial with no representable motion would
    // restart the same root search forever. Grow inside the proven
    // bracket, always solving from the original state.
    if (auto m = bracket.monitor; m && accepted && target == end &&
        t == bracket.begin && end <= bracket.trial && end < bracket.right) {
        auto j = bracket.index;
        if (m->start[j] == m->mid[j] && m->start[j] == m->end[j]) {
            bracket.left = end;
            bracket.trial = std::min(bracket.right,end+(end-t));
            return bracket.trial;
        }
    }
    bracket = next;
    return target;
}

bool BehaviorEvents::depart(bool& knot) {
    knot = true;
    bool changed = false;
    for (auto& m : monitors) for (size_t j=0; j<m.start.size(); ++j) {
        const auto& g = m.law->boundaries[j];
        if (!g.latched(project_knots)) continue;
        double next = 0.;
        if (crossing(g,m.data->params,m.start[j],m.mid[j],m.end[j],0,1,&next) == 0) {
            knot &= g.surface == BehaviorLaw::Surface::Knot;
            m.data->params[g.state()] = next;
            changed = true;
        }
    }
    return changed;
}

} // namespace mirch
