#include "behavior_events.hpp"
#include "transient_feedback.hpp"

#include <algorithm>
#include <cmath>

namespace mirch {

void BehaviorLaw::operator()(PhysicsBuilder& b) const {
    auto& dst = *b.var(0).graph();
    PhysicsGraph::Specialization spec;
    spec.hoist_recip = false;
    Expr output(&dst,graph.specialize_into(dst,spec,{root})[0]);
    if (branch < 0) {
        b.add_branch_F(0,1,output);
    } else {
        b.add_branch_F(0,1,b.var(branch));
        b.add_F(branch,b.var(0)-b.var(1)-output);
    }
}

// The guard and compiled stamp use the same parsed graph and parameter
// slots. Only the selected side of each comparison is fixed during a
// trial. Its arguments still follow the solved electrical trajectory.
double BehaviorLaw::sample(const PhysicsDeviceData& data, const Vec& x, const Vec* dx,
                         double t, Vec& v, Vec& distances) const {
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
    double estimate = std::lerp(t,end,std::clamp(u,0.,1.));
    if (discrete) return std::nextafter(estimate,end);
    // For a continuous knot stop on the approaching side. Even a
    // one-tick overshoot amplifies the stage defect of a high-gain
    // clamp. Once the root is between adjacent timestamps, let the
    // full error tests check the departure from the nearer left point.
    double left = std::nextafter(estimate,t);
    return left > t ? left : end;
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
            const int slot = m.law->boundaries[j].slot;
            if (slot >= 0 && !accepted) continue;
            const double a = m.start[j], b = m.mid[j], z = m.end[j];
            const double sign = slot >= 0 ? -m.data->params[slot] :
                                (a > 0 || (a == 0 && b > 0) ? -1. : 1.);
            target = std::min(target,probe(sign*a,sign*b,sign*z,t,end,slot >= 0));
        }
    }
    return target;
}

bool BehaviorEvents::depart() {
    bool changed = false;
    for (auto& m : monitors) for (size_t j=0; j<m.start.size(); ++j) {
        int slot = m.law->boundaries[j].slot;
        if (slot < 0) continue;
        double& side = m.data->params[slot];
        if (probe(-side*m.start[j],-side*m.mid[j],-side*m.end[j],0,1,true) == 0) {
            side = -side;
            changed = true;
        }
    }
    return changed;
}

} // namespace mirch
