#include "constitutive.hpp"
#include "storage.hpp"

#include <cmath>
#include <numeric>

namespace mirch {
namespace {

// A fixed charge or flux offset has identically zero time derivative.
// Remove additive offsets before floating-point evaluation can erase the
// entire moving part. Propagate this equivalence through linear operations
// only. A constant inside (x + k)^2, for instance, must remain in place.
ExprId remove_offset(PhysicsGraph& graph, ExprId root) {
    std::vector<ExprId> moving(root+1);
    auto fixed = [&](ExprId i) { return graph.node(i).stage < Stage::Time; };
    auto zero = graph.constant(0.).id();
    for (ExprId i = 0; i <= root; ++i) {
        auto n = graph.node(i); // emitting new operations can reallocate
        if (fixed(i)) moving[i] = zero;
        else if (n.op == IrOp::Neg)
            moving[i] = graph.unary(n.op,moving[n.a]).id();
        else if (n.op == IrOp::Add || n.op == IrOp::Sub)
            moving[i] = graph.binary(n.op,moving[n.a],moving[n.b]).id();
        else if ((n.op == IrOp::Mul || n.op == IrOp::Div) && fixed(n.b))
            moving[i] = graph.binary(n.op,moving[n.a],n.b).id();
        else if (n.op == IrOp::Mul && fixed(n.a))
            moving[i] = graph.binary(n.op,n.a,moving[n.b]).id();
        else moving[i] = i;
    }
    return moving[root];
}

struct Law {
    PhysicsGraph graph;
    ExprId value, slope, absolute;
    bool flux;

    void operator()(PhysicsBuilder& b) const {
        auto& dst = *b.var(0).graph();
        PhysicsGraph::Specialization spec;
        spec.hoist_recip = false;
        auto ids = graph.specialize_into(dst,spec,{value,slope,absolute});
        Expr q(&dst,ids[0]), c(&dst,ids[1]);
        auto bad = std::numeric_limits<double>::quiet_NaN();
        // Removing an offset must never hide a domain error in it.
        if (absolute != value)
            q = ir_select(ir_abs(Expr(&dst,ids[2])) < std::numeric_limits<double>::infinity(), q, bad);
        // Negative or unresolved differential storage invalidates the
        // one-to-one IC and breakpoint projections. Reject a trial that
        // enters that domain even when a device is never probed.
        q = ir_select(c > 0., q, bad);
        if (flux) {
            b.add_branch_F(0,1,b.var(2));
            b.add_F(2,b.var(0)-b.var(1));
            b.add_Q(2,-q);
        } else b.add_branch_Q(0,1,q);
    }
};

// Evaluate exactly the same graph at an independent voltage or current.
// This path is used outside Newton, for endpoint slopes and observations.
struct Sample {
    double stored, slope, absolute;
};

struct Evaluator {
    const Device& device;
    const Law& law;
    Vec scratch;
    explicit Evaluator(const Device& d)
        : device(d), law(*d.physics->model->build.target<Law>()), scratch(law.graph.size()) {}

    Sample operator()(double x) {
        auto arg = [&](int id) { return id < 0 ? 0. : scratch[id]; };
        int i = 0;
        for (const auto& n : law.graph.nodes()) {
            switch (n.op) {
            case IrOp::Const: scratch[i] = n.value; break;
            case IrOp::Var: scratch[i] = n.index == 1 ? 0. : x; break;
            case IrOp::Param: scratch[i] = device.physics->params.at(n.index); break;
            default: scratch[i] = eval_scalar_op(n.op,arg(n.a),arg(n.b),arg(n.c)); break;
            }
            ++i;
        }
        Sample s{scratch[law.value],scratch[law.slope],scratch[law.absolute]};
        if (!(s.slope > 0.) || !std::isfinite(s.slope) ||
            !std::isfinite(s.stored) || !std::isfinite(s.absolute))
            throw Error("E_STORAGE",device.name + " needs finite Q or Flux with positive finite slope.");
        return s;
    }
};

// Energy is the integral of x dQ or x dΦ. Refine the work and verify
// the independent integrated derivative against the endpoint change.
struct Integral {
    long double charge, work;
    Integral operator+(Integral b) const { return {charge+b.charge, work+b.work}; }
};

Integral panel(Evaluator& eval, double a, double b, int depth) {
    auto left = eval(a), right = eval(b);
    auto half = std::midpoint(a,b);
    auto mid = eval(half);
    auto simpson = [](long double a, long double b, double l, double m, double r) {
        long double h = (b-a)/6;
        return Integral{h*(l+4.L*m+r), h*(a*l+2*(a+b)*m+b*r)};
    };
    auto coarse = simpson(a,b,left.slope,mid.slope,right.slope);
    auto fine = simpson(a,half,left.slope,eval(std::midpoint(a,half)).slope,mid.slope)
              + simpson(half,b,mid.slope,eval(std::midpoint(half,b)).slope,right.slope);
    auto charge = std::abs(fine.charge);
    auto noise = 64*std::numeric_limits<double>::epsilon()*(std::abs(left.stored)+std::abs(right.stored));
    auto scale = std::max(std::abs(a),std::abs(b));
    if (std::abs(fine.charge - (right.stored-left.stored)) <= 1e-9L*charge + noise &&
        std::abs(fine.work - coarse.work) <= 1e-8L*charge*scale) return fine;
    if (depth == 0 || half == a || half == b)
        throw Error("E_STORAGE",eval.device.name + " failed to resolve stored energy.");
    return panel(eval,a,half,depth-1) + panel(eval,half,b,depth-1);
}

} // namespace

void bind_constitutive_law(PhysicsModel& model, PhysicsGraph graph, ExprId root, bool flux) {
    auto value = remove_offset(graph,root);
    auto slope = graph.diff_forward_var(flux ? 2 : 0)[root];
    if (flux) model.ports.push_back({"branch",false,true});
    model.build = Law{std::move(graph), value, slope, root, flux};
}

std::pair<double,double> constitutive_bias(const Device& d, double x) {
    auto s = Evaluator{d}(x);
    return {s.absolute,s.slope};
}

double constitutive_slope(const Device& d, double x) {
    return Evaluator{d}(x).slope;
}

double constitutive_change(const Device& d, double a, double b, double dx) {
    Evaluator eval(d);
    auto left = eval(a), right = eval(b);
    double delta = right.stored-left.stored;
    if (std::abs(delta) > 1e-6*(std::abs(left.stored)+std::abs(right.stored))) return delta;
    // A solved increment can survive even when a+dx rounds back to a.
    if (a == b) return left.slope*dx;
    return panel(eval,a,b,16).charge*(dx/(b-a));
}

long double constitutive_work(const Device& d, double a, double b) {
    Evaluator eval(d);
    return panel(eval,a,b,16).work;
}

} // namespace mirch
