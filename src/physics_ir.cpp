#include "physics_ir.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <unordered_set>

namespace mirch {
namespace {

constexpr double kBoltzmann = 1.380649e-23;
constexpr double kElemCharge = 1.602176634e-19;
constexpr double kBoltzmannOverQ = kBoltzmann / kElemCharge;

uint64_t norm_bits(double v) {
    if (v == 0.0) v = 0.0; // Canonicalize -0.0 to +0.0
    return std::bit_cast<uint64_t>(v);
}

bool is_commutative(IrOp op) {
    // The derivative at a tie depends on operand order for Min and Max.
    return op == IrOp::Add || op == IrOp::Mul;
}

} // namespace

double eval_scalar_op(IrOp op, double a, double b, double c) {
    switch (op) {
    case IrOp::Neg: return -a;
    case IrOp::Sqrt: return std::sqrt(a);
    case IrOp::Exp: return std::exp(a);
    case IrOp::Expm1: return std::expm1(a);
    case IrOp::Log: return std::log(a);
    case IrOp::Log1p: return std::log1p(a);
    case IrOp::Tanh: return std::tanh(a);
    case IrOp::Sin: return std::sin(a);
    case IrOp::Cos: return std::cos(a);
    case IrOp::Tan: return std::tan(a);
    case IrOp::Asin: return std::asin(a);
    case IrOp::Acos: return std::acos(a);
    case IrOp::Atan: return std::atan(a);
    case IrOp::Sinh: return std::sinh(a);
    case IrOp::Cosh: return std::cosh(a);
    case IrOp::Asinh: return std::asinh(a);
    case IrOp::Acosh: return std::acosh(a);
    case IrOp::Atanh: return std::atanh(a);
    case IrOp::Log10: return std::log10(a);
    case IrOp::Floor: return std::floor(a);
    case IrOp::Softplus: return eval_softplus(a);
    case IrOp::Sigmoid: return eval_sigmoid(a);
    case IrOp::Abs: return std::abs(a);
    case IrOp::Add: return a + b;
    case IrOp::Sub: return a - b;
    case IrOp::Mul: return a * b;
    case IrOp::Div: return a / b;
    case IrOp::Pow: return std::pow(a, b);
    case IrOp::Atan2: return a == 0.0 && b == 0.0 ? std::numeric_limits<double>::quiet_NaN()
                                                    : std::atan2(a, b);
    case IrOp::Hypot: return std::hypot(a, b);
    case IrOp::Min: return a < b ? a : b;
    case IrOp::Max: return a > b ? a : b;
    case IrOp::CmpLt: return a < b ? 1.0 : 0.0;
    case IrOp::CmpLe: return a <= b ? 1.0 : 0.0;
    case IrOp::CmpGt: return a > b ? 1.0 : 0.0;
    case IrOp::CmpGe: return a >= b ? 1.0 : 0.0;
    case IrOp::Select: return (a != 0.0) ? b : c;
    case IrOp::Fma: return std::fma(a, b, c);
    case IrOp::Fnma: return std::fma(-a, b, c);
    case IrOp::Fms: return std::fma(a, b, -c);
    default: return 0.0;
    }
}

namespace {

Stage max_stage(Stage a, Stage b) {
    return static_cast<uint8_t>(a) >= static_cast<uint8_t>(b) ? a : b;
}

Stage max_stage(Stage a, Stage b, Stage c) {
    return max_stage(max_stage(a, b), c);
}

} // namespace

double eval_softplus(double x) {
    if (x > 35.0) return x;
    if (x < -35.0) return std::exp(x);
    return x > 0.0 ? x + std::log1p(std::exp(-x)) : std::log1p(std::exp(x));
}

double eval_sigmoid(double x) {
    if (x >= 0.0) {
        double e = std::exp(-x);
        return 1.0 / (1.0 + e);
    }
    double e = std::exp(x);
    return e / (1.0 + e);
}

// --- Expr operators ---

Expr Expr::operator-() const { return g_->unary(IrOp::Neg, id_); }

Expr operator+(Expr a, Expr b) { return a.graph()->binary(IrOp::Add, a.id(), b.id()); }
Expr operator+(Expr a, double b) { return a + a.graph()->constant(b); }
Expr operator+(double a, Expr b) { return b.graph()->constant(a) + b; }
Expr operator-(Expr a, Expr b) { return a.graph()->binary(IrOp::Sub, a.id(), b.id()); }
Expr operator-(Expr a, double b) { return a - a.graph()->constant(b); }
Expr operator-(double a, Expr b) { return b.graph()->constant(a) - b; }
Expr operator*(Expr a, Expr b) { return a.graph()->binary(IrOp::Mul, a.id(), b.id()); }
Expr operator*(Expr a, double b) { return a * a.graph()->constant(b); }
Expr operator*(double a, Expr b) { return b.graph()->constant(a) * b; }
Expr operator/(Expr a, Expr b) { return a.graph()->binary(IrOp::Div, a.id(), b.id()); }
Expr operator/(Expr a, double b) { return a / a.graph()->constant(b); }
Expr operator/(double a, Expr b) { return b.graph()->constant(a) / b; }

Expr operator<(Expr a, Expr b) { return a.graph()->binary(IrOp::CmpLt, a.id(), b.id()); }
Expr operator<(Expr a, double b) { return a < a.graph()->constant(b); }
Expr operator<(double a, Expr b) { return b.graph()->constant(a) < b; }
Expr operator<=(Expr a, Expr b) { return a.graph()->binary(IrOp::CmpLe, a.id(), b.id()); }
Expr operator<=(Expr a, double b) { return a <= a.graph()->constant(b); }
Expr operator<=(double a, Expr b) { return b.graph()->constant(a) <= b; }
Expr operator>(Expr a, Expr b) { return a.graph()->binary(IrOp::CmpGt, a.id(), b.id()); }
Expr operator>(Expr a, double b) { return a > a.graph()->constant(b); }
Expr operator>(double a, Expr b) { return b.graph()->constant(a) > b; }
Expr operator>=(Expr a, Expr b) { return a.graph()->binary(IrOp::CmpGe, a.id(), b.id()); }
Expr operator>=(Expr a, double b) { return a >= a.graph()->constant(b); }
Expr operator>=(double a, Expr b) { return b.graph()->constant(a) >= b; }

Expr ir_sqrt(Expr a) { return a.graph()->unary(IrOp::Sqrt, a.id()); }
Expr ir_exp(Expr a) { return a.graph()->unary(IrOp::Exp, a.id()); }
Expr ir_expm1(Expr a) { return a.graph()->unary(IrOp::Expm1, a.id()); }
Expr ir_log(Expr a) { return a.graph()->unary(IrOp::Log, a.id()); }
Expr ir_log1p(Expr a) { return a.graph()->unary(IrOp::Log1p, a.id()); }
Expr ir_tanh(Expr a) { return a.graph()->unary(IrOp::Tanh, a.id()); }
Expr ir_softplus(Expr a) { return a.graph()->unary(IrOp::Softplus, a.id()); }
Expr ir_sigmoid(Expr a) { return a.graph()->unary(IrOp::Sigmoid, a.id()); }
Expr ir_abs(Expr a) { return a.graph()->unary(IrOp::Abs, a.id()); }
Expr ir_pow(Expr a, Expr b) { return a.graph()->binary(IrOp::Pow, a.id(), b.id()); }
Expr ir_pow(Expr a, double b) { return a.graph()->binary(IrOp::Pow, a.id(), a.graph()->constant(b).id()); }
Expr ir_min(Expr a, Expr b) { return a.graph()->binary(IrOp::Min, a.id(), b.id()); }
Expr ir_min(Expr a, double b) { return a.graph()->binary(IrOp::Min, a.id(), a.graph()->constant(b).id()); }
Expr ir_max(Expr a, Expr b) { return a.graph()->binary(IrOp::Max, a.id(), b.id()); }
Expr ir_max(Expr a, double b) { return a.graph()->binary(IrOp::Max, a.id(), a.graph()->constant(b).id()); }
Expr ir_select(Expr cond, Expr t_val, Expr f_val) {
    return cond.graph()->ternary(IrOp::Select, cond.id(), t_val.id(), f_val.id());
}
Expr ir_select(Expr cond, Expr t_val, double f_val) {
    return ir_select(cond, t_val, cond.graph()->constant(f_val));
}
Expr ir_select(Expr cond, double t_val, Expr f_val) {
    return ir_select(cond, cond.graph()->constant(t_val), f_val);
}
Expr ir_select(Expr cond, double t_val, double f_val) {
    return ir_select(cond, cond.graph()->constant(t_val), cond.graph()->constant(f_val));
}
Expr ir_clamp(Expr x, Expr lo, Expr hi) { return ir_min(ir_max(x, lo), hi); }
Expr ir_clamp(Expr x, double lo, double hi) { return ir_min(ir_max(x, lo), hi); }

// --- PhysicsGraph ---

size_t PhysicsGraph::NodeKeyHash::operator()(const NodeKey& k) const noexcept {
    uint64_t h = static_cast<uint64_t>(k.op);
    auto mix = [&](uint64_t x) {
        h ^= x + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
    };
    mix(static_cast<uint32_t>(k.a));
    mix(static_cast<uint32_t>(k.b));
    mix(static_cast<uint32_t>(k.c));
    mix(static_cast<uint32_t>(k.index));
    mix(k.val_bits);
    return static_cast<size_t>(h);
}

PhysicsGraph::PhysicsGraph() {
    nodes_.reserve(256);
    cse_.reserve(256);
}

ExprId PhysicsGraph::intern(const IrNode& node) {
    NodeKey key{node.op, node.a, node.b, node.c, node.index,
                node.op == IrOp::Const ? norm_bits(node.value) : 0ULL};
    auto it = cse_.find(key);
    if (it != cse_.end()) return it->second;
    ExprId id = static_cast<ExprId>(nodes_.size());
    nodes_.push_back(node);
    cse_.emplace(key, id);
    return id;
}

bool PhysicsGraph::is_const(ExprId id, double* out) const {
    if (id < 0 || static_cast<size_t>(id) >= nodes_.size()) return false;
    const auto& n = nodes_[id];
    if (n.op != IrOp::Const) return false;
    if (out) *out = n.value;
    return true;
}

bool PhysicsGraph::is_zero(ExprId id) const {
    double v = 0.0;
    return is_const(id, &v) && v == 0.0;
}

bool PhysicsGraph::is_one(ExprId id) const {
    double v = 0.0;
    return is_const(id, &v) && v == 1.0;
}

Expr PhysicsGraph::constant(double v) {
    if (v == 0.0) v = 0.0;
    IrNode n;
    n.op = IrOp::Const;
    n.stage = Stage::Const;
    n.value = v;
    return Expr(this, intern(n));
}

Expr PhysicsGraph::param(int32_t index, Stage stage) {
    IrNode n;
    n.op = IrOp::Param;
    n.stage = stage;
    n.index = index;
    return Expr(this, intern(n));
}

Expr PhysicsGraph::time() {
    IrNode n;
    n.op = IrOp::Time;
    n.stage = Stage::Time;
    return Expr(this, intern(n));
}

Expr PhysicsGraph::var(int32_t index) {
    IrNode n;
    n.op = IrOp::Var;
    n.stage = Stage::Bias;
    n.index = index;
    return Expr(this, intern(n));
}

Expr PhysicsGraph::unary(IrOp op, ExprId a) {
    double ca = 0.0;
    if (is_const(a, &ca)) {
        double r = eval_scalar_op(op, ca, 0.0, 0.0);
        if (std::isfinite(r)) return constant(r);
    }
    if (op == IrOp::Neg) {
        const auto& na = nodes_[a];
        if (na.op == IrOp::Neg) return Expr(this, na.a);
        if (na.op == IrOp::Sub) return binary(IrOp::Sub, na.b, na.a);
    } else if (op == IrOp::Abs) {
        const auto& na = nodes_[a];
        if (na.op == IrOp::Abs) return Expr(this, a);
        if (na.op == IrOp::Neg) return unary(IrOp::Abs, na.a);
    }
    IrNode n;
    n.op = op;
    n.stage = nodes_[a].stage;
    n.a = a;
    return Expr(this, intern(n));
}

Expr PhysicsGraph::binary(IrOp op, ExprId a, ExprId b) {
    if (is_commutative(op) && a > b) std::swap(a, b);
    double ca = 0.0, cb = 0.0;
    const bool ka = is_const(a, &ca);
    const bool kb = is_const(b, &cb);
    if (ka && kb) {
        double r = eval_scalar_op(op, ca, cb, 0.0);
        if (std::isfinite(r)) return constant(r);
    }
    switch (op) {
    case IrOp::Add:
        if (ka && ca == 0.0) return Expr(this, b);
        if (kb && cb == 0.0) return Expr(this, a);
        if (nodes_[a].op == IrOp::Neg && nodes_[a].a == b) return constant(0.0);
        if (nodes_[b].op == IrOp::Neg && nodes_[b].a == a) return constant(0.0);
        break;
    case IrOp::Sub:
        if (kb && cb == 0.0) return Expr(this, a);
        if (ka && ca == 0.0) return unary(IrOp::Neg, b);
        if (a == b) return constant(0.0);
        if (nodes_[b].op == IrOp::Neg) return binary(IrOp::Add, a, nodes_[b].a);
        break;
    case IrOp::Mul:
        if ((ka && ca == 0.0) || (kb && cb == 0.0)) return constant(0.0);
        if (ka && ca == 1.0) return Expr(this, b);
        if (kb && cb == 1.0) return Expr(this, a);
        if (ka && ca == -1.0) return unary(IrOp::Neg, b);
        if (kb && cb == -1.0) return unary(IrOp::Neg, a);
        if (nodes_[a].op == IrOp::Neg && nodes_[b].op == IrOp::Neg)
            return binary(IrOp::Mul, nodes_[a].a, nodes_[b].a);
        break;
    case IrOp::Div:
        if (kb && cb == 1.0) return Expr(this, a);
        if (kb && cb == -1.0) return unary(IrOp::Neg, a);
        if (ka && ca == 0.0 && kb && cb != 0.0) return constant(0.0);
        break;
    case IrOp::Pow:
        if (kb && cb == 0.0) return constant(1.0);
        if (kb && cb == 1.0) return Expr(this, a);
        if (kb && cb == 2.0) return binary(IrOp::Mul, a, a);
        if (kb && cb == 0.5) return unary(IrOp::Sqrt, a);
        break;
    case IrOp::Min:
    case IrOp::Max:
        if (a == b) return Expr(this, a);
        break;
    case IrOp::CmpLt:
    case IrOp::CmpGt:
        if (a == b) return constant(0.0);
        break;
    case IrOp::CmpLe:
    case IrOp::CmpGe:
        if (a == b) return constant(1.0);
        break;
    default:
        break;
    }
    IrNode n;
    n.op = op;
    n.stage = max_stage(nodes_[a].stage, nodes_[b].stage);
    n.a = a;
    n.b = b;
    return Expr(this, intern(n));
}

Expr PhysicsGraph::ternary(IrOp op, ExprId a, ExprId b, ExprId c) {
    if (op == IrOp::Select) {
        double ca = 0.0;
        if (is_const(a, &ca)) return Expr(this, ca != 0.0 ? b : c);
        if (b == c) return Expr(this, b);
    }
    IrNode n;
    n.op = op;
    n.stage = max_stage(nodes_[a].stage, nodes_[b].stage, nodes_[c].stage);
    n.a = a;
    n.b = b;
    n.c = c;
    return Expr(this, intern(n));
}

// --- Exact Symbolic Forward-Mode AD ---

namespace {

// tanh(x) = 2 sigmoid(2x) - 1. Evaluate the slope on the negative
// half-axis so rounding a saturated output to one cannot erase a
// representable derivative, including the incremental inductance.
Expr sigmoid_slope(Expr x) {
    Expr p = ir_sigmoid(-ir_abs(x));
    return p * (1.0 - p);
}

// The same local slopes feed Newton, frequency-domain sensitivities
// and adjoints. Use hypot before dividing to retain scale when a
// squared argument would underflow or overflow.
Expr hypot_expr(Expr x, Expr y) {
    return x.graph()->binary(IrOp::Hypot,x.id(),y.id());
}

Expr math_slope(IrOp op, Expr x, Expr value) {
    auto unary = [&](IrOp f) { return x.graph()->unary(f,x.id()); };
    switch (op) {
    case IrOp::Sin: return unary(IrOp::Cos);
    case IrOp::Cos: return -unary(IrOp::Sin);
    case IrOp::Tan: return 1.0 + value*value;
    case IrOp::Asin: return 1.0 / ir_sqrt((1.0-x)*(1.0+x));
    case IrOp::Acos: return -1.0 / ir_sqrt((1.0-x)*(1.0+x));
    case IrOp::Atan: {
        Expr h = hypot_expr(x,x.graph()->constant(1.0));
        return (1.0/h)/h;
    }
    case IrOp::Sinh: return unary(IrOp::Cosh);
    case IrOp::Cosh: return unary(IrOp::Sinh);
    case IrOp::Asinh: return 1.0 / hypot_expr(x,x.graph()->constant(1.0));
    case IrOp::Acosh: return (1.0/ir_sqrt(x-1.0))/ir_sqrt(x+1.0);
    case IrOp::Atanh: return 1.0 / ((1.0-x)*(1.0+x));
    case IrOp::Log10: return std::numbers::log10e / x;
    default: throw std::logic_error("no unary math slope");
    }
}

// d(0^y)/dy = 0 for y > 0. In particular a second live control
// changing the exponent must not introduce a spurious log(0).
Expr exponent_slope(Expr x, Expr y, Expr value) {
    Expr ordinary = value * ir_log(x);
    return ir_select(x, ordinary, ir_select(y > 0.0, 0.0, ordinary));
}

std::vector<ExprId> diff_forward_impl(PhysicsGraph& g,
                                      const std::function<bool(const IrNode&)>& is_target,
                                      size_t n_orig, int32_t derivative_stride = 0) {
    const ExprId zero = g.constant(0.0).id();
    const ExprId one = g.constant(1.0).id();
    std::vector<ExprId> d(n_orig, zero);

    for (size_t i = 0; i < n_orig; ++i) {
        // Copy node value because adding new derivative nodes may reallocate nodes_.
        const IrNode node = g.node(static_cast<ExprId>(i));
        const ExprId id = static_cast<ExprId>(i);
        if (is_target(node)) {
            d[i] = one;
            continue;
        }
        if (derivative_stride && node.op == IrOp::Var) {
            d[i] = g.var(node.index + derivative_stride).id();
            continue;
        }
        switch (node.op) {
        case IrOp::Const:
        case IrOp::Param:
        case IrOp::Time:
        case IrOp::Var:
        case IrOp::CmpLt:
        case IrOp::CmpLe:
        case IrOp::CmpGt:
        case IrOp::CmpGe:
        case IrOp::Floor:
            d[i] = zero;
            continue;
        default:
            break;
        }

        const ExprId da = node.a >= 0 ? d[node.a] : zero;
        const ExprId db = node.b >= 0 ? d[node.b] : zero;
        const ExprId dc = node.c >= 0 ? d[node.c] : zero;
        if (da == zero && db == zero && dc == zero) {
            d[i] = zero;
            continue;
        }

        auto E = [&](ExprId x) { return Expr(&g, x); };
        switch (node.op) {
        case IrOp::Neg:
            d[i] = (-E(da)).id();
            break;
        case IrOp::Sqrt:
            // d(sqrt(a)) = da / (2 * sqrt(a))
            d[i] = (E(da) / (2.0 * E(id))).id();
            break;
        case IrOp::Exp:
            d[i] = (E(id) * E(da)).id();
            break;
        case IrOp::Expm1:
            // Exact even for a << -1 where expm1(a)+1 loses precision.
            d[i] = (ir_exp(E(node.a)) * E(da)).id();
            break;
        case IrOp::Log:
            d[i] = (E(da) / E(node.a)).id();
            break;
        case IrOp::Log1p:
            d[i] = (E(da) / (1.0 + E(node.a))).id();
            break;
        case IrOp::Sin: case IrOp::Cos: case IrOp::Tan:
        case IrOp::Asin: case IrOp::Acos: case IrOp::Atan:
        case IrOp::Sinh: case IrOp::Cosh: case IrOp::Asinh:
        case IrOp::Acosh: case IrOp::Atanh: case IrOp::Log10:
            d[i] = (math_slope(node.op,E(node.a),E(id)) * E(da)).id();
            break;
        case IrOp::Tanh:
            d[i] = (4.0 * sigmoid_slope(2.0 * E(node.a)) * E(da)).id();
            break;
        case IrOp::Softplus:
            d[i] = (ir_sigmoid(E(node.a)) * E(da)).id();
            break;
        case IrOp::Sigmoid:
            d[i] = (sigmoid_slope(E(node.a)) * E(da)).id();
            break;
        case IrOp::Abs:
            d[i] = ir_select(E(node.a) >= 0.0, E(da), -E(da)).id();
            break;
        case IrOp::Add:
            d[i] = (E(da) + E(db)).id();
            break;
        case IrOp::Sub:
            d[i] = (E(da) - E(db)).id();
            break;
        case IrOp::Mul:
            d[i] = (E(da) * E(node.b) + E(node.a) * E(db)).id();
            break;
        case IrOp::Div:
            if (db == zero) d[i] = (E(da) / E(node.b)).id();
            else if (da == zero) d[i] = (-(E(id) * E(db)) / E(node.b)).id();
            else d[i] = ((E(da) - E(id) * E(db)) / E(node.b)).id();
            break;
        case IrOp::Hypot:
            // The symmetric subgradient at the norm's origin.
            d[i] = ir_select(E(id),E(node.a)/E(id)*E(da) + E(node.b)/E(id)*E(db),0.).id();
            break;
        case IrOp::Atan2: {
            Expr h = hypot_expr(E(node.a),E(node.b));
            d[i] = ((E(node.b)/h*E(da) - E(node.a)/h*E(db))/h).id();
            break;
        }
        case IrOp::Pow: {
            if (db == zero) {
                d[i] = (E(node.b) * ir_pow(E(node.a), E(node.b) - 1.0) * E(da)).id();
            } else {
                Expr slope = exponent_slope(E(node.a),E(node.b),E(id))*E(db);
                if (da != zero)
                    slope = slope + E(node.b)*ir_pow(E(node.a),E(node.b)-1.0)*E(da);
                d[i] = slope.id();
            }
            break;
        }
        case IrOp::Min:
            // Strict '<' makes clamp(x, 0, 1) = min(max(x, 0), 1) right-continuous at upper bound.
            d[i] = ir_select(E(node.a) < E(node.b), E(da), E(db)).id();
            break;
        case IrOp::Max:
            // '>=' makes clamp(x, 0, 1) right-continuous at lower bound.
            d[i] = ir_select(E(node.a) >= E(node.b), E(da), E(db)).id();
            break;
        case IrOp::Select:
            // Forward-mode Select discards dead branch without 0 * NaN hazard.
            d[i] = ir_select(E(node.a), E(db), E(dc)).id();
            break;
        case IrOp::Fma:
            d[i] = (E(da) * E(node.b) + E(node.a) * E(db) + E(dc)).id();
            break;
        case IrOp::Fnma:
            d[i] = (E(dc) - (E(da) * E(node.b) + E(node.a) * E(db))).id();
            break;
        case IrOp::Fms:
            d[i] = (E(da) * E(node.b) + E(node.a) * E(db) - E(dc)).id();
            break;
        default:
            d[i] = zero;
            break;
        }
    }
    return d;
}

} // namespace

std::vector<ExprId> PhysicsGraph::diff_forward_var(int32_t var_index) {
    return diff_forward_impl(*this, [var_index](const IrNode& n) {
        return n.op == IrOp::Var && n.index == var_index;
    }, size());
}

std::vector<ExprId> PhysicsGraph::diff_forward_time(int32_t derivative_stride) {
    return diff_forward_impl(*this, [](const IrNode& n) {
        return n.op == IrOp::Time;
    }, size(), derivative_stride);
}

std::vector<ExprId> PhysicsGraph::diff_forward_param(int32_t param_index) {
    return diff_forward_impl(*this, [param_index](const IrNode& n) {
        return n.op == IrOp::Param && n.index == param_index;
    }, size());
}

// --- Exact Symbolic Reverse-Mode AD (Adjoint / VJP) ---

std::vector<ExprId> PhysicsGraph::diff_reverse(
    const std::vector<std::pair<ExprId, ExprId>>& seeds) {
    const size_t n_orig = nodes_.size();
    const ExprId zero = constant(0.0).id();
    std::vector<ExprId> adj(n_orig, zero);

    auto E = [&](ExprId x) { return Expr(this, x); };
    auto accum = [&](ExprId target, Expr contrib) {
        if (target < 0 || static_cast<size_t>(target) >= n_orig) return;
        if (is_zero(contrib.id())) return;
        if (adj[target] == zero) adj[target] = contrib.id();
        else adj[target] = (E(adj[target]) + contrib).id();
    };
    // Prevent 0 * NaN / 0 * Inf when backpropagating through a domain-restricted
    // op on an unselected branch, without killing the derivative of a_id when
    // a_id happens to be zero at a regular (finite local_deriv) operating point.
    auto guarded_mul = [&](ExprId a_id, Expr local_deriv) -> Expr {
        Expr prod = E(a_id) * local_deriv;
        if (is_const(a_id)) return prod;
        constexpr double inf = std::numeric_limits<double>::infinity();
        return ir_select(ir_abs(local_deriv) < inf, prod,
                         ir_select(ir_abs(E(a_id)) > 0.0, prod, 0.0));
    };

    for (auto [out_id, weight_id] : seeds) {
        if (out_id >= 0 && static_cast<size_t>(out_id) < n_orig && !is_zero(weight_id))
            accum(out_id, E(weight_id));
    }

    for (size_t i = n_orig; i-- > 0;) {
        const ExprId a_out = adj[i];
        if (is_zero(a_out)) continue;
        const IrNode node = nodes_[i];
        const ExprId id = static_cast<ExprId>(i);
        switch (node.op) {
        case IrOp::Const:
        case IrOp::Param:
        case IrOp::Time:
        case IrOp::Var:
        case IrOp::CmpLt:
        case IrOp::CmpLe:
        case IrOp::CmpGt:
        case IrOp::CmpGe:
        case IrOp::Floor:
            break;
        case IrOp::Neg:
            accum(node.a, -E(a_out));
            break;
        case IrOp::Sqrt:
            accum(node.a, guarded_mul(a_out, 0.5 / E(id)));
            break;
        case IrOp::Exp:
            accum(node.a, E(a_out) * E(id));
            break;
        case IrOp::Expm1:
            accum(node.a, E(a_out) * ir_exp(E(node.a)));
            break;
        case IrOp::Log:
            accum(node.a, guarded_mul(a_out, 1.0 / E(node.a)));
            break;
        case IrOp::Log1p:
            accum(node.a, guarded_mul(a_out, 1.0 / (1.0 + E(node.a))));
            break;
        case IrOp::Sin: case IrOp::Cos: case IrOp::Tan:
        case IrOp::Asin: case IrOp::Acos: case IrOp::Atan:
        case IrOp::Sinh: case IrOp::Cosh: case IrOp::Asinh:
        case IrOp::Acosh: case IrOp::Atanh: case IrOp::Log10:
            accum(node.a,guarded_mul(a_out,math_slope(node.op,E(node.a),E(id))));
            break;
        case IrOp::Tanh:
            accum(node.a, E(a_out) * (4.0 * sigmoid_slope(2.0 * E(node.a))));
            break;
        case IrOp::Softplus:
            accum(node.a, E(a_out) * ir_sigmoid(E(node.a)));
            break;
        case IrOp::Sigmoid:
            accum(node.a, E(a_out) * sigmoid_slope(E(node.a)));
            break;
        case IrOp::Abs:
            accum(node.a, ir_select(E(node.a) >= 0.0, E(a_out), -E(a_out)));
            break;
        case IrOp::Add:
            accum(node.a, E(a_out));
            accum(node.b, E(a_out));
            break;
        case IrOp::Sub:
            accum(node.a, E(a_out));
            accum(node.b, -E(a_out));
            break;
        case IrOp::Mul:
            accum(node.a, E(a_out) * E(node.b));
            accum(node.b, E(a_out) * E(node.a));
            break;
        case IrOp::Div:
            accum(node.a, guarded_mul(a_out, 1.0 / E(node.b)));
            accum(node.b, guarded_mul(a_out, -E(id) / E(node.b)));
            break;
        case IrOp::Hypot:
            accum(node.a,guarded_mul(a_out,ir_select(E(id),E(node.a)/E(id),0.)));
            accum(node.b,guarded_mul(a_out,ir_select(E(id),E(node.b)/E(id),0.)));
            break;
        case IrOp::Atan2: {
            Expr h = hypot_expr(E(node.a),E(node.b));
            accum(node.a,guarded_mul(a_out,(E(node.b)/h)/h));
            accum(node.b,guarded_mul(a_out,-(E(node.a)/h)/h));
            break;
        }
        case IrOp::Pow:
            accum(node.a, guarded_mul(a_out, E(node.b) * ir_pow(E(node.a), E(node.b) - 1.0)));
            if (!is_const(node.b))
                accum(node.b, guarded_mul(a_out, exponent_slope(E(node.a),E(node.b),E(id))));
            break;
        case IrOp::Min: {
            Expr cond = E(node.a) < E(node.b);
            accum(node.a, ir_select(cond, E(a_out), 0.0));
            accum(node.b, ir_select(cond, 0.0, E(a_out)));
            break;
        }
        case IrOp::Max: {
            Expr cond = E(node.a) >= E(node.b);
            accum(node.a, ir_select(cond, E(a_out), 0.0));
            accum(node.b, ir_select(cond, 0.0, E(a_out)));
            break;
        }
        case IrOp::Select:
            accum(node.b, ir_select(E(node.a), E(a_out), 0.0));
            accum(node.c, ir_select(E(node.a), 0.0, E(a_out)));
            break;
        case IrOp::Fma:
            accum(node.a, E(a_out) * E(node.b));
            accum(node.b, E(a_out) * E(node.a));
            accum(node.c, E(a_out));
            break;
        case IrOp::Fnma:
            accum(node.a, -E(a_out) * E(node.b));
            accum(node.b, -E(a_out) * E(node.a));
            accum(node.c, E(a_out));
            break;
        case IrOp::Fms:
            accum(node.a, E(a_out) * E(node.b));
            accum(node.b, E(a_out) * E(node.a));
            accum(node.c, -E(a_out));
            break;
        default:
            break;
        }
    }
    return adj;
}

// --- Specialization & DCE ---

std::vector<ExprId> PhysicsGraph::specialize_into(PhysicsGraph& dst,
                                                  const Specialization& spec,
                                                  const std::vector<ExprId>& roots) const {
    const size_t n = nodes_.size();
    std::vector<uint8_t> live(n, 0);
    std::vector<ExprId> stack;
    for (ExprId r : roots) {
        if (r >= 0 && static_cast<size_t>(r) < n && !live[r]) {
            live[r] = 1;
            stack.push_back(r);
        }
    }
    while (!stack.empty()) {
        ExprId cur = stack.back();
        stack.pop_back();
        const auto& nd = nodes_[cur];
        for (ExprId ch : {nd.a, nd.b, nd.c}) {
            if (ch >= 0 && !live[ch]) {
                live[ch] = 1;
                stack.push_back(ch);
            }
        }
    }

    std::vector<ExprId> remap(n, kInvalidExpr);
    for (size_t i = 0; i < n; ++i) {
        if (!live[i]) continue;
        const auto& nd = nodes_[i];
        ExprId ma = nd.a >= 0 ? remap[nd.a] : kInvalidExpr;
        ExprId mb = nd.b >= 0 ? remap[nd.b] : kInvalidExpr;
        ExprId mc = nd.c >= 0 ? remap[nd.c] : kInvalidExpr;
        switch (nd.op) {
        case IrOp::Const:
            remap[i] = dst.constant(nd.value).id();
            break;
        case IrOp::Param:
            if (nd.index >= 0 && static_cast<size_t>(nd.index) < spec.has_param_val.size() &&
                spec.has_param_val[nd.index]) {
                remap[i] = dst.constant(spec.param_val[nd.index]).id();
            } else {
                remap[i] = dst.param(nd.index + spec.param_offset, nd.stage).id();
            }
            break;
        case IrOp::Time:
            remap[i] = dst.time().id();
            break;
        case IrOp::Var:
            if (nd.index >= 0 && static_cast<size_t>(nd.index) < spec.var_is_const.size() &&
                spec.var_is_const[nd.index]) {
                remap[i] = dst.constant(spec.var_const[nd.index]).id();
            } else if (nd.index >= 0 && static_cast<size_t>(nd.index) < spec.var_expr.size() &&
                       spec.var_expr[nd.index] >= 0) {
                remap[i] = spec.var_expr[nd.index];
            } else if (nd.index >= 0 && static_cast<size_t>(nd.index) < spec.var_remap.size()) {
                remap[i] = dst.var(spec.var_remap[nd.index]).id();
            } else {
                remap[i] = dst.var(nd.index).id();
            }
            break;
        case IrOp::Neg:
        case IrOp::Sqrt:
        case IrOp::Exp:
        case IrOp::Expm1:
        case IrOp::Log:
        case IrOp::Log1p:
        case IrOp::Sin: case IrOp::Cos: case IrOp::Tan:
        case IrOp::Asin: case IrOp::Acos: case IrOp::Atan:
        case IrOp::Sinh: case IrOp::Cosh: case IrOp::Asinh:
        case IrOp::Acosh: case IrOp::Atanh: case IrOp::Log10:
        case IrOp::Floor:
        case IrOp::Tanh:
        case IrOp::Softplus:
        case IrOp::Sigmoid:
        case IrOp::Abs:
            remap[i] = dst.unary(nd.op, ma).id();
            break;
        case IrOp::Div: {
            // Hoist division by Stage 1-3 invariant into multiplication by hoisted reciprocal.
            if (spec.hoist_recip &&
                static_cast<uint8_t>(dst.node(ma).stage) > static_cast<uint8_t>(dst.node(mb).stage) &&
                static_cast<uint8_t>(dst.node(mb).stage) <= static_cast<uint8_t>(Stage::Temperature)) {
                Expr inv = dst.binary(IrOp::Div, dst.constant(1.0).id(), mb);
                remap[i] = dst.binary(IrOp::Mul, ma, inv.id()).id();
            } else {
                remap[i] = dst.binary(IrOp::Div, ma, mb).id();
            }
            break;
        }
        case IrOp::Add:
        case IrOp::Sub:
        case IrOp::Mul:
        case IrOp::Pow:
        case IrOp::Atan2:
        case IrOp::Hypot:
        case IrOp::Min:
        case IrOp::Max:
        case IrOp::CmpLt:
        case IrOp::CmpLe:
        case IrOp::CmpGt:
        case IrOp::CmpGe:
            remap[i] = dst.binary(nd.op, ma, mb).id();
            break;
        case IrOp::Select:
        case IrOp::Fma:
        case IrOp::Fnma:
        case IrOp::Fms:
            remap[i] = dst.ternary(nd.op, ma, mb, mc).id();
            break;
        default:
            remap[i] = dst.constant(0.0).id();
            break;
        }
    }

    std::vector<ExprId> out;
    out.reserve(roots.size());
    for (ExprId r : roots)
        out.push_back(r >= 0 ? remap[r] : dst.constant(0.0).id());
    return out;
}

// --- PhysicsBuilder & PhysicsModel ---

PhysicsBuilder::PhysicsBuilder(PhysicsGraph& g, int num_ports,
                               const std::vector<PhysicsParamDesc>& params,
                               int32_t temp_k_param)
    : graph_(g), num_ports_(num_ports), params_(params), temp_k_param_(temp_k_param),
      f_(num_ports, g.constant(0.0).id()), q_(num_ports, g.constant(0.0).id()) {
    for (size_t i = 0; i < params.size(); ++i)
        param_map_[params[i].name] = static_cast<int32_t>(i);
}

Expr PhysicsBuilder::param(const std::string& name) {
    auto it = param_map_.find(name);
    if (it == param_map_.end())
        throw std::runtime_error("PhysicsBuilder: unknown parameter " + name);
    return param(it->second);
}

Expr PhysicsBuilder::param(int32_t idx) {
    return graph_.param(idx, params_[idx].stage);
}

Expr PhysicsBuilder::temp_k() {
    return graph_.param(temp_k_param_, Stage::Temperature);
}

Expr PhysicsBuilder::vt() {
    return temp_k() * kBoltzmannOverQ;
}

void PhysicsBuilder::add_F(int port, Expr val) {
    if (port < 0 || port >= num_ports_) return;
    f_[port] = (Expr(&graph_, f_[port]) + val).id();
}

void PhysicsBuilder::add_Q(int port, Expr val) {
    if (port < 0 || port >= num_ports_) return;
    q_[port] = (Expr(&graph_, q_[port]) + val).id();
}

void PhysicsBuilder::add_branch_F(int p, int n, Expr current) {
    add_F(p, current);
    add_F(n, -current);
}

void PhysicsBuilder::add_branch_Q(int p, int n, Expr charge) {
    add_Q(p, charge);
    add_Q(n, -charge);
}

int PhysicsModel::num_external_ports() const {
    int count = 0;
    for (const auto& p : ports)
        if (!p.is_internal && !p.is_branch) ++count;
    return count;
}

int PhysicsModel::num_internal_nodes() const {
    int count = 0;
    for (const auto& p : ports)
        if (p.is_internal) ++count;
    return count;
}

int PhysicsModel::num_branches() const {
    int count = 0;
    for (const auto& p : ports)
        if (p.is_branch) ++count;
    return count;
}

int PhysicsModel::find_param(const std::string& name) const {
    for (size_t i = 0; i < params.size(); ++i)
        if (params[i].name == name) return static_cast<int>(i);
    return -1;
}

void PhysicsModel::finalize() {
    if (temp_k_param >= 0) return;
    temp_k_param = static_cast<int32_t>(params.size());
    params.push_back({"__temp_k", Stage::Temperature, 300.15, true, false, false});
}

// --- CompiledKernel::eval_setup ---

void CompiledKernel::eval_setup(const std::vector<double>& param_values,
                                std::vector<double>& hoisted_out) const {
    std::vector<double> tmp(setup_ops.size(), 0.0);
    for (size_t i = 0; i < setup_ops.size(); ++i) {
        const auto& op = setup_ops[i];
        switch (op.op) {
        case IrOp::Const:
            tmp[i] = op.value;
            break;
        case IrOp::Param:
            tmp[i] = param_values[op.index];
            break;
        default: {
            double a = op.a >= 0 ? tmp[op.a] : 0.0;
            double b = op.b >= 0 ? tmp[op.b] : 0.0;
            double c = op.c >= 0 ? tmp[op.c] : 0.0;
            tmp[i] = eval_scalar_op(op.op, a, b, c);
            break;
        }
        }
    }
    hoisted_out.resize(num_hoisted);
    for (int k = 0; k < num_hoisted; ++k)
        hoisted_out[k] = tmp[hoisted_src[k]];
}

// --- 4-Stage Specialization + AD + FMA Fusion + Register Allocation Compiler ---

CompiledKernel compile_kernel(const PhysicsModel& model, const KernelCompileSpec& spec) {
    CompiledKernel kernel;
    kernel.model_id = model.id;
    const int n_ports = model.num_ports();
    kernel.num_ports = n_ports;

    // 1. Build primal IR graph once from the declarative law.
    PhysicsGraph primal;
    PhysicsBuilder builder(primal, n_ports, model.params, model.temp_k_param);
    model.build(builder);
    kernel.primal_ir_nodes = primal.size();

    // 2. Build live variable map from topology specialization (Stage 2).
    kernel.port_to_live_var.assign(n_ports, -1);
    std::unordered_map<int, int> rep_to_live;
    for (int p = 0; p < n_ports; ++p) {
        int cls = p < static_cast<int>(spec.port_class.size()) ? spec.port_class[p] : p;
        if (cls < 0) continue; // -1 grounded, -2 folded DC rail
        auto [it, inserted] = rep_to_live.emplace(cls, static_cast<int>(kernel.live_var_to_port.size()));
        if (inserted) kernel.live_var_to_port.push_back(cls);
        kernel.port_to_live_var[p] = it->second;
    }
    kernel.num_live_vars = static_cast<int>(kernel.live_var_to_port.size());

    // Specialize primal graph with Stage 1 (fixed dead features) and Stage 2 (pin topology & rails).
    PhysicsGraph::Specialization pspec;
    pspec.has_param_val = spec.fix_param;
    pspec.param_val = spec.fix_param_val;
    pspec.var_is_const.assign(n_ports, 0);
    pspec.var_remap.assign(n_ports, 0);
    pspec.var_const.assign(n_ports, 0.0);
    for (int p = 0; p < n_ports; ++p) {
        int cls = p < static_cast<int>(spec.port_class.size()) ? spec.port_class[p] : p;
        if (cls == -1) {
            pspec.var_is_const[p] = 1;
            pspec.var_const[p] = 0.0;
        } else if (cls == -2) {
            pspec.var_is_const[p] = 1;
            pspec.var_const[p] = p < static_cast<int>(spec.rail_val.size()) ? spec.rail_val[p] : 0.0;
        } else {
            pspec.var_remap[p] = kernel.port_to_live_var[p];
        }
    }
    pspec.hoist_recip = false; // Defer reciprocal hoisting until after AD!

    std::vector<ExprId> primal_roots;
    primal_roots.reserve(2 * n_ports);
    for (int p = 0; p < n_ports; ++p) {
        bool row_active = p >= static_cast<int>(spec.need_row.size()) || spec.need_row[p];
        primal_roots.push_back(row_active ? builder.F()[p] : primal.constant(0.0).id());
    }
    for (int p = 0; p < n_ports; ++p) {
        bool row_active = spec.need_q && (p >= static_cast<int>(spec.need_row.size()) || spec.need_row[p]);
        primal_roots.push_back(row_active ? builder.Q()[p] : primal.constant(0.0).id());
    }

    PhysicsGraph diff_graph;
    auto spec_roots = primal.specialize_into(diff_graph, pspec, primal_roots);
    std::vector<ExprId> f_roots(spec_roots.begin(), spec_roots.begin() + n_ports);
    std::vector<ExprId> q_roots(spec_roots.begin() + n_ports, spec_roots.end());

    // 3. Exact Symbolic Forward-Mode AD for dF/dx, dQ/dx, dQ/dt.
    struct NamedRoot {
        enum Kind : uint8_t { F, Q, DF, DQ, DQ_DT } kind;
        int16_t row;
        int16_t col;
        ExprId id;
    };
    std::vector<NamedRoot> outputs;
    for (int r = 0; r < n_ports; ++r) {
        if (!diff_graph.is_zero(f_roots[r]))
            outputs.push_back({NamedRoot::F, static_cast<int16_t>(r), -1, f_roots[r]});
    }
    if (spec.need_q) {
        for (int r = 0; r < n_ports; ++r) {
            if (!diff_graph.is_zero(q_roots[r])) {
                outputs.push_back({NamedRoot::Q, static_cast<int16_t>(r), -1, q_roots[r]});
                kernel.has_charge = true;
            }
        }
    }

    // A comparator between two constants has zero slope on both
    // sides, yet crossing its threshold changes F. Re-evaluate it even
    // when the entire Jacobian is constant.
    for (const auto& node : diff_graph.nodes())
        if (node.stage == Stage::Bias && (node.op == IrOp::CmpLt || node.op == IrOp::CmpLe ||
            node.op == IrOp::CmpGt || node.op == IrOp::CmpGe || node.op == IrOp::Floor ||
            (node.op == IrOp::Select && diff_graph.node(node.a).stage == Stage::Bias)))
            kernel.is_linear = false;

    const size_t primal_size = diff_graph.size();
    if (spec.need_derivatives) {
        // All columns differentiate the same primal graph. Including
        // earlier columns would generate unused mixed derivatives of
        // ever higher order as a law acquires more control terminals.
        for (int lv = 0; lv < kernel.num_live_vars; ++lv) {
            const int col_port = kernel.live_var_to_port[lv];
            auto d = diff_forward_impl(diff_graph, [lv](const IrNode& node) {
                return node.op == IrOp::Var && node.index == lv;
            }, primal_size);
            for (int r = 0; r < n_ports; ++r) {
                ExprId df = d[f_roots[r]];
                if (!diff_graph.is_zero(df)) {
                    outputs.push_back({NamedRoot::DF, static_cast<int16_t>(r),
                                       static_cast<int16_t>(col_port), df});
                    if (static_cast<uint8_t>(diff_graph.node(df).stage) >= static_cast<uint8_t>(Stage::Time))
                        kernel.is_linear = false;
                }
                if (spec.need_q) {
                    ExprId dq = d[q_roots[r]];
                    if (!diff_graph.is_zero(dq)) {
                        outputs.push_back({NamedRoot::DQ, static_cast<int16_t>(r),
                                           static_cast<int16_t>(col_port), dq});
                        if (static_cast<uint8_t>(diff_graph.node(dq).stage) >= static_cast<uint8_t>(Stage::Time)) {
                            kernel.has_nonlinear_charge = true;
                            kernel.is_linear = false;
                        }
                    }
                }
            }
        }
    }

    if (spec.need_q) {
        auto dt = diff_forward_impl(diff_graph, [](const IrNode& node) {
            return node.op == IrOp::Time;
        }, primal_size);
        for (int r = 0; r < n_ports; ++r) {
            ExprId dqdt = dt[q_roots[r]];
            if (!diff_graph.is_zero(dqdt)) {
                outputs.push_back({NamedRoot::DQ_DT, static_cast<int16_t>(r), -1, dqdt});
                kernel.has_time_varying_charge = true;
                kernel.has_nonlinear_charge = true;
                kernel.is_linear = false;
            }
        }
    }

    // Check static gate current path for 4-terminal devices (row 1 depending on col 0 or 2).
    for (const auto& o : outputs) {
        if (o.kind == NamedRoot::DF && o.row == 1 && (o.col == 0 || o.col == 2))
            kernel.has_static_gate_path = true;
    }

    // 4. Final DCE + CSE + Stage 1-3 reciprocal hoisting across primal + all derivatives.
    std::vector<ExprId> all_root_ids;
    all_root_ids.reserve(outputs.size());
    for (const auto& o : outputs) all_root_ids.push_back(o.id);

    PhysicsGraph final_graph;
    PhysicsGraph::Specialization final_spec;
    final_spec.hoist_recip = true;
    auto final_roots = diff_graph.specialize_into(final_graph, final_spec, all_root_ids);
    kernel.specialized_ir_nodes = final_graph.size();

    // 5. Partition into Stage 1-3 setup_ops vs Stage 4 bias_ops.
    const size_t fn = final_graph.size();
    std::vector<uint8_t> is_dynamic(fn, 0);
    for (size_t i = 0; i < fn; ++i) {
        if (static_cast<uint8_t>(final_graph.node(static_cast<ExprId>(i)).stage) >=
            static_cast<uint8_t>(Stage::Time)) {
            is_dynamic[i] = 1;
            if (final_graph.node(static_cast<ExprId>(i)).op == IrOp::Time)
                kernel.uses_time = true;
        }
    }

    // Map Stage 1-3 nodes into setup_ops.
    std::vector<int32_t> setup_idx(fn, -1);
    for (size_t i = 0; i < fn; ++i) {
        if (is_dynamic[i]) continue;
        const auto& nd = final_graph.node(static_cast<ExprId>(i));
        SetupInstr s;
        s.op = nd.op;
        s.stage = nd.stage;
        s.a = nd.a >= 0 ? setup_idx[nd.a] : -1;
        s.b = nd.b >= 0 ? setup_idx[nd.b] : -1;
        s.c = nd.c >= 0 ? setup_idx[nd.c] : -1;
        s.index = nd.index;
        s.value = nd.value;
        setup_idx[i] = static_cast<int32_t>(kernel.setup_ops.size());
        kernel.setup_ops.push_back(s);
    }

    // Identify which setup nodes are hoisted inputs to Stage 4 or hoisted outputs.
    std::vector<int32_t> hoisted_slot(fn, -1);
    auto get_hoisted = [&](ExprId id) -> int32_t {
        if (hoisted_slot[id] >= 0) return hoisted_slot[id];
        int32_t slot = kernel.num_hoisted++;
        hoisted_slot[id] = slot;
        kernel.hoisted_src.push_back(setup_idx[id]);
        kernel.hoisted_stage.push_back(final_graph.node(id).stage);
        return slot;
    };

    // Mark root dynamic outputs and count dynamic uses for FMA fusion.
    std::vector<uint32_t> dyn_uses(fn, 0);
    std::vector<uint8_t> is_root_node(fn, 0);
    for (ExprId r : final_roots) {
        is_root_node[r] = 1;
        if (is_dynamic[r]) ++dyn_uses[r];
    }
    for (size_t i = 0; i < fn; ++i) {
        if (!is_dynamic[i]) continue;
        const auto& nd = final_graph.node(static_cast<ExprId>(i));
        for (ExprId ch : {nd.a, nd.b, nd.c}) {
            if (ch >= 0 && is_dynamic[ch]) ++dyn_uses[ch];
        }
    }

    // FMA fusion pass: detect Add/Sub consuming a single-use dynamic Mul.
    struct FusedInfo {
        bool absorbed = false;
        IrOp op = IrOp::Const;
        ExprId a = kInvalidExpr, b = kInvalidExpr, c = kInvalidExpr;
    };
    std::vector<FusedInfo> fused(fn);
    for (size_t i = 0; i < fn; ++i) {
        if (!is_dynamic[i]) continue;
        const auto& nd = final_graph.node(static_cast<ExprId>(i));
        fused[i].op = nd.op;
        fused[i].a = nd.a;
        fused[i].b = nd.b;
        fused[i].c = nd.c;
        auto can_absorb_mul = [&](ExprId m) {
            return m >= 0 && is_dynamic[m] && !is_root_node[m] &&
                   final_graph.node(m).op == IrOp::Mul && dyn_uses[m] == 1;
        };
        if (nd.op == IrOp::Add) {
            if (can_absorb_mul(nd.a)) {
                const auto& m = final_graph.node(nd.a);
                fused[nd.a].absorbed = true;
                fused[i].op = IrOp::Fma;
                fused[i].a = m.a;
                fused[i].b = m.b;
                fused[i].c = nd.b;
            } else if (can_absorb_mul(nd.b)) {
                const auto& m = final_graph.node(nd.b);
                fused[nd.b].absorbed = true;
                fused[i].op = IrOp::Fma;
                fused[i].a = m.a;
                fused[i].b = m.b;
                fused[i].c = nd.a;
            }
        } else if (nd.op == IrOp::Sub) {
            if (can_absorb_mul(nd.b)) {
                const auto& m = final_graph.node(nd.b);
                fused[nd.b].absorbed = true;
                fused[i].op = IrOp::Fnma; // nd.a - m.a * m.b
                fused[i].a = m.a;
                fused[i].b = m.b;
                fused[i].c = nd.a;
            } else if (can_absorb_mul(nd.a)) {
                const auto& m = final_graph.node(nd.a);
                fused[nd.a].absorbed = true;
                fused[i].op = IrOp::Fms; // m.a * m.b - nd.b
                fused[i].a = m.a;
                fused[i].b = m.b;
                fused[i].c = nd.b;
            }
        }
    }

    // Build virtual SSA instruction list (including loads for external Stage 1-3 / Const / Var / Time leaves).
    struct VirtualInstr {
        IrOp op;
        int32_t vreg_dst;
        int32_t a, b, c; // virtual register indices (or payload for Load*)
        double imm = 0.0;
    };
    std::vector<VirtualInstr> vinstrs;
    std::vector<int32_t> node_to_vreg(fn, -1);
    int32_t next_vreg = 0;

    auto ensure_vreg = [&](ExprId id) -> int32_t {
        if (id < 0) return -1;
        if (node_to_vreg[id] >= 0) return node_to_vreg[id];
        const auto& nd = final_graph.node(id);
        int32_t vr = next_vreg++;
        node_to_vreg[id] = vr;
        if (nd.op == IrOp::Const) {
            vinstrs.push_back({IrOp::LoadConst, vr, 0, 0, 0, nd.value});
        } else if (!is_dynamic[id]) {
            int32_t hslot = get_hoisted(id);
            vinstrs.push_back({IrOp::LoadHoistedLane, vr, hslot, 0, 0, 0.0});
        } else if (nd.op == IrOp::Var) {
            vinstrs.push_back({IrOp::LoadVar, vr, nd.index, 0, 0, 0.0});
        } else if (nd.op == IrOp::Time) {
            vinstrs.push_back({IrOp::LoadTime, vr, 0, 0, 0, 0.0});
        }
        return vr;
    };

    for (size_t i = 0; i < fn; ++i) {
        if (!is_dynamic[i] || fused[i].absorbed) continue;
        const auto& nd = final_graph.node(static_cast<ExprId>(i));
        if (nd.op == IrOp::Var || nd.op == IrOp::Time) {
            ensure_vreg(static_cast<ExprId>(i));
            continue;
        }
        int32_t va = fused[i].a >= 0 ? ensure_vreg(fused[i].a) : 0;
        int32_t vb = fused[i].b >= 0 ? ensure_vreg(fused[i].b) : 0;
        int32_t vc = fused[i].c >= 0 ? ensure_vreg(fused[i].c) : 0;
        int32_t vr = next_vreg++;
        node_to_vreg[i] = vr;
        vinstrs.push_back({fused[i].op, vr, va, vb, vc, 0.0});
    }

    // Also ensure any dynamic root that was simply a Var/Time gets a vreg.
    for (ExprId r : final_roots) {
        if (is_dynamic[r]) ensure_vreg(r);
    }

    // 6. Linear-scan register allocation over vinstrs.
    // Keep output vregs alive until end of program so scatter reads them directly with zero copies.
    std::vector<int> last_use(next_vreg, -1);
    for (size_t k = 0; k < vinstrs.size(); ++k) {
        const auto& ins = vinstrs[k];
        if (ins.op == IrOp::LoadConst || ins.op == IrOp::LoadHoistedLane ||
            ins.op == IrOp::LoadHoistedUniform || ins.op == IrOp::LoadVar ||
            ins.op == IrOp::LoadTime) {
            last_use[ins.vreg_dst] = std::max(last_use[ins.vreg_dst], static_cast<int>(k));
            continue;
        }
        auto touch = [&](int32_t vr) {
            if (vr >= 0 && vr < next_vreg)
                last_use[vr] = std::max(last_use[vr], static_cast<int>(k));
        };
        touch(ins.a);
        // Binary/ternary ops use b and c
        bool is_unary = unary_op(ins.op);
        if (!is_unary) touch(ins.b);
        if (ins.op == IrOp::Select || ins.op == IrOp::Fma ||
            ins.op == IrOp::Fnma || ins.op == IrOp::Fms) touch(ins.c);
    }
    constexpr int kKeepLive = std::numeric_limits<int>::max();
    for (ExprId r : final_roots) {
        if (is_dynamic[r] && node_to_vreg[r] >= 0)
            last_use[node_to_vreg[r]] = kKeepLive;
    }

    std::vector<int> vreg_to_preg(next_vreg, -1);
    std::vector<int> free_regs;
    int max_preg = 0;
    auto alloc_reg = [&]() -> int {
        if (!free_regs.empty()) {
            int r = free_regs.back();
            free_regs.pop_back();
            return r;
        }
        return max_preg++;
    };

    kernel.bias_ops.reserve(vinstrs.size());
    for (size_t k = 0; k < vinstrs.size(); ++k) {
        const auto& ins = vinstrs[k];
        VmInstr out;
        out.op = ins.op;
        out.imm = ins.imm;
        bool is_load = (ins.op == IrOp::LoadConst || ins.op == IrOp::LoadHoistedLane ||
                        ins.op == IrOp::LoadHoistedUniform || ins.op == IrOp::LoadVar ||
                        ins.op == IrOp::LoadTime);
        if (is_load) {
            int dst = alloc_reg();
            vreg_to_preg[ins.vreg_dst] = dst;
            out.dst = static_cast<uint16_t>(dst);
            out.a = static_cast<uint16_t>(ins.a);
            if (last_use[ins.vreg_dst] <= static_cast<int>(k)) free_regs.push_back(dst);
        } else {
            bool is_unary = unary_op(ins.op);
            bool is_ternary = (ins.op == IrOp::Select || ins.op == IrOp::Fma ||
                               ins.op == IrOp::Fnma || ins.op == IrOp::Fms);
            int pa = vreg_to_preg[ins.a];
            int pb = !is_unary ? vreg_to_preg[ins.b] : 0;
            int pc = is_ternary ? vreg_to_preg[ins.c] : 0;
            out.a = static_cast<uint16_t>(pa);
            out.b = static_cast<uint16_t>(pb);
            out.c = static_cast<uint16_t>(pc);
            int dst = alloc_reg();
            vreg_to_preg[ins.vreg_dst] = dst;
            out.dst = static_cast<uint16_t>(dst);
            // Release dead inputs AFTER allocating dst so dst never aliases a, b, or c.
            auto release_if_dead = [&](int32_t vr) {
                if (vr >= 0 && last_use[vr] == static_cast<int>(k)) {
                    free_regs.push_back(vreg_to_preg[vr]);
                    last_use[vr] = -2; // Prevent double-free when a == b
                }
            };
            release_if_dead(ins.a);
            if (!is_unary) release_if_dead(ins.b);
            if (is_ternary) release_if_dead(ins.c);
            if (last_use[ins.vreg_dst] <= static_cast<int>(k)) free_regs.push_back(dst);
        }
        kernel.bias_ops.push_back(out);
    }
    kernel.num_regs = max_preg;

    // 7. Bind OutputSlots.
    for (size_t i = 0; i < outputs.size(); ++i) {
        const auto& o = outputs[i];
        ExprId r = final_roots[i];
        OutputSlot slot;
        slot.row = o.row;
        slot.col = o.col;
        double cv = 0.0;
        if (final_graph.is_const(r, &cv)) {
            slot.is_const = true;
            slot.const_val = cv;
        } else if (!is_dynamic[r]) {
            slot.is_hoisted = true;
            slot.slot = static_cast<uint16_t>(get_hoisted(r));
        } else {
            slot.slot = static_cast<uint16_t>(vreg_to_preg[node_to_vreg[r]]);
        }
        switch (o.kind) {
        case NamedRoot::F: kernel.out_f.push_back(slot); break;
        case NamedRoot::Q: kernel.out_q.push_back(slot); break;
        case NamedRoot::DF: kernel.out_df.push_back(slot); break;
        case NamedRoot::DQ: kernel.out_dq.push_back(slot); break;
        case NamedRoot::DQ_DT: kernel.out_dq_dt.push_back(slot); break;
        }
    }

    return kernel;
}

// --- AdjointKernel (Exact Reverse-Mode VJP + Parameter Sensitivities) ---

AdjointKernel compile_adjoint_kernel(const PhysicsModel& model) {
    AdjointKernel ak;
    const int np = model.num_ports();
    ak.num_ports = np;
    ak.num_params = static_cast<int>(model.params.size());
    for (int i = 0; i < ak.num_params; ++i)
        if (model.params[i].differentiable) ak.diff_params.push_back(i);

    PhysicsGraph raw;
    PhysicsBuilder builder(raw, np, model.params, model.temp_k_param);
    model.build(builder);

    // Reserve Var(np .. 2*np-1) for lambda_f and Var(2*np .. 3*np-1) for lambda_q.
    std::vector<std::pair<ExprId, ExprId>> seeds_f, seeds_q;
    for (int r = 0; r < np; ++r) {
        if (!raw.is_zero(builder.F()[r]))
            seeds_f.emplace_back(builder.F()[r], raw.var(np + r).id());
        if (!raw.is_zero(builder.Q()[r]))
            seeds_q.emplace_back(builder.Q()[r], raw.var(2 * np + r).id());
    }

    // Locate the ExprId of each Var(0..np-1) and Param(0..num_params-1) in raw.
    std::vector<ExprId> var_ids(np, kInvalidExpr);
    std::vector<ExprId> param_ids(ak.num_params, kInvalidExpr);
    for (size_t i = 0; i < raw.size(); ++i) {
        const auto& nd = raw.node(static_cast<ExprId>(i));
        if (nd.op == IrOp::Var && nd.index >= 0 && nd.index < np)
            var_ids[nd.index] = static_cast<ExprId>(i);
        else if (nd.op == IrOp::Param && nd.index >= 0 && nd.index < ak.num_params)
            param_ids[nd.index] = static_cast<ExprId>(i);
    }

    auto adj_f = raw.diff_reverse(seeds_f);
    auto adj_q = raw.diff_reverse(seeds_q);

    const ExprId zero = raw.constant(0.0).id();
    std::vector<ExprId> roots;
    auto pick = [&](const std::vector<ExprId>& adj, ExprId id) {
        return (id >= 0 && static_cast<size_t>(id) < adj.size()) ? adj[id] : zero;
    };
    for (int j = 0; j < np; ++j) roots.push_back(pick(adj_f, var_ids[j]));
    for (int j = 0; j < np; ++j) roots.push_back(pick(adj_q, var_ids[j]));
    for (int p : ak.diff_params) roots.push_back(pick(adj_f, param_ids[p]));
    for (int p : ak.diff_params) roots.push_back(pick(adj_q, param_ids[p]));

    PhysicsGraph::Specialization spec;
    spec.hoist_recip = false;
    auto remapped = raw.specialize_into(ak.graph, spec, roots);

    size_t pos = 0;
    ak.out_vjp_f_x.assign(remapped.begin() + pos, remapped.begin() + pos + np); pos += np;
    ak.out_vjp_q_x.assign(remapped.begin() + pos, remapped.begin() + pos + np); pos += np;
    const size_t ndp = ak.diff_params.size();
    ak.out_grad_f_p.assign(remapped.begin() + pos, remapped.begin() + pos + ndp); pos += ndp;
    ak.out_grad_q_p.assign(remapped.begin() + pos, remapped.begin() + pos + ndp);
    return ak;
}

void AdjointKernel::evaluate(const std::vector<double>& x, double time,
                             const std::vector<double>& params,
                             const std::vector<double>& lambda_f,
                             const std::vector<double>& lambda_q,
                             std::vector<double>* vjp_f_x,
                             std::vector<double>* vjp_q_x,
                             std::vector<double>* grad_f_p,
                             std::vector<double>* grad_q_p) const {
    const auto& nodes = graph.nodes();
    std::vector<double> vals(nodes.size(), 0.0);
    for (size_t i = 0; i < nodes.size(); ++i) {
        const auto& nd = nodes[i];
        switch (nd.op) {
        case IrOp::Const: vals[i] = nd.value; break;
        case IrOp::Param: vals[i] = params[nd.index]; break;
        case IrOp::Time: vals[i] = time; break;
        case IrOp::Var:
            if (nd.index < num_ports) vals[i] = x[nd.index];
            else if (nd.index < 2 * num_ports) vals[i] = lambda_f[nd.index - num_ports];
            else vals[i] = lambda_q[nd.index - 2 * num_ports];
            break;
        default: {
            double a = nd.a >= 0 ? vals[nd.a] : 0.0;
            double b = nd.b >= 0 ? vals[nd.b] : 0.0;
            double c = nd.c >= 0 ? vals[nd.c] : 0.0;
            vals[i] = eval_scalar_op(nd.op, a, b, c);
            break;
        }
        }
    }
    if (vjp_f_x) {
        vjp_f_x->resize(num_ports);
        for (int j = 0; j < num_ports; ++j) (*vjp_f_x)[j] = vals[out_vjp_f_x[j]];
    }
    if (vjp_q_x) {
        vjp_q_x->resize(num_ports);
        for (int j = 0; j < num_ports; ++j) (*vjp_q_x)[j] = vals[out_vjp_q_x[j]];
    }
    if (grad_f_p) {
        grad_f_p->resize(diff_params.size());
        for (size_t k = 0; k < diff_params.size(); ++k) (*grad_f_p)[k] = vals[out_grad_f_p[k]];
    }
    if (grad_q_p) {
        grad_q_p->resize(diff_params.size());
        for (size_t k = 0; k < diff_params.size(); ++k) (*grad_q_p)[k] = vals[out_grad_q_p[k]];
    }
}

// --- HessianKernel (Exact Second-Order Bilinear Contractions for AC Adjoint) ---

HessianKernel compile_hessian_kernel(const PhysicsModel& model) {
    HessianKernel hk;
    const int np = model.num_ports();
    hk.num_ports = np;
    hk.num_params = static_cast<int>(model.params.size());
    for (int i = 0; i < hk.num_params; ++i)
        if (model.params[i].differentiable) hk.diff_params.push_back(i);

    PhysicsGraph raw;
    PhysicsBuilder builder(raw, np, model.params, model.temp_k_param);
    model.build(builder);

    // Var slots:
    //   [0, np)         : state x
    //   [np, 2*np)      : u_f
    //   [2*np, 3*np)    : u_q
    //   [3*np, 4*np)    : v_f
    //   [4*np, 5*np)    : v_q
    std::vector<std::pair<ExprId, ExprId>> seeds_f, seeds_q;
    for (int r = 0; r < np; ++r) {
        if (!raw.is_zero(builder.F()[r]))
            seeds_f.emplace_back(builder.F()[r], raw.var(np + r).id());
        if (!raw.is_zero(builder.Q()[r]))
            seeds_q.emplace_back(builder.Q()[r], raw.var(2 * np + r).id());
    }

    std::vector<ExprId> var_ids(np, kInvalidExpr);
    std::vector<ExprId> param_ids(hk.num_params, kInvalidExpr);
    for (size_t i = 0; i < raw.size(); ++i) {
        const auto& nd = raw.node(static_cast<ExprId>(i));
        if (nd.op == IrOp::Var && nd.index >= 0 && nd.index < np)
            var_ids[nd.index] = static_cast<ExprId>(i);
        else if (nd.op == IrOp::Param && nd.index >= 0 && nd.index < hk.num_params)
            param_ids[nd.index] = static_cast<ExprId>(i);
    }

    auto adj_f = raw.diff_reverse(seeds_f);
    auto adj_q = raw.diff_reverse(seeds_q);

    const ExprId zero = raw.constant(0.0).id();
    auto pick = [&](const std::vector<ExprId>& adj, ExprId id) {
        return (id >= 0 && static_cast<size_t>(id) < adj.size()) ? adj[id] : zero;
    };

    std::vector<std::pair<ExprId, ExprId>> seeds_hf, seeds_hq;
    for (int j = 0; j < np; ++j) {
        ExprId vj_f = pick(adj_f, var_ids[j]);
        if (!raw.is_zero(vj_f))
            seeds_hf.emplace_back(vj_f, raw.var(3 * np + j).id());
        ExprId vj_q = pick(adj_q, var_ids[j]);
        if (!raw.is_zero(vj_q))
            seeds_hq.emplace_back(vj_q, raw.var(4 * np + j).id());
    }

    auto hess_f = raw.diff_reverse(seeds_hf);
    auto hess_q = raw.diff_reverse(seeds_hq);

    std::vector<ExprId> roots;
    for (int m = 0; m < np; ++m) roots.push_back(pick(hess_f, var_ids[m]));
    for (int m = 0; m < np; ++m) roots.push_back(pick(hess_q, var_ids[m]));
    for (int p : hk.diff_params) roots.push_back(pick(hess_f, param_ids[p]));
    for (int p : hk.diff_params) roots.push_back(pick(hess_q, param_ids[p]));

    PhysicsGraph::Specialization spec;
    spec.hoist_recip = false;
    auto remapped = raw.specialize_into(hk.graph, spec, roots);

    size_t pos = 0;
    hk.out_hx_f.assign(remapped.begin() + pos, remapped.begin() + pos + np); pos += np;
    hk.out_hx_q.assign(remapped.begin() + pos, remapped.begin() + pos + np); pos += np;
    const size_t ndp = hk.diff_params.size();
    hk.out_hp_f.assign(remapped.begin() + pos, remapped.begin() + pos + ndp); pos += ndp;
    hk.out_hp_q.assign(remapped.begin() + pos, remapped.begin() + pos + ndp);
    return hk;
}

void HessianKernel::evaluate(const std::vector<double>& x, double time,
                             const std::vector<double>& params,
                             const std::vector<double>& u_f,
                             const std::vector<double>& v_f,
                             const std::vector<double>& u_q,
                             const std::vector<double>& v_q,
                             std::vector<double>* hx_f,
                             std::vector<double>* hx_q,
                             std::vector<double>* hp_f,
                             std::vector<double>* hp_q) const {
    const auto& nodes = graph.nodes();
    std::vector<double> vals(nodes.size(), 0.0);
    for (size_t i = 0; i < nodes.size(); ++i) {
        const auto& nd = nodes[i];
        switch (nd.op) {
        case IrOp::Const: vals[i] = nd.value; break;
        case IrOp::Param: vals[i] = params[nd.index]; break;
        case IrOp::Time: vals[i] = time; break;
        case IrOp::Var:
            if (nd.index < num_ports) vals[i] = x[nd.index];
            else if (nd.index < 2 * num_ports) vals[i] = u_f[nd.index - num_ports];
            else if (nd.index < 3 * num_ports) vals[i] = u_q[nd.index - 2 * num_ports];
            else if (nd.index < 4 * num_ports) vals[i] = v_f[nd.index - 3 * num_ports];
            else vals[i] = v_q[nd.index - 4 * num_ports];
            break;
        default: {
            double a = nd.a >= 0 ? vals[nd.a] : 0.0;
            double b = nd.b >= 0 ? vals[nd.b] : 0.0;
            double c = nd.c >= 0 ? vals[nd.c] : 0.0;
            vals[i] = eval_scalar_op(nd.op, a, b, c);
            break;
        }
        }
    }
    if (hx_f) {
        hx_f->resize(num_ports);
        for (int m = 0; m < num_ports; ++m) (*hx_f)[m] = vals[out_hx_f[m]];
    }
    if (hx_q) {
        hx_q->resize(num_ports);
        for (int m = 0; m < num_ports; ++m) (*hx_q)[m] = vals[out_hx_q[m]];
    }
    if (hp_f) {
        hp_f->resize(diff_params.size());
        for (size_t k = 0; k < diff_params.size(); ++k) (*hp_f)[k] = vals[out_hp_f[k]];
    }
    if (hp_q) {
        hp_q->resize(diff_params.size());
        for (size_t k = 0; k < diff_params.size(); ++k) (*hp_q)[k] = vals[out_hp_q[k]];
    }
}

} // namespace mirch
