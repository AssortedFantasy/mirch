#include "behavior.hpp"
#include "behavior_events.hpp"
#include "constitutive.hpp"

#include <algorithm>
#include <numbers>
#include <numeric>

namespace mirch::input {

bool behavioral(char tag, Cursor in) {
    if (tag == 'b') return true;
    if (tag == 'c' || tag == 'l') {
        in.name();
        in.name();
        if (in.empty()) return false;
        auto first = in.text.front();
        if (tag == 'c' ? first != 'q' && first != 'Q' : first != 'f' && first != 'F') return false;
        return lower(in.word()) == (tag == 'c' ? "q" : "flux") && in.eat('=');
    }
    if (tag != 'e' && tag != 'g') return false;
    in.name();
    in.name();
    auto key = lower(in.word());
    // VALUE and TABLE are still valid linear control node names.
    return (key == "value" && in.eat('=')) ||
           (key == "table" && in.eat('{'));
}

namespace {

struct Expression {
    Cursor& in;
    const std::function<string(View)>& node;
    const std::function<double(View)>& value;
    vector<string> pins;
    vector<std::pair<int,string>> currents;
    int clock_origin = -1;
    PhysicsGraph graph;
    vector<BehaviorLaw::Boundary> boundaries;
    std::unordered_map<ExprId,ExprId> tanh_inputs;
    vector<BehaviorLaw::State> states;
    // Later operands can still add controls. Give each state a virtual
    // port above the graph-size limit until all pin pairs are known.
    static constexpr int state_base = 16384;
    void knot(Expr x, Expr y) {
        if (graph.node(x.id()).stage >= Stage::Time || graph.node(y.id()).stage >= Stage::Time)
            boundaries.push_back({x.id(),y.id()});
    }
    PhysicsModel law;
    Vec values;
    View remaining;
    Map<int> inputs, differences;
    string binding_id;
    bool reads_temperature = false;
    bool dynamic_condition = false, unlatched_condition = false;
    vector<std::pair<ExprId,int>> comparisons;
    bool syntax_only = false;
    char storage = 0;
    bool pi_declared = false, voltage_output = false, differentiating = false;

    Expression(Cursor& in, const std::function<string(View)>& node,
               const std::function<double(View)>& value) : in(in), node(node), value(value) {}

    // Min, max, comparisons and saturating functions can mask a NaN
    // or infinity. Keep bad operands visible to the stamp checks, while
    // allowing IF to discard its unselected arm (including its domain).
    Expr checked(Expr x, Expr result) {
        if (graph.node(x.id()).op == IrOp::Var || graph.node(x.id()).op == IrOp::Param)
            return result;
        return ir_select(ir_abs(x) < infinity, result, x);
    }

    int predicate(Expr condition) {
        if (graph.node(condition.id()).stage < Stage::Time) return -1;
        dynamic_condition = true;
        for (auto [test,boundary] : comparisons)
            if (test == condition.id()) return boundary;
        unlatched_condition = true;
        return -1;
    }

    // At x = y the two arms can select x and y directly, or both
    // vanish as multiples of the same difference. Check identities,
    // never the size of the jump at a sampled solution. Literals and
    // bound parameters occupy distinct slots even for equal values.
    bool joins(const BehaviorLaw::Boundary& g, ExprId yes, ExprId no) const {
        auto scalar = [&](ExprId i) -> std::optional<double> {
            bool negative = graph.node(i).op == IrOp::Neg;
            const auto& n = graph.node(negative ? graph.node(i).a : i);
            if (n.op == IrOp::Const) return negative ? -n.value : n.value;
            if (n.op == IrOp::Param && n.stage == Stage::Instance)
                return negative ? -values[n.index] : values[n.index];
            return {};
        };
        auto same = [&](ExprId a, ExprId b) {
            return a == b || (scalar(a) && scalar(a) == scalar(b));
        };
        auto pair = [&](ExprId a, ExprId b) {
            return (same(a,g.positive) && same(b,g.negative)) ||
                   (same(b,g.positive) && same(a,g.negative));
        };
        ExprId zero = scalar(g.negative) == 0. ? g.positive :
                      scalar(g.positive) == 0. ? g.negative : kInvalidExpr;
        auto vanishes = [&](ExprId i) {
            for (;;) {
                if (i == zero || scalar(i) == 0.) return true;
                const auto& n = graph.node(i);
                if (n.op == IrOp::Sub) {
                    // Negating a voltage drop swaps its two operands.
                    if (pair(n.a,n.b)) return true;
                    if (zero < 0) return false;
                    const auto& z = graph.node(zero);
                    return z.op == IrOp::Sub && n.a == z.b && n.b == z.a;
                }
                if (n.op == IrOp::Neg) i = n.a;
                else if (n.op == IrOp::Mul && scalar(n.a)) i = n.b;
                else if (n.op == IrOp::Mul && scalar(n.b)) i = n.a;
                else return false;
            }
        };
        return pair(yes,no) || (vanishes(yes) && vanishes(no));
    }

    Expr choose(Expr condition, Expr yes, Expr no) {
        int i = predicate(condition);
        if (i >= 0 && joins(boundaries[i],yes.id(),no.id())) {
            // Keep the original comparison (including its equality
            // convention) and the one-sided latch for slope projection.
            boundaries[i].surface = BehaviorLaw::Surface::Knot;
            // The proof can differ between instances of a shared law.
            binding_id += " knot" + std::to_string(i);
        }
        return checked(condition, ir_select(condition, yes, no));
    }

    Expr truth(Expr condition) {
        predicate(condition);
        return checked(condition, ir_select(condition, 1., 0.));
    }

    // Kernel caches use the law ID. Replace each literal or parameter
    // by its instance slot and each control name by its local port. Keep
    // operators and delimiters so only identical equations share code.
    void replace(View start, const string& slot) {
        law.id += remaining.substr(0, remaining.size() - start.size());
        law.id += slot;
        remaining = in.text;
    }

    // Keep each voltage as a pin pair. This permits subtraction before
    // rounding, even when overlapping pairs share one terminal.
    Expr control() {
        in.empty();
        auto start = in.text;
        auto p = node(in.name());
        auto n = in.eat(',') ? node(in.name()) : "0";
        auto [it, fresh] = inputs.emplace(lower(p) + "," + lower(n), pins.size());
        int i = it->second;
        if (fresh) {
            if (inputs.size() > 32) fail("more than 32 behavioral voltage controls", "E_RANGE");
            for (const auto& name : {p,n}) {
                law.ports.push_back({"in" + std::to_string(pins.size())});
                pins.push_back(name);
            }
        }
        replace(start, law.ports[i].name + "," + law.ports[i+1].name);
        return graph.var(i) - graph.var(i+1);
    }

    Expr current() {
        in.empty();
        auto start = in.text;
        string name(in.name());
        auto [it,fresh] = inputs.emplace("i:" + lower(name),pins.size());
        int i = it->second;
        if (fresh) {
            if (inputs.size() > 32) fail("more than 32 behavioral controls", "E_RANGE");
            currents.emplace_back(i,name);
            // Preserve the pairing of all other V(a,b) inputs.
            pins.insert(pins.end(),2,"0");
            law.ports.push_back({"sense" + std::to_string(i)});
            law.ports.push_back({"ref" + std::to_string(i)});
        }
        replace(start,law.ports[i].name);
        return graph.var(i);
    }

    static bool letter(char c) {
        return (c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z') || c == '_';
    }

    static bool digit(char c) { return c >= '0' && c <= '9'; }

    View token() {
        if (in.empty()) fail("missing behavioral operand");
        auto text = in.text;
        size_t n = 0;
        if (letter(text.front())) {
            while (n < text.size() && (letter(text[n]) || digit(text[n]))) ++n;
        } else {
            while (n < text.size() && (digit(text[n]) || text[n] == '.')) ++n;
            if (!n) fail("expected a behavioral operand near '" + string(text) + "'");
            if (n < text.size() && (text[n] == 'e' || text[n] == 'E')) {
                ++n;
                if (n < text.size() && (text[n] == '+' || text[n] == '-')) ++n;
                while (n < text.size() && digit(text[n])) ++n;
            }
            while (n < text.size() && letter(text[n])) ++n;
        }
        in.text.remove_prefix(n);
        return text.substr(0,n);
    }

    Expr parameter(View start, View name, double sign = 1) {
        double number = !pi_declared && lower(name) == "pi" ? std::numbers::pi :
                        letter(name.front()) ? value("{" + string(name) + "}") : value(name);
        int index = static_cast<int>(values.size());
        values.push_back(sign * number);
        string key = "p" + std::to_string(index);
        law.params.push_back({key, Stage::Instance, 0., false, false, false});
        replace(start, key);
        return graph.param(index, Stage::Instance);
    }

    // Interpolate only the selected interval. Using the left endpoint
    // avoids cancellation from a sum of ramps far outside their intervals.
    Expr table(Expr x, bool pairs) {
        vector<Expr> xs, ys;
        double last = -infinity;
        auto scalar = [&] {
            in.empty();
            auto start = in.text;
            bool negative = in.eat('-');
            if (!negative) in.eat('+');
            auto name = token();
            return parameter(start, name, negative ? -1 : 1);
        };
        do {
            if (pairs) in.require('(');
            xs.push_back(scalar());
            double next = values.back();
            if (!syntax_only && next <= last) fail("TABLE inputs must increase strictly", "E_RANGE");
            in.require(',');
            ys.push_back(scalar());
            if (!syntax_only && xs.size() > 1) {
                double dy = values.back() - values[values.size()-3];
                double dx = next - last;
                if (!std::isfinite(dx) || !std::isfinite(1 / dx) || !std::isfinite(dy / dx))
                    fail("TABLE span or slope out of range", "E_RANGE");
            }
            last = next;
            if (pairs) in.require(')');
            if (xs.size() > 256) fail("TABLE supports up to 256 points", "E_RANGE");
        } while (pairs ? !in.empty() : in.eat(','));
        if (xs.size() < 2) fail("TABLE needs at least two input/output pairs", "E_RANGE");
        if (syntax_only) return x;
        Expr result = ys.back();
        for (size_t i = xs.size()-1; i > 0; --i) {
            Expr slope = (ys[i] - ys[i-1]) / (xs[i] - xs[i-1]);
            Expr segment = ys[i-1] + (x - xs[i-1]) * slope;
            result = corner(xs[i],x,segment,result,ir_select(x < xs[i], segment, result));
        }
        return checked(x, corner(xs.front(),x,ys.front(),result,ir_select(x < xs.front(), ys.front(), result)));
    }

    Expr latch(bool predicate = true) {
        dynamic_condition |= predicate;
        int slot = int(values.size());
        law.params.push_back({"__region" + std::to_string(slot),Stage::Instance,0.,false,false,false});
        values.push_back(0.);
        return graph.param(slot,Stage::Instance);
    }

    // Keep the original primitive for bias, AC and unconstrained
    // transients. A capacitor path can turn a change of slope into an
    // instantaneous source current, requiring a one-sided branch.
    Expr corner(Expr x, Expr y, Expr positive, Expr negative, Expr raw, bool inclusive = false) {
        if (graph.node(x.id()).stage < Stage::Time && graph.node(y.id()).stage < Stage::Time)
            return raw;
        boundaries.push_back({x.id(),y.id()});
        // A continuous kink inside ddt becomes a jump in the output,
        // even for a current law without a capacitive load.
        if (!voltage_output && !differentiating) return raw;
        auto& g = boundaries.back();
        g.slot = int(values.size());
        g.inclusive = inclusive;
        if (!differentiating) g.surface = BehaviorLaw::Surface::Knot;
        auto active = latch(differentiating);
        return ir_select(active,ir_select(active > 0.,positive,negative),raw);
    }

    Expr extremum(Expr x, Expr y, bool maximum) {
        return maximum ? corner(x,y,x,y,ir_max(x,y),true) :
                         corner(x,y,y,x,ir_min(x,y),true);
    }

    // DC and AC see the mathematical floor. Each transient trial sees
    // a constant bin until the solver has located its first crossing.
    Expr floor(Expr x) {
        Expr raw = graph.unary(IrOp::Floor,x.id());
        if (graph.node(x.id()).stage < Stage::Time) return raw;
        boundaries.push_back({x.id(),graph.constant(0.).id(),int(values.size()),false,BehaviorLaw::Surface::Bin});
        Expr active = latch();
        Expr bin = latch();
        return checked(x,ir_select(active,bin,raw));
    }

    Expr compare(Expr x, Expr y, bool less, bool equal = false) {
        Expr test = less ? (equal ? x <= y : x < y) : (equal ? x >= y : x > y);
        int boundary = -1;
        if (graph.node(test.id()).stage >= Stage::Time) {
            boundary = int(boundaries.size());
            boundaries.push_back({less ? y.id() : x.id(),less ? x.id() : y.id(),int(values.size()),equal});
            auto region = latch();
            // Zero uses the exact original predicate for bias and AC.
            // A transient step solves the approaching smooth branch.
            test = ir_select(region,region > 0.,test);
        }
        auto result = checked(x, checked(y, test));
        comparisons.emplace_back(result.id(),boundary);
        return result;
    }

    Expr power(Expr a, Expr b) {
        Expr result = ir_pow(a,b);
        // Keep a static exponent of zero constant, including at zero
        // input. Do not stamp the spurious 0 × 0^-1 derivative there.
        if (graph.node(b.id()).stage < Stage::Time)
            result = ir_select(b,result,1.);
        return checked(a,checked(b,result));
    }

    Expr state(Expr input, Expr initial, bool derivative) {
        if (states.size() >= 32) fail("more than 32 behavioral states", "E_RANGE");
        int slot = int(states.size());
        states.push_back({input.id(),initial.id(),derivative});
        return graph.var(state_base + slot);
    }

    // Apply the chain rule before time discretization. Differencing a
    // nonlinear expression at SDIRK stages would turn curvature into a
    // first-order derivative error and a large DC offset into noise.
    // One actual rate equation suffices per distinct control or clock.
    Expr rate(Expr x) {
        vector<int> variables;
        bool clock = false;
        vector<bool> need(x.id()+1);
        need[x.id()] = true;
        for (int i=x.id(); i>=0; --i) if (need[i]) {
            const auto& n = graph.node(i);
            for (int j : {n.a,n.b,n.c}) if (j >= 0) need[j] = true;
            if (n.op == IrOp::Time) clock = true;
            if (n.op == IrOp::Var && (n.index >= state_base || !(n.index % 2)))
                variables.push_back(n.index);
            // The finite-domain select in checked() has a constant
            // infinity bound. A switching predicate can instead make
            // the derivative a train of impulses at the crossings.
            if (n.stage < Stage::Time) continue;
            bool predicate = n.op == IrOp::CmpLt || n.op == IrOp::CmpLe ||
                             n.op == IrOp::CmpGt || n.op == IrOp::CmpGe;
            double bound;
            bool finite = n.op == IrOp::CmpLt && graph.is_const(n.b,&bound) && bound == infinity;
            if (n.op == IrOp::Floor || (predicate && !finite) ||
                (n.op == IrOp::Select && graph.node(n.a).stage >= Stage::Time &&
                 graph.node(n.a).op != IrOp::CmpLt))
                fail("ddt requires a continuous input", "E_BEHAVIOR");
        }
        auto result = graph.constant(0.);
        auto add = [&](Expr drive, ExprId slope) {
            if (graph.is_zero(slope)) return;
            Expr z;
            for (size_t i=0; i<states.size(); ++i)
                if (states[i].differentiate && states[i].input == drive.id())
                    z = graph.var(state_base + int(i));
            if (!z.valid()) z = state(drive,graph.constant(0.),true);
            result = result + Expr(&graph,slope)*z;
        };
        const auto expression = graph;
        auto slope = [&](int key) {
            // Differentiate just the primal graph. Running forward AD
            // on earlier partials would build mixed derivatives here.
            auto primal = expression;
            auto part = key < 0 ? primal.diff_forward_time() : primal.diff_forward_var(key);
            PhysicsGraph::Specialization spec;
            spec.hoist_recip = false;
            return primal.specialize_into(graph,spec,{part[x.id()]})[0];
        };
        if (clock) add(graph.time(),slope(-1));
        for (int i : variables) {
            auto input = graph.var(i);
            if (i >= state_base) {
                if (states[i-state_base].differentiate)
                    fail("nested derivatives need a continuous differentiable rate", "E_BEHAVIOR");
            } else if (!law.ports[i].name.starts_with("sense"))
                input = input - graph.var(i+1);
            add(input,slope(i));
        }
        return checked(x,result);
    }

    Expr call(const string& name, int depth) {
        if (storage && (name == "v" || name == "i" || name == "idt" || name == "ddt" ||
                        name == "absdelay" || name == "laplace"))
            fail("Q and Flux use x for the branch voltage or current", "E_STORAGE");
        if (name == "v") return control();
        if (name == "i") return current();
        bool outer = differentiating;
        if (name == "ddt" || name == "idt") differentiating = name == "ddt";
        Expr a = expression(depth);
        differentiating = outer;
        if (name == "idt" || name == "ddt") {
            bool derivative = name == "ddt";
            Expr initial = graph.constant(0.);
            if (in.eat(',')) {
                if (derivative) fail("ddt expects a single argument", "E_BEHAVIOR");
                initial = expression(depth);
                if (graph.node(initial.id()).stage >= Stage::Time)
                    fail("idt initial value must be independent of time and circuit state", "E_BEHAVIOR");
                if (in.eat(',')) fail("idt reset is unsupported", "E_BEHAVIOR");
            }
            return derivative ? rate(a) : state(a,initial,false);
        }
        if (name == "abs") {
            return corner(a,graph.constant(0.),a,-a,ir_abs(a),true);
        }
        if (name == "sqr") return a*a;
        if (name == "floor") return floor(a);
        if (name == "ceil") return -floor(-a);
        if (name == "uramp") {
            return checked(a,extremum(a,graph.constant(0.),true));
        }
        if (name == "sgn" || name == "u") {
            auto zero = graph.constant(0.);
            Expr positive = compare(a,zero,false);
            Expr sign = positive - compare(a,zero,true);
            return name == "u" ? (1. + sign)*.5 : sign;
        }
        // A saturating function can make a bad operand look finite
        // (e.g. atan(1/0)). Keep the original domain error visible.
        static const Map<IrOp> functions{
            {"sqrt",IrOp::Sqrt}, {"exp",IrOp::Exp}, {"expm1",IrOp::Expm1}, {"softplus",IrOp::Softplus},
            {"log",IrOp::Log}, {"ln",IrOp::Log}, {"log10",IrOp::Log10}, {"log1p",IrOp::Log1p},
            {"sin",IrOp::Sin}, {"cos",IrOp::Cos}, {"tan",IrOp::Tan},
            {"asin",IrOp::Asin}, {"acos",IrOp::Acos}, {"atan",IrOp::Atan},
            {"sinh",IrOp::Sinh}, {"cosh",IrOp::Cosh}, {"tanh",IrOp::Tanh},
            {"asinh",IrOp::Asinh}, {"acosh",IrOp::Acosh}, {"atanh",IrOp::Atanh},
        };
        if (auto op = functions.find(name); op != functions.end()) {
            auto result = checked(a,graph.unary(op->second,a.id()));
            if (op->second == IrOp::Tanh) tanh_inputs.emplace(result.id(),a.id());
            return result;
        }
        if (name != "min" && name != "max" && name != "pwr" && name != "limit" &&
            name != "pow" && name != "pwrs" && name != "atan2" && name != "hypot" &&
            name != "clamp" && name != "if" && name != "table")
            fail("unsupported behavioral function " + name, "E_BEHAVIOR");
        in.require(',');
        if (name == "table") return table(a, false);
        Expr b = expression(depth);
        if (name == "min" || name == "max")
            return checked(a, checked(b, extremum(a,b,name == "max")));
        if (name == "pow") return power(a,b);
        if (name == "pwr") return power(ir_abs(a),b);
        if (name == "pwrs") {
            Expr magnitude = power(ir_abs(a),b);
            // Use the instantaneous sign for the continuous law. A
            // latched sign here would reverse the arriving derivative
            // of PWRS(x,1) at x=0 and invent a capacitor-current jump.
            Expr signed_power = ir_select(a < 0.,-magnitude,magnitude);
            Expr negative = compare(a,graph.constant(0.),true);
            // PWRS(x,0) is SGN(x), including the zero at the origin.
            return ir_select(b,signed_power,compare(a,graph.constant(0.),false)-negative);
        }
        if (name == "atan2" || name == "hypot") {
            auto op = name == "atan2" ? IrOp::Atan2 : IrOp::Hypot;
            Expr result = graph.binary(op,a.id(),b.id());
            if (op == IrOp::Atan2) {
                // Continue the arriving side across the negative real
                // axis while probing. Publish the jump only on departure.
                Expr top = compare(a,graph.constant(0.),false,true);
                Expr turn = graph.constant(2*std::numbers::pi);
                result = ir_select(b < 0.,ir_select(top,
                    ir_select(result < 0.,result + turn,result),
                    ir_select(result > 0.,result - turn,result)),result);
            }
            return checked(a,checked(b,result));
        }
        in.require(',');
        Expr c = expression(depth);
        if (name == "if") return choose(a,b,c);
        // Bounds can themselves be rails that exchange order at startup.
        if (!voltage_output && !differentiating) {
            knot(a,b);
            knot(a,c);
            knot(b,c);
            return checked(a, checked(b, checked(c, ir_clamp(a,ir_min(b,c),ir_max(b,c)))));
        }
        auto lo = extremum(b,c,false), hi = extremum(b,c,true);
        return checked(a, checked(b, checked(c, extremum(extremum(a,lo,true),hi,false))));
    }

    Expr atom(int depth) {
        if (depth > 48 || graph.size() > 4096)
            fail("behavioral expression too large or deeply nested", "E_RANGE");
        if (in.eat('(')) {
            auto x = expression(depth+1);
            in.require(')');
            return x;
        }
        if (in.eat('{')) {
            auto x = expression(depth+1);
            in.require('}');
            return x;
        }
        auto start = in.text;
        auto word = token();
        if (letter(word.front())) {
            auto name = lower(word);
            if (in.eat('(')) {
                auto x = call(name, depth+1);
                in.require(')');
                return x;
            }
            if (storage && name == "x")
                return storage == 'c' ? graph.var(0) - graph.var(1) : graph.var(2);
            if (storage && name == "time")
                fail("Q and Flux require a time-invariant law of x", "E_STORAGE");
            if (name == "time") {
                if (clock_origin < 0) {
                    clock_origin = int(values.size());
                    law.params.push_back({"__time_origin",Stage::Instance,0.,false,false,false});
                    values.push_back(0.);
                }
                return graph.time() + graph.param(clock_origin,Stage::Instance);
            }
            if (name == "temp") {
                reads_temperature = true;
                return graph.param(law.temp_k_param, Stage::Temperature) - 273.15;
            }
        }
        return parameter(start, word);
    }

    // SPICE power binds tighter than unary sign and chains from
    // the left. A leading sign on an exponent belongs to it alone.
    Expr factor(int depth, bool powers = true) {
        if (depth > 48) fail("behavioral expression too deeply nested", "E_RANGE");
        if (in.eat('-')) return -factor(depth+1,powers);
        if (in.eat('+')) return factor(depth+1,powers);
        Expr x = atom(depth);
        while (powers && !in.empty()) {
            if (in.text.starts_with("**")) in.text.remove_prefix(2);
            else if (!in.eat('^')) break;
            x = power(x,factor(depth+1,false));
        }
        return x;
    }

    Expr product(int depth) {
        Expr x = factor(depth);
        for (;;) {
            if (in.eat('*')) x = x * factor(depth);
            else if (in.eat('/')) {
                Expr y = factor(depth);
                x = checked(y, x / y);
            }
            else return x;
        }
    }

    // On a high-side sensor, both absolute voltages can round to the
    // same binary64 number. Bind a direct V(a)-V(b) as V(a,b), so a
    // refined voltage drop reaches the law before either leg is rounded.
    // Unary negation of an IR difference swaps its two operands.
    Expr voltage_drop(Expr x, Expr y, bool subtract) {
        auto potential = [&](Expr term) {
            const auto& op = graph.node(term.id());
            if (op.op != IrOp::Sub) return 0;
            const auto& a = graph.node(op.a);
            const auto& b = graph.node(op.b);
            if (a.op != IrOp::Var || b.op != IrOp::Var || (a.index ^ b.index) != 1) return 0;
            int i = a.index & ~1;
            if (i >= int(pins.size()) || pins[i+1] != "0") return 0;
            return i == a.index ? i : -i;
        };
        int i = potential(x), j = subtract ? -potential(y) : potential(y);
        if (i < 0) std::swap(i,j);
        if (i <= 0 || j >= 0 || i == -j) return {};
        string key = std::to_string(i) + "," + std::to_string(-j);
        auto [it, fresh] = differences.emplace(key,pins.size());
        if (fresh) {
            // A control may also occur on its own, or participate in
            // several differences. Keep its original binding intact.
            for (int pin : {i,-j}) {
                law.ports.push_back({"in" + std::to_string(pins.size())});
                binding_id += " " + law.ports.back().name + "=" + law.ports[pin].name;
                pins.push_back(pins[pin]);
            }
        }
        int k = it->second;
        return graph.var(k) - graph.var(k+1);
    }

    Expr sum(int depth) {
        Expr x = product(depth);
        for (;;) {
            bool subtract = in.eat('-');
            if (!subtract && !in.eat('+')) return x;
            Expr y = product(depth);
            // When tanh rounds to +/-1, a saturated comparator can lose
            // its entire tail while Newton still sees the nonzero slope.
            // Constants are instance parameters in a shared graph. Keep
            // the offset and its derivative even on the unit branch.
            auto t = tanh_inputs.find(y.id());
            if (t != tanh_inputs.end() && graph.node(x.id()).op == IrOp::Param) {
                Expr u(&graph,t->second);
                Expr offset = x - 1.;
                Expr tail = 2.*ir_sigmoid((subtract ? -2. : 2.)*u);
                x = ir_select(offset, subtract ? x-y : x+y, checked(u,offset+tail));
                continue;
            }
            Expr drop = voltage_drop(x,y,subtract);
            x = drop.valid() ? drop : subtract ? x-y : x+y;
        }
    }

    Expr comparison(int depth) {
        Expr x = sum(depth);
        bool less = in.eat('<');
        if (!less && !in.eat('>')) return x;
        bool equal = in.eat('=');
        Expr y = sum(depth);
        Expr drop = voltage_drop(x,y,true);
        if (drop.valid()) return compare(drop,graph.constant(0.),less,equal);
        return compare(x,y,less,equal);
    }

    Expr conjunction(int depth) {
        Expr x = comparison(depth);
        while (in.eat('&')) {
            in.eat('&');
            x = choose(x, truth(comparison(depth)), graph.constant(0.));
            comparisons.emplace_back(x.id(),-1);
        }
        return x;
    }

    Expr expression(int depth) {
        Expr x = conjunction(depth);
        while (in.eat('|')) {
            in.eat('|');
            x = choose(x, graph.constant(1.), truth(conjunction(depth)));
            comparisons.emplace_back(x.id(),-1);
        }
        if (!in.eat('?')) return x;
        Expr yes = expression(depth+1);
        in.require(':');
        return choose(x,yes,expression(depth+1));
    }

    // Equal samples of a saturated guard can hide every root. Partition
    // at zeros of dynamic factors and at folds such as |t-t0|^n, even
    // when a following exponential underflows at all three trial points.
    // Restrict the walk to the guard operands. Ordinary products and
    // smooth non-switching sources need no extra event machinery.
    void factors() {
        if (boundaries.empty()) return;
        Expr zero = graph.constant(0.);
        vector<bool> used(graph.size()), split(graph.size()), phase(graph.size());
        for (const auto& g : boundaries) {
            used[g.positive] = used[g.negative] = true;
            if (g.negative == zero.id()) split[g.positive] = true;
        }
        for (int i=int(graph.size()); i-- > 0;) if (used[i]) {
            const auto& n = graph.node(i);
            for (int j : {n.a,n.b,n.c}) if (j >= 0) used[j] = true;
            auto add = [&](int j) {
                if (split[j]) return;
                split[j] = true;
                knot(Expr(&graph,j),zero);
            };
            // A periodic guard can span whole turns while all three
            // trial samples have the same sign. Watch its argument.
            if ((n.op == IrOp::Sin || n.op == IrOp::Cos || n.op == IrOp::Tan) &&
                n.stage >= Stage::Time && !phase[n.a]) {
                phase[n.a] = true;
                boundaries.push_back({n.a,zero.id(),-1,false,BehaviorLaw::Surface::Phase});
            }
            if (n.op == IrOp::Pow)
                add(graph.node(n.a).op == IrOp::Abs ? graph.node(n.a).a : n.a);
            if (n.op == IrOp::Mul && graph.node(n.a).stage >= Stage::Time &&
                graph.node(n.b).stage >= Stage::Time) {
                add(n.a);
                add(n.b);
            }
        }
    }

    // i = k*ddt(v(p,n)) on that same branch is dQ/dt with Q = k*v.
    // A separate rate coordinate asks the controller to resolve a
    // derivative approaching zero even after all charge has settled.
    // Keep the gain in the graph for instance edits and sensitivities.
    ExprId branch_charge(ExprId result) {
        if (states.size()!=1 || !states[0].differentiate || !boundaries.empty() ||
            !currents.empty() || clock_origin>=0 || dynamic_condition) return kInvalidExpr;
        Expr v(&graph,states[0].input);
        const auto& diff = graph.node(v.id());
        if (diff.op!=IrOp::Sub) return kInvalidExpr;
        const auto& a = graph.node(diff.a);
        const auto& b = graph.node(diff.b);
        if (a.op!=IrOp::Var || b.op!=IrOp::Var || a.index>=int(pins.size()) ||
            b.index>=int(pins.size())) return kInvalidExpr;
        auto p = lower(pins[a.index]), n = lower(pins[b.index]);
        bool reverse = p==lower(pins[1]) && n==lower(pins[0]);
        if (!reverse && !(p==lower(pins[0]) && n==lower(pins[1]))) return kInvalidExpr;
        auto rate = checked(v,graph.var(state_base));
        auto scale = graph.constant(reverse ? -1. : 1.);
        double coefficient = reverse ? -1 : 1;
        while (result!=rate.id()) {
            auto op = graph.node(result);
            if (op.op==IrOp::Neg) {
                scale = -scale;
                coefficient = -coefficient;
                result = op.a;
                continue;
            }
            if (op.op!=IrOp::Mul) return kInvalidExpr;
            if (graph.node(op.a).stage>=Stage::Time) std::swap(op.a,op.b);
            auto factor = graph.node(op.a);
            if (factor.op==IrOp::Const) coefficient *= factor.value;
            else if (factor.op==IrOp::Param && factor.stage==Stage::Instance)
                coefficient *= values[factor.index];
            else return kInvalidExpr;
            scale = scale*Expr(&graph,op.a);
            result = op.b;
        }
        // Active and zero gains retain the general behavioral equation.
        if (!(coefficient>0) || !std::isfinite(coefficient)) return kInvalidExpr;
        PhysicsGraph dst;
        PhysicsGraph::Specialization spec;
        spec.hoist_recip = false;
        auto q = graph.specialize_into(dst,spec,{(scale*(graph.var(0)-graph.var(1))).id()})[0];
        graph = std::move(dst);
        law.id += reverse ? " charge-" : " charge+";
        law.ports.resize(2);
        pins.resize(2);
        return q;
    }

    ExprId bind_states(ExprId result) {
        if (states.empty()) return result;
        PhysicsGraph::Specialization spec;
        spec.hoist_recip = false;
        spec.var_remap.resize(state_base + states.size());
        std::iota(spec.var_remap.begin(),spec.var_remap.end(),0);
        for (size_t i = 0; i < states.size(); ++i) {
            spec.var_remap[state_base+i] = int(law.ports.size());
            law.ports.push_back({"state" + std::to_string(i),true});
        }
        vector<ExprId> indices(graph.size());
        std::iota(indices.begin(),indices.end(),0);
        PhysicsGraph dst;
        auto map = graph.specialize_into(dst,spec,indices);
        graph = std::move(dst);
        for (auto& s : states) {
            s.input = map[s.input];
            s.initial = map[s.initial];
        }
        for (auto& g : boundaries) {
            g.positive = map[g.positive];
            g.negative = map[g.negative];
        }
        return map[result];
    }

    Behavior constitutive(char tag, BehaviorMap* bindings) {
        storage = tag;
        law.id = tag == 'c' ? "Q=" : "Flux=";
        in.require('=');
        remaining = in.text;
        auto result = expression(0);
        law.id += remaining.substr(0,remaining.size()-in.text.size());
        if (dynamic_condition || !boundaries.empty())
            fail("Q and Flux require a smooth function of x without switching conditions", "E_STORAGE");
        if (graph.node(result.id()).stage < Stage::Bias)
            fail("Q and Flux require dependence on x", "E_STORAGE");
        std::optional<double> ic;
        if (!in.empty()) {
            if (lower(in.word()) != "ic") fail("expected ic= after Q or Flux", "E_STORAGE");
            in.require('=');
            ic = value(in.field_value());
        }
        in.finish();
        if (syntax_only) return {};
        return bind_storage(bindings,result.id(),tag == 'l',ic);
    }

    Behavior bind_storage(BehaviorMap* bindings, ExprId root, bool flux,
                          std::optional<double> ic = {}) {
        auto [it, fresh] = bindings->laws.try_emplace(law.id);
        if (fresh) {
            bind_constitutive_law(law,std::move(graph),root,flux);
            it->second = std::make_shared<const PhysicsModel>(std::move(law));
        }
        auto data = std::make_shared<PhysicsDeviceData>();
        data->constitutive = it->second;
        data->model = data->constitutive.get();
        data->params = std::move(values);
        data->reads_temperature = reads_temperature;
        return {std::move(pins),{},std::move(data),ic};
    }

    Behavior read(char tag, BehaviorMap* bindings) {
        syntax_only = !bindings;
        pins.push_back(node(in.name()));
        pins.push_back(node(in.name()));
        auto key = lower(in.word());
        if (tag == 'b' && key != "v" && key != "i")
            fail("B source requires V=expression or I=expression", "E_BEHAVIOR");
        bool voltage = tag == 'e' || (tag == 'b' && key == "v");
        voltage_output = voltage;
        law.id = voltage ? "behavior_v " : "behavior_i ";
        law.ports = {{"p"},{"n"}};
        law.finalize();
        values.push_back(0.); // __temp_k
        if (tag == 'c' || tag == 'l') return constitutive(tag,bindings);
        remaining = in.text;
        Expr result;
        if (key == "table") {
            law.id += "table";
            in.require('{');
            auto x = expression(0);
            in.require('}');
            in.require('=');
            result = table(x, true);
        } else {
            in.require('=');
            result = expression(0);
        }
        in.finish();
        if (syntax_only) return {};
        law.id += remaining;
        // Derived port bindings and continuous thresholds can vary by instance.
        law.id += binding_id;
        ExprId q = !voltage && bindings->branch_charge ? branch_charge(result.id()) : kInvalidExpr;
        if (q>=0) return bind_storage(bindings,q,false);
        ExprId root = bind_states(result.id());
        int branch = voltage ? int(law.ports.size()) : -1;
        if (voltage) law.ports.push_back({"branch",false,true});
        factors();
        bool guarded = !boundaries.empty();
        law.build = BehaviorLaw{std::move(graph),std::move(boundaries),root,branch,dynamic_condition,unlatched_condition,
                                std::move(states),int(pins.size())};
        auto data = std::make_shared<PhysicsDeviceData>();
        // Each instantiated subcircuit needs its own pins and values.
        // Only the equation survives in the graph, so keep one copy
        // per structural ID, exactly as the kernel compiler does.
        auto [it, fresh] = bindings->laws.try_emplace(law.id);
        if (fresh) it->second = std::make_shared<const PhysicsModel>(std::move(law));
        data->behavior = it->second;
        data->model = data->behavior.get();
        data->params = std::move(values);
        data->reads_temperature = reads_temperature;
        data->guarded = guarded;
        data->reads_time = clock_origin >= 0;
        return {std::move(pins),std::move(currents),std::move(data)};
    }
};

} // namespace

Behavior BehaviorMap::read(char tag, Cursor& in, const std::function<string(View)>& node,
                           const std::function<double(View)>& value, bool pi_declared) {
    Expression parser(in,node,value);
    parser.pi_declared = pi_declared;
    return parser.read(tag,this);
}

void check_behavior(char tag, Cursor& in) {
    // Use the same grammar and token checks as an active device. No
    // connected pins, parameter evaluation, table slopes or model binding.
    Expression(in, [](View pin) { return string(pin); }, [](View token) {
        return token.starts_with('{') ? 0. : literal(token,false);
    }).read(tag,nullptr);
}

} // namespace mirch::input
