#include "behavior.hpp"

namespace mirch::input {

bool behavioral(char tag, Cursor in) {
    if (tag == 'b') return true;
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
    PhysicsGraph graph;
    PhysicsModel law;
    Vec values;
    View remaining;
    Map<int> inputs;
    bool reads_temperature = false;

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

    Expr choose(Expr condition, Expr yes, Expr no) {
        return checked(condition, ir_select(condition, yes, no));
    }

    Expr truth(Expr condition) {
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
        double number = letter(name.front()) ? value("{" + string(name) + "}") : value(name);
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
            if (next <= last) fail("TABLE inputs must increase strictly", "E_RANGE");
            in.require(',');
            ys.push_back(scalar());
            if (xs.size() > 1) {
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
        Expr result = ys.back();
        for (size_t i = xs.size()-1; i > 0; --i) {
            Expr slope = (ys[i] - ys[i-1]) / (xs[i] - xs[i-1]);
            Expr segment = ys[i-1] + (x - xs[i-1]) * slope;
            result = ir_select(x < xs[i], segment, result);
        }
        return checked(x, ir_select(x < xs.front(), ys.front(), result));
    }

    Expr call(const string& name, int depth) {
        if (name == "v") return control();
        Expr a = expression(depth);
        if (name == "abs") return ir_abs(a);
        if (name == "tanh") return checked(a, ir_tanh(a));
        if (name == "sqrt") return ir_sqrt(a);
        if (name == "exp") return checked(a, ir_exp(a));
        if (name == "ln") return ir_log(a);
        if (name != "min" && name != "max" && name != "pwr" && name != "limit" &&
            name != "clamp" && name != "if" && name != "table")
            fail("unsupported behavioral function " + name, "E_BEHAVIOR");
        in.require(',');
        if (name == "table") return table(a, false);
        Expr b = expression(depth);
        if (name == "min") return checked(a, checked(b, ir_min(a,b)));
        if (name == "max") return checked(a, checked(b, ir_max(a,b)));
        if (name == "pwr") {
            Expr power = ir_pow(ir_abs(a), b);
            // At x=0, a constant exponent of zero still gives a
            // constant 1. Avoid evaluating the spurious 0 * 0^-1 slope.
            if (graph.node(b.id()).stage < Stage::Bias)
                power = ir_select(b, power, 1.);
            return checked(a, checked(b, power));
        }
        in.require(',');
        Expr c = expression(depth);
        if (name == "if") return choose(a,b,c);
        // Bounds can themselves be rails that exchange order at startup.
        return checked(a, checked(b, checked(c, ir_clamp(a,ir_min(b,c),ir_max(b,c)))));
    }

    Expr atom(int depth) {
        if (depth > 48 || graph.size() > 4096)
            fail("behavioral expression too large or deeply nested", "E_RANGE");
        if (in.eat('-')) return -atom(depth+1);
        if (in.eat('+')) return atom(depth+1);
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
            if (name == "temp") {
                reads_temperature = true;
                return graph.param(law.temp_k_param, Stage::Temperature) - 273.15;
            }
        }
        return parameter(start, word);
    }

    Expr product(int depth) {
        Expr x = atom(depth);
        for (;;) {
            if (in.eat('*')) x = x * atom(depth);
            else if (in.eat('/')) {
                Expr y = atom(depth);
                x = checked(y, x / y);
            }
            else return x;
        }
    }

    Expr sum(int depth) {
        Expr x = product(depth);
        for (;;) {
            if (in.eat('+')) x = x + product(depth);
            else if (in.eat('-')) x = x - product(depth);
            else return x;
        }
    }

    Expr comparison(int depth) {
        Expr x = sum(depth);
        bool less = in.eat('<');
        if (!less && !in.eat('>')) return x;
        bool equal = in.eat('=');
        Expr y = sum(depth);
        Expr test = less ? (equal ? x <= y : x < y) : (equal ? x >= y : x > y);
        return checked(x, checked(y, test));
    }

    Expr conjunction(int depth) {
        Expr x = comparison(depth);
        while (in.eat('&')) {
            in.eat('&');
            x = choose(x, truth(comparison(depth)), graph.constant(0.));
        }
        return x;
    }

    Expr expression(int depth) {
        Expr x = conjunction(depth);
        while (in.eat('|')) {
            in.eat('|');
            x = choose(x, graph.constant(1.), truth(conjunction(depth)));
        }
        if (!in.eat('?')) return x;
        Expr yes = expression(depth+1);
        in.require(':');
        return choose(x,yes,expression(depth+1));
    }

    Behavior read(char tag, BehaviorMap& bindings) {
        pins.push_back(node(in.name()));
        pins.push_back(node(in.name()));
        auto key = lower(in.word());
        if (tag == 'b' && key != "v" && key != "i")
            fail("B source requires V=expression or I=expression", "E_BEHAVIOR");
        bool voltage = tag == 'e' || (tag == 'b' && key == "v");
        law.id = voltage ? "behavior_v " : "behavior_i ";
        law.ports = {{"p"},{"n"}};
        law.finalize();
        values.push_back(0.); // __temp_k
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
        law.id += remaining;
        int branch = voltage ? int(pins.size()) : -1;
        if (voltage) law.ports.push_back({"branch",false,true});
        law.build = [source=std::move(graph), root=result.id(), branch](PhysicsBuilder& b) {
            auto& dst = *b.var(0).graph();
            PhysicsGraph::Specialization spec;
            spec.hoist_recip = false;
            Expr output(&dst,source.specialize_into(dst,spec,{root})[0]);
            if (branch < 0) {
                b.add_branch_F(0,1,output);
            } else {
                b.add_branch_F(0,1,b.var(branch));
                b.add_F(branch,b.var(0)-b.var(1)-output);
            }
        };
        auto data = std::make_shared<PhysicsDeviceData>();
        // Each instantiated subcircuit needs its own pins and values.
        // Only the equation survives in the graph, so keep one copy
        // per structural ID, exactly as the kernel compiler does.
        auto [it, fresh] = bindings.laws.try_emplace(law.id);
        if (fresh) it->second = std::make_shared<const PhysicsModel>(std::move(law));
        data->behavior = it->second;
        data->model = data->behavior.get();
        data->params = std::move(values);
        data->reads_temperature = reads_temperature;
        return {std::move(pins),std::move(data)};
    }
};

} // namespace

Behavior BehaviorMap::read(char tag, Cursor& in, const std::function<string(View)>& node,
                           const std::function<double(View)>& value) {
    return Expression(in,node,value).read(tag,*this);
}

} // namespace mirch::input
