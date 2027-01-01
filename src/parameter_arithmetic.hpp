#pragma once
#include "deck_source.hpp"
#include "statistical.hpp"
#include <algorithm>
#include <functional>
#include <type_traits>
#include <unordered_set>

namespace mirch::input {

// Existing names can contain operator characters. An exact declaration
// wins for {r-1}, {2*width} and {a/b}. Parentheses force arithmetic.
inline bool arithmetic_token(View expr, auto declared) {
    if (!expr.starts_with('{') || !expr.ends_with('}')) return false;
    if (expr.find_first_of("( \r\t") != View::npos) return true;
    auto body = expr.substr(1, expr.size() - 2);
    return (body.find_first_of("+-*/%^!<>=&|?:") != View::npos ||
            body.find_first_of(".0123456789") == 0) && !declared(lower(body));
}

// Scalar arithmetic only. Delegate references to the existing binder
// so lexical scope and edit tracking survive. Use the deck's literal rules.
// The same parser serves native {(...)} expressions and historical SPICE
// quoted / bare expressions: both are arithmetic over the same atoms.
// Distribution calls are syntax checked even when deferred. Only a seeded
// binding may sample an active call.
inline bool is_identifier(View value) {
    if (value.empty()) return false;
    auto letter = [](char c) { return ('a' <= c && c <= 'z') || ('A' <= c && c <= 'Z'); };
    if (!letter(value.front()) && value.front() != '_') return false;
    for (char c : value)
        if (!letter(c) && !('0' <= c && c <= '9') && c != '_') return false;
    return true;
}

inline bool is_stochastic_name(const string& name) {
    return name == "agauss" || name == "gauss" || name == "unif" || name == "aunif" ||
           name == "limit" || name == "bif" || name == "abif" || name == "norm" || name == "anorm";
}

// True when the token is made only of digits, dots, exponent signs
// and scale letters, starting like a number. Such a token is a
// numeric literal (possibly malformed, e.g. 1e+3.2) and must be
// reported by literal() rather than parsed as an expression.
inline bool is_numeric_shaped(View value) {
    if (value.empty()) return false;
    auto digit_or_dot = [](char c) { return ('0' <= c && c <= '9') || c == '.'; };
    if (!digit_or_dot(value.front()) &&
        !((value.front() == '+' || value.front() == '-') && value.size() > 1 && digit_or_dot(value[1])))
        return false;
    for (size_t i = 0; i < value.size(); ++i) {
        char c = value[i];
        if (digit_or_dot(c) || ('a' <= c && c <= 'z') || ('A' <= c && c <= 'Z')) continue;
        // A sign is a numeric sign only at the start or as an
        // exponent sign; anywhere else the token is an expression.
        if ((c == '+' || c == '-') && (i == 0 || value[i - 1] == 'e' || value[i - 1] == 'E')) continue;
        return false;
    }
    return true;
}

struct ScalarFunction {
    Line line;
    vector<string> formals;
    View body;
};

using Functions = Map<ScalarFunction>;

inline void declare_function(Functions& functions, const Line& line, Cursor& in) {
    auto identifier = [&] {
        string name = lower(in.name());
        if (!is_identifier(name))
            fail("invalid .func identifier " + name, "E_PARAM");
        return name;
    };
    auto name = identifier();
    if (name == "if" || name == "ternary_fcn" || is_stochastic_name(name))
        fail("reserved function name " + name, "E_PARAM");
    ScalarFunction fn{line, {}, {}};
    in.require('(');
    if (!in.eat(')')) {
        do {
            auto arg = identifier();
            if (std::find(fn.formals.begin(), fn.formals.end(), arg) != fn.formals.end())
                fail("duplicate argument " + arg + " to " + name, "E_DUPLICATE");
            fn.formals.push_back(std::move(arg));
        } while (in.eat(','));
        in.require(')');
    }
    in.eat('=');
    auto body = in.field_value();
    if (!body.starts_with('{') && !body.starts_with('\''))
        fail("expected .func " + name + "(...) {expression}", "E_PARAM");
    fn.body = body.substr(1, body.size() - 2);
    if (!functions.emplace(name, std::move(fn)).second)
        fail("duplicate function " + name, "E_DUPLICATE");
}

// Native bodies use definition scope. Expanded calls use the caller's scope.
// A new instance supplies its own read callback, even for the same body.
struct FunctionScope {
    const Functions& definitions;
    std::function<double(View, int)> read;
    const FunctionScope* parent = nullptr;
};

struct ParameterArithmetic {
    struct Validation {
        std::function<bool(const string&)> declared;
        std::unordered_set<const ScalarFunction*> done;
    };
    struct Evaluation {
        bool legacy;
        int parameter_depth;
        unsigned calls = 0;
        Validation* validation = nullptr;
    };
    Cursor in;
    const FunctionScope& scope;
    Evaluation& evaluation;
    // Syntax-only pass: parse the whole expression, checking structure
    // and function names, without evaluating values or domains. This
    // lets a stochastic call be reported as malformed even when its
    // enclosing expression is also malformed.
    bool syntax_only = false;
    const ScalarFunction* definition = nullptr;
    const vector<double>* arguments = nullptr;
    const ParameterArithmetic* caller = nullptr;
    const vector<View>* actuals = nullptr;

    bool eat(View op) {
        if (in.empty() || !in.text.starts_with(op)) return false;
        in.text.remove_prefix(op.size());
        return true;
    }

    // Always parse both arms, including literal spelling and arity. Only
    // the selected arm can read a parameter, draw or trigger a domain error.
    double branch(bool active, auto parse) {
        bool saved = syntax_only;
        syntax_only = saved || !active;
        double value = parse();
        syntax_only = saved;
        return value;
    }

    double checked(double x) const {
        if (syntax_only) return 0;
        if (!std::isfinite(x)) fail("non-finite parameter arithmetic", "E_PARAM");
        return x;
    }

    // Arity (and function identity) is checked identically in the
    // syntax-only pass and during evaluation, so a wrong-arity call
    // cannot be hidden behind an earlier stochastic failure.
    void check_arity(const string& name, const vector<double>& args) const {
        auto one = [&] {
            if (args.size() != 1)
                fail("function '" + name + "' expects 1 argument", "E_PARAM");
        };
        auto two = [&] {
            if (args.size() != 2)
                fail("function '" + name + "' expects 2 arguments", "E_SYNTAX");
        };
        if (name == "limit") {
            // ngspice 47 samples using the first and last arguments.
            if ((evaluation.legacy || statistics::current.ngspice47) && args.size() == 3)
                fail("ambiguous three-argument limit in --legacy or --sampling ngspice47. "
                     "Use clamp(x,a,b) for clipping or limit(nominal,variation) for sampling", "E_SYNTAX");
            if (args.size() != 2 && args.size() != 3)
                fail("use limit(nominal,variation) for sampling or limit(x,a,b) for clipping", "E_SYNTAX");
            return;
        }
        if (is_stochastic_name(name)) {
            if (args.size() < 2)
                fail("stochastic distribution function '" + name +
                     "' requires at least two arguments", "E_PARAM");
            if ((name == "agauss" || name == "gauss") && args.size() != 3)
                fail("function '" + name + "' expects 3 arguments", "E_PARAM");
            if (name == "unif" || name == "aunif") two();
            return;
        }
        if (name == "abs" || name == "sgn" || name == "sqrt" || name == "sqr" ||
            name == "exp" || name == "log" || name == "ln" || name == "log10" ||
            name == "tanh" || name == "atan" || name == "sin" || name == "cos" ||
            name == "tan" || name == "asin" || name == "acos" || name == "sinh" ||
            name == "cosh" || name == "asinh" || name == "acosh" || name == "atanh" ||
            name == "int" || name == "floor" || name == "ceil") return one();
        if (name == "atan2" || name == "pow" || name == "pwr" || name == "pwrs" || name == "hypot") return two();
        if (name == "clamp") {
            if (args.size() != 3) fail("function '" + name + "' expects 3 arguments", "E_PARAM");
            return;
        }
        if (name == "min" || name == "max") {
            if (args.empty()) fail("function '" + name + "' expects at least 1 argument", "E_PARAM");
            return;
        }
        fail("unknown function '" + name + "' in parameter arithmetic", "E_PARAM");
    }

    double apply(const string& name, const vector<double>& args) {
        check_arity(name, args);
        if (syntax_only) return 0;
        // Three-argument LIMIT is deterministic even in a seeded binding.
        if (name == "clamp" || (name == "limit" && args.size() == 3))
            return std::clamp(args[0], std::min(args[1], args[2]), std::max(args[1], args[2]));
        if (is_stochastic_name(name)) return checked(statistics::sample(name, args));
        if (name == "abs") { return checked(std::abs(args[0])); }
        if (name == "sgn") { return args[0] > 0 ? 1 : args[0] < 0 ? -1 : 0; }
        if (name == "sqrt") {
            if (args[0] < 0) fail("sqrt of a negative value in parameter arithmetic", "E_PARAM");
            return checked(std::sqrt(args[0]));
        }
        if (name == "sqr") { return checked(args[0] * args[0]); }
        if (name == "exp") { return checked(std::exp(args[0])); }
        if (name == "log" || name == "ln") {
            if (!(args[0] > 0)) fail("log of a non-positive value in parameter arithmetic", "E_PARAM");
            return checked(std::log(args[0]));
        }
        if (name == "log10") {
            if (!(args[0] > 0)) fail("log10 of a non-positive value in parameter arithmetic", "E_PARAM");
            return checked(std::log10(args[0]));
        }
        if (name == "tanh") { return checked(std::tanh(args[0])); }
        if (name == "atan") { return checked(std::atan(args[0])); }
        if (name == "atan2") { return checked(std::atan2(args[0], args[1])); }
        if (name == "sin") { return checked(std::sin(args[0])); }
        if (name == "cos") { return checked(std::cos(args[0])); }
        if (name == "tan") { return checked(std::tan(args[0])); }
        if (name == "asin") {
            if (std::abs(args[0]) > 1) fail("asin argument outside [-1, 1] in parameter arithmetic", "E_PARAM");
            return checked(std::asin(args[0]));
        }
        if (name == "acos") {
            if (std::abs(args[0]) > 1) fail("acos argument outside [-1, 1] in parameter arithmetic", "E_PARAM");
            return checked(std::acos(args[0]));
        }
        if (name == "sinh") { return checked(std::sinh(args[0])); }
        if (name == "cosh") { return checked(std::cosh(args[0])); }
        if (name == "asinh") { return checked(std::asinh(args[0])); }
        if (name == "acosh") {
            if (args[0] < 1) fail("acosh argument below 1 in parameter arithmetic", "E_PARAM");
            return checked(std::acosh(args[0]));
        }
        if (name == "atanh") {
            if (std::abs(args[0]) >= 1) fail("atanh argument outside (-1, 1) in parameter arithmetic", "E_PARAM");
            return checked(std::atanh(args[0]));
        }
        if (name == "int") { return checked(std::trunc(args[0])); }
        if (name == "floor") { return checked(std::floor(args[0])); }
        if (name == "ceil") { return checked(std::ceil(args[0])); }
        if (name == "pow") {
            // True power: the sign follows the base for integer
            // exponents and a negative base with a fractional exponent
            // is an error (ngspice 42: pow(-2,3) = -8).
            if (args[0] < 0 && args[1] != std::trunc(args[1]))
                fail("pow of a negative base with a fractional exponent in parameter arithmetic", "E_PARAM");
            return checked(std::pow(args[0], args[1]));
        }
        if (name == "pwr" || name == "pwrs") {
            double magnitude = checked(std::pow(std::abs(args[0]), args[1]));
            if (name == "pwr") return magnitude;
            // PWRS(x,0) is sgn(x), including zero at the origin.
            return args[0] < 0 ? -magnitude : args[0] > 0 ? magnitude : 0;
        }
        if (name == "min") {
            return checked(*std::min_element(args.begin(), args.end()));
        }
        if (name == "max") {
            return checked(*std::max_element(args.begin(), args.end()));
        }
        if (name == "hypot") { return checked(std::hypot(args[0], args[1])); }
        fail("unknown function '" + name + "' in parameter arithmetic", "E_PARAM");
    }

    double function(const string& name, int depth) {
        // in is positioned at '(' after the name has been consumed.
        in.require('(');
        if (name == "if" || name == "ternary_fcn") {
            double test = conditional(depth + 1);
            in.require(',');
            double x = choice(test, ',', depth);
            in.require(')');
            return x;
        }
        // ngspice expands .func arguments by occurrence. Capture the
        // caller expression so two uses of a draw stay independent and
        // an unused branch does not force a sample.
        const FunctionScope* env = &scope;
        while (env && !env->definitions.contains(name)) env = env->parent;
        bool defer = env && !syntax_only && statistics::current.ngspice47;
        vector<View> actual;
        vector<double> args;
        if (!in.eat(')')) {
            for (;;) {
                auto start = in.text;
                args.push_back(branch(!defer,[&]{ return conditional(depth + 1); }));
                if (defer) actual.push_back(start.substr(0,start.size()-in.text.size()));
                if (in.eat(',')) continue;
                in.require(')');
                break;
            }
        }
        if (env) {
            const auto& fn = env->definitions.at(name);
            try {
                if (args.size() != fn.formals.size())
                    fail("expects " + std::to_string(fn.formals.size()) +
                         (fn.formals.size() == 1 ? " argument" : " arguments") +
                         ", received " + std::to_string(args.size()), "E_PARAM");
                auto check = evaluation.validation;
                if (syntax_only && (!check || env != &scope || check->done.contains(&fn))) return 0;
                for (const auto* frame = this; frame; frame = frame->caller)
                    if (frame->definition == &fn) fail("cyclic function definition", "E_PARAM");
                // Even a small acyclic set of functions can expand exponentially.
                if (!syntax_only && ++evaluation.calls > 65536)
                    fail("more than 65536 function calls in one expression", "E_PARAM");
                ParameterArithmetic body{{fn.body}, defer ? scope : *env, evaluation, syntax_only,
                                         &fn, &args, this};
                if (defer) body.actuals = &actual;
                double result = body.finish(depth + 1);
                if (check) check->done.insert(&fn);
                return result;
            } catch (const Error& e) {
                throw Error(e.code, fn.line.origin() + " function " + name + " " +
                            e.what() + fn.line.file->parent);
            }
        }
        return apply(name, args);
    }

    // Checked wrapper sensitivities replay just this arithmetic grammar
    // with dual numbers. Keep the SPICE literal rules and power grouping
    // identical. The tangent reader admits a few pure built-ins. Never
    // replay a user function, random draw or conditional in this pass.
    template<class Read>
    using Result = std::invoke_result_t<const Read&, const string&>;
    template<class Read>
    static constexpr bool scalar = std::is_same_v<Result<Read>, double>;

    template<class Read>
    Result<Read> atom(int depth, const Read& read) {
        if (depth > 32) fail("arithmetic nesting exceeds 32", "E_PARAM");
        if (in.eat('!')) {
            if constexpr (scalar<Read>) return !atom(depth+1, read);
            else fail("unsupported SPICE derivative for logical negation", "E_SENSITIVITY");
        }
        if (in.eat('(')) {
            Result<Read> x;
            if constexpr (scalar<Read>) x = conditional(depth+1);
            else x = sum(depth+1, read);
            in.require(')');
            return x;
        }
        auto text = in.text;
        auto letter = [](char c) { return ('a' <= c && c <= 'z') || ('A' <= c && c <= 'Z'); };
        auto digit = [](char c) { return '0' <= c && c <= '9'; };
        size_t n = 0;
        if (!text.empty() && (letter(text[0]) || text[0] == '_')) {
            while (n < text.size() && (letter(text[n]) || digit(text[n]) || text[n] == '_')) ++n;
            string name(text.substr(0, n));
            in.text.remove_prefix(n);
            // A name immediately followed by '(' (after optional space)
            // is a function call, not a parameter reference.
            Cursor peek = in;
            if (!peek.empty() && peek.text.front() == '(') {
                if constexpr (scalar<Read>) return function(lower(name), depth);
                else {
                    auto key = lower(name);
                    read.require_builtin(key);
                    in.require('(');
                    vector<Result<Read>> args;
                    do { args.push_back(sum(depth + 1, read)); } while (in.eat(','));
                    in.require(')');
                    return Result<Read>::builtin(key, args);
                }
            }
            return read(name);
        }
        // Mantissa: digits with at most one dot. A second dot must
        // terminate the number (expression() then rejects the rest)
        // instead of being swallowed and passed back unchanged.
        bool seen_digit = false, seen_dot = false;
        while (n < text.size() && (digit(text[n]) || text[n] == '.')) {
            if (text[n] == '.') {
                if (seen_dot) break;
                seen_dot = true;
            } else seen_digit = true;
            ++n;
        }
        if (!seen_digit) fail("expected a literal, name or parenthesized expression", "E_PARAM");
        if (n < text.size() && (text[n] == 'e' || text[n] == 'E')) {
            ++n;
            if (n < text.size() && (text[n] == '+' || text[n] == '-')) ++n;
            while (n < text.size() && digit(text[n])) ++n;
        }
        while (n < text.size() && letter(text[n])) ++n;
        in.text.remove_prefix(n);
        return literal(text.substr(0,n), evaluation.legacy);
    }

    // ngspice parameter powers use the magnitude of the base, group
    // left to right and bind more tightly than a leading sign. A sign
    // on an exponent applies to that operand only.
    template<class Read>
    Result<Read> factor(int depth, const Read& read, bool powers = true) {
        if (depth > 32) fail("arithmetic nesting exceeds 32", "E_PARAM");
        if (in.eat('-')) return -factor(depth + 1, read, powers);
        if (in.eat('+')) return factor(depth + 1, read, powers);
        auto x = atom(depth, read);
        while (powers && (in.eat('^') || eat("**"))) {
            auto y = factor(depth + 1, read, false);
            if constexpr (scalar<Read>) {
                if (!syntax_only) x = checked(std::pow(std::abs(x), y));
            } else x = x.power(y);
        }
        return x;
    }

    template<class Number>
    Number checked(Number x) const { return x.checked(); }

    template<class Read>
    Result<Read> product(int depth, const Read& read) {
        auto x = factor(depth, read);
        for (;;) {
            if (in.eat('*')) x = checked(x * factor(depth, read));
            else if (in.eat('/')) {
                auto y = factor(depth, read);
                if constexpr (scalar<Read>) {
                    if (!y && !syntax_only) fail("division by zero in parameter arithmetic", "E_PARAM");
                    x = checked(y ? x / y : 0);
                } else x = (x / y).checked();
            } else if (in.eat('%')) {
                if constexpr (scalar<Read>) {
                    double y = factor(depth, read);
                    if (!y && !syntax_only) fail("remainder by zero in parameter arithmetic", "E_PARAM");
                    x = checked(y ? std::fmod(x, y) : 0);
                } else fail("unsupported SPICE derivative for remainder", "E_SENSITIVITY");
            } else return x;
        }
    }

    template<class Read>
    Result<Read> sum(int depth, const Read& read) {
        auto x = product(depth, read);
        for (;;) {
            if (in.eat('+')) x = checked(x + product(depth, read));
            else if (in.eat('-')) x = checked(x - product(depth, read));
            else return x;
        }
    }

    double sum(int depth) {
        return sum(depth, [&](const string& name) {
            if (definition) {
                auto key = lower(name);
                for (size_t i = 0; i < definition->formals.size(); ++i) {
                    if (definition->formals[i] != key) continue;
                    if (syntax_only) return 0.;
                    if (!actuals) return (*arguments)[i];
                    auto argument = *caller;
                    argument.in = Cursor{(*actuals)[i]};
                    return argument.finish(depth+1);
                }
                if (evaluation.validation && !evaluation.validation->declared(key))
                    fail("undefined parameter " + key, "E_PARAM");
            }
            if (syntax_only) return 0.;
            return scope.read("{" + name + "}", evaluation.parameter_depth);
        });
    }

    double comparison(int depth) {
        double x = sum(depth);
        for (;;) {
            if (eat("<=")) x = x <= sum(depth);
            else if (eat(">=")) x = x >= sum(depth);
            else if (eat("!=") || eat("<>")) x = x != sum(depth);
            else if (eat("==")) x = x == sum(depth);
            else if (in.eat('<')) x = x < sum(depth);
            else if (in.eat('>')) x = x > sum(depth);
            else return x;
        }
    }

    double conjunction(int depth) {
        double x = comparison(depth);
        while (eat("&&")) {
            double y = branch(x, [&] { return comparison(depth); });
            x = x && y;
        }
        return x;
    }

    double choice(double test, char separator, int depth) {
        auto operand = [&] { return conditional(depth + 1); };
        double yes = branch(test, operand);
        in.require(separator);
        double no = branch(!test, operand);
        return test ? yes : no;
    }

    double conditional(int depth) {
        double x = conjunction(depth);
        while (eat("||")) {
            double y = branch(!x, [&] { return conjunction(depth); });
            x = x || y;
        }
        return in.eat('?') ? choice(x, ':', depth) : x;
    }

    double finish(int depth = 0) {
        double x = conditional(depth);
        in.finish();
        return x;
    }
};

// Finish checking a deferred expression without evaluating its operands.
inline void syntax_check(View expr, bool legacy, const FunctionScope& scope) {
    ParameterArithmetic::Evaluation eval{legacy, 0};
    ParameterArithmetic parser{{expr}, scope, eval, true};
    parser.finish();
}

// Traverse each scope's call graph once. Outer definitions have already
// been checked against their own parameters. Forward references are fine,
// even a dormant cycle is an error, and no parameter values are evaluated.
inline void validate_functions(const FunctionScope& scope, bool legacy, auto declared) {
    if (scope.definitions.empty()) return;
    ParameterArithmetic::Validation check{declared, {}};
    ParameterArithmetic::Evaluation eval{legacy, 0, 0, &check};
    for (const auto& [name, fn] : scope.definitions) {
        if (check.done.contains(&fn)) continue;
        try {
            ParameterArithmetic parser{{fn.body}, scope, eval, true, &fn};
            parser.finish();
            check.done.insert(&fn);
        } catch (const Error& e) {
            throw Error(e.code, fn.line.origin() + " function " + name + " " +
                        e.what() + fn.line.file->parent);
        }
    }
}

inline double expression(View expr, const FunctionScope& scope, bool legacy, int depth) {
    ParameterArithmetic::Evaluation eval{legacy, depth};
    ParameterArithmetic parser{{expr}, scope, eval};
    try {
        return parser.finish();
    } catch (const Error& e) {
        // Validate the rest of this exact expression before a binder can
        // defer it. This also covers aliases and nested calls.
        if (e.code == "E_STOCHASTIC") syntax_check(expr, legacy, scope);
        throw;
    }
}

} // namespace mirch::input
