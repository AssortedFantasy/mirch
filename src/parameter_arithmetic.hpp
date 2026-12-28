#pragma once
#include "deck_source.hpp"
#include <algorithm>
#include <functional>

namespace mirch::input {

// Existing names can contain operator characters. Names like {r-1} are
// always references. For {2*width} or {a/b}, an exact name wins if visible.
inline bool arithmetic_token(View expr, auto declared) {
    if (!expr.starts_with('{') || !expr.ends_with('}')) return false;
    if (expr.find_first_of("( \r\t") != View::npos) return true;
    return expr.find_first_of("*/") != View::npos &&
           !declared(lower(expr.substr(1, expr.size()-2)));
}

// Scalar arithmetic only. Delegate every literal and reference to the
// existing binder so lexical scope, scale rules and edit tracking survive.
// The same parser serves native {(...)} expressions and historical SPICE
// quoted / bare expressions: both are arithmetic over the same atoms.
// Stochastic distribution functions are recognised syntactically but
// rejected at evaluation; a deterministic binder must not draw a random
// value or silently substitute its mean. Callers that resolve parameters
// eagerly may defer a parameter whose definition is such a call, and it
// will still fail if a device or model actually reads it.
inline bool is_identifier(View value) {
    if (value.empty()) return false;
    auto letter = [](char c) { return ('a' <= c && c <= 'z') || ('A' <= c && c <= 'Z'); };
    if (!letter(value.front())) return false;
    for (char c : value)
        if (!letter(c) && !('0' <= c && c <= '9') && c != '_') return false;
    return true;
}

inline bool is_stochastic_name(const string& name) {
    return name == "agauss" || name == "gauss" || name == "unif" || name == "aunif" ||
           name == "bif" || name == "abif" || name == "norm" || name == "anorm";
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

template<class Read>
struct ParameterArithmetic {
    Cursor in;
    Read read;
    // Syntax-only pass: parse the whole expression, checking structure
    // and function names, without evaluating values or domains. This
    // lets a stochastic call be reported as malformed even when its
    // enclosing expression is also malformed.
    bool syntax_only = false;

    double checked(double x) const {
        if (syntax_only) return 0;
        if (!std::isfinite(x)) fail("non-finite parameter arithmetic", "E_PARAM");
        return x;
    }

    // Arity (and function identity) is checked identically in the
    // syntax-only pass and during evaluation, so a wrong-arity call
    // cannot be hidden behind an earlier stochastic failure.
    static void check_arity(const string& name, const vector<double>& args) {
        auto one = [&] {
            if (args.size() != 1)
                fail("function '" + name + "' expects 1 argument", "E_PARAM");
        };
        auto two = [&] {
            if (args.size() != 2)
                fail("function '" + name + "' expects 2 arguments", "E_SYNTAX");
        };
        if (is_stochastic_name(name)) {
            if (args.size() < 2)
                fail("stochastic distribution function '" + name +
                     "' requires at least two arguments", "E_PARAM");
            return;
        }
        if (name == "abs" || name == "sgn" || name == "sqrt" || name == "sqr" ||
            name == "exp" || name == "log" || name == "ln" || name == "log10" ||
            name == "tanh" || name == "atan" || name == "sin" || name == "cos" ||
            name == "tan" || name == "asin" || name == "acos" || name == "sinh" ||
            name == "cosh" || name == "asinh" || name == "acosh" || name == "atanh" ||
            name == "int" || name == "floor" || name == "ceil") return one();
        if (name == "atan2" || name == "pow" || name == "pwr" || name == "hypot") return two();
        if (name == "min" || name == "max") {
            if (args.empty()) fail("function '" + name + "' expects at least 1 argument", "E_PARAM");
            return;
        }
        fail("unknown function '" + name + "' in parameter arithmetic", "E_PARAM");
    }

    double apply(const string& name, const vector<double>& args) {
        check_arity(name, args);
        if (syntax_only) return 0;
        if (is_stochastic_name(name))
            fail("stochastic distribution function '" + name +
                 "' is not supported in deterministic parameter evaluation", "E_STOCHASTIC");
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
        if (name == "pwr") {
            // The reference simulator applies the power to the absolute
            // base (pwr(-2,3) = 8, pwr(-2,0.5) = sqrt(2)).
            return checked(std::pow(std::abs(args[0]), args[1]));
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
        vector<double> args;
        if (!in.eat(')')) {
            for (;;) {
                args.push_back(sum(depth + 1));
                if (in.eat(',')) continue;
                in.require(')');
                break;
            }
        }
        return apply(name, args);
    }

    double atom(int depth) {
        if (depth > 32) fail("arithmetic nesting exceeds 32", "E_PARAM");
        if (in.eat('-')) return -atom(depth+1);
        if (in.eat('+')) return atom(depth+1);
        if (in.eat('(')) {
            double x = sum(depth+1);
            in.require(')');
            return x;
        }
        auto text = in.text;
        auto letter = [](char c) { return ('a' <= c && c <= 'z') || ('A' <= c && c <= 'Z'); };
        auto digit = [](char c) { return '0' <= c && c <= '9'; };
        size_t n = 0;
        if (!text.empty() && letter(text[0])) {
            while (n < text.size() && (letter(text[n]) || digit(text[n]) || text[n] == '_')) ++n;
            string name(text.substr(0, n));
            in.text.remove_prefix(n);
            // A name immediately followed by '(' (after optional space)
            // is a function call, not a parameter reference.
            Cursor peek = in;
            if (!peek.empty() && peek.text.front() == '(')
                return function(lower(name), depth);
            return read("{" + name + "}");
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
        return read(text.substr(0,n));
    }

    double product(int depth) {
        double x = atom(depth);
        for (;;) {
            if (in.eat('*')) x = checked(x * atom(depth));
            else if (in.eat('/')) {
                double y = atom(depth);
                if (!y && !syntax_only) fail("division by zero in parameter arithmetic", "E_PARAM");
                x = checked(y ? x / y : 0);
            } else return x;
        }
    }

    double sum(int depth) {
        double x = product(depth);
        for (;;) {
            if (in.eat('+')) x = checked(x + product(depth));
            else if (in.eat('-')) x = checked(x - product(depth));
            else return x;
        }
    }
};

// Finish checking a deferred expression without evaluating its operands.
// Numeric tokens are still spelling-checked through literal(), so
// incomplete exponents and unknown scales are not accepted here.
inline void syntax_check(View expr, bool legacy) {
    ParameterArithmetic<std::function<double(View)>> parser{
        {expr},
        [legacy](View token) {
            auto digit_or_dot = [](char c) { return ('0' <= c && c <= '9') || c == '.'; };
            if (!token.empty() && (digit_or_dot(token.front()) ||
                ((token.front() == '+' || token.front() == '-') && token.size() > 1 &&
                 digit_or_dot(token[1]))))
                (void)literal(token, legacy);
            return 0.0;
        }};
    parser.syntax_only = true;
    parser.sum(0);
    parser.in.finish();
}

template<class Read>
double expression(View expr, Read read, bool legacy) {
    ParameterArithmetic<Read> parser{{expr}, read};
    try {
        double x = parser.sum(0);
        parser.in.finish();
        return x;
    } catch (const Error& e) {
        // Validate the rest of this exact expression before a binder can
        // defer it. This also covers aliases and nested calls. A {name}
        // reference never needs to be reinterpreted as arithmetic.
        if (e.code == "E_STOCHASTIC") syntax_check(expr, legacy);
        throw;
    }
}

template<class Read>
double arithmetic(View expr, Read read, bool legacy) {
    return expression(expr.substr(1, expr.size() - 2), read, legacy);
}

} // namespace mirch::input
