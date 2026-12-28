#pragma once
#include "deck_source.hpp"
#include <algorithm>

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
template<class Read>
struct ParameterArithmetic {
    Cursor in;
    Read read;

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
            in.text.remove_prefix(n);
            auto name = text.substr(0,n);
            if (!in.eat('(')) return read("{" + string(name) + "}");
            auto fn = lower(name);
            if (fn != "abs" && fn != "sqrt" && fn != "min" && fn != "max" && fn != "pwr")
                fail("unknown scalar function " + fn, "E_PARAM");
            double x = sum(depth+1);
            if (fn == "abs" || fn == "sqrt") {
                in.require(')');
                return fn == "abs" ? std::abs(x) : checked(std::sqrt(x));
            }
            in.require(',');
            double y = sum(depth+1);
            in.require(')');
            if (fn == "min") return std::min(x, y);
            if (fn == "max") return std::max(x, y);
            // SPICE PWR uses the magnitude even for an odd integer exponent.
            return checked(std::pow(std::abs(x), y));
        }
        while (n < text.size() && (digit(text[n]) || text[n] == '.')) ++n;
        if (!n) fail("expected a literal, name or parenthesized expression", "E_PARAM");
        if (n < text.size() && (text[n] == 'e' || text[n] == 'E')) {
            ++n;
            if (n < text.size() && (text[n] == '+' || text[n] == '-')) ++n;
            while (n < text.size() && digit(text[n])) ++n;
        }
        while (n < text.size() && letter(text[n])) ++n;
        in.text.remove_prefix(n);
        return read(text.substr(0,n));
    }

    static double checked(double x) {
        if (!std::isfinite(x)) fail("non-finite parameter arithmetic", "E_PARAM");
        return x;
    }

    double product(int depth) {
        double x = atom(depth);
        for (;;) {
            if (in.eat('*')) x = checked(x * atom(depth));
            else if (in.eat('/')) {
                double y = atom(depth);
                if (!y) fail("division by zero in parameter arithmetic", "E_PARAM");
                x = checked(x / y);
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

template<class Read>
double arithmetic(View expr, Read read) {
    ParameterArithmetic<Read> parser{{expr.substr(1, expr.size()-2)}, read};
    double x = parser.sum(0);
    parser.in.finish();
    return x;
}

} // namespace mirch::input
