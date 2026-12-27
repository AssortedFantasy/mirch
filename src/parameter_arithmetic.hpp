#pragma once
#include "deck_source.hpp"

namespace mirch::input {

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
            return read("{" + string(text.substr(0,n)) + "}");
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
    if (!expr.ends_with(")}")) fail("expected {(expression)}", "E_PARAM");
    ParameterArithmetic<Read> parser{{expr.substr(2, expr.size()-4)}, read};
    double x = parser.sum(0);
    parser.in.finish();
    return x;
}

} // namespace mirch::input
