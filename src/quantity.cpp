#include "error.hpp"
#include "mi_ast.hpp"
#include "wide_float.hpp"

#include <charconv>
#include <cmath>
#include <limits>

namespace mirch::mi {
namespace {
using View = std::string_view;
struct Unit { View name; Dimension dim; };
constexpr Unit symbols[] = {
    {"V", voltage_dim}, {"A", current_dim}, {"s", time_dim}, {"m", length_dim},
    {"Hz", frequency_dim}, {"Ohm", resistance_dim}, {"S", conductance_dim},
    {"F", capacitance_dim}, {"H", inductance_dim}, {"W", power_dim}, {"J", energy_dim},
    {"K", temperature_dim}, {"C", charge_dim}, {"Ω", resistance_dim},
};
constexpr std::pair<View,int> prefixes[] = {
    {"a",-18}, {"f",-15}, {"p",-12}, {"n",-9}, {"u",-6}, {"µ",-6}, {"μ",-6},
    {"m",-3}, {"k",3}, {"M",6}, {"G",9}, {"T",12}
};

[[noreturn]] void invalid(const string& message) { throw Error("E_UNIT", message); }

// Keep powers small so even repeated exponentiation is checked before
// intermediate integer arithmetic can overflow.
Dimension combine(Dimension a, Dimension b, int factor) {
    auto add = [factor](int x, int y) {
        auto z = x + static_cast<long long>(factor) * y;
        if (z < -128 || z > 128) invalid("unit exponent outside [-128, 128]");
        return static_cast<int>(z);
    };
    return {add(a.volts,b.volts), add(a.amps,b.amps),
            add(a.seconds,b.seconds), add(a.metres,b.metres), add(a.kelvins,b.kelvins)};
}

struct Scaled { Dimension dim{}; int exponent = 0; };

Scaled symbol(View word) {
    for (auto unit : symbols) if (word == unit.name) return {unit.dim};
    for (auto [prefix, power] : prefixes) {
        if (!word.starts_with(prefix)) continue;
        if (word == prefix)
            invalid("'" + string(word) + "' is a prefix. Supply a full unit such as " +
                    string(prefix) + "F, " + string(prefix) + "s or " + string(prefix) + "Ohm");
        for (auto unit : symbols)
            if (word.substr(prefix.size()) == unit.name) return {unit.dim, power};
    }
    invalid("unknown unit '" + string(word) +
            "'. Use case-sensitive SI symbols such as mV, MOhm, fF or ns");
}

bool digit(char c) { return c >= '0' && c <= '9'; }

int exponent(View& text) {
    auto digits = text;
    if (text.starts_with('+') || text.starts_with('-')) text.remove_prefix(1);
    if (text.empty() || !digit(text.front())) invalid("expected an integer exponent");
    if (digits.starts_with('+')) digits.remove_prefix(1);
    int x = 0;
    const auto end = text.data()+text.size();
    auto [p, ec] = std::from_chars(digits.data(), end, x);
    if (ec != std::errc()) invalid("exponent out of range");
    text = View(p, end);
    return x;
}

Scaled units(View text) {
    if (text.empty()) return {};
    if (!text.starts_with('[')) return symbol(text);
    if (!text.ends_with(']')) invalid("expected closing ']' after compound unit");
    text = text.substr(1, text.size()-2);
    Scaled result;
    int sign = 1;
    for (;;) {
        auto name = text.substr(0, text.find_first_of("*/^"));
        if (name.empty()) invalid("expected a unit in brackets");
        Scaled u = name == "1" ? Scaled{} : symbol(name);
        text.remove_prefix(name.size());
        int power = 1;
        if (text.starts_with('^')) {
            text.remove_prefix(1);
            power = exponent(text);
            if (power < -16 || power > 16) invalid("unit power outside [-16, 16]");
        }
        result.dim = combine(result.dim, u.dim, sign * power);
        result.exponent += sign * power * u.exponent;
        if (result.exponent < -10000 || result.exponent > 10000) invalid("prefix exponent out of range");
        if (text.empty()) return result;
        if (!text.starts_with('*') && !text.starts_with('/')) invalid("expected '*' or '/' between units");
        sign = text.front() == '/' ? -1 : 1;
        text.remove_prefix(1);
    }
}

#if LDBL_MANT_DIG == DBL_MANT_DIG
// On Apple Silicon long double has no extra bits. Keep a second word
// during expression evaluation only. Widening the window by even one
// ulp would also admit a genuinely late sample.
struct Guard {
    double hi, lo = 0;
    static Guard sum(double a, double b) {
        double s = a+b;
        return {s, detail::add_tail(a,b,s)};
    }
    Guard operator+(Guard b) const {
        Guard s = sum(hi,b.hi);
        return sum(s.hi,s.lo+(lo+b.lo));
    }
    Guard operator-() const { return {-hi,-lo}; }
    Guard operator*(Guard b) const {
        double p = hi*b.hi;
        return sum(p,std::fma(hi,b.hi,-p)+(hi*b.lo+lo*b.hi));
    }
    Guard operator/(Guard b) const {
        double q = hi/b.hi;
        Guard r = *this + -(b*Guard{q});
        return sum(q,r.hi/b.hi);
    }
    Guard power(int n) const {
        Guard base = *this, result{1};
        if (n < 0) base = result/base;
        for (int i=0; i<std::abs(n); ++i) result = result*base;
        return result;
    }
};

// Reconstruct the low word without changing the correctly rounded
// from_chars result. Limit work on long decimals and avoid large powers
// of ten in intermediates, including for subnormal literals.
double literal_tail(View digits, long long scale, double rounded) {
    if (!rounded) return 0;
    Guard x{0};
    bool fraction = false;
    for (char c : digits) {
        if (c == '-') continue;
        if (c == '.') { fraction = true; continue; }
        if (fraction) --scale;
        if (x.hi >= 1e34) ++scale;
        else x = x*Guard{10}+Guard{double(c-'0')};
    }
    while (scale >= 16) { x = x*Guard{1e16}; scale -= 16; }
    while (scale <= -16) { x = x/Guard{1e16}; scale += 16; }
    if (scale) x = x*Guard{10}.power(int(scale));
    if (digits.front() == '-') x = -x;
    double tail = (x.hi-rounded)+x.lo;
    return std::isfinite(tail) ? tail : 0;
}
#endif

struct Factors { long double left = 1, right = 1; };
Quantity arithmetic(const Expr& expr, Quantity a, Quantity b, Factors* factors) {
    auto& op = expr.text;
    Dimension dim;
    long double x;
    if (op == "+" || op == "-") {
        require(b, a.dim, "right operand of " + op);
        dim = a.dim;
        x = op == "+" ? a.wide + b.wide : a.wide - b.wide;
        if (factors && op == "-") factors->right = -1;
    } else if (op == "*") {
        dim = combine(a.dim, b.dim, 1);
        x = a.wide * b.wide;
        if (factors) *factors = {b.wide,a.wide};
    } else if (op == "/") {
        if (b.wide == 0) throw Error("E_RANGE", "division by zero");
        dim = combine(a.dim, b.dim, -1);
        x = a.wide / b.wide;
        if (factors) *factors = {1/b.wide,-x/b.wide};
    } else if (op == "^") {
        double n = require(b, scalar_dim, "exponent");
        if (n != std::trunc(n) || std::abs(n) > 16) invalid("power must be an integer in [-16, 16]");
        if (!a.wide && n <= 0) throw Error("E_RANGE", "zero raised to nonpositive power");
        dim = combine({}, a.dim, static_cast<int>(n));
        x = std::pow(a.wide, n);
        if (factors) {
            // Use the same validated integer as the value. The exponent
            // itself has no continuous neighborhood in this language.
            factors->left = n == 0 ? 0 : n*std::pow(a.wide,n-1);
            factors->right = std::numeric_limits<long double>::quiet_NaN();
        }
    } else throw Error("E_EXPR", "unknown operator " + op);
#if LDBL_MANT_DIG == DBL_MANT_DIG
    Guard lhs{a.value,a.tail}, rhs{b.value,b.tail};
    Guard result = op == "+" ? lhs+rhs : op == "-" ? lhs+(-rhs) :
                   op == "*" ? lhs*rhs : op == "/" ? lhs/rhs : lhs.power(int(b.value));
    x = result.hi;
#endif
    if (!std::isfinite(x) || std::abs(x) > std::numeric_limits<double>::max())
        throw Error("E_RANGE", "quantity outside floating-point range");
    Quantity q{static_cast<double>(x), dim, x};
#if LDBL_MANT_DIG == DBL_MANT_DIG
    q.tail = result.lo;
#endif
    if (!q.value && (x || (a.wide && b.wide && op != "+" && op != "-")))
        throw Error("E_RANGE", "quantity outside floating-point range");
    return q;
}
} // namespace

string unit_name(Dimension dim) {
    if (dim == scalar_dim) return "1";
    if (dim == flux_dim) return "V*s";
    if (dim == kp_dim) return "A/V^2";
    for (auto unit : symbols) if (unit.dim == dim) return string(unit.name);
    string out;
    auto append = [&](string name, int power) {
        if (!power) return;
        if (!out.empty()) out += "*";
        out += name;
        if (power != 1) out += "^" + std::to_string(power);
    };
    append("V",dim.volts);
    append("A",dim.amps);
    append("s",dim.seconds);
    append("m",dim.metres);
    append("K",dim.kelvins);
    return out;
}

Quantity parse_quantity(std::string_view literal) {
    View token = literal;
    if (token.starts_with('+')) token.remove_prefix(1);
    View suffix = token;
    if (suffix.starts_with('-') && !literal.starts_with('+')) suffix.remove_prefix(1);
    auto digits = [&] {
        size_t n = 0;
        while (n < suffix.size() && digit(suffix[n])) ++n;
        suffix.remove_prefix(n);
        return n;
    };
    size_t n = digits();
    if (suffix.starts_with('.')) {
        suffix.remove_prefix(1);
        n += digits();
    }
    if (!n) throw Error("E_NUMBER", "expected a decimal quantity, got '" + string(literal) + "'");
    View significand = token.substr(0, token.size() - suffix.size());
    int power = 0;
    if (suffix.starts_with('e') || suffix.starts_with('E')) {
        suffix.remove_prefix(1);
        power = exponent(suffix);
    }
    // Scale the exact decimal before rounding. 1000ns and 1us must denote
    // the very same endpoint, even inside a closed measurement window.
    auto unit = units(suffix);
    string decimal(significand);
    decimal += 'e';
    decimal += std::to_string(static_cast<long long>(power) + unit.exponent);
    double x;
    auto end = decimal.data() + decimal.size();
    auto [p, ec] = std::from_chars(decimal.data(), end, x);
    if (ec != std::errc() || p != end || !std::isfinite(x))
        throw Error("E_NUMBER", "quantity out of range '" + string(literal) + "'");
    // Parse the binary64 value directly above, avoiding double rounding
    // of exact literals. Subsequent operations use a wider conversion.
#if LDBL_MANT_DIG == DBL_MANT_DIG
    return {x, unit.dim, x, literal_tail(significand,static_cast<long long>(power)+unit.exponent,x)};
#else
    long double wide;
    auto extra = std::from_chars(decimal.data(), end, wide);
    if (extra.ec != std::errc() || extra.ptr != end) wide = x;
    return {x, unit.dim, wide};
#endif
}

double require(const Quantity& q, Dimension expected, std::string_view label) {
    if (q.dim != expected) {
        string wanted = expected == scalar_dim ? "a dimensionless value" : unit_name(expected);
        string actual = q.dim == scalar_dim ? "a dimensionless value" : unit_name(q.dim);
        invalid(string(label) + " expects " + wanted + ", received " + actual);
    }
    return q.value;
}

Quantity evaluate(const Expr& root, const Lookup& lookup, Partials* partials) {
    // A parameter can refer to another parameter while deep in a sum.
    // Keep operations on an explicit stack, so tree depth and reference
    // depth cannot multiply each other's call stack usage.
    using K = Expr::Kind;
    struct Frame {
        const Expr* op;
        Quantity left{};
        bool right = false;
        size_t begin = 0, middle = 0;
    };
    // A checked constant expression can name a physical field. Propagate
    // its local partials with the same stack and validated SI operations.
    // Keep one term per occurrence to preserve repeated names in products.
    if (partials) partials->clear();
    auto scale = [&](size_t begin, size_t end, long double gain) {
        if (gain == 1) return;
        for (size_t i=begin; i<end; ++i) (*partials)[i].second *= gain;
    };
    vector<Frame> stack;
    const Expr* e = &root;
    Quantity value;
    for (;;) {
        if (e->kind == K::Unary || e->kind == K::Binary) {
            stack.push_back({e});
            if (partials) stack.back().begin = partials->size();
            e = &e->args.at(0).expr;
            continue;
        }
        if (e->kind == K::Name) {
            value = lookup({e->text, e->source});
            if (partials) partials->emplace_back(e->text,1);
        } else {
            try {
                if (e->kind != K::Literal)
                    throw Error("E_EXPR", "expected a constant quantity, got '" + e->text + "'");
                value = parse_quantity(e->text);
            } catch (const Error& ex) {
                throw Error(ex.code, e->source.location() + " " + ex.what());
            }
        }
        while (!stack.empty()) {
            auto& f = stack.back();
            e = f.op;
            if (e->kind == K::Binary && !f.right) {
                f.left = value;
                f.right = true;
                if (partials) f.middle = partials->size();
                e = &e->args.at(1).expr;
                break;
            }
            try {
                if (e->kind == K::Binary) {
                    const bool active = partials && f.begin != partials->size();
                    Factors factors;
                    value = arithmetic(*e, f.left, value, active ? &factors : nullptr);
                    if (active) {
                        scale(f.begin,f.middle,factors.left);
                        scale(f.middle,partials->size(),factors.right);
                    }
                } else if (e->text == "-") {
                    value.value = -value.value;
                    value.wide = -value.wide;
#if LDBL_MANT_DIG == DBL_MANT_DIG
                    value.tail = -value.tail;
#endif
                    if (partials) scale(f.begin,partials->size(),-1);
                } else if (e->text != "+") throw Error("E_EXPR", "unknown unary operator " + e->text);
            } catch (const Error& ex) {
                throw Error(ex.code, e->source.location() + " " + ex.what());
            }
            stack.pop_back();
        }
        if (stack.empty()) return value;
    }
}

} // namespace mirch::mi
