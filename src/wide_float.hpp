#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

namespace mirch::detail {

// x87 has an efficient extended accumulator. Elsewhere long double may
// only have 53 bits, or need a helper call per operation (AArch64 Linux).
constexpr bool compensated_rows = std::numeric_limits<long double>::digits != 64;

constexpr bool narrow_exponent = std::numeric_limits<long double>::min_exponent >=
                                 std::numeric_limits<double>::min_exponent;

// Wide recheck near underflow, overflow and the acceptance boundary.
// One ppm covers scale summation even at the 32-bit index limit.
inline bool in_range(double r, double scale, double limit) {
    return scale >= 0x1p-900 && std::isfinite(scale) &&
           std::abs(std::abs(r)-scale*limit) > 1e-6*scale*limit;
}

// Knuth TwoSum. Assumes round-to-nearest and no fast-math reassociation.
inline double add_tail(double a, double b, double sum) {
    double part = sum - a;
    return (a - (sum - part)) + (b - part);
}

// Two normalized binary64 words for platforms with a 53-bit long double.
// Keep low bits across multiple corrections and common-mode cancellation.
// The exponent range stays binary64. Subnormal products can lose tails,
// and inputs and intermediate results must remain finite.
struct DoubleDouble {
    double hi, lo;

    DoubleDouble(double high = 0, double low = 0) : hi(high), lo(low) {}
    explicit operator double() const { return hi+lo; }

    static DoubleDouble sum(double a, double b) {
        double s = a+b;
        return {s, add_tail(a,b,s)};
    }
    DoubleDouble operator+(DoubleDouble b) const {
        DoubleDouble s = sum(hi,b.hi);
        return sum(s.hi,s.lo+(lo+b.lo));
    }
    DoubleDouble operator-() const { return {-hi,-lo}; }
    DoubleDouble operator-(DoubleDouble b) const { return *this + (-b); }
    DoubleDouble& operator+=(DoubleDouble b) { return *this = *this+b; }
    friend DoubleDouble operator*(DoubleDouble a, DoubleDouble b) {
        double p = a.hi*b.hi;
        return sum(p,std::fma(a.hi,b.hi,-p)+(a.hi*b.lo+a.lo*b.hi));
    }
    DoubleDouble operator/(DoubleDouble b) const {
        double q = hi/b.hi;
        DoubleDouble r = *this - b*q;
        return sum(q,r.hi/b.hi);
    }
    DoubleDouble power(int n) const {
        DoubleDouble base = *this, result{1};
        if (n < 0) base = result/base;
        for (int i=0; i<std::abs(n); ++i) result = result*base;
        return result;
    }
};

// Retain the tails of both the addition and the multiplication. Their
// sum is itself rounded. This is a compensated dot, not an exact sum.
struct ProductSum {
    double hi, lo = 0;

    void add(double value, double tail = 0) {
        double sum = hi + value;
        lo += add_tail(hi,value,sum) + tail;
        hi = sum;
    }

    double product(double a, double b) {
        double value = a * b;
        add(value, std::fma(a,b,-value));
        return value;
    }

    double value() const { return hi + lo; }
};

// A quarter quantum vanishes in a double product but can still
// drive a representable correction through a small conductance.
// Normalize the entire row before multiplying, even when every
// product in the first pass rounded to zero, or the norm overflowed.
struct ScaledRow { int row, shift; double residual, denominator; };

template<class Terms>
ScaledRow scaled_row(int i, double rhs, Terms terms) {
    constexpr int empty = std::numeric_limits<int>::max();
    int shift = rhs ? -std::ilogb(rhs) : empty;
    bool valid = true;
    terms([&](double a, double x, double tail = 0) {
        if (!std::isfinite(a) || !std::isfinite(x) || !std::isfinite(tail)) valid = false;
        else if (a && x) shift = std::min(shift,-std::ilogb(a)-std::ilogb(x));
    });
    if (!valid) return {i,0,0,std::numeric_limits<double>::infinity()};
    if (shift == empty) return {i,0,0,0};
    ProductSum sum{std::scalbn(rhs,shift)}, norm{std::abs(sum.hi)};
    terms([&](double a, double x, double tail = 0) {
        if (!a || !x) return;
        int e;
        double f = std::frexp(a,&e);
        double y = std::scalbn(x,shift+e);
        sum.product(-f,y);
        norm.product(std::abs(f),std::abs(y));
        // A normalized low word cannot change its coefficient's sign.
        if (tail) {
            double low = std::scalbn(tail,-e);
            sum.product(-low,y);
            norm.product(f < 0 ? -low : low,std::abs(y));
        }
    });
    return {i,shift,sum.value(),norm.value()};
}

// After cancellation of directly prescribed drives, a third signal
// can be smaller than the rounding error of the two-word dot. Keep
// all nonzero tails as a floating-point expansion on this rare path.
class Expansion {
    std::vector<double> parts;

public:
    void add(double x) {
        std::size_t n = 0;
        for (double p : parts) {
            double sum = x + p;
            double tail = add_tail(x,p,sum);
            if (tail) parts[n++] = tail;
            x = sum;
        }
        parts.resize(n);
        if (x) parts.push_back(x);
    }

    bool product(double a, double b) {
        double x = a*b;
        // Keep space for the bottom bit of the 106-bit product.
        if (std::abs(x) < 0x1p-960 || !std::isfinite(x)) return false;
        add(std::fma(a,b,-x));
        add(x);
        return true;
    }

    void clear() { parts.clear(); }

    bool add_product(const Expansion& a, const Expansion& b, int sign) {
        for (double x : a.parts)
            for (double y : b.parts) if (!product(x,sign*y)) return false;
        return true;
    }

    // Accumulate a scaled, distinct expansion without rounding either
    // the product or intermediate sums. Fail outside the safe exponent range.
    bool add_scaled(const Expansion& other, double scale) {
        if (scale == 0) return true;
        for (double p : other.parts) {
            if (scale == 1 || scale == -1) add(p*scale);
            else if (!product(p,scale)) return false;
        }
        return true;
    }

    ProductSum words() const {
        ProductSum sum{0};
        for (double p : parts) sum.add(p);
        return sum;
    }

    double value() const { return words().value(); }
};

// A second, smaller pair of opposing stamps can cancel inside the
// compensation word itself. Its rounding error scales with the sum of
// absolute tails. Revisit only entries where that error could exceed
// 1e-12 of the coefficient. A later residual check cannot recover a
// shunt that was already missing from the assembled matrix.
template<class Index, class Value>
ProductSum stamp_sum(Index first, Index end, Value value) {
    double high = value(first), low = 0, tails = 0;
    for (Index t=first+1; t<end; ++t) {
        double y = value(t);
        double sum = high+y;
        double tail = add_tail(high,y,sum);
        tails += std::abs(tail);
        low += tail;
        high = sum;
    }
    double x = high+low;
    constexpr double guard = std::numeric_limits<double>::epsilon()*1e12;
    if (tails && std::abs(x) <= tails*(guard*(end-first))) {
        Expansion exact;
        for (Index t=first; t<end; ++t) exact.add(value(t));
        auto pair = exact.words();
        high = pair.hi;
        low = pair.lo;
        x = high+low;
    }
    return {x,add_tail(high,low,x)};
}

} // namespace mirch::detail
