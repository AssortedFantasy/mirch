#pragma once

#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

namespace mirch::detail {

// x87 has an efficient extended accumulator. Elsewhere long double may
// only have 53 bits, or need a helper call per operation (AArch64 Linux).
constexpr bool compensated_rows = std::numeric_limits<long double>::digits != 64;

// Knuth TwoSum. Assumes round-to-nearest and no fast-math reassociation.
inline double add_tail(double a, double b, double sum) {
    double part = sum - a;
    return (a - (sum - part)) + (b - part);
}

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

// After cancellation of directly prescribed drives, a third signal
// can be smaller than the rounding error of the two-word dot. Keep
// all nonzero tails as a floating-point expansion on this rare path.
class DriveSum {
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

    double value() const {
        double sum = 0;
        for (double p : parts) sum += p;
        return sum;
    }
};

} // namespace mirch::detail
