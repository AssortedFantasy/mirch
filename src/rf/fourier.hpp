#pragma once

#include "types.hpp"
#include <complex>
#include <bit>
#include <cmath>
#include <numbers>

namespace mirch::rf {
using Complex = std::complex<double>;
using Spectrum = vector<Complex>;
constexpr double turn = 2 * std::numbers::pi;
constexpr Complex j(0, 1);

inline int round_grid(int requested) {
    return int(std::bit_ceil(unsigned(requested)));
}

// Small radix-two complex FFT. Analysis returns mean(x exp(-j theta)).
// Synthesis maps a signed coefficient pair to twice its real contribution.
class Axis {
    vector<int> reverse;
    Spectrum root;
public:
    const int n;
    explicit Axis(int size) : reverse(size), root(size/2), n(size) {
        for (int i = 1; i < n; ++i)
            reverse[i] = reverse[i >> 1]/2 + (i & 1)*(n/2);
        for (int i = 0; i < n/2; ++i)
            root[i] = std::polar(1., -turn*i/n);
    }
    void apply(Complex* x, int stride, bool analyze) const {
        for (int i = 0; i < n; ++i)
            if (i < reverse[i]) std::swap(x[i*stride], x[reverse[i]*stride]);
        for (int w = 1; w < n; w *= 2) {
            for (int k = 0; k < w; ++k) {
                Complex twiddle = root[k*(n/(2*w))];
                if (!analyze) twiddle = std::conj(twiddle);
                for (int i = k; i < n; i += 2*w) {
                    Complex a = x[i*stride], b = x[(i+w)*stride]*twiddle;
                    x[i*stride] = a + b;
                    x[(i+w)*stride] = a - b;
                }
            }
        }
        if (analyze)
            for (int i = 0; i < n; ++i) x[i*stride] /= n;
    }
};

struct Grid {
    Axis a, b;
    int size() const { return a.n * b.n; }
    int index(int k, int l) const { return (k & (a.n-1)) + a.n*(l & (b.n-1)); }
    void transform(Spectrum& x, bool analyze) const {
        for (int l = 0; l < b.n; ++l) a.apply(x.data() + l*a.n, 1, analyze);
        if (b.n > 1)
            for (int k = 0; k < a.n; ++k) b.apply(x.data() + k, a.n, analyze);
    }
};
} // namespace mirch::rf
