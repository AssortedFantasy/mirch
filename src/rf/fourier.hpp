#pragma once

#include "error.hpp"
#include "types.hpp"
#include <algorithm>
#include <bit>
#include <cmath>
#include <complex>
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
    void apply(Complex* x, bool analyze) const {
        for (int i = 0; i < n; ++i)
            if (i < reverse[i]) std::swap(x[i], x[reverse[i]]);
        for (int w = 1; w < n; w *= 2) {
            for (int k = 0; k < w; ++k) {
                Complex twiddle = root[k*(n/(2*w))];
                if (!analyze) twiddle = std::conj(twiddle);
                for (int i = k; i < n; i += 2*w) {
                    Complex a = x[i], b = x[i+w]*twiddle;
                    x[i] = a + b;
                    x[i+w] = a - b;
                }
            }
        }
        if (analyze)
            for (int i = 0; i < n; ++i) x[i] /= n;
    }
};

struct Grid {
    Axis a, b;
    bool panels = false, transpose = false;
    int size() const { return a.n * b.n; }
};

// Sweep the second phase one row at a time. A nodal waveform has no
// first-axis bins outside [-h,h]. After stamping a row we need at most
// [-2h,2h] for slope convolutions, plus a Nyquist image of each output
// bin for the independent half-grid check. Keep those columns through
// the second FFT and reuse the row for the next phase.
class Strips {
    const Grid& g;
    vector<int> bins, offsets;
public:
    // One-tone quadrature may use a nonuniform panel rule. It has
    // just one row and continues to use the original FFT bin numbers.
    const int width;
    Strips(const Grid& grid, int row_width, int h, bool slopes, bool half)
        : g(grid), width(row_width) {
        if (g.b.n == 1) return;
        offsets.resize(g.a.n,-1);
        auto keep = [&](int k) {
            int bin = k & (g.a.n-1);
            offsets[bin] = size();
            bins.push_back(bin);
        };
        int limit = slopes ? 2*h : h;
        for (int k = -limit; k <= limit; ++k) keep(k);
        // Output modes use the k >= 0 member of each conjugate pair.
        if (half)
            for (int k = 0; k <= h; ++k) keep(k+g.a.n/2);
    }
    int size() const { return width + int(bins.size())*g.b.n; }
    // Public mode indices stay in the original tone order even when
    // we split the second axis and sweep the first.
    int mode(int k, int l) const {
        return g.transpose ? index(l,k) : index(k,l);
    }
    int index(int k, int l) const {
        if (bins.empty()) return k & (g.a.n-1);
        int offset = offsets[k & (g.a.n-1)];
        if (offset < 0) throw Error("E_HB_RANGE", "Missing first-axis FFT bin.");
        return offset + (l & (g.b.n-1));
    }
    // Synthesis starts along the second axis. Analysis ends there.
    void columns(Spectrum& y, bool analyze) const {
        if (y.empty()) return;
        for (int k : bins) g.b.apply(y.data()+offsets[k],analyze);
    }
    void synthesize(Spectrum& y, int row) const {
        if (!bins.empty()) {
            std::fill_n(y.begin(),width,0.);
            for (int k : bins) y[k] = y[offsets[k]+row];
        }
        g.a.apply(y.data(),false);
    }
    void project(Spectrum& y, int row) const {
        if (y.empty() || std::none_of(y.begin(),y.begin()+width,[](Complex v) { return v != 0.; }))
            return;
        g.a.apply(y.data(),true);
        for (int k : bins) y[offsets[k]+row] = y[k];
        if (!bins.empty()) std::fill_n(y.begin(),width,0.);
    }
};
} // namespace mirch::rf
