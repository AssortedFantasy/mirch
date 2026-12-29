#pragma once

#include "device.hpp"
#include "error.hpp"
#include "linear.hpp"
#include <complex>
#include <cmath>
#include <numbers>

namespace mirch {
// Reduce cycles before combining Fourier axes. Keep the low part of
// f * td so that even a trip of many periods retains its true phase
// for the two binary64 inputs. A product larger than binary64 range
// has no fractional bits.
inline long double flight_turns(double frequency, double delay) {
    double high = frequency * delay;
    if (!std::isfinite(high)) return 0;
    double low = std::fma(frequency,delay,-high);
    return std::remainder(high,1.) + (long double)std::remainder(low,1.);
}

// A nominal quarter turn (250 MHz and 1 ns, for example) can differ
// from it by O(epsilon) after decimal conversion. Check whether removing
// that tiny detuning exposes a singular linear system. The returned
// solution always uses the original phase.
struct PoleCheck {
    vector<size_t> weak;
    void verify(const Entries& matrix, int size, Stats& stats, bool stalled = false) const {
        if (weak.empty()) return;
        Entries cardinal = matrix;
        for (size_t i : weak) cardinal[i].value = 0;
        Vec zero(size);
        try {
            Linear trial;
            trial.solve(cardinal,zero,stats);
        } catch (const Error& e) {
            if (e.code != "E_SINGULAR") throw;
            if (stalled)
                throw Error("E_LINE_POLE", "Harmonic balance stalled. Moving a line phase by "
                            "roundoff to a quarter-turn multiple makes the last Jacobian singular. "
                            "Check losses, load and detuning.");
            throw Error("E_LINE_POLE", "A line phase within roundoff of a quarter-turn multiple "
                        "makes the system singular. Check losses, load and detuning.");
        }
    }
};

// A single real DC block or interleaved complex coordinates at offset.
struct PhasorStamp {
    Entries& matrix;
    int offset = 0;
    bool dc = false;
    PoleCheck* pole = nullptr;
    void operator()(int row, int col, std::complex<double> x) const {
        if (row < 0 || col < 0) return;
        if (dc) {
            matrix.push_back({row,col,x.real()});
            return;
        }
        int r = offset + 2*row, k = offset + 2*col;
        auto mark = [&] {
            pole->weak.push_back(matrix.size());
            pole->weak.push_back(matrix.size()+1);
        };
        if (x.real()) {
            if (pole && std::abs(x.real()) < std::abs(x.imag())) mark();
            matrix.push_back({r,k,x.real()});
            matrix.push_back({r+1,k+1,x.real()});
        }
        if (x.imag()) {
            if (pole && std::abs(x.imag()) < std::abs(x.real())) mark();
            matrix.push_back({r,k+1,-x.imag()});
            matrix.push_back({r+1,k,x.imag()});
        }
    }
};

// Keep exact quarter turns and exact opposition. Computing cos(pi/2)
// directly can hide a singular open line behind a 1e16 gain or leave a
// spurious current after cancellation between coherent sources.
inline std::complex<double> quarter_phasor(int quarter, double remainder) {
    constexpr std::complex<double> rotations[] = {{1,0},{0,1},{-1,0},{0,-1}};
    return rotations[unsigned(quarter)%4] * std::polar(1.,remainder);
}

// At either end of a lossless line, V - Z I equals the other end's
// delayed V + Z I. Keeping both currents avoids the cotangent and
// cosecant poles in a pure admittance formulation.
inline void line_phasor(const Device& d, int a, int b, long double turns, PhasorStamp add) {
    auto [p,n,q,m] = d.pin;
    int quarter = int(std::round(4*turns));
    double angle = -2 * std::numbers::pi * (turns-.25L*quarter);
    if (std::abs(angle) > 4*std::numeric_limits<double>::epsilon()) add.pole = nullptr;
    auto t = quarter_phasor(-quarter,angle);
    auto end = [&](int i, int j, int u, int v, int w, int z) {
        add(u, i, 1);
        add(v, i, -1);
        add(i, u, 1);
        add(i, v, -1);
        add(i, i, -d.value);
        add(i, w, -t);
        add(i, z, t);
        add(i, j, -d.value*t);
    };
    end(a,b,p,n,q,m);
    end(b,a,q,m,p,n);
}
} // namespace mirch
