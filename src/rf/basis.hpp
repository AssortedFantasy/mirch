#pragma once

#include "circuit.hpp"
#include "system.hpp"
#include "fourier.hpp"
#include "tone.hpp"
#include "../line_phasor.hpp"
#include <algorithm>
#include <complex>
#include <cmath>

namespace mirch::rf {
struct Mode {
    int k, l;
    double omega;
};

// Keep one representative of each conjugate pair. The k > 0 representative
// can have negative physical frequency, so omega must retain its sign.
struct Basis {
    int n;
    vector<Mode> modes;
    struct Line { const Device* device; long double a, z; };
    vector<Line> lines;
    explicit Basis(const Circuit& c) : n(c.size()) {
        auto& o = c.opt;
        // Append two port currents per line after the ordinary MNA rows.
        for (const auto& d : c.devices) if (d.kind == Kind::T) {
            lines.push_back({&d,flight_turns(o.freq,d.td),flight_turns(o.freq2,d.td)});
            n += 2;
        }
        int h = o.harmonics, g = o.harmonics2;
        if (h < 1 || h > 2047 || g < 0 || g > 2047 ||
            !(o.freq > 0) || (g ? !(o.freq2 > 0) : o.freq2 != 0) ||
            o.samples < 0 || o.samples > 4096 ||
            (o.samples && o.samples < 2*std::max(h,g)+1))
            throw Error("E_HB_RANGE", "Check positive frequencies, harmonic orders and samples.");
        long long length = (2*h+1)*(2*g+1);
        if (length > 16383 || length*n > 2000000)
            throw Error("E_HB_SIZE", "Reduce the number of retained harmonics or circuit unknowns.");
        vector<long double> frequencies;
        for (int k = 0; k <= h; ++k) {
            for (int l = k ? -g : 0; l <= g; ++l) {
                long double freq = k*(long double)o.freq + l*(long double)o.freq2;
                double omega = turn*freq;
                if (!std::isfinite(omega))
                    throw Error("E_HB_RANGE", "Harmonic frequency is out of range.");
                modes.push_back({k,l,omega});
                frequencies.push_back(std::abs(freq));
            }
        }
        std::sort(frequencies.begin(), frequencies.end());
        long double sep = 16*std::numeric_limits<double>::epsilon()*frequencies.back();
        for (size_t i = 1; i < frequencies.size(); ++i)
            if (frequencies[i] - frequencies[i-1] <= sep)
                throw Error("E_HB_COLLISION", "Retained combinations have coincident frequencies. "
                            "Use independent tones or reduce harmonic orders.");
    }
    int count() const { return int(modes.size()); }
    int size() const { return (2*count()-1)*n; }
    int start(int h) const { return h ? (2*h-1)*n : 0; }
    int real(int h, int i) const { return h ? start(h)+2*i : i; }
    Complex get(const Vec& x, int h, int i) const {
        int r = real(h,i);
        return {x[r], h ? x[r+1] : 0.};
    }
    void add(Vec& x, int h, int i, Complex value) const {
        if (i < 0) return;
        int r = real(h,i);
        x[r] += value.real();
        if (h) x[r+1] += value.imag();
    }
};

inline Complex phase(double deg) {
    int quadrant;
    double reduced = std::remquo(deg,90.,&quadrant);
    return quarter_phasor(quadrant,reduced*(turn/360));
}

// Fourier coefficients of tanh(gain*cos(theta)), computed on successively
// doubled grids. Symmetry makes even coefficients and imaginary parts zero.
// gain=0 denotes an unclipped cosine for the ideal product source.
inline Vec local_oscillator(double gain, int order, int samples) {
    if (gain == 0) {
        Vec c(order+1);
        c[1] = 0.5;
        return c;
    }
    Vec old;
    for (int n = round_grid(std::max({32, samples, 2*order+1})); n <= 65536; n *= 2) {
        Spectrum wave(n);
        for (int s = 0; s < n; ++s)
            wave[s] = std::tanh(gain * std::cos(turn*(s+0.5)/n));
        Axis(n).apply(wave.data(), 1, true);
        Vec c(order+1);
        double worst = 0;
        for (int k = 1; k <= order; k += 2) {
            c[k] = (wave[k]*std::polar(1., -turn*k/(2*n))).real();
            if (!old.empty()) worst = std::max(worst, std::abs(c[k] - old[k]));
        }
        if (!old.empty() && worst < 1e-13*std::min(1., gain)) return c;
        old.swap(c);
    }
    throw Error("E_HB_ALIAS", "LO coefficients failed phase-grid refinement. Reduce mixer gain.");
}

inline double add_error(double a, double b, double sum) {
    double z = sum - a;
    return (a - (sum-z)) + (b-z);
}

inline Vec drive(const Circuit& c, const Basis& b) {
    // A weak current can be the entire signal after stronger drives
    // cancel. Keep the low part separately in each real or imaginary row.
    Vec rhs(b.size()), low;
    auto inject = [&](int row, double value) {
        double previous = rhs[row];
        rhs[row] += value;
        if (!std::isfinite(rhs[row]))
            throw Error("E_HB_RANGE", "Harmonic source current outside floating-point range.");
        double error = add_error(previous,value,rhs[row]);
        if (error != 0) {
            if (low.empty()) low.resize(rhs.size());
            low[row] += error;
        }
    };
    for (const auto& d : c.devices) {
        if (d.kind != Kind::I && d.kind != Kind::V) continue;
        auto put = [&](int h, Complex value) {
            if (d.kind == Kind::V) b.add(rhs,h,d.branch,value);
            else if (d.pin[0] != d.pin[1]) {
                for (int end : {0,1}) if (d.pin[end] >= 0) {
                    int r = b.real(h,d.pin[end]);
                    inject(r,end ? value.real() : -value.real());
                    if (h) inject(r+1,end ? value.imag() : -value.imag());
                }
            }
        };
        const auto& a = d.source.args;
        auto axis = [&](double freq) {
            if (freq == c.opt.freq) return 0;
            if (freq == c.opt.freq2 && c.opt.freq2 > 0) return 1;
            throw Error("E_HB_DRIVE", d.origin + " " + d.name +
                        " frequency must match an HB axis.");
        };
        if (d.source.wave == Wave::DC) {
            put(0, d.value);
        } else if (d.source.wave == Wave::Tone) {
            put(0, a.at(0));
            int k = tone_order(a.at(2),c.opt.freq,c.opt.harmonics);
            int l = tone_order(a.at(2),c.opt.freq2,c.opt.harmonics2);
            if (!k && !l)
                throw Error("E_HB_DRIVE", d.name+" needs a retained harmonic on one HB axis.");
            put(k*(2*c.opt.harmonics2+1)+l, (0.5*a.at(1))*phase(a.at(3)));
        } else if (d.source.wave == Wave::Mix) {
            int second = axis(a.at(1));
            if (axis(a.at(3)) == second || !(a.at(5) >= 0))
                throw Error("E_HB_DRIVE", d.origin + " MIX requires two distinct HB axes and nonnegative gain.");
            Vec lo = local_oscillator(a[5], second ? c.opt.harmonics : c.opt.harmonics2, c.opt.samples);
            for (int h = 1; h < b.count(); ++h) {
                auto m = b.modes[h];
                int rf = second ? m.l : m.k, osc = second ? m.k : m.l;
                if (std::abs(rf) != 1 || osc == 0) continue;
                put(h, (0.5*a[0]*lo[std::abs(osc)]) * phase(rf*a[2]) *
                       phase(osc*std::remainder(a[4],360.)));
            }
        } else {
            throw Error("E_HB_DRIVE", d.origin + " HB requires DC, TONE or MIX excitation.");
        }
    }
    for (size_t i = 0; i < low.size(); ++i) rhs[i] += low[i];
    return rhs;
}

inline void linear_terms(const System& sys, const Basis& b, int h, int offset, Entries& a) {
    bool dc = h == 0;
    const auto& m = b.modes[h];
    for (auto [r,k,g] : sys.df) {
        if (dc) a.push_back({r,k,g});
        else {
            a.push_back({offset+2*r,offset+2*k,g});
            a.push_back({offset+2*r+1,offset+2*k+1,g});
        }
    }
    if (!dc) {
        for (auto [r,k,q] : sys.dq) {
            double y = m.omega*q;
            if (!std::isfinite(y) || (y == 0 && q != 0))
                throw Error("E_HB_RANGE", "Reactive admittance outside floating-point range.");
            a.push_back({offset+2*r,offset+2*k+1,-y});
            a.push_back({offset+2*r+1,offset+2*k,y});
        }
    }
}

inline void linear_matrix(const System& sys, const Basis& b, int h, int offset, Entries& a,
                          PoleCheck* pole = nullptr) {
    linear_terms(sys,b,h,offset,a);
    bool dc = h == 0;
    const auto& m = b.modes[h];
    int next = b.n - 2*int(b.lines.size());
    for (auto [d,first,second] : b.lines) {
        line_phasor(*d,next,next+1,m.k*first+m.l*second,{a,offset,dc,pole});
        next += 2;
    }
}

} // namespace mirch::rf
