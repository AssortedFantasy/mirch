#pragma once

#include "stats.hpp"
#include <algorithm>
#include <array>
#include <cmath>

namespace mirch::directed {

constexpr int max_nodes = 8, max_pins = 48;
using Pins = std::array<double,max_pins>;
using Row = std::array<double,max_nodes>;
using Matrix = std::array<Row,max_nodes>;

struct Channel {
    int d, g, s;
    double gain, sign, threshold, lambda;
    int body = -1;
    double gamma = 0, phi = 0, root = 0;
};

struct Block {
    int n, pins;
    vector<Channel> channels;
    Matrix inv{}; // inverse capacitance
    bool diagonal = true;

    template<int N>
    bool slope(const Pins& x, Pins& f, Matrix& jac) const {
        const int size = N ? N : n;
        std::fill_n(f.begin(),pins,0.);
        for (int i = 0; i < size; ++i) std::fill_n(jac[i].begin(),size,0.);
        for (const auto& m : channels) {
            int d = m.d, s = m.s;
            double v = x[d]-x[s];
            double i, gd, gs;
            if (m.g < 0) {
                // Resistor.
                i = m.gain*v;
                gd = m.gain;
                gs = -m.gain;
            } else {
                // Effective source changes discontinuously on reversal, while
                // current and all its terminal partials remain continuous.
                bool rev = v*m.sign < 0;
                double vs = x[rev ? d : s];
                double a = m.sign*(x[m.g]-vs)-m.threshold;
                double body = 0;
                if (m.body >= 0) {
                    double vsb = m.sign*(vs-x[m.body]);
                    if (vsb >= 0) {
                        double r = std::sqrt(m.phi+vsb);
                        a -= m.gamma*vsb/(m.root+r);
                        body = m.gamma/(2*r);
                    } else {
                        a -= m.gamma*std::max(-m.root,vsb/(2*m.root));
                        if (vsb > -2*m.phi) body = m.gamma/(2*m.root);
                    }
                }
                // Overflow in a body-bias correction can look like a
                // negative overdrive. It is a model failure, even at rest.
                if (!std::isfinite(a) || !std::isfinite(body)) return false;
                if (a <= 0) continue;
                double vd = std::abs(v);
                double channel = std::min(a,vd);
                double gain = m.gain*(1+m.lambda*vd);
                double bare = m.gain*channel*(a-0.5*channel);
                i = (rev ? -m.sign : m.sign)*bare*(1+m.lambda*vd);
                double gm = gain*channel;
                double gds = gain*(a-channel)+m.lambda*bare;
                double gmb = gm*body;
                gd = rev ? gds+gm+gmb : gds;
                gs = rev ? -gds : -(gds+gm+gmb);
                // An internal gate or bulk belongs to this Newton solve.
                auto partial = [&](int k, double slope) {
                    slope = rev ? -slope : slope;
                    if (d < size) jac[d][k] -= slope;
                    if (s < size) jac[s][k] += slope;
                };
                if (m.g < size) partial(m.g,gm);
                if (m.body >= 0 && m.body < size) partial(m.body,gmb);
            }
            if (!std::isfinite(i) || !std::isfinite(gd) || !std::isfinite(gs)) return false;
            f[d] -= i;
            f[s] += i;
            if (d < size) {
                jac[d][d] -= gd;
                if (s < size) jac[d][s] -= gs;
            }
            if (s < size) {
                jac[s][s] += gs;
                if (d < size) jac[s][d] += gd;
            }
        }
        // f[k] for a prescribed voltage pin k is already the current
        // entering that voltage source. Leave it in amperes for quadrature.
        if (diagonal) {
            for (int i = 0; i < size; ++i) {
                f[i] *= inv[i][i];
                for (int k = 0; k < size; ++k) jac[i][k] *= inv[i][i];
            }
        } else {
            Matrix j{};
            Row g{};
            for (int i = 0; i < size; ++i)
                for (int k = 0; k < size; ++k) {
                    g[i] += inv[i][k]*f[k];
                    for (int l = 0; l < size; ++l)
                        j[i][l] += inv[i][k]*jac[k][l];
                }
            for (int i = 0; i < size; ++i) { f[i] = g[i]; jac[i] = j[i]; }
        }
        return true;
    }
};

template<int N>
bool solve(int count, Matrix& a, Row& b) {
    const int n = N ? N : count;
    // Row pivoting only within the small channel network.
    for (int i = 0; i < n; ++i) {
        int p = i;
        for (int j = i+1; j < n; ++j)
            if (std::abs(a[j][i]) > std::abs(a[p][i])) p = j;
        if (p != i) {
            for (int k = i; k < n; ++k) std::swap(a[p][k],a[i][k]);
            std::swap(b[p],b[i]);
        }
        if (!(std::abs(a[i][i]) > 1e-30)) return false;
        for (int j = i+1; j < n; ++j) {
            double f = a[j][i]/a[i][i];
            for (int k = i+1; k < n; ++k) a[j][k] -= f*a[i][k];
            b[j] -= f*b[i];
        }
    }
    for (int i = n-1; i >= 0; --i) {
        for (int k = i+1; k < n; ++k) b[i] -= a[i][k]*b[k];
        b[i] /= a[i][i];
    }
    return true;
}

struct Step {
    Pins x{}, first{}, last{}, start_f{}, first_f{}, last_f{};
    Matrix j1{}, j2{};
    Row carry{};

    // Both implicit stages can round back to the starting voltage even
    // while a small current is charging a load. In that case accumulate
    // the Radau charge increment below one ulp. Apply only on a locally
    // non-stiff row and recompute derivatives after a representable move.
    template<int N>
    bool collect(const Block& block, double h) {
        const int n = N ? N : block.n;
        bool moved = false;
        for (int i = 0; i < n; ++i) {
            double ulp = std::numeric_limits<double>::epsilon()*std::abs(x[i]);
            double rounded = last[i]-x[i];
            if (std::abs(rounded) > 64*ulp || ulp == 0) {
                carry[i] = 0;
                continue;
            }
            double increment = h*(.75*first_f[i]+.25*last_f[i]);
            double conductance = 0;
            for (int j = 0; j < n; ++j)
                conductance += std::max(std::abs(j1[i][j]),std::abs(j2[i][j]));
            if (!(h*conductance < .125 && std::abs(increment-rounded) <= 2*ulp)) {
                carry[i] = 0;
                continue;
            }
            carry[i] += increment-rounded;
            double corrected = last[i]+carry[i];
            carry[i] -= corrected-last[i];
            if (corrected != last[i]) moved = true;
            last[i] = corrected;
        }
        return moved;
    }

    // Radau IIA, c=(1/3,1). Multiplication by inverse Butcher matrix
    // makes the interstage Jacobian blocks scalar multiples of I. Newton
    // then solves (B2 B1 + 2.25 I) d1 = B2 r1 - .5 r2, with B1=1.5I-hJ1,
    // B2=2.5I-hJ2. This eliminates both stages with one small local LU.
    template<int N>
    double attempt(const Block& block, double h, double tol, Stats& stats) {
        const int n = N ? N : block.n;
        for (int i = 0; i < n; ++i) first[i] = last[i] = x[i];
        Row r1, r2, delta;
        Matrix a;
        for (int k = 0; k < 10; ++k) {
            if (!block.slope<N>(first, first_f, j1) ||
                !block.slope<N>(last, last_f, j2)) return infinity;
            double worst = 0;
            for (int i = 0; i < n; ++i) {
                double d1 = first[i]-x[i], d2 = last[i]-x[i];
                r1[i] = h*first_f[i]-1.5*d1-0.5*d2;
                r2[i] = h*last_f[i]+4.5*d1-2.5*d2;
                worst = std::max({worst,std::abs(r1[i]),std::abs(r2[i])});
            }
            // Never accumulate a tiny drift by repeatedly accepting x as
            // both stages. A nonzero first residual requires a correction.
            if (worst == 0 || (k && worst <= tol*1e-4)) {
                double err = 0;
                for (int i = 0; i < n; ++i) {
                    if (!std::isfinite(first[i]) || !std::isfinite(last[i]) ||
                        !std::isfinite(r1[i]) || !std::isfinite(r2[i])) return infinity;
                    // Defect of the stage interpolant at the initial point,
                    // O(h^3) after multiplication by the duration.
                    double defect = start_f[i]-1.5*first_f[i]+0.5*last_f[i];
                    err = std::max(err,std::abs(h*defect)/tol);
                }
                return err;
            }
            ++stats.newton;
            for (int i = 0; i < n; ++i) {
                for (int j = 0; j < n; ++j) {
                    j1[i][j] *= -h;
                    j2[i][j] *= -h;
                }
                j1[i][i] += 1.5;
                j2[i][i] += 2.5;
            }
            for (int i = 0; i < n; ++i) {
                delta[i] = -0.5*r2[i];
                for (int j = 0; j < n; ++j) {
                    delta[i] += j2[i][j]*r1[j];
                    a[i][j] = i == j ? 2.25 : 0.;
                    for (int l = 0; l < n; ++l) a[i][j] += j2[i][l]*j1[l][j];
                }
            }
            ++stats.solves;
            ++stats.factors;
            stats.factor_columns += n;
            if (!solve<N>(n,a,delta)) return infinity;
            for (int i = 0; i < n; ++i) {
                double dl = r1[i];
                for (int j = 0; j < n; ++j) dl -= j1[i][j]*delta[j];
                first[i] += delta[i];
                last[i] += 2*dl;
            }
        }
        return infinity;
    }
};

} // namespace mirch::directed
