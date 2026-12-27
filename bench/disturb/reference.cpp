// Standalone check for the fixture subset. Units are ps, mA, V, fF and kOhm.
// Between stimulus corners C*x' = I(x,t) + Ccoupling*Vsource'.
// The circuit is small enough to integrate every dynamic node at every step.
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <map>
#include <stdexcept>
#include <utility>
#include <vector>

namespace {
using Row = std::vector<double>;
using Links = std::vector<std::pair<int, double>>;

struct Gate {
    int d, g, s, sign;
    double beta;
};
struct Pair {
    int a, b;
    double value;
};

// Eliminate constant positive-definite C once by symmetric Schur updates.
// The factors contain no transistor linearization or timestep parameters.
struct Storage {
    Row diagonal;
    std::vector<Links> upper;
    Storage(int n, const std::vector<Pair>& caps) : diagonal(n), upper(n) {
        std::vector<std::map<int,double>> m(n);
        for (auto [i, j, c] : caps) {
            if (i < n) m[i][i] += c;
            if (j < n) m[j][j] += c;
            if (i < n && j < n) m[std::min(i,j)][std::max(i,j)] -= c;
        }
        for (int i = 0; i < n; ++i) {
            if (!(m[i][i] > 0)) throw std::runtime_error("nonpositive C pivot");
            diagonal[i] = 1 / m[i][i];
            for (auto [j, c] : m[i]) if (j > i) {
                double l = c * diagonal[i];
                upper[i].emplace_back(j, l);
                for (auto it = m[i].lower_bound(j); it != m[i].end(); ++it)
                    m[j][it->first] -= l * it->second;
            }
        }
    }
    void solve(Row& b) const {
        for (int i = 0; i < int(diagonal.size()); ++i) {
            for (auto [j, l] : upper[i]) b[j] -= l*b[i];
            b[i] *= diagonal[i];
        }
        for (int i = int(diagonal.size())-1; i >= 0; --i)
            for (auto [j, l] : upper[i]) b[i] -= l*b[j];
    }
};

struct Observation {
    double start, peak = 0, peak_time = 0, entry = -1, recovery = -1;
    int pulses = 0;
    double deviation(double v) const { return start == 0 ? v : start - v; }
    void step(double t, double h, double x, double y) {
        if (!std::isfinite(y)) throw std::runtime_error("RK4 did not converge");
        double a = deviation(x), b = deviation(y);
        if (b > peak) { peak = b; peak_time = t+h; }
        if (a < .9 && b >= .9) {
            if (++pulses == 1) entry = t + h*(.9-a)/(b-a);
        }
        if (a >= .9 && b < .9 && recovery < 0)
            recovery = t + h*(.9-a)/(b-a);
    }
};

void run() {
    int n, sources, channels, wires, caps, intervals;
    double max_h;
    std::cin >> n >> sources >> channels >> wires >> caps >> intervals >> max_h;
    if (n <= 0 || sources < 2 || max_h <= 0) throw std::runtime_error("bad dimensions");
    Row v(n+sources);
    std::vector<Observation> observations(n);
    for (int i = 0; i < n; ++i) {
        std::cin >> v[i];
        observations[i].start = v[i];
    }
    std::vector<Gate> gates(channels);
    for (auto& g : gates) std::cin >> g.d >> g.g >> g.s >> g.sign >> g.beta;
    std::vector<Pair> resistors(wires), capacitors(caps);
    for (auto& r : resistors) std::cin >> r.a >> r.b >> r.value;
    for (auto& c : capacitors) std::cin >> c.a >> c.b >> c.value;
    Storage storage(n, capacitors);

    Row force(n), trial(n+sources), a(n), b(n), c(n), d(n), slope(sources), begin(sources);
    auto current = [&](const Row& x, Row& out) {
        auto inject = [&](int p, int q, double i) {
            if (p < n) out[p] -= i;
            if (q < n) out[q] += i;
        };
        for (auto [p, q, r] : resistors) inject(p,q,(x[p]-x[q])/r);
        for (auto [drain, gate, source, sign, beta] : gates) {
            if (sign*(x[drain]-x[source]) < 0) std::swap(drain, source);
            double z = sign*(x[gate]-x[source]) - .45;
            if (z <= 0) continue;
            double drop = sign*(x[drain]-x[source]);
            double f = z < drop ? .5*z*z : (z-.5*drop)*drop;
            inject(drain, source, sign * beta * f * (1 + .04*drop));
        }
    };
    for (int segment = 0; segment < intervals; ++segment) {
        double left, right;
        std::cin >> left >> right;
        for (int i = 0; i < sources; ++i) {
            double end;
            std::cin >> begin[i] >> end;
            slope[i] = (end - begin[i]) / (right - left);
            v[n+i] = begin[i];
        }
        if (!segment) {
            current(v,a);
            for (double residual : a)
                if (std::abs(residual) > 1e-12) throw std::runtime_error("unbalanced initial KCL");
        }
        std::fill(force.begin(), force.end(), 0);
        for (auto [p, q, cap] : capacitors) {
            if (p < n && q >= n) force[p] += cap*slope[q-n];
            if (q < n && p >= n) force[q] += cap*slope[p-n];
        }
        int steps = int(std::ceil((right-left)/max_h));
        double h = (right-left)/steps;
        for (int j = 0; j < steps; ++j) {
            auto stage = [&](const Row& delta, double dt, Row& out) {
                for (int i = 0; i < n; ++i) trial[i] = v[i] + dt*delta[i];
                for (int i = 0; i < sources; ++i)
                    trial[n+i] = begin[i] + (j*h + dt)*slope[i];
                out = force;
                current(trial, out);
                storage.solve(out);
            };
            stage(force,0,a);
            stage(a,h/2,b);
            stage(b,h/2,c);
            stage(c,h,d);
            for (int i = 0; i < n; ++i) {
                double old = v[i];
                v[i] += (h/6)*(a[i]+2*b[i]+2*c[i]+d[i]);
                observations[i].step(left + j*h, h, old, v[i]);
            }
        }
    }
    for (int i = 0; i < n; ++i) {
        auto z = observations[i];
        std::cout << z.start << ' ' << z.peak << ' ' << z.peak_time << ' '
                  << z.entry << ' ' << z.recovery << ' ' << z.pulses << ' ' << v[i] << '\n';
    }
}
}

int main() {
    std::cin.exceptions(std::ios::failbit | std::ios::badbit);
    std::cout << std::setprecision(17);
    try { run(); }
    catch (const std::exception& e) { std::cerr << e.what() << '\n'; return 1; }
}
