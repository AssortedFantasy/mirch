// Independent reference for the specific feed-forward CMOS family in check.py.
// Time in ps, capacitance in fF, current in mA, charge in fC.
#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>

namespace {
using State = std::array<double, 9>; // charge from supply, stages 1..8

// Positive current magnitude with source at the corresponding rail.
double channel(double overdrive, double drop, double beta, double lambda) {
    if (overdrive <= 0) return 0;
    const double v = std::min(overdrive, drop);
    return beta * v * (overdrive - v * .5) * (1 + lambda * drop);
}

struct Chain {
    int n;
    double scale, load;
    bool rising;

    State derivative(double t, const State &x) const {
        State dx{};
        double gate = 1.8 * std::min(1., t / 100);
        if (!rising) gate = 1.8 - gate;
        for (int i = 1; i <= n; ++i) {
            const double w = i == n ? scale : 1;
            double p = channel(1.3 - gate, 1.8 - x[i], .1 * 1.7 / .18 * w, .025);
            double m = channel(gate - .45, x[i], .2 / .18 * w, .04);
            dx[i] = (p - m) / (i == n ? load : 10);
            dx[0] += p;
            gate = x[i];
        }
        return dx;
    }

    // The input is constant in [0, 1 ns], so start from the exact initial rails.
    State solve(int steps_per_ps) const {
        State x{};
        if (n < 2 || n > 8 || n % 2) throw std::runtime_error("invalid chain length");
        for (int i = 1; i <= n; ++i) x[i] = ((i % 2) == rising) ? 1.8 : 0;
        double h = 1.0 / steps_per_ps;
        std::array<double, 3> edges{};
        for (int k = 0; k < 9000 * steps_per_ps; ++k) {
            double t = k * h;
            auto stage = [&](const State& dx, double dt) {
                State y{};
                for (int j = 0; j <= n; ++j) y[j] = x[j] + dt * dx[j];
                return derivative(t + dt, y);
            };
            double prev = x[n];
            auto a = derivative(t, x);
            auto b = stage(a, h/2);
            auto c = stage(b, h/2);
            auto d = stage(c, h);
            for (int j = 0; j <= n; ++j)
                x[j] += h / 6 * (a[j] + 2*b[j] + 2*c[j] + d[j]);
            if (rising ? x[n] < prev - 1e-12 : x[n] > prev + 1e-12)
                throw std::runtime_error("nonmonotone output");
            for (int i = 0; i < 3; ++i) {
                const double level = .36 + i * .54;
                if (rising ? (prev < level && level <= x[n]) : (prev > level && level >= x[n]))
                    edges[i] = 1e-12 * (1000 + t + h * (level - prev) / (x[n] - prev));
            }
        }
        for (double t : edges) {
            if (!(t > 1e-9)) throw std::runtime_error("missing edge");
            std::cout << t << ' ';
        }
        return x;
    }
};
} // namespace

int main() {
    Chain c;
    int steps;
    std::cout << std::setprecision(17);
    while (std::cin >> c.n >> c.scale >> c.load >> c.rising >> steps) {
        auto x = c.solve(steps);
        std::cout << -1e-15 * x[0];
        for (int i = 1; i <= c.n; ++i) std::cout << ' ' << x[i];
        std::cout << '\n';
    }
    if (!std::cin.eof()) return 1;
}
