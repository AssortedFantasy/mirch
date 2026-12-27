// Independent time-domain solution for the fixed NAND cell family.
// Inputs are operand tuples, never an elaborated circuit or a simulator trace.
// Units internally: V, ps, fF, mA and fC.
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {
using Vec = std::vector<double>;
constexpr double supply = 1.8;
constexpr int maxbits = 16;

// Signed drain-to-source current. Reflect p channels about the supply before use.
// Saturation and linear regions are separated at pinch-off.
double channel(double g, double d, double s, double beta, double vt, double lambda) {
    double sign = 1;
    if (d < s) {
        std::swap(d, s);
        sign = -1;
    }
    double drive = g - s - vt;
    if (drive <= 0) return 0;
    double drop = d - s;
    double i = drop >= drive ? drive*drive/2 : drop * (drive - drop/2);
    return sign * beta * (1 + lambda*drop) * i;
}

struct Gate {
    int upper, lower, out;
};

struct Trace {
    std::vector<double> crossings;
    double lo, hi;
    void start(double x) { lo = hi = x; crossings.clear(); }
    void update(double t, double h, double before, double after) {
        lo = std::min(lo, after);
        hi = std::max(hi, after);
        for (double level : {.36, .90, 1.44}) {
            bool rise = before < level && after >= level;
            bool fall = before > level && after <= level;
            if (rise || fall) {
                double code = (rise ? 1 : -1) * std::round(level * 100 / supply);
                crossings.push_back(code);
                crossings.push_back(t + h*(level-before)/(after-before));
            }
        }
    }
};

struct Circuit {
    int bits, span, per_ps, skew;
    bool coupled;
    std::vector<Gate> stack;
    std::vector<int> outputs;
    Vec state, a, b, c, d, work, low, high, initial_drive, drive_delta;
    std::vector<Trace> pins;

    int nand(int u, int v) {
        int y = int(state.size());
        stack.push_back({u,v,y});
        bool upper = state[u] > 0, lower = state[v] > 0;
        state.push_back(upper && lower ? 0. : supply);
        state.push_back(upper && !lower ? supply : 0.);
        return y;
    }
    int xor_out(int x, int y, int xy) {
        int l = nand(x, xy), r = nand(y, xy);
        return nand(l, r);
    }
    Vec operands(int x, int y) const {
        Vec result;
        for (int num : {x, y}) {
            for (int bit = 0; bit < bits; ++bit)
                result.push_back(num & (1 << bit) ? supply : 0.);
        }
        return result;
    }

    Circuit(int n, int window, int density, int skew_ps, bool parasitic, bool multiply,
            int first, int second)
        : bits(n), span(window), per_ps(density), skew(skew_ps), coupled(parasitic),
          state(operands(first, second)), pins(2*n) {
        if (multiply) wallace();
        else ripple();
        a = b = c = d = work = Vec(state.size());
    }
    void ripple() {
        outputs.resize(2*bits);
        int carry = -1;
        for (int k = 0; k < bits; ++k) {
            int ab = nand(k, bits+k);
            int prop = xor_out(k, bits+k, ab);
            if (carry < 0) {
                outputs[k] = prop;
                carry = nand(ab, ab);
            } else {
                int mask = nand(prop, carry);
                outputs[k] = xor_out(prop, carry, mask);
                carry = nand(ab, mask);
            }
            outputs[bits+k] = carry;
        }
    }

    void wallace() {
        using Layer = std::vector<std::vector<int>>;
        Layer src(2*bits);
        for (int weight = 0; weight < 2*bits-1; ++weight)
            for (int x = std::max(0, weight-bits+1); x <= std::min(weight, bits-1); ++x) {
                int wire = nand(x, bits+weight-x);
                src[weight].push_back(nand(wire, wire));
            }
        // A 3:2 compressor is two XORs and the carry generate/propagate OR.
        auto compress = [&](const int* p, bool half = false) {
            int g = nand(p[0], p[1]), u = xor_out(p[0], p[1], g);
            if (half) return std::pair{u, nand(g, g)};
            int t = nand(u, p[2]);
            return std::pair{xor_out(u, p[2], t), nand(g, t)};
        };
        for (;;) {
            Layer dst(2*bits);
            bool changed = false;
            for (size_t i = 0; i < src.size(); ++i) {
                const auto& wires = src[i];
                size_t k = 0;
                for (; k+3 <= wires.size(); k+=3) {
                    auto [digit, next] = compress(&wires[k]);
                    dst[i].push_back(digit);
                    dst.at(i+1).push_back(next);
                    changed = true;
                }
                dst[i].insert(dst[i].end(), wires.begin()+k, wires.end());
            }
            if (!changed) break;
            src.swap(dst);
        }
        for (size_t i = 0; i < src.size(); ++i) {
            if (src[i].size() == 1) outputs.push_back(src[i].front());
            else {
                if (src[i].empty() || src[i].size() > 3) throw std::runtime_error("bad final column");
                auto [digit, next] = compress(src[i].data(), src[i].size() == 2);
                outputs.push_back(digit);
                src.at(i+1).push_back(next);
            }
        }
    }
    int output(int j) const { return outputs[j]; }

    double derivative(double within, Vec& x, Vec& slope) const {
        double u = std::min(1., within/100.);
        double v = std::clamp((within-skew)/100., 0., 1.);
        for (int i = 0; i < 2*bits; ++i)
            x[i] = initial_drive[i] + (i < bits ? u : v)*drive_delta[i];
        double drawn = 0;
        for (auto [top, bot, y] : stack) {
            double upper_n = channel(x[top], x[y], x[y+1], .2*2/.18, .45, .04);
            double lower_n = channel(x[bot], x[y+1], 0., .2*2/.18, .45, .04);
            double upper_p = channel(supply-x[top], supply-x[y], 0., .1*1.7/.18, .5, .025);
            double lower_p = channel(supply-x[bot], supply-x[y], 0., .1*1.7/.18, .5, .025);
            double up = upper_p + lower_p;
            slope[y] = (up-upper_n)/10;
            slope[y+1] = (upper_n-lower_n)/5;
            drawn += up;
        }
        if (coupled) {
            // Invert [10.2, -0.2; -0.2, 10.2] fF on each (sum,carry) pair.
            for (int j = 0; j < bits; ++j) {
                int s = output(j), k = output(bits+j);
                double change = (slope[s]-slope[k])*(.2/10.4);
                slope[s] -= change;
                slope[k] += change;
            }
        }
        return drawn;
    }

    void window(int j, int first, int second, std::ofstream& trace) {
        double start = 500 + j*span;
        // The specified precharge is an exact zero-current equilibrium, so the
        // initial quiescent 500 ps require no integration.
        initial_drive.assign(state.begin(), state.begin()+2*bits);
        drive_delta = operands(first, second);
        for (int k = 0; k < 2*bits; ++k) drive_delta[k] -= initial_drive[k];
        for (int k = 0; k < 2*bits; ++k) pins[k].start(state[output(k)]);
        low = high = state;
        double h = 1./per_ps, charge = 0;
        auto prepare = [&](const Vec& slope, double interval) {
            for (int k = 2*bits; k < int(state.size()); ++k)
                work[k] = state[k] + interval*slope[k];
        };
        for (int step = 0; step < span*per_ps; ++step) {
            double t = step*h;
            double ia = derivative(t, state, a);
            prepare(a,h/2);
            double ib = derivative(t+h/2, work, b);
            prepare(b,h/2);
            double ic = derivative(t+h/2, work, c);
            prepare(c,h);
            double id = derivative(t+h, work, d);
            charge += (ia+2*ib+2*ic+id)*h/6;
            for (int k = 2*bits; k < int(state.size()); ++k) {
                work[k] = state[k] + h/6*(a[k]+2*b[k]+2*c[k]+d[k]);
                if (!std::isfinite(work[k])) throw std::runtime_error("nonfinite RK4 state");
                low[k] = std::min(low[k],work[k]);
                high[k] = std::max(high[k],work[k]);
            }
            for (int k = 0; k < 2*bits; ++k)
                pins[k].update(start+t, h, state[output(k)], work[output(k)]);
            if (trace.is_open() && step % per_ps == 0) {
                trace << start+t << ',' << ia;
                for (int k = 0; k < 2*bits; ++k) trace << ',' << state[output(k)];
                trace << '\n';
            }
            state.swap(work);
        }

        int active = 0;
        for (int k = 2*bits; k < int(state.size()); ++k)
            active += high[k] - low[k] >= 0.1*supply;
        std::cout << j << ' ' << charge << ' ' << active << ' ' << 2*stack.size() << '\n';
        for (int k = 0; k < 2*bits; ++k) {
            const auto& pin = pins[k];
            std::cout << state[output(k)] << ' ' << pin.lo << ' ' << pin.hi;
            for (double x : pin.crossings) std::cout << ' ' << x;
            std::cout << '\n';
        }
    }
};
} // namespace

int main(int argc, char** argv) try {
    std::cout << std::setprecision(17);
    int bits, span, density, skew, coupled, multiply, num, x, y;
    if (!(std::cin >> bits >> span >> density >> skew >> coupled >> multiply >> num >> x >> y) ||
        bits < 1 || bits > maxbits || span <= 100 || density <= 0 ||
        skew < 0 || skew > span-100 || density > 10000 || span > 100000 || num < 1)
        throw std::runtime_error("invalid stimulus");
    std::ofstream trace;
    if (argc == 2) {
        trace.open(argv[1]);
        trace.exceptions(std::ios::failbit | std::ios::badbit);
        trace << std::setprecision(17) << "ps,drawn_mA";
        for (int i = 0; i < 2*bits; ++i)
            trace << ',' << (multiply ? 'p' : i < bits ? 's' : 'c') << (multiply ? i : i%bits);
        trace << '\n';
    }
    Circuit circuit(bits, span, density, skew, coupled != 0, multiply != 0, x, y);
    for (int j = 0; j < num; ++j) {
        if (!(std::cin >> x >> y)) throw std::runtime_error("missing operand pair");
        circuit.window(j, x, y, trace);
    }
} catch (const std::exception& e) {
    std::cerr << "arithmetic reference: " << e.what() << '\n';
    return 1;
}
