// Independent 2x2 charge equations with fixed RK4 steps, units ps, mA, fF.
// Neither the deck generator nor Mirch is linked into this executable.
#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>

using State = std::array<double, 12>;
using Results = std::map<std::string, double>;

// Each column stores b,z,q0,n0,q1,n1. Signed current from d to s.
// For a PMOS reflect all voltages about the supply, and swap current sign.
double channel(double d, double s, double g, double beta, double threshold = 0.3) {
    double left = std::max(g - threshold - s, 0.);
    double right = std::max(g - threshold - d, 0.);
    return (0.5 * beta) * (left * left - right * right);
}

// Ramp from off to on and back over the first and last ps.
double command(double t, int begin, int end, double on) {
    double high = std::clamp(std::min(t - begin, end - t), 0., 1.);
    return -0.75 + high * (on + 0.75);
}

struct Trial {
    int width, flip, per_ps;
    double couple, access, neighbor;

    int bit(int row, int col) const { return (row + col + flip) % 2; }

    State derivative(const State& x, double t, int plateau, bool write) const {
        State dx;
        double wl = std::clamp(std::min(t-1100., 1120.+plateau-t) / 10, 0., 1.);
        for (int c : {0,1}) {
            for (int side : {0,1}) {
                int b = 6*c + side;
                bool driven = write && !c;
                bool high = driven && side == flip;
                double pull = command(t, 0, high ? 1220+plateau : 1000, 1.5);
                double ib = channel(1, x[b], pull + x[b]/2, 10, 0);
                if (driven && !high) {
                    double sink = command(t, 1000, 1220+plateau, 1);
                    ib -= channel(x[b], 0, sink + x[b]/2, 10, 0);
                }
                for (int row : {0,1}) {
                    int j = b + 2 + 2*row;
                    double input = x[j ^ 1];
                    double beta = (j == 2 ? access : 2.) * 0.1;
                    double load = channel(x[b], x[j], row ? 0. : wl, beta);
                    ib -= load;
                    double width = j == 8 + bit(0,1) ? neighbor : 4.;
                    dx[j] = load + channel(1-x[j], 0, 1-input, 0.05)
                                 - channel(x[j], 0, input, 0.1*width);
                }
                // Eliminate the two storage derivatives from each bitline.
                double k = couple / (2 + couple);
                dx[b] = (ib + k*(dx[b+2] + dx[b+4])) / (20 + 4*k);
                for (int i : {b+2,b+4}) dx[i] = dx[i]/(2+couple) + k*dx[b];
            }
        }
        return dx;
    }

    Results solve() const {
        State x;
        for (int c : {0,1}) {
            x[6*c] = x[6*c+1] = 1;
            for (int r : {0,1}) {
                x[6*c+2+2*r] = bit(r,c);
                x[6*c+3+2*r] = 1-bit(r,c);
            }
        }
        // The all-off initial hold is a rail equilibrium.
        int start = 2000;
        Results y;
        double h = 1. / per_ps;
        for (int j : {0,1,2}) {
            bool writing = j == 1;
            int plateau = writing ? width : 2000;
            int duration = plateau + 3220;
            auto id = std::to_string(j);
            double peak = -1, quiet = -1, edge = -1;
            double direction = (flip ^ (j == 2)) ? 1. : -1.;
            for (int k = 0; k < duration * per_ps; ++k) {
                double t = double(k) / per_ps;
                auto shift = [&](const State& f, double dt) {
                    State z;
                    for (int i = 0; i < 12; ++i) z[i] = x[i] + dt*f[i];
                    return z;
                };
                auto k1 = derivative(x, t, plateau, writing);
                auto k2 = derivative(shift(k1,h/2), t+h/2, plateau, writing);
                auto k3 = derivative(shift(k2,h/2), t+h/2, plateau, writing);
                auto k4 = derivative(shift(k3,h), t+h, plateau, writing);
                double before = direction * (x[0]-x[1]);
                for (int i=0; i<12; ++i) x[i] += (k1[i] + 2*(k2[i]+k3[i]) + k4[i]) * h/6;
                double sense = direction * (x[0]-x[1]);
                if (k+1 >= 1100*per_ps) {
                    peak = std::max(peak, x[8 + bit(0,1)]);
                    if (edge < 0 && before < .1 && sense >= .1)
                        edge = t + h*(.1-before)/(sense-before);
                }
                quiet = std::max(quiet, x[4 + bit(1,0)]);
                if (!writing && k+1 == (1110+plateau)*per_ps)
                    y["sense" + id] = sense;
            }
            if (!writing && (j == 0 || width >= 500)) {
                if (edge < 0) throw std::runtime_error("missing reference crossing");
                y["read"+id] = (start+edge)*1e-12;
            }
            y["half"+id] = peak;
            y["quiet"+id] = quiet;
            for (int r : {0,1}) for (int c : {0,1}) {
                auto key = std::to_string(r)+"_"+std::to_string(c);
                y["s"+id+"_q"+key] = x[6*c+2+2*r];
                y["s"+id+"_n"+key] = x[6*c+3+2*r];
            }
            start += duration;
        }
        return y;
    }
};

int main() {
    std::cout << std::setprecision(17);
    Trial p;
    while (std::cin >> p.width >> p.flip >> p.couple >> p.access >> p.neighbor >> p.per_ps) {
        for (const auto& [name,v] : p.solve()) {
            if (!std::isfinite(v)) return 1;
            std::cout << name << '=' << v << ' ';
        }
        std::cout << '\n';
    }
    return !std::cin.eof();
}
