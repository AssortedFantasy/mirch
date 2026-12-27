#include "disturb_flow.hpp"
#include "error.hpp"
#include "system.hpp"

#include <algorithm>
#include <cmath>
#include <map>

namespace mirch {
namespace {
struct Rail { int node; double sign; const Device* device; };
struct Channel { int drain, gate, source; double sign, beta, vto, lambda; };

// Eliminate grounded ideal voltage sources in a circuit with constant charge
// matrix. Every free node needs a capacitance to a prescribed node, giving a
// strictly positive definite mass matrix even in the presence of coupling.
class Flow {
    const Circuit& c;
    vector<Rail> inputs;
    vector<int> free;
    vector<Entry> resistors, coupling, injection, factors;
    vector<Channel> transistors;
    Vec diagonal, grounded, inverse, drive, slope, original, residual, magnitude;
    vector<bool> rail;
    vector<long double> precise, imbalance, scale;
    double limit = infinity;
    bool prescribed(int p) const { return p < 0 || rail[p]; }

    bool source(const Device& d) {
        int p = d.pin[0], n = d.pin[1];
        if ((p < 0) == (n < 0) || rail[std::max(p,n)]) return false;
        if (d.source.wave != Wave::DC && d.source.wave != Wave::PWL &&
            d.source.wave != Wave::Pulse) return false;
        rail[std::max(p,n)] = true;
        inputs.push_back({std::max(p,n), p < 0 ? -1. : 1., &d});
        return true;
    }

    void cap(int i, int j, double value) {
        if (value == 0 || i == j) return;
        if (prescribed(i)) std::swap(i,j);
        if (prescribed(i)) return;
        diagonal[i] += value;
        if (prescribed(j)) {
            grounded[i] += value;
            if (j >= 0) injection.push_back({i,j,value});
        } else {
            diagonal[j] += value;
            coupling.push_back({i,j,value});
        }
    }

    // Sparse LDL^T, used for every Runge-Kutta stage. Fall back before
    // pathological fill. The ODE checks residuals against the original C.
    bool factor() {
        vector<std::map<int,double>> a(c.nodes);
        for (auto [i,j,v] : coupling)
            a[std::min(i,j)][std::max(i,j)] -= v;
        inverse = diagonal;
        for (int k : free) {
            if (!(grounded[k] > 0 && grounded[k] >= 1e-5 * diagonal[k] &&
                  inverse[k] >= 0.99 * grounded[k])) return false;
            inverse[k] = 1 / inverse[k];
            if (!std::isfinite(inverse[k]) || a[k].size() > 64) return false;
            for (auto t = a[k].begin(); t != a[k].end(); ++t) {
                auto [i,v] = *t;
                double multiplier = v * inverse[k];
                factors.push_back({i,k,multiplier});
                inverse[i] -= multiplier * v;
                auto next = t;
                for (++next; next != a[k].end(); ++next)
                    a[i][next->first] -= multiplier * next->second;
            }
        }
        return true;
    }

    bool compile() {
        if (c.opt.given || !c.queries.empty()) return false;
        for (const auto& d : c.devices)
            if (d.kind == Kind::V && !source(d)) return false;
        for (int i = 0; i < c.nodes; ++i) if (!rail[i]) free.push_back(i);
        if (free.empty()) return false;
        for (const auto& d : c.devices) {
            auto [i,j,s,b] = d.pin;
            if (d.kind == Kind::V) continue;
            if (d.kind == Kind::R) {
                resistors.push_back({i,j,1 / d.value});
            } else if (d.kind == Kind::C) {
                cap(i,j,d.value);
            } else if (d.kind == Kind::NMOS || d.kind == Kind::PMOS) {
                const auto& m = d.model;
                if (m.level != 1 || m.gamma != 0 || b != s) return false;
                double sign = d.kind == Kind::NMOS ? 1 : -1;
                transistors.push_back({i,j,s,sign,m.kp*(d.w/d.l),m.vto,m.lambda});
                cap(j,s,m.cgs);
                cap(j,i,m.cgd);
            } else return false;
        }
        return factor();
    }

    double at(const Rail& r, double t) const {
        return r.sign * r.device->source.at(t,r.device->value);
    }
    void tiny_solve(Vec& f) {
        // Even a well-conditioned C can give a subnormal derivative
        // hundreds of coupling hops away. Retry in extended precision,
        // round once and independently check the original equations.
        if (std::numeric_limits<long double>::min_exponent >=
            std::numeric_limits<double>::min_exponent)
            throw Error("E_FLOW","Extended range unavailable.");
        precise.assign(original.begin(),original.end());
        for (auto [i,j,v] : factors) precise[i] -= v*precise[j];
        for (int i : free) precise[i] *= inverse[i];
        for (auto k = factors.rbegin(); k != factors.rend(); ++k)
            precise[k->col] -= k->value * precise[k->row];
        imbalance.resize(c.nodes);
        scale.resize(c.nodes);
        for (int i : free) {
            f[i] = double(precise[i]);
            long double v = static_cast<long double>(diagonal[i])*f[i];
            imbalance[i] = original[i] - v;
            scale[i] = std::abs(original[i]) + std::abs(v);
        }
        for (auto [i,j,v] : coupling) {
            long double c = v;
            imbalance[i] += c*f[j];
            imbalance[j] += c*f[i];
            scale[i] += std::abs(c*f[j]);
            scale[j] += std::abs(c*f[i]);
        }
        for (int i : free) {
            long double r = std::abs(imbalance[i]);
            if (!std::isfinite(scale[i]) || !std::isfinite(r))
                throw Error("E_FLOW","Nonfinite extended solve.");
            if (r > 1e-10L*scale[i]) {
                // Half a subnormal quantum per rounded derivative times
                // the absolute row sum, which is at most twice C_ii.
                long double allowance = static_cast<long double>(diagonal[i]) *
                                        std::numeric_limits<double>::denorm_min();
                if (scale[i] > 1e-300L || r > allowance + 1e-10L*scale[i])
                    throw Error("E_FLOW","Extended capacitance balance failed at " + c.names[i]);
                ++stats->underflow_rows;
            }
            if (scale[i]) stats->worst_backward_error =
                std::max(stats->worst_backward_error,double(r/scale[i]));
        }
    }

    void rates(Vec& x, Vec& f, double t) {
        for (const auto& r : inputs) x[r.node] = at(r,t);
        f = drive;
        for (auto [i,j,g] : resistors) {
            double current = (get(x,i) - get(x,j)) * g;
            if (i >= 0) f[i] -= current;
            if (j >= 0) f[j] += current;
        }
        for (auto [d,g,s,sign,beta,vto,lambda] : transistors) {
            double vd = get(x,d), vs = get(x,s);
            double v = sign * (vd - vs);
            double over = sign * (get(x,g) - (v < 0 ? vd : vs) - vto);
            if (over <= 0) continue;
            double channel = std::min(std::abs(v),over);
            double current = beta*channel*(over-0.5*channel)*(1+lambda*std::abs(v));
            double flow = (v < 0 ? -sign : sign) * current;
            if (d >= 0) f[d] -= flow;
            if (s >= 0) f[s] += flow;
        }
        ++stats->solves;
        original = f;
        for (auto [i,j,v] : factors) f[i] -= v*f[j];
        for (int i : free) f[i] *= inverse[i];
        for (auto k = factors.rbegin(); k != factors.rend(); ++k)
            f[k->col] -= k->value * f[k->row];

        for (int i : free) {
            double v = diagonal[i]*f[i];
            residual[i] = original[i] - v;
            magnitude[i] = std::abs(original[i]) + std::abs(v);
        }
        for (auto [i,j,v] : coupling) {
            residual[i] += v*f[j];
            residual[j] += v*f[i];
            magnitude[i] += std::abs(v*f[j]);
            magnitude[j] += std::abs(v*f[i]);
        }
        for (int i : free) {
            if (magnitude[i] < 1e-300 && std::abs(residual[i]) > 1e-10*magnitude[i]) {
                ++stats->solves;
                return tiny_solve(f);
            }
            if (!std::isfinite(magnitude[i]) || !std::isfinite(residual[i]) ||
                std::abs(residual[i]) > 1e-10 * magnitude[i])
                throw Error("E_FLOW", "Capacitance balance failed at " + c.names[i]);
            if (magnitude[i] > 0)
                stats->worst_backward_error = std::max(stats->worst_backward_error,
                                                        std::abs(residual[i])/magnitude[i]);
        }
    }
    // A channel can turn on just before D=S and be invisible at *all*
    // embedded derivative samples. Resolve changes of both signed gate
    // overdrives, including reverse operation. A cubic Hermite segment lies
    // inside its four Bernstein controls. A same-side endpoint pair alone
    // cannot exclude an interior threshold crossing.
    double boundary(const Vec& x, const Vec& y, const Vec& k1, const Vec& k4,
                    double h, double level) const {
        auto rate = [&](const Vec& k, int i) {
            return i < 0 ? 0. : rail[i] ? slope[i] : k[i];
        };
        double fraction = 1;
        auto inspect = [&](int i, int j, double v, bool split) {
            double a = get(x,i)-get(x,j)-v, b = get(y,i)-get(y,j)-v;
            double eps = 64 * std::numeric_limits<double>::epsilon() *
                (std::abs(v) + std::abs(get(x,i)) + std::abs(get(y,i)) +
                 std::abs(get(x,j)) + std::abs(get(y,j)));
            if ((a < -eps && b > eps) || (a > eps && b < -eps)) {
                if (split) fraction = std::min(fraction, a/(a-b));
                return;
            }
            double left = a + (h/3)*(rate(k1,i)-rate(k1,j));
            double right = b - (h/3)*(rate(k4,i)-rate(k4,j));
            if ((a <= eps && b <= eps && std::max(left,right) > eps) ||
                (a >= -eps && b >= -eps && std::min(left,right) < -eps))
                fraction = std::min(fraction, 0.5);
        };
        for (const auto& m : transistors) {
            inspect(m.gate,m.source,m.vto,true);
            inspect(m.gate,m.drain,m.vto,true);
        }
        for (int i : free) inspect(i,-1,level,false);
        return fraction;
    }

    Stats* stats;
public:
    Flow(const Circuit& c, Stats& s) : c(c), diagonal(c.nodes), grounded(c.nodes),
        drive(c.nodes), slope(c.nodes), residual(c.nodes), magnitude(c.nodes),
        rail(c.nodes), stats(&s) {}

    bool run(const Sample& sample, double threshold) {
        if (!compile()) return false;
        Vec x = op(c,*stats), k1, k2, k3, k4, temp(c.nodes), y(c.nodes);
        ++stats->factors;
        stats->method = "disturb-bs32";
        sample(0,x);
        double time = 0;
        double h = c.opt.maxstep;
        int rejected = 0;
        while (time < c.opt.stop) {
            double finish = c.opt.stop;
            for (const auto& r : inputs)
                finish = std::min(finish, r.device->source.next(time));
            bool moving = false;
            for (const auto& r : inputs) {
                slope[r.node] = (at(r,finish) - at(r,time)) / (finish-time);
                moving |= slope[r.node] != 0;
            }
            std::fill(drive.begin(),drive.end(),0);
            for (auto [i,j,v] : injection) drive[i] += v*slope[j];
            rates(x,k1,time);
            limit = moving ? std::min(c.opt.maxstep,(finish-time)/16) : c.opt.maxstep;
            while (time < finish) {
                if (stats->steps >= c.opt.maxsteps)
                    throw Error("E_FLOW","Explicit solver reached the step limit.");
                h = std::min(h,limit);
                double left = finish - time;
                double end = h >= left ? finish : time + (left < h*1.2 ? left/2 : h);
                h = end - time;
                if (!(h > 0)) throw Error("E_FLOW","Cannot resolve explicit step.");
                // Embedded Bogacki-Shampine 3(2), with cached endpoint
                // derivative except at source corners.
                for (int i : free) temp[i] = x[i] + h*0.5*k1[i];
                rates(temp,k2,time+h*0.5);
                for (int i : free) temp[i] = x[i] + h*0.75*k2[i];
                rates(temp,k3,time+h*0.75);
                for (int i : free) y[i] = x[i] + h*(2*k1[i]+3*k2[i]+4*k3[i])/9;
                rates(y,k4,end);
                double error = 0;
                for (int i : free) {
                    double diff = h*(-5*k1[i]+6*k2[i]+8*k3[i]-9*k4[i])/72;
                    double tol = c.opt.atol + std::min(c.opt.rtol,1e-4) *
                        std::max(std::abs(x[i]),std::abs(y[i]));
                    // Hermite midpoint. Control curvature as well as the
                    // embedded estimator to avoid hiding a returning pulse.
                    double mid = h/8*(k1[i]-k4[i]);
                    temp[i] = 0.5*x[i] + 0.5*y[i] + mid;
                    double ratio = std::max(std::abs(diff),std::abs(mid)/8) / tol;
                    if (!std::isfinite(ratio)) throw Error("E_FLOW","Unresolved explicit update.");
                    error = std::max(error,ratio);
                }
                if (error > 1) {
                    ++stats->rejected;
                    if (++rejected > 20) throw Error("E_FLOW","Repeated explicit rejection.");
                    h *= std::max(0.1,0.8/std::cbrt(error));
                    continue;
                }
                double part = boundary(x,y,k1,k4,h,threshold);
                if (part < 1) {
                    double knot = time + h*part;
                    if (knot <= time || knot >= end || ++rejected > 50)
                        throw Error("E_FLOW","Cannot resolve internal channel boundary.");
                    ++stats->rejected;
                    h = knot-time;
                    continue;
                }
                rejected = 0;
                ++stats->steps;
                double mid = time + h*0.5;
                if (mid > time && mid < end) {
                    for (const auto& r : inputs) temp[r.node] = at(r,mid);
                    sample(mid,temp);
                }
                sample(end,y);
                time = end;
                x.swap(y);
                k1.swap(k4);
                h *= error == 0 ? 4 : std::clamp(0.85/std::cbrt(error),0.5,4.);
            }
        }
        return true;
    }
};
} // namespace

bool disturb_flow(const Circuit& c, const Sample& sample, double threshold, Stats& stats) {
    return Flow(c,stats).run(sample,threshold);
}
}
