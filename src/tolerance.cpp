#include "error.hpp"
#include "linear.hpp"
#include "tolerance_sign.hpp"

#include <algorithm>
#include <cmath>

namespace mirch::tolerance {
namespace {

struct Bias {
    Vec x, z; // voltage response to b and to probe c
};

double drop(const Vec& x, const Edge& e) { return x[e.a] - x[e.b]; }

struct Search {
    const Network& net;
    Stats& stats;
    Entries matrix;
    Linear solver;

    Search(const Network& net, Stats& stats) : net(net), stats(stats) {}

    // One factorization serves both the actual drive and an adjoint injection.
    Bias solve(const Vec& d) {
        matrix.clear();
        Vec x(net.order.size()), z(net.order.size());
        for (int i : net.order) {
            x[net.free_id[i]] = net.b[i];
            z[net.free_id[i]] = (i == net.p) - (i == net.q);
        }
        for (size_t k = 0; k < net.edges.size(); ++k) {
            const auto& e = net.edges[k];
            if (!e.active) continue;
            double g = 1/(e.r*(1+d[k]));
            auto stamp = [&](int a, int b) {
                int i = net.free_id[a], j = net.free_id[b];
                if (i < 0) return;
                matrix.push_back({i,i,g});
                if (j >= 0) matrix.push_back({i,j,-g});
                else x[i] += g*net.rail[b];
            };
            stamp(e.a,e.b);
            stamp(e.b,e.a);
        }
        if (!x.empty()) {
            solver.solve(matrix,x,stats);
            solver.solve(matrix,z,stats);
        }
        Bias result{net.rail, Vec(net.n+1)};
        for (int i : net.order) {
            result.x[i] = x[net.free_id[i]];
            result.z[i] = z[net.free_id[i]];
        }
        return result;
    }

    // With every other resistor fixed, the response is fractional linear
    // in R_k. A nonzero derivative points to the better endpoint on that
    // coordinate. Simultaneous updates can cycle, so polish one edge at a time.
    Vec corner(int s, const Bias& nominal) const {
        Vec d(net.edges.size());
        for (size_t k = 0; k < d.size(); ++k) {
            auto& e = net.edges[k];
            d[k] = s*drop(nominal.x,e)*drop(nominal.z,e) >= 0 ? e.tol : -e.tol;
        }
        return d;
    }

    bool improve(int s, const Bias& pair, Vec& d, const string& fixed) const {
        double best = 0;
        size_t key = 0;
        for (size_t k = 0; k < d.size(); ++k) {
            auto& e = net.edges[k];
            if (fixed[k] != '?') continue;
            double gain = -s*d[k]*drop(pair.x,e)*drop(pair.z,e)/e.r;
            if (gain > best) {
                best = gain;
                key = k;
            }
        }
        if (!best) return false;
        d[key] = -d[key];
        return true;
    }

    // At a fixed corner the excess of the alternate endpoint's penalty
    // over the chosen one's has form A/alpha+B+C alpha with A,C >= 0.
    // Minimize the sum of positive parts by bisection in log(alpha).
    double scale(int s, const Bias& pair, const Vec& d) const {
        double a = 0, b = 0;
        for (const auto& e : net.edges) {
            if (!e.active) continue;
            double x = drop(pair.x,e), z = drop(pair.z,e);
            a += x*x/e.r;
            b += z*z/e.r;
        }
        double center = a > 0 && b > 0 ? std::sqrt(a/b) : 1;
        if (!(center > 0 && std::isfinite(center))) return 1;
        double lo = center/128, hi = center*128, alpha = center;
        for (int pass = 0; pass < 14; ++pass) {
            double derivative = 0;
            for (size_t k = 0; k < d.size(); ++k) {
                const auto& e = net.edges[k];
                if (!e.active || !d[k]) continue;
                double x = drop(pair.x,e), z = s*alpha*drop(pair.z,e);
                double excess = d[k]*(d[k]*(x*x+z*z) - 2*x*z);
                if (excess > 0)
                    derivative += d[k]*d[k]*(z*z-x*x)/(e.r*(1-d[k])*(1+d[k])*(1+d[k]));
            }
            if (!derivative) break;
            if (derivative < 0) lo = alpha;
            else hi = alpha;
            alpha = std::sqrt(lo*hi);
        }
        return alpha > 0 && std::isfinite(alpha) ? alpha : center;
    }

    Proof polarize(int s, double alpha, const Bias& pair, const Vec& d) const {
        Proof proof{alpha,pair.x,Vec(d.size())};
        for (int i : net.order) proof.voltage[i] -= s*alpha*pair.z[i];
        for (size_t k = 0; k < d.size(); ++k) {
            auto& e = net.edges[k];
            if (e.active)
                proof.flow[k] = (drop(pair.x,e) + s*alpha*drop(pair.z,e))/(e.r*(1+d[k]));
        }
        return proof;
    }

    // A convex combination of the two endpoint penalties uses an arithmetic
    // mixture of R for the flow, and of G for the dual voltage. Take one
    // residual correction with the existing corner factor. This is just a
    // proposal. The certificate recomputes all tree currents independently.
    void correct(Vec& v, int s, double alpha, const Vec& d, bool primal) {
        Vec residual(net.order.size());
        for (int i : net.order)
            residual[net.free_id[i]] = net.b[i] + s*alpha*((i == net.p) - (i == net.q));
        for (size_t k = 0; k < d.size(); ++k) {
            const auto& e = net.edges[k];
            if (!e.active) continue;
            double g = primal ? 1/(1+d[k]) : (1-d[k])/(1-e.tol*e.tol);
            double flow = g*drop(v,e)/e.r;
            int a = net.free_id[e.a], b = net.free_id[e.b];
            if (a >= 0) residual[a] -= flow;
            if (b >= 0) residual[b] += flow;
        }
        solver.solve(matrix,residual,stats);
        for (int i : net.order) v[i] += residual[net.free_id[i]];
    }

    void mix(int s, double alpha, const Bias& pair, Vec d, Side& result, const string& fixed) {
        Proof trial = result.global;
        Vec x = pair.x;
        for (int i : net.order) x[i] += s*alpha*pair.z[i];
        for (int iter = 0; iter < 4; ++iter) {
            bool changed = false;
            for (size_t k = 0; k < d.size(); ++k) {
                const auto& e = net.edges[k];
                if (!e.active || e.tol == 0 || fixed[k] != '?') continue;
                double u = trial.flow[k]*e.r, v = drop(trial.voltage,e);
                double a = u*u, b = v*v/(1-e.tol*e.tol);
                if (!(a+b > 0)) continue;
                double next = std::clamp(d[k]+(a-b)/(a/(1+d[k])+b/(1-d[k])), -e.tol,e.tol);
                changed |= next != d[k];
                d[k] = next;
            }
            if (!changed) break;
            correct(x,s,alpha,d,true);
            correct(trial.voltage,-s,alpha,d,false);
            for (size_t k = 0; k < d.size(); ++k) {
                const auto& e = net.edges[k];
                if (e.active) trial.flow[k] = drop(x,e)/(e.r*(1+d[k]));
            }
            double upper = net.bound(s,trial,&fixed);
            if (upper < result.outer) {
                result.outer = upper;
                result.global = trial;
                result.mixed_steps = iter + 1;
            } else break;
        }
    }

    // A drop sign that cannot change throughout the box fixes the
    // derivative sign when paired with an equally stable adjoint drop.
    // Freeze those endpoints and repeat on the remaining face.
    void restrict_box(int s, const Bias& nominal, const Projector& projector,
                      string& fixed, Side& side) {
        Vec d(net.edges.size());
        Bias pair = nominal;
        for (int iter=0; iter<32; ++iter) {
            Vec dx = projector.radius(net,d,pair.x,false);
            if (dx.empty()) break;
            Vec dz = projector.radius(net,d,pair.z,true);
            if (dz.empty()) break;
            bool changed = false;
            for (size_t k=0; k<d.size(); ++k) {
                if (fixed[k] != '?') continue;
                auto& e = net.edges[k];
                double x = drop(pair.x,e), z = drop(pair.z,e);
                if (std::nextafter(std::abs(x),0.) <= dx[k] ||
                    std::nextafter(std::abs(z),0.) <= dz[k]) continue;
                bool high = s > 0 ? (x > 0) == (z > 0) : (x > 0) != (z > 0);
                fixed[k] = high ? '+' : '-';
                d[k] = high ? e.tol : -e.tol;
                changed = true;
            }
            if (!changed) break;
            side.steps.push_back({std::move(pair.x),std::move(pair.z),
                                  std::move(dx),std::move(dz),fixed});
            if (fixed.find('?') == string::npos) break;
            pair = solve(d);
        }
    }

    Side optimize_side(int s, const Bias& nominal, const Projector* projector) {
        Side result{};
        string fixed(net.edges.size(),'?');
        for (size_t k=0; k<net.edges.size(); ++k)
            if (!net.edges[k].active || !net.edges[k].tol) fixed[k] = '+';
        if (projector) restrict_box(s,nominal,*projector,fixed,result);
        Vec d = corner(s,nominal);
        for (size_t k=0; k<d.size(); ++k)
            if (fixed[k] != '?') d[k] = (fixed[k] == '+' ? 1 : -1)*net.edges[k].tol;
        Bias pair = solve(d);
        for (int pass = 0; pass < 3 && improve(s,pair,d,fixed); ++pass)
            pair = solve(d);
        for (double f : d) result.signs.push_back(f < 0 ? '-' : '+');
        double alpha = scale(s,pair,d);
        result.upper = polarize(s,alpha,pair,d);
        result.lower = polarize(-s,alpha,pair,d);
        result.witness_hi = net.bound(s,result.upper,&result.signs);
        result.witness_lo = -net.bound(-s,result.lower,&result.signs);
        result.outer = net.bound(s,result.upper,&fixed);
        result.global = result.upper;
        if (fixed.find('?') != string::npos) mix(s,alpha,pair,d,result,fixed);
        if (!(result.witness_lo <= result.witness_hi && result.witness_lo <= result.outer))
            throw Error("E_TOLERANCE", "inconsistent tolerance endpoints");
        return result;
    }
};
} // namespace

Envelope optimize(const Network& net, bool refine) {
    Envelope result;
    Search search(net,result.stats);
    auto nominal = search.solve(Vec(net.edges.size()));
    if (refine) {
        try {
            Projector projection(net);
            result.low = search.optimize_side(-1,nominal,&projection);
            result.high = search.optimize_side(1,nominal,&projection);
            result.refinement = "attempted";
            return result;
        } catch (const Error& e) {
            if (e.code != "E_REFINE_SIZE" && e.code != "E_RANGE") throw;
            result.refinement = e.code == "E_REFINE_SIZE" ? "size_fallback" : "range_fallback";
        }
    }
    result.low = search.optimize_side(-1,nominal,nullptr);
    result.high = search.optimize_side(1,nominal,nullptr);
    return result;
}
} // namespace mirch::tolerance
