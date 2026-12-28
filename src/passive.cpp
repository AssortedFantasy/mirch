#include "passive.hpp"
#include "dc.hpp"
#include "device_plan.hpp"
#include "linear.hpp"
#include "magnetics.hpp"
#include "transient_feedback.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <numeric>

namespace mirch {
namespace {
constexpr int stages = 6;
constexpr double eps = std::numeric_limits<double>::epsilon();

// Radau IIA in a shifted Legendre basis. Expand dx/du on 0 <= u <= 1
// as sum y[k] P_k(2u-1). Integrating P_k gives (P_{k+1}-P_{k-1})/(4k+2)
// for k>0. At the right Radau nodes P_m=P_{m-1}. The resulting system
// is block tridiagonal even with algebraic rows. x(1)-x(0) = y[0].
struct Plan {
    const Circuit& c;
    Stats& stats;
    int n = c.size();
    DevicePlan devices{c};
    Linear lu, irregular;
    System sys, blocks;
    Vec currents, rhs, candidate, change, magnitude, residual, scale;
    struct Store { int p, n; double weight; };
    vector<Store> energy;
    vector<int> observed;
    Vec shunt;
    vector<int> contacts, algebraic;
    vector<const Device*> drives;
    vector<std::pair<int,int>> drops;
    double previous = 0;

    Plan(const Circuit& c, Stats& s) : c(c), stats(s), rhs(n*stages),
        candidate(n), change(n), magnitude(n), residual(n), scale(n), shunt(c.nodes) {}

    bool eligible() {
        if (c.opt.given || c.prebias || c.queries.empty() || !(c.opt.stop > 0))
            return false;
        for (const auto& q : c.queries)
            if (q.current || q.thermal || q.negative >= 0 || q.index < 0 ||
                (q.metric != Metric::Value && q.metric != Metric::Min && q.metric != Metric::Max))
                return false;
        vector<bool> cap(c.nodes);
        for (const auto& d : c.devices) {
            if (d.physics) return false;
            if (d.kind == Kind::V) {
                if (d.pin[0] < 0 || d.pin[1] >= 0 || (d.source.wave != Wave::PWL &&
                    d.source.wave != Wave::Pulse && d.source.wave != Wave::DC)) return false;
                drives.push_back(&d);
            } else if (d.source.wave != Wave::DC) return false;
            else if (d.kind == Kind::R || d.kind == Kind::C) {
                int a = d.pin[0], b = d.pin[1];
                if (a >= 0 && b >= 0 && a != b) drops.emplace_back(a,b);
                if (d.kind == Kind::C && a != b) {
                    energy.push_back({a,b,d.value});
                    if (a >= 0) cap[a] = true;
                    if (b >= 0) cap[b] = true;
                    if (a < 0 || b < 0) shunt[std::max(a,b)] += d.value;
                }
                if (d.kind == Kind::R && d.branch >= 0) contacts.push_back(d.branch);
            } else if (d.kind == Kind::K) {
                // 2 M i1 i2 <= |M| (i1^2+i2^2) also for reversed dots.
                for (int winding : d.windings)
                    energy.push_back({c.devices[winding].branch,-1,std::abs(mutual_inductance(c,d))});
            } else if (d.kind == Kind::L) energy.push_back({d.branch,-1,d.value});
            else return false;
        }
        // No impulsive change of a source branch current at a corner.
        for (auto d : drives) if (cap[d->pin[0]]) return false;
        for (const auto& q : c.queries) {
            if (!(shunt[q.index] > 0) || !std::isfinite(shunt[q.index])) return false;
            observed.push_back(q.index);
        }
        std::sort(observed.begin(),observed.end());
        observed.erase(std::unique(observed.begin(),observed.end()),observed.end());
        return !drives.empty();
    }

    void bind() {
        // For an algebraic equation G*x=b, collocate the derivative
        // directly by inverting the small Legendre integration block.
        // In particular an unloaded winding must have all current
        // coefficients zero. Combining neighbors first can lose this
        // exact constraint in the block solve.
        vector<bool> storage(n);
        for (auto e : sys.dq) if (e.value) storage[e.row]=true;
        for (int i=0; i<n; ++i) if (!storage[i]) algebraic.push_back(i);
        for (int k=0; k<stages; ++k) {
            for (auto [i,j,v] : sys.dq)
                blocks.dq.push_back({k*n+i,k*n+j,v});
            for (auto [i,j,v] : sys.df) {
                if (!storage[i]) {
                    blocks.df.push_back({k*n+i,k*n+j,v});
                    continue;
                }
                auto add = [&](int row, double scale) {
                    blocks.df.push_back({row*n+i,k*n+j,v*scale});
                };
                if (k == 0) add(0,.5);
                else add(k-1,-1./(4*k+2));
                add(std::min(k+1,stages-1),1./(4*k+2));
            }
        }
        auto layout = std::make_shared<JacobianLayout>();
        layout->fixed_df.assign(blocks.df.size(),true);
        layout->fixed_dq.assign(blocks.dq.size(),true);
        blocks.layout = std::move(layout);
    }

    bool trial(const Vec& x, double t, double end, double& worst) {
        double h = end-t;
        std::fill(rhs.begin()+n,rhs.end(),0);
        for (int i=0; i<n; ++i) rhs[i] = -sys.f[i];
        for (auto d : drives) rhs[d->branch] = 0;
        for (int i : contacts) rhs[i] = 0;
        // The polynomial 1-(P_6-P_5)/2 rises from zero to one at
        // every collocation node. Its derivative has Legendre
        // coefficients 1,-3,5,-7,9,-11. Apply them to any initial
        // imbalance. An affine voltage drive contributes only to y0.
        for (int i : algebraic) {
            double initial = rhs[i];
            for (int k=1; k<stages; ++k)
                rhs[k*n+i] = (k%2 ? -1 : 1)*(2*k+1)*initial;
        }
        for (auto d : drives)
            rhs[d->branch] = d->source.at(end,d->value)-d->source.at(t,d->value);
        // Keep the main factor when a breakpoint clips one step.
        // Only exact equality of the elapsed time allows a repeated solve.
        if (h == previous) lu.resolve(rhs,stats);
        else if (h != std::scalbn(1.,std::ilogb(h))) irregular.solve(blocks,1/h,rhs,stats);
        else {
            lu.solve(blocks,1/h,rhs,stats);
            previous = h;
        }
        worst = 0;
        auto tail = [&](int i, double start, double finish, double term) {
            double tol = sdirk::tolerance(c,i,std::max(std::abs(start),std::abs(finish)));
            worst = std::max(worst, 8*std::abs(term) / ((4*stages-2)*tol));
        };
        const auto* high = rhs.data() + (stages-1)*n;
        for (int i=0; i<n; ++i) {
            candidate[i] = x[i]+rhs[i];
            if (!std::isfinite(candidate[i])) return false;
            tail(i,x[i],candidate[i],high[i]);
        }
        for (auto [a,b] : drops)
            tail(a,x[a]-x[b],candidate[a]-candidate[b],high[a]-high[b]);
        // The only polynomial residual is G*y[m-1]*a(u), where
        // a=(P_m-P_{m-1})/(4m-2). Subtracting a*y[m-1] from the
        // interpolant changes that forcing into a derivative of stored
        // charge/flux. Passivity bounds its effect in the energy norm
        // by (|a(0)| + integral |a'| + max |a|)*||y[m-1]|| <= ||y[m-1]||.
        // This additional local check requires a shunt at every probe.
        long double norm2 = 0;
        for (auto [p,b,w] : energy) {
            long double v = (p<0 ? 0 : high[p]) - (b<0 ? 0 : high[b]);
            norm2 += w*v*v;
        }
        if (!std::isfinite(norm2)) return false;
        for (int i : observed) {
            double tol = sdirk::tolerance(c,i,std::max(std::abs(x[i]),std::abs(candidate[i])));
            worst = std::max(worst,double(std::sqrt(norm2/shunt[i])/tol));
        }
        return std::isfinite(worst);
    }

    bool balanced(double end, double h) {
        for (auto d : drives) candidate[d->pin[0]] = d->source.at(end,d->value);
        devices.evaluate(candidate,end,end,sys,&currents);
        std::fill(change.begin(),change.end(),0);
        std::fill(magnitude.begin(),magnitude.end(),0);
        for (int k=0; k<stages; ++k)
            for (int i=0; i<n; ++i) {
                change[i] += rhs[k*n+i];
                magnitude[i] += std::abs(rhs[k*n+i]);
            }
        residual = sys.f;
        currents.resize(n,0);
        std::fill(scale.begin(),scale.end(),0);
        for (auto [i,j,v] : sys.dq) {
            double term = v*change[j]/h;
            residual[i] += term;
            currents[i] += std::abs(term);
            scale[i] += std::abs(v)*magnitude[j]/h;
        }
        for (int i=0; i<n; ++i) {
            double limit = (i < c.nodes ? 0.5*(1e-3*c.opt.atol+c.opt.rtol*currents[i]) :
                            c.opt.atol) + 64*eps*scale[i];
            if (!std::isfinite(limit) || !(std::abs(residual[i]) <= limit)) return false;
        }
        return true;
    }

    // Use the collocation polynomial between endpoints. The coefficient
    // of P_k in the derivative is rhs[k*n+i].
    double value(const Vec& x,int i,double u) const {
        double sum = u*rhs[i], z=2*u-1, a=1, b=z;
        for (int k=1; k<stages; ++k) {
            double next = ((2*k+1)*z*b-k*a)/(k+1);
            sum += rhs[k*n+i]*(next-a)/(4*k+2);
            a=b; b=next;
        }
        return x[i]+sum;
    }
    using Coeff = std::array<double,stages>;

    // Convert the derivative to Bernstein form. Elevate by one degree
    // before adding P_k with signed binomial coefficients at degree k.
    Coeff derivative(int i) const {
        Coeff d{rhs[i]};
        for (int k=1; k<stages; ++k) {
            for (int j=k; j>0; --j)
                d[j] = std::lerp(d[j],d[j-1],double(j)/k);
            int binomial = 1;
            for (int j=0; j<=k; ++j) {
                d[j] += ((k-j)%2 ? -binomial : binomial)*rhs[k*n+i];
                binomial = binomial*(k-j)/(j+1);
            }
        }
        return d;
    }

    bool measure(const Vec& x, double t, double end, Results& out) const {
        for (size_t j=0; j<c.queries.size(); ++j) {
            const auto& q = c.queries[j];
            auto& r = out[j];
            int i = q.index;
            auto at = [&](double s) {
                if (s == t) return x[i];
                if (s == end) return candidate[i];
                return value(x,i,(s-t)/(end-t));
            };
            if (q.metric == Metric::Value) {
                if (t <= q.at && q.at <= end) {
                    r.value = at(q.at);
                    r.sampling[0] = {t,end};
                    if (!std::isfinite(r.value)) return false;
                }
                continue;
            }
            double a = std::max(t,q.from), b = std::min(end,q.to);
            if (b<a) continue;
            auto sample = [&](double s) {
                double v = at(s);
                if (!std::isfinite(v)) return false;
                if (q.metric == Metric::Min ? v < r.value : v > r.value) {
                    r.value = v;
                    r.extremum_at = s;
                    r.sampling[0] = {t,end};
                }
                return true;
            };
            if (!sample(a) || !sample(b)) return false;
            double radius = 0;
            for (int k=1; k<stages; ++k) radius += std::abs(rhs[k*n+i]);
            if (std::abs(rhs[i]) >= radius) continue; // |P_k| <= 1
            // A derivative whose control polygon stays on one side
            // of zero cannot hide an extremum. Otherwise subdivide by
            // de Casteljau until the chord error is below atol/8.
            auto refine = [&](auto&& self, double left, double right, Coeff d) -> bool {
                if (right<=a || left>=b) return true;
                auto [lo,hi] = std::minmax_element(d.begin(),d.end());
                if (*lo >= 0 || *hi <= 0) return true;
                double curvature = (stages-1)*(*hi-*lo);
                if (!std::isfinite(curvature)) return false;
                if (curvature*((right-left)/(end-t)) <= c.opt.atol) return true;
                double mid = std::midpoint(left,right);
                if (mid == left || mid == right) return false;
                if (a < mid && mid < b && !sample(mid)) return false;
                double u = (mid-left)/(right-left);
                Coeff l{}, r{};
                for (int k=0; k<stages; ++k) {
                    l[k] = d[0];
                    r[stages-1-k] = d[stages-1-k];
                    for (int j=0; j<stages-1-k; ++j) d[j] = std::lerp(d[j],d[j+1],u);
                }
                return self(self,left,mid,l) && self(self,mid,right,r);
            };
            if (!refine(refine,t,end,derivative(i))) return false;
        }
        return true;
    }

    bool run(Results& out) {
        Vec x = transient_bias(c,stats);
        devices.evaluate(x,0,0,sys,&currents);
        bind();
        for (const auto& q : c.queries) {
            Result r{"V"};
            if (q.metric == Metric::Min) r.value = infinity;
            if (q.metric == Metric::Max) r.value = -infinity;
            out.push_back(r);
        }
        double cap = std::scalbn(1.,std::ilogb(std::min(c.opt.maxstep,c.opt.stop)));
        double h = cap;
        for (double t=0; t<c.opt.stop;) {
            double edge = c.opt.stop;
            for (auto d : drives) edge = std::min(edge,d->source.next(t));
            if (stats.steps >= c.opt.maxsteps) return false;
            int retries = 0;
            while (true) {
                double end = std::min(edge,t+h);
                if (!(end>t) || !std::isfinite(1/(end-t))) return false;
                double error;
                if (!trial(x,t,end,error)) return false;
                if (error>1) {
                    ++stats.rejected;
                    if (++retries>32) return false;
                    h *= .5;
                    continue;
                }
                if (!balanced(end,end-t)) return false;
                if (!measure(x,t,end,out)) return false;
                ++stats.steps;
                x.swap(candidate);
                if (error < .005 && h < cap && end-t > .75*h) h *= 2;
                t = end;
                break;
            }
        }
        stats.method = "radau6";
        return true;
    }
};
} // namespace

bool passive_radau(const Circuit& c, Results& out, Stats& stats) {
    // Amortize the six-block setup while bounding its sparse fill.
    if (c.size() < 24 || c.size() > 2048) return false;
    if (std::none_of(c.devices.begin(),c.devices.end(),
                     [](const Device& d) { return d.kind == Kind::K; })) return false;
    Stats work;
    Plan plan(c,work);
    if (!plan.eligible()) return false;
    try {
        if (plan.run(out)) {
            stats = std::move(work);
            return true;
        }
    } catch (const Error& e) {
        if (e.code != "E_BACKWARD" && e.code != "E_SINGULAR") throw;
    }
    // A discarded trial cannot consume the generic step budget or
    // supply a partial measurement. Count its linear work.
    stats.solves += work.solves;
    stats.factors += work.factors;
    stats.factor_columns += work.factor_columns;
    stats.worst_backward_error = std::max(stats.worst_backward_error,work.worst_backward_error);
    return false;
}
} // namespace mirch
