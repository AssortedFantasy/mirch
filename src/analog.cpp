#include "error.hpp"
#include "linear.hpp"
#include "stamp.hpp"
#include "regeneration.hpp"

#include <algorithm>
#include <complex>
#include <cmath>
#include <numbers>
#include <iomanip>
#include <sstream>

namespace mirch {
namespace {

using Real = long double;
using Z = std::complex<Real>;
constexpr Real pi = std::numbers::pi_v<Real>;

// Promote each C voltage and L current to an independent boundary condition.
// The extra unknown is C current or L voltage, with the same p -> n sign.
// K is constant. Solve for the intercept and both columns of its affine map.
struct Flow {
    int n = 0;
    bool homogeneous = true;
    Real initial[2]{}, drive[2]{}, rate[2]{}, a[2][2]{};
    Vec base, basis[2];

    bool condense(const Circuit& c, Stats& stats) {
        const Device* storage[2]{};
        for (const auto& d : c.devices) {
            if (d.source.wave != Wave::DC) return false;
            switch (d.kind) {
            case Kind::C: case Kind::L:
                if (n == 2 || d.value <= 0) return false;
                storage[n++] = &d;
                break;
            case Kind::I: case Kind::V: case Kind::R:
            case Kind::G: case Kind::E: case Kind::F: case Kind::H:
                break;
            default: return false;
            }
        }
        if (!n) return false;
        System sys;
        int m = c.size();
        stamp(c,Vec(m),0,sys);
        base.resize(m+n);
        for (int k=c.nodes; k<m; ++k) base[k] = -sys.f[k];
        // At the origin the only KCL forcing is from I sources. Sum it
        // independently with compensation. A tiny injected seed can
        // otherwise disappear between two opposing bias currents.
        Vec compensation(c.nodes);
        auto inject = [&](int i, double current) {
            if (i < 0) return;
            double old = base[i], sum = old+current;
            compensation[i] += std::abs(old) >= std::abs(current) ?
                                (old-sum)+current : (current-sum)+old;
            base[i] = sum;
        };
        for (const auto& d : c.devices) if (d.kind == Kind::I && d.pin[0] != d.pin[1]) {
            inject(d.pin[0],-d.value);
            inject(d.pin[1],d.value);
        }
        for (int i=0; i<c.nodes; ++i) base[i] += compensation[i];
        auto matrix = std::move(sys.df);
        for (int j=0; j<n; ++j) {
            auto& d = *storage[j];
            initial[j] = d.ic;
            if (d.kind == Kind::C) {
                for (int i=0; i<2; ++i) if (d.pin[i] >= 0) {
                    matrix.push_back({d.pin[i],m+j,i ? -1. : 1.});
                    matrix.push_back({m+j,d.pin[i],i ? -1. : 1.});
                }
            } else {
                matrix.push_back({d.branch,m+j,-1});
                matrix.push_back({m+j,d.branch,1});
            }
            basis[j].resize(m+n);
            basis[j][m+j] = 1;
        }
        Linear lu;
        lu.solve(matrix,base,stats);
        Circuit unforced(c);
        for (auto& d : unforced.devices)
            if (d.kind == Kind::V || d.kind == Kind::I) d.value = 0;

        // Restamp physical currents, guarding against a tiny resistive drop
        // lost when two large terminal voltages round to the same double.
        auto balanced = [&](const Circuit& net, const Vec& x) {
            Vec currents;
            stamp(net,x,0,sys,&currents);
            for (int j=0; j<n; ++j) if (storage[j]->kind == Kind::C) {
                for (int k=0; k<2; ++k) {
                    int p = storage[j]->pin[k];
                    if (p < 0) continue;
                    sys.f[p] += k ? -x[m+j] : x[m+j];
                    currents[p] += std::abs(x[m+j]);
                }
            }
            for (int i=0; i<c.nodes; ++i)
                if (!std::isfinite(currents[i]) ||
                    !(std::abs(sys.f[i]) <= 1e-10 * currents[i] + 1e-22)) return false;
            return true;
        };
        if (!balanced(c,base)) return false;
        for (int j=0; j<n; ++j) {
            lu.solve(matrix,basis[j],stats);
            if (!balanced(unforced,basis[j])) return false;
        }
        Vec x(base);
        for (int i=0; i<m+n; ++i) {
            Real value = base[i];
            for (int j=0; j<n; ++j) value += basis[j][i]*initial[j];
            x[i] = value;
        }
        if (!balanced(c,x)) return false;
        for (int i=0; i<n; ++i) {
            Real slope = base[m+i];
            drive[i] = slope/storage[i]->value;
            homogeneous &= slope == 0;
            for (int j=0; j<n; ++j) {
                slope += basis[j][m+i] * initial[j];
                a[i][j] = Real(basis[j][m+i])/storage[i]->value;
            }
            rate[i] = slope/storage[i]->value;
        }
        return true;
    }
};

// Integral of exp(z*t), and its primitive, both anchored at zero.
Z primitive(Z z, Real t, int order) {
    if (std::abs(z*t) < 0.01L) {
        Z term = order == 1 ? t : t*t/2;
        Z sum = term;
        for (int i=1; i<=8; ++i) sum += (term *= z*t/Real(i+order));
        return sum;
    }
    Z i = (std::exp(z*t) - Real(1))/z;
    return order == 1 ? i : (i-t)/z;
}

// Decompose the state before projecting any observable. Combining a
// volt-scale decaying mode with a tiny growing seed before decomposition
// can round away the seed, or make the entire dispatch depend on probes.
struct Spectrum {
    int terms = 1;
    Z pole[2]{}, weight[2][2]{};
    bool homogeneous = false;

    bool build(const Flow& f, Real stop) {
        auto& a = f.a;
        if (f.n == 1) {
            pole[0] = a[0][0];
            weight[0][0] = f.rate[0];
        } else {
            Real h = (a[0][0]+a[1][1])/2, d = (a[0][0]-a[1][1])/2;
            Real product = a[0][1]*a[1][0], disc = d*d+product;
            // Near a defective double root the residues can be ill-conditioned.
            if (std::abs(disc) <= 1e-10L*(d*d+std::abs(product))) return false;
            if (disc > 0) {
                Real l = h + std::copysign(std::sqrt(disc),h);
                Real r = (a[0][0]*a[1][1]-product)/l;
                if (product == 0) { l = a[0][0]; r = a[1][1]; }
                terms = 2;
                pole[0] = l;
                pole[1] = r;
                for (int i=0; i<2; ++i) {
                    for (int j=0; j<2; ++j) {
                        Real p = pole[j].real(), other = pole[1-j].real();
                        // Project initial conditions and drive separately.
                        // P A = p P. Forming A x0 + b first can discard a
                        // tiny b in an otherwise exactly unexcited mode.
                        bool suspect = false;
                        auto combine = [&](Real x, Real y) {
                            Real sum = x+y;
                            if (sum && std::abs(sum) < 1e-12L*(std::abs(x)+std::abs(y)))
                                suspect = true;
                            return sum;
                        };
                        auto project = [&](const Real* x) {
                            return combine((a[i][i]-other)*x[i],a[i][1-i]*x[1-i]);
                        };
                        Real seed = combine(p*project(f.initial),project(f.drive));
                        if (p*stop > 1 && suspect) return false;
                        weight[j][i] = seed/(p-other);
                    }
                }
            } else {
                Real w = std::sqrt(-disc);
                if (w*stop > 1e11L) return false;
                pole[0] = {h,w};
                for (int i=0; i<2; ++i) {
                    Real b = (a[i][i]-h)*f.rate[i] + a[i][1-i]*f.rate[1-i];
                    weight[0][i] = {f.rate[i],-b/w};
                }
            }
        }
        homogeneous = f.homogeneous;
        for (int j=0; j<terms; ++j) {
            homogeneous &= pole[j] != Z{};
            if (!(pole[j].real()*stop <= 680)) return false;
            for (int i=0; i<f.n; ++i)
                if (!std::isfinite(std::abs(weight[j][i]))) return false;
        }
        return true;
    }
};

// The derivative g of every linear observation satisfies
// g'' - tr(A) g' + det(A) g = 0. One complex term stores a conjugate pair.
struct Signal {
    Real y0 = 0, turn = 0, spacing = 0, offset = 0;
    bool homogeneous;
    Z weight[2]{}, pole[2]{};
    int terms;
    Signal(const Flow& f, const Spectrum& modes, const Query& q)
        : homogeneous(modes.homogeneous), terms(modes.terms) {
        auto probe = [&](const Vec& x) { return Real(get(x,q.index)) - get(x,q.negative); };
        y0 = offset = probe(f.base);
        for (int j=0; j<terms; ++j) pole[j] = modes.pole[j];
        for (int i=0; i<f.n; ++i) {
            Real p = probe(f.basis[i]);
            y0 += p*f.initial[i];
            for (int j=0; j<terms; ++j) weight[j] += p*modes.weight[j][i];
        }
        if (terms == 2) {
            Real u = weight[0].real(), v = weight[1].real();
            if (u*v < 0) turn = std::log(-v/u)/(pole[0]-pole[1]).real();
        } else if (pole[0].imag() && weight[0] != Z{}) {
            Real slope = weight[0].real(), b = -weight[0].imag();
            Real phase = slope == 0 ? pi : std::atan2(std::abs(slope),slope < 0 ? b : -b);
            turn = phase/pole[0].imag();
            spacing = pi/pole[0].imag();
        }
    }

    // With unforced state dynamics, zero state is an exact equilibrium.
    // Reconstructing that equilibrium by subtraction could leave a constant
    // 1e-19 residue on a ring-down of amplitude 1e-200. Use the known value
    // after all exponentials are away from their series expansion at zero.
    bool centered(Real t) const {
        if (!homogeneous) return false;
        for (int j=0; j<terms; ++j) if (std::abs(pole[j]*t)<0.1L) return false;
        return true;
    }

    Real at(Real t, Real* slope = nullptr) const {
        Real dc = y0, transient = 0;
        if (slope) *slope = 0;
        for (int j=0; j<terms; ++j) {
            if (std::abs(pole[j]*t) < 0.1L) {
                transient += (weight[j]*primitive(pole[j],t,1)).real();
                if (slope) *slope += (weight[j]*std::exp(pole[j]*t)).real();
            } else {
                Z residue = weight[j]/pole[j];
                dc -= residue.real();
                Z mode = residue*std::exp(pole[j]*t);
                transient += mode.real();
                if (slope) *slope += (pole[j]*mode).real();
            }
        }
        return (centered(t) ? offset : dc)+transient;
    }
    Real area(Real a, Real b) const {
        Real dt = b-a, dc = y0, sum = 0;
        for (int j=0; j<terms; ++j) {
            if (std::abs(pole[j]*b) < 0.1L) {
                sum += (weight[j]*(dt*primitive(pole[j],a,1)+
                     std::exp(pole[j]*a)*primitive(pole[j],dt,2))).real();
            } else {
                Z residue = weight[j]/pole[j];
                dc -= residue.real();
                sum += (residue*std::exp(pole[j]*a)*primitive(pole[j],dt,1)).real();
            }
        }
        return (centered(b) ? offset : dc)*dt + sum;
    }

    // Partition into monotone arcs. First and last may be clipped. On a
    // spiral the subsequence of left (or right) extrema of any one parity
    // is monotone, since each offset from equilibrium scales by exp(h*T).
    // The eligible turns of each parity therefore form an integer interval.
    using Index = long long;
    Real extremum(Index k) const { return turn + spacing*k; }
    Index before(Real t) const {
        if (!(turn > 0 && turn < t)) return 0;
        if (!spacing) return 1;
        Index k = std::floor((t-turn)/spacing);
        return k + (extremum(k)<t);
    }
    Result measure(const Query& q) const {
        Result result{unit(q)};
        Real a = q.from, b = q.to;
        if (q.metric == Metric::Value) {
            result.value = at(q.at);
            return result;
        }
        if (q.metric == Metric::Integral) {
            result.value = area(a,b);
            return result;
        }
        Index first = before(a), end = before(b);
        if (q.metric == Metric::Max || q.metric == Metric::Min) {
            int sign = q.metric == Metric::Max ? 1 : -1;
            Real best = std::max(sign*at(a),sign*at(b));
            for (Index k : {first,first+1,end-2,end-1})
                if (k >= first && k < end) best = std::max(best,sign*at(extremum(k)));
            result.value = sign*best;
            return result;
        }

        result.status = "no_crossing_in_window";
        int sign = q.metric == Metric::Rise ? 1 : -1;
        Index rank = q.count;
        bool uncertain = false;
        // When the level equals the asymptote, divide the residual
        // by its slowest exponential. No underflow-induced false edges.
        Real center = y0;
        Real shift = -infinity;
        bool ac = true;
        for (int j=0; j<terms; ++j) {
            if (weight[j] == Z{}) continue;
            if (pole[j] == Z{}) { ac = false; break; }
            center -= (weight[j]/pole[j]).real();
            shift = std::max(shift,pole[j].real());
        }
        if (homogeneous) center = offset;
        ac &= center == q.level && std::isfinite(shift);
        auto residual = [&](Real t, Real* derivative = nullptr) {
            Real value = 0, scale = 0;
            if (derivative) *derivative = 0;
            if (ac) {
                for (int j=0; j<terms; ++j) if (weight[j] != Z{}) {
                    Z term = weight[j]/pole[j]*std::exp((pole[j]-shift)*t);
                    value += term.real();
                    if (derivative) *derivative += ((pole[j]-shift)*term).real();
                    else scale += std::abs(term);
                }
            } else {
                value = at(t,derivative)-q.level;
                if (!derivative && centered(t)) {
                    scale = std::abs(offset)+std::abs(q.level);
                    for (int j=0; j<terms; ++j)
                        scale += std::abs(weight[j]/pole[j])*std::exp(pole[j].real()*t);
                } else if (!derivative) {
                    scale = std::abs(y0)+std::abs(q.level);
                    for (int j=0; j<terms; ++j) scale += std::abs(weight[j]*primitive(pole[j],t,1));
                }
            }
            if (derivative) *derivative *= sign;
            if (t > 0 && scale && std::abs(value) <= 1e-14L*scale) uncertain = true;
            return sign*value;
        };
        auto arc = [&](Real left, Real right, bool clipped) {
            // On a clipped arc, test direction before intersecting with
            // [a,b] so a crossing exactly at the left boundary survives.
            if (!(residual(left)<0 && residual(right)>=0)) return false;
            // Try Newton inside the selected monotone arc. Retain the
            // bracket for flat slopes and extreme time-constant ratios.
            Real root = (left+right)/2;
            // 2200 halvings cover the full binary64 exponent span and
            // mantissa, even after twelve attempts at Newton acceleration.
            for (int i=0; i<2200; ++i) {
                if (double(left) == double(right) || root == left || root == right) break;
                Real slope;
                Real value = residual(root,&slope);
                if (value == 0) break;
                if (value < 0) left = root;
                else right = root;
                if (i < 12 && slope > 0) {
                    Real next = root-value/slope;
                    if (double(next) == double(root)) break;
                    if (left < next && next < right) {
                        root = next;
                        continue;
                    }
                }
                root = (left+right)/2;
            }
            root = double(root);
            if (clipped && (root < a || root > b)) return false;
            if (--rank) return false;
            result.value = root;
            result.status = "ok";
            return true;
        };
        Real left = first ? extremum(first-1) : 0;
        if (!arc(left,first < end ? extremum(first) : b,true) && first < end) {
            if (first+1 < end) {
                // Find the parity with the requested direction. A remaining
                // complete arc must start below and end at or above level.
                Index start = first;
                bool rising = weight[0].real() > 0 ||
                    (weight[0].real() == 0 && weight[0].imag() < 0);
                if ((rising != bool((first+1)%2)) != (sign>0)) ++start;
                Index lo = 0, hi = (end-start)/2;
                auto clip = [&](int side) {
                    auto hit = [&](Index k) {
                        Real value = residual(extremum(start+2*k+side));
                        return side ? value >= 0 : value < 0;
                    };
                    if (lo == hi) return;
                    bool head = hit(lo), tail = hit(hi-1);
                    if (head == tail) {
                        if (!head) hi = lo;
                        return;
                    }
                    Index l = lo, r = hi-1;
                    while (l+1 < r) {
                        Index mid = (l+r)/2;
                        if (hit(mid) == head) l = mid;
                        else r = mid;
                    }
                    (head ? hi : lo) = r;
                };
                clip(0);
                clip(1);
                if (rank <= hi-lo) {
                    Index k = start+2*(lo+rank-1);
                    rank = 1;
                    if (!arc(extremum(k),extremum(k+1),false)) uncertain = true;
                } else rank -= hi-lo;
            }
            if (result.status != "ok") arc(extremum(end-1),b,true);
        }
        if (uncertain) result.status = "uncertain_crossing";
        return result;
    }
};
} // namespace

Sample regeneration_check(const Circuit& c, Stats& stats) {
    if (!c.opt.given || !c.cascades.empty()) return {};
    for (const auto& d : c.devices)
        if (d.kind == Kind::NMOS || d.kind == Kind::PMOS) return nonlinear_regeneration(c);
    Flow flow;
    Spectrum modes;
    try {
        if (!flow.condense(c,stats) || !modes.build(flow,c.opt.stop)) return {};
    } catch (const Error&) {
        return {}; // the given ICs may be dependent, as in parallel C branches
    }
    Real growth = modes.pole[0].real();
    if (modes.terms == 2) growth = std::max(growth,modes.pole[1].real());
    if (growth*c.opt.stop < 1) return {};

    struct State {
        Query q;
        Signal predicted;
    };
    vector<State> states;
    for (auto& d : c.devices) if (d.kind == Kind::C || d.kind == Kind::L) {
        Query q;
        q.name = d.name;
        q.current = d.kind == Kind::L;
        q.index = q.current ? d.branch : d.pin[0];
        q.negative = q.current ? -1 : d.pin[1];
        states.push_back({q,Signal(flow,modes,q)});
    }

    // Local truncation tests and backward-error checks cannot see a tiny
    // perturbation that was *already lost*. Compare every storage state
    // with its modal prediction, independently of the requested probes.
    // This is a gross disagreement detector, not a global error estimate.
    // Check at most once per half e-fold, and always at the requested stop.
    return [states=std::move(states),opt=c.opt,growth,next=Real(0)](double t,const Vec& x) mutable {
        if (t < next && t < opt.stop) return;
        next = t + 0.5L/growth;
        for (const auto& [q,signal] : states) {
            Real expected = signal.at(t), actual = read(x,q);
            Real scale = std::abs(signal.y0);
            for (int j=0; j<signal.terms; ++j)
                scale += std::abs(signal.weight[j]*primitive(signal.pole[j],t,1));
            Real absolute = opt.atol*(q.current ? 1e-3L : 1.L);
            Real allowance = 16*absolute+std::clamp(64*opt.rtol,0.005,0.25)*scale;
            if (std::isfinite(expected) && std::isfinite(allowance) &&
                std::abs(actual-expected) <= allowance) continue;
            std::ostringstream message;
            message << std::setprecision(12) << "At " << t << " s, " << q.name
                    << " stepped to " << actual << " versus projected " << expected
                    << (q.current ? " A" : " V") << " after " << t*growth
                    << " e-folds. Regeneration can amplify roundoff or a missed seed. "
                       "Check source cancellation and initial conditions. Run without "
                       "--generic or --trace for direct linear measurements.";
            throw Error("E_GROWTH",message.str());
        }
    };
}


bool analog(const Circuit& c, Results& out, Stats& stats) {
    if (c.opt.analysis != Analysis::Tran || !c.opt.given || c.queries.empty() || !c.cascades.empty())
        return false;
    Flow flow;
    Stats trial;
    try {
        if (!flow.condense(c,trial)) return false;
    } catch (const Error&) {
        return false; // dependent initial conditions or failed algebraic elimination
    }
    Spectrum modes;
    if (!modes.build(flow,c.opt.stop)) return false;
    Results results;
    for (const auto& q : c.queries) {
        if (q.metric > Metric::Integral) return false;
        Signal signal(flow,modes,q);
        auto r = signal.measure(q);
        if (!std::isfinite(r.value)) return false;
        results.push_back(std::move(r));
    }
    trial.method = "linear-flow";
    trial.active_states = flow.n;
    stats = trial;
    out = std::move(results);
    return true;
}
} // namespace mirch
