#include "ac_null.hpp"
#include "probe.hpp"
#include "session_ports.hpp"
#include "error.hpp"
#include "linear.hpp"
#include "wide_float.hpp"

#include <algorithm>
#include <complex>
#include <cmath>
#include <numbers>
#include <numeric>

namespace mirch {

namespace {

using Z = std::complex<long double>;
constexpr int max_ports = 12;
constexpr long double eps = std::numeric_limits<long double>::epsilon();
using Row = std::array<Z, max_ports>;
using Matrix = std::array<Row, max_ports>;

struct Edge {
    int a, b;             // ground = -1, retained terminals first, then interior
    double weight;        // magnitude of conductance or susceptance
    bool capacitor;
    Z y() const { return capacitor ? Z{0, weight} : Z{weight}; }
};

Edge branch(const Device& d, double omega, int a, int b) {
    bool capacitor = d.kind == Kind::C;
    return {a, b, capacitor ? omega * d.value : 1 / d.value, capacitor};
}

bool safe(const Edge& e) {
    return e.weight >= 1e-100 && e.weight <= 1e100;
}

struct Forest {
    vector<int> root;
    long double resistance = 0;
    explicit Forest(int n) : root(n + 1) {
        std::iota(root.begin(), root.end(), 0);
    }
    int find(int i) {
        while (root[i] != i) {
            root[i] = root[root[i]];
            i = root[i];
        }
        return i;
    }
    void join(int a, int b, long double cost = 0) {
        int i = find(a+1), j = find(b+1);
        if (i == j) return;
        root[std::max(i,j)] = std::min(i,j);
        resistance += cost;
    }
};

// For Y=G+jB, Re(exp(-j*pi/4)Y) on the free nodes is a grounded
// conductance network with edge weights |y|/sqrt(2). On any spanning
// tree of total resistance R, Cauchy-Schwarz along each path gives
// ||x||_inf^2 <= R Re(exp(-j*pi/4) x*Yx). Hence ||Y^-1 r||_inf <=
// R ||r||_1. Prefer strong links so a tiny shunt cannot spoil the bound.
bool path_bound(const vector<Edge>& edges, int n, int fixed, int ports,
                long double& interior_r, Forest& condensed) {
    vector<size_t> order(edges.size());
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](size_t a, size_t b) {
        return edges[a].weight > edges[b].weight;
    });
    Forest full(n), interior(n);
    for (int i = 0; i < ports; ++i) {
        interior.join(-1, i);
        if (i < fixed) full.join(-1, i);
    }
    for (size_t i : order) {
        const auto& e = edges[i];
        const long double cost = std::numbers::sqrt2_v<long double> / e.weight;
        full.join(e.a, e.b, cost);
        interior.join(e.a, e.b, cost);
    }
    // The changeable edges can only touch retained nodes. Any floating
    // interior component here must remain floating in every edited case.
    for (int i = ports; i < n; ++i)
        if (interior.find(i+1) != 0) return false;
    interior_r = interior.resistance;
    condensed.resistance = full.resistance;
    for (int i = 0; i < ports; ++i)
        condensed.join(i, full.find(i+1) - 1);
    return true;
}

void stamp(Entries& m, int width, int i, int j, Z y) {
    if (y.real() != 0) {
        m.push_back({width*i, width*j, double(y.real())});
        if (width == 2) m.push_back({2*i+1, 2*j+1, double(y.real())});
    }
    if (y.imag() != 0) {
        m.push_back({2*i, 2*j+1, -double(y.imag())});
        m.push_back({2*i+1, 2*j, double(y.imag())});
    }
}

Z entry(const Vec& x, int width, int k) {
    return {x[width*k], width == 2 ? x[2*k+1] : 0};
}

void set(Vec& x, int width, int k, Z z) {
    x[width*k] = double(z.real());
    if (width == 2) x[2*k+1] = double(z.imag());
}

// Harmonic extension of each terminal unit voltage. Columns of P are
// approximate solutions. Project branch differences with P^T Y P (plain
// transpose, even at AC): the interior residual contributes quadratically,
// and a long series path never requires subtracting two large admittances.
bool project(const vector<Edge>& edges, int n, int p, int width, long double resistance,
             Matrix& y, long double& uncertainty, Stats& stats) {
    vector<Vec> x(p, Vec(width * (n-p)));
    if (n > p) {
        Entries a;
        for (const Edge& edge : edges) {
            auto terminal = [&](int i, int j) {
                if (i < p) return;
                stamp(a, width, i-p, i-p, edge.y());
                if (j >= p) stamp(a, width, i-p, j-p, -edge.y());
                else if (j >= 0)
                    set(x[j], width, i-p, entry(x[j], width, i-p) + edge.y());
            };
            terminal(edge.a, edge.b);
            terminal(edge.b, edge.a);
        }
        Linear factor;
        for (auto& column : x) factor.solve(a, column, stats);
    }

    vector<Z> residual(size_t(n-p)*p);
    Row flow{}, drop{};
    Matrix correction{};
    long double magnitude = 0;
    for (const auto& e : edges) {
        auto value = [&](int i, int k) -> Z {
            return i < p ? Z{static_cast<long double>(i == k)} : entry(x[k], width, i-p);
        };
        long double max_drop = 0;
        for (int i = 0; i < p; ++i) {
            drop[i] = value(e.a, i) - value(e.b, i);
            flow[i] = e.y() * drop[i];
            max_drop = std::max(max_drop, std::abs(drop[i]));
            if (e.a >= p) residual[size_t(e.a-p)*p+i] += flow[i];
            if (e.b >= p) residual[size_t(e.b-p)*p+i] -= flow[i];
        }
        magnitude += e.weight * max_drop * max_drop;
        for (int i = 0; i < p; ++i)
            for (int j = 0; j <= i; ++j) {
                Z term = flow[i]*drop[j] - correction[i][j];
                Z next = y[i][j] + term;
                correction[i][j] = (next - y[i][j]) - term;
                y[i][j] = next;
            }
    }
    for (int i = 0; i < p; ++i)
        for (int j = 0; j < i; ++j) y[j][i] = y[i][j];

    // Exact port error from the interior KCL residual r is r^T Y_ii^-1 r.
    // Pad the estimate for arithmetic in the compensated projection.
    long double worst = 0;
    for (int k = 0; k < p; ++k) {
        long double sum = 0;
        for (int i = p; i < n; ++i) sum += std::abs(residual[size_t(i-p)*p+k]);
        worst = std::max(worst, sum);
    }
    uncertainty = worst*worst*resistance + 32*eps*magnitude;
    return std::isfinite(uncertainty);
}

} // namespace

struct SessionPorts::Response {
    struct Change { size_t index; int a, b; };
    struct Probe { int a, b; };
    vector<Change> edits, sources;
    vector<Probe> probes;
    vector<int> terminal;
    Matrix base{};
    double omega = 0;
    bool can_center = true;
    int fixed = 0, width = 1;
    long double uncertainty = 0;
    Forest forest{0};

    int port(int node) const {
        if (node < 0) return -1;
        auto it = std::find(terminal.begin(), terminal.end(), node);
        return it == terminal.end() ? -2 : int(it - terminal.begin());
    }

    bool includes(size_t index) const {
        for (const auto& e : edits) if (e.index == index) return true;
        return false;
    }

    bool prepare(const Circuit& c, const vector<size_t>& changes, Stats& stats) {
        if (c.opt.analysis == Analysis::AC) {
            width = 2;
            omega = (2*std::numbers::pi) * c.opt.freq;
            if (!(omega > 0 && std::isfinite(omega))) return false;
        }
        auto retain = [&](int k) {
            if (port(k) == -2) terminal.push_back(k);
            return port(k);
        };
        for (size_t k = 0; k < c.devices.size(); ++k) {
            const auto& d = c.devices[k];
            if (d.kind != Kind::V) continue;
            auto [a,b,u,v] = d.pin;
            if ((a < 0) == (b < 0) || d.source.wave != Wave::DC ||
                int(terminal.size()) == max_ports || port(std::max(a,b)) != -2)
                return false;
            sources.push_back({k, retain(a), retain(b)});
        }
        fixed = int(sources.size());
        for (size_t k = 0; k < c.devices.size(); ++k) {
            const auto& d = c.devices[k];
            if (d.kind == Kind::I) {
                can_center = false;
                if (d.source.wave != Wave::DC || sources.size() >= max_ports) return false;
                sources.push_back({k, retain(d.pin[0]), retain(d.pin[1])});
            } else if (d.kind != Kind::R && d.kind != Kind::C && d.kind != Kind::V) {
                return false;
            }
        }
        if (sources.empty()) return false;
        for (size_t i : changes) {
            const auto& d = c.devices[i];
            edits.push_back({i, retain(d.pin[0]), retain(d.pin[1])});
        }
        for (const auto& q : c.queries) {
            if (width == 1 && q.metric != Metric::Value) return false;
            if (!q.current) {
                probes.push_back({retain(q.index), retain(q.negative)});
            } else {
                int index = -1;
                for (int i = 0; i < fixed; ++i)
                    if (q.index == c.devices[sources[i].index].branch) index = i;
                if (index == -1 || q.negative >= 0) return false;
                probes.push_back({index,-1});
            }
            if (terminal.size() > max_ports) return false;
        }
        const int p = int(terminal.size());
        if (p == 0 || c.nodes > std::numeric_limits<int>::max() / width) return false;
        vector<int> rank(c.nodes, -1);
        for (int i = 0; i < p; ++i) rank[terminal[i]] = i;
        int next = p;
        for (auto& r : rank) if (r < 0) r = next++;
        auto id = [&](int k) { return k < 0 ? -1 : rank[k]; };
        vector<Edge> edges;
        edges.reserve(c.devices.size());
        for (size_t k = 0; k < c.devices.size(); ++k) {
            const auto& d = c.devices[k];
            if (d.kind != Kind::R && !(width == 2 && d.kind == Kind::C)) continue;
            if (d.pin[0] < 0 || d.pin[1] < 0) can_center = false;
            if (includes(k)) continue;
            Edge e = branch(d, omega, id(d.pin[0]), id(d.pin[1]));
            if (!safe(e)) return false;
            if (e.a != e.b) edges.push_back(e);
        }
        forest = Forest(p);
        long double resistance = 0;
        if (!path_bound(edges, c.nodes, fixed, p, resistance, forest)) return false;
        return project(edges, c.nodes, p, width, resistance, base, uncertainty, stats);
    }

    bool solve(const Circuit& c, Results& out, Stats& stats) const {
        Matrix y = base;
        Forest graph = forest;
        for (const auto& change : edits) {
            const auto& d = c.devices[change.index];
            if (d.kind != Kind::R && !(width == 2 && d.kind == Kind::C)) continue;
            const auto e = branch(d, omega, change.a, change.b);
            if (!safe(e)) return false;
            if (e.a == e.b) continue;
            graph.join(e.a, e.b, std::numbers::sqrt2_v<long double>/e.weight);
            if (e.a >= 0) y[e.a][e.a] += e.y();
            if (e.b >= 0) y[e.b][e.b] += e.y();
            if (e.a >= 0 && e.b >= 0) {
                y[e.a][e.b] -= e.y();
                y[e.b][e.a] -= e.y();
            }
        }
        const int p = int(terminal.size());
        for (int i = fixed; i < p; ++i) if (graph.find(i+1) != 0) return false;

        Row voltage{}, injection{}, current{};
        // Contributions may cancel through several distinct scales. A
        // residual based on a rounded-away injection cannot detect the
        // missing drive. Sum the independent currents before the port solve.
        std::array<std::array<double,max_ports>,max_ports> amps;
        std::array<int,max_ports> counts{};
        for (const auto& s : sources) {
            const auto& d = c.devices[s.index];
            if (width == 2 && d.value != 0) return false; // leave biased AC to normal analysis
            double v = width == 2 ? d.source.ac : d.value;
            if (d.kind == Kind::V) voltage[std::max(s.a,s.b)] = s.a >= 0 ? v : -v;
            else if (s.a != s.b) {
                if (s.a >= 0) amps[s.a][counts[s.a]++] = -v;
                if (s.b >= 0) amps[s.b][counts[s.b]++] = v;
            }
        }
        for (int i = 0; i < p; ++i) if (counts[i]) {
            auto sum = detail::stamp_sum(0,counts[i],[&](int k) { return amps[i][k]; });
            injection[i] = static_cast<long double>(sum.hi) + sum.lo;
        }
        // Only voltage sources touch ground. Center the drive just as
        // in AcExcitation, so a common level cannot swamp a tiny drop.
        long double origin = can_center && fixed ? voltage[0].real() : 0;
        for (int i = 1; i < fixed && origin; ++i)
            if (std::abs(voltage[i].real()-origin) > 0.25L*std::abs(origin)) origin = 0;
        if (origin) for (int i = 0; i < fixed; ++i) voltage[i] -= origin;
        if (p > fixed) {
            Entries a;
            Vec b(width*(p-fixed));
            for (int i = fixed; i < p; ++i) {
                Z rhs = injection[i];
                for (int j = 0; j < fixed; ++j) rhs -= y[i][j]*voltage[j];
                for (int j = fixed; j < p; ++j) stamp(a, width, i-fixed, j-fixed, y[i][j]);
                set(b, width, i-fixed, rhs);
            }
            Linear{}.solve(a, b, stats);
            for (int i = fixed; i < p; ++i) voltage[i] = entry(b, width, i-fixed);
        }

        // Check the condensed solve in extended precision. Estimate the
        // error at each requested terminal from both the projection error
        // and its own KCL residual, including rail current sensitivities.
        long double norm = 0, residual = 0;
        for (int i = 0; i < p; ++i) norm += std::abs(voltage[i]);
        std::array<long double,max_ports> error{}, gain{};
        for (int i = 0; i < p; ++i) {
            Z r = injection[i];
            long double scale = std::abs(r);
            for (int j = 0; j < p; ++j) {
                Z term = y[i][j]*voltage[j];
                r -= term;
                scale += std::abs(term);
                if (j >= fixed) gain[i] += std::abs(y[i][j]) + uncertainty;
            }
            error[i] = norm*uncertainty + (4*p+8)*eps*scale;
            if (i >= fixed) residual += std::abs(r) + error[i];
            else current[i] = sources[i].a >= 0 ? r : -r;
        }
        long double dv = graph.resistance*residual;
        if (!std::isfinite(dv)) return false;

        AcNull null(c);
        Results results;
        for (size_t k = 0; k < probes.size(); ++k) {
            const auto& q = c.queries[k];
            auto [a,b] = probes[k];
            Z z;
            long double bound;
            if (q.current) {
                z = current[a];
                bound = error[a] + gain[a]*dv;
            } else {
                z = (a < 0 ? Z{} : voltage[a]) - (b < 0 ? Z{} : voltage[b]);
                z += origin*((a >= 0) - (b >= 0));
                bound = ((a >= fixed) + (b >= fixed))*dv;
            }
            // Near a zero or phase branch cut, a tiny absolute error can
            // change the answer discontinuously. Ask the full solver.
            if (!(bound <= (q.current ? 1e-15L : 1e-12L) + 1e-9L*std::abs(z))) return false;
            bool phase = q.metric == Metric::Phase || q.metric == Metric::UnwrappedPhase;
            if ((phase || q.metric == Metric::Decibels) && std::abs(z)*1e-9L <= bound) return false;
            if (phase && z.real() < 0 && std::abs(z.imag()) <= bound) return false;
            if (!std::isfinite(double(z.real())) || !std::isfinite(double(z.imag()))) return false;
            if (width == 1) results.push_back({unit(q), double(z.real())});
            else {
                Phasor v = null.voltage(q.index,q.negative,Phasor(z));
                results.push_back(measure_phasor(v,q));
            }
        }
        stats.method = width == 1 ? "ports-op" : "ports-ac";
        out = std::move(results);
        return true;
    }
};

SessionPorts::SessionPorts() = default;
SessionPorts::~SessionPorts() = default;

void SessionPorts::reset() {
    saved.reset();
}

bool SessionPorts::measure(const Circuit& c, const vector<size_t>& edits, Results& out, Stats& stats) {
    if (c.queries.empty() || edits.size() > max_edits || has_device_current(c) ||
        (c.opt.analysis != Analysis::Op && c.opt.analysis != Analysis::AC)) return false;
    try {
        // An undo must give the original answer. Using the union of earlier
        // edit sites would let history change both the floating-point problem
        // and which solver is selected. This includes the unedited baseline.
        if (!saved || (c.opt.analysis == Analysis::AC &&
                       saved->omega != (2*std::numbers::pi) * c.opt.freq) ||
            saved->edits.size() != edits.size() ||
            !std::equal(edits.begin(), edits.end(), saved->edits.begin(),
                        [](size_t k, const Response::Change& e) { return k == e.index; })) {
            auto next = std::make_unique<Response>();
            if (!next->prepare(c, edits, stats)) return false;
            saved = std::move(next);
        }
        return saved->solve(c, out, stats);
    } catch (const Error&) {
        // A failed projection or condensed solve says nothing about the
        // original system. Let the ordinary solver diagnose that case.
        return false;
    }
}

} // namespace mirch
