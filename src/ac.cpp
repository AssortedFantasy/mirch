#include "magnetics.hpp"
#include "ac_ports.hpp"
#include "storage.hpp"
#include "dc.hpp"

#include <cmath>
#include <numbers>

namespace mirch {
namespace {

// In a linear circuit with no DC drive, x=0 already satisfies the bias
// equations. This also admits a floating DC node grounded at AC through C.
bool needs_bias(const Device& d) {
    switch (d.kind) {
    case Kind::R: case Kind::L: case Kind::K: case Kind::C: case Kind::G: case Kind::E: case Kind::T:
        return false;
    case Kind::V: case Kind::I:
        return d.source.at(0, d.value) != 0;
    default:
        return true;
    }
}

// At DC each ladder segment becomes its total series resistance.
void linearize(const Circuit& c, const vector<Segment>& ports, size_t lines, Stats& stats, System& s) {
    bool biased = std::any_of(c.devices.begin(), c.devices.end(), needs_bias);
    DCNodes wide;
    auto linearize_at = [&](const Circuit& network, const Vec& x) {
        if (wide.v.empty()) stamp(network,x,0,s);
        else {
            Vec currents;
            stamp_refined(network,x,wide,s,currents);
        }
    };
    if (!lines && (!biased || ports.empty())) {
        linearize_at(c, biased ? op_refined(c,stats,wide) : Vec(c.size()));
        return;
    }
    Circuit local = c;
    local.cascades.clear();
    auto original = local.devices.size();
    Vec state(c.size());
    if (biased) {
        for (const auto& segment : ports) {
            if (!std::isfinite(segment.resistance))
                throw Error("E_AC_RANGE", "Cascade resistance exceeds the DC range");
            Device& r = local.devices.emplace_back();
            r.name = "cascade resistance";
            r.pin[0] = segment.left;
            r.pin[1] = segment.right;
            r.value = segment.resistance;
        }
        state = lines ? line_op(local, stats) : op_refined(local,stats,wide);
        local.devices.resize(original);
    }
    if (lines) filter_devices(local, [](const Device& d){ return d.kind == Kind::T; });
    linearize_at(local,state);
}

void stamp_ports(const Circuit& c, const vector<Segment>& ports, Entries& matrix) {
    auto add = [&](int row, int col, Phasor x) {
        if (row < 0 || col < 0) return;
        if (x.real()) {
            matrix.push_back({2*row, 2*col, x.real()});
            matrix.push_back({2*row+1, 2*col+1, x.real()});
        }
        if (x.imag()) {
            matrix.push_back({2*row, 2*col+1, -x.imag()});
            matrix.push_back({2*row+1, 2*col, x.imag()});
        }
    };
    int next = c.size();
    for (const auto& p : ports) {
        // Keeping Iout as an unknown avoids subtracting nearly equal
        // voltages across very short segments at closely spaced taps.
        int i = next++;
        add(p.left, p.left, p.y);
        add(p.left, i, p.t);
        add(p.right, i, -1);
        add(i, p.right, 1);
        add(i, p.left, -p.t);
        add(i, i, p.z);
    }
    for (const auto& d : c.devices) {
        if (d.kind != Kind::T) continue;
        // Delayed traveling waves. Unlike cotangent/cosecant admittances
        // these equations remain finite for half- and full-wave lines.
        int a = next++, b = next++;
        auto [p, n, q, m] = d.pin;
        long double cycles = static_cast<long double>(c.opt.freq) * d.td;
        double angle = -2 * std::numbers::pi * std::remainder(cycles, 1.L);
        Phasor t = std::polar(1.0, angle);
        auto end = [&](int i, int j, int u, int v, int w, int z) {
            add(u, i, 1);
            add(v, i, -1);
            add(i, u, 1);
            add(i, v, -1);
            add(i, i, -d.value);
            add(i, w, -t);
            add(i, z, t);
            add(i, j, -d.value * t);
        };
        end(a, b, p, n, q, m);
        end(b, a, q, m, p, n);
    }
}

} // namespace

Result measure_phasor(Phasor value, const Query& q) {
    Result result{unit(q)};
    switch (q.metric) {
    case Metric::Real: result.value = value.real(); break;
    case Metric::Imag: result.value = value.imag(); break;
    case Metric::Mag: result.value = std::abs(value); break;
    case Metric::Phase:
        if (value == 0.0)
            result.status = "undefined_phase";
        else
            result.value = std::arg(value) * (180 / std::numbers::pi);
        break;
    default:
        throw Error("E_AC_METRIC", q.name + " requires real, imag, mag or phase");
    }
    if (!std::isfinite(result.value))
        throw Error("E_AC_RANGE", "nonfinite AC result for " + q.name);
    return result;
}

static Phasor difference(const Vec& x, const Query& q) {
    auto read = [&](int k) {
        return k < 0 ? Phasor{} : Phasor{x[2*k], x[2*k+1]};
    };
    return read(q.index) - read(q.negative);
}

Result measure_ac(const Vec& x, const Query& q) {
    return measure_phasor(difference(x, q), q);
}

void append_ac_matrix(const System& s, double omega, Entries& matrix, bool transpose) {
    matrix.reserve(matrix.size() + 2 * (s.df.size() + s.dq.size()));
    for (auto [r, k, g] : s.df) {
        if (transpose) std::swap(r, k);
        matrix.push_back({2*r,   2*k,   g});
        matrix.push_back({2*r+1, 2*k+1, g});
    }
    for (auto [r, k, charge] : s.dq) {
        if (transpose) std::swap(r, k);
        const double b = omega * charge;
        if (!std::isfinite(b) || (b == 0 && charge != 0))
            throw Error("E_AC_RANGE", "AC reactive stamp outside floating-point range");
        matrix.push_back({2*r,   2*k+1, -b});
        matrix.push_back({2*r+1, 2*k,    b});
    }
}

bool tree_ac(const Circuit&, const vector<Segment>&, Results&, Stats&);

Results ac(const Circuit& c, Stats& stats, bool generic) {
    return AcSweep{}.solve(c, stats, generic);
}

int AcSweep::assemble(const Circuit& c, Stats& stats, Results* fast) {
    for (const auto& d : c.devices) if (moving_storage(d))
        throw Error("E_AC_MODEL", d.name + " has time-varying storage. AC requires a time-invariant bias.");
    const double omega = (2 * std::numbers::pi) * c.opt.freq;
    if (!(omega > 0) || !std::isfinite(omega))
        throw Error("E_AC_FREQ", "AC requires a positive finite angular frequency");
    auto ports = segments(c, omega);
    size_t lines = 0;
    bool coupled = false;
    for (const auto& d : c.devices) {
        lines += d.kind == Kind::T;
        coupled |= d.kind == Kind::K;
    }
    auto unknowns = c.names.size() + ports.size() + 2*lines;
    if (unknowns > std::numeric_limits<int>::max() / 2)
        throw Error("E_AC_SIZE", "AC system exceeds the matrix index range");

    if (fast && !lines) {
        if (!mesh && tree_ac(c, ports, *fast, stats)) return 0;
        if (ports.empty() && solve_mesh(c, omega, *fast, stats)) return 0;
    }
    if (coupled) check_winding_constraints(c);

    // Linearize F + dQ/dt = B. With exp(+j omega t) the complex matrix
    // is dF/dx + j omega dQ/dx. Keep each unknown's real and imaginary
    // entries adjacent so a narrow-band network stays narrow.
    if (!factor) {
        linearize(c, ports, lines, stats, derivatives);
        factor = std::make_unique<Linear>();
    }
    // The Jacobians are frequency independent. Delay and cascade stamps
    // are not. Linear checks the coordinates before reusing its pattern.
    matrix.clear();
    append_ac_matrix(derivatives, omega, matrix);
    if (!ports.empty() || lines) stamp_ports(c, ports, matrix);
    stats.method = !ports.empty() ? "ac-cascade" : lines ? "ac-line" : "ac";
    return int(unknowns);
}

Results AcSweep::solve(const Circuit& c, Stats& stats, bool generic) {
    Results results;
    int unknowns = assemble(c, stats, generic ? nullptr : &results);
    if (!unknowns) return results;
    Vec x(2 * unknowns), correction;
    // Opposing independent currents can hide a much smaller excitation
    // before it reaches either the solve or its residual check.
    auto inject = [&](int node, double value) {
        if (node < 0) return;
        double& prior = x[2*node];
        double sum = prior + value;
        double low = std::abs(prior) >= std::abs(value) ? (prior-sum)+value : (value-sum)+prior;
        if (low) {
            if (correction.empty()) correction.resize(c.nodes);
            correction[node] += low;
        }
        prior = sum;
    };
    for (const auto& d : c.devices) {
        if (d.kind == Kind::V) {
            x[2*d.branch] = d.source.ac;
        } else if (d.kind == Kind::I) {
            // A positive current flows out of the positive node.
            inject(d.pin[0],-d.source.ac);
            inject(d.pin[1],d.source.ac);
        }
    }
    for (size_t j=0; j<correction.size(); ++j) x[2*j] += correction[j];
    auto tail = solve_ac_linear(c,matrix,*factor,x,stats);
    results.reserve(c.queries.size());
    for (const auto& q : c.queries) {
        auto v = difference(x, q);
        if (!tail.empty()) v += difference(tail, q);
        results.push_back(measure_phasor(v, q));
    }
    return results;
}

} // namespace mirch
