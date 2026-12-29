#include "ac_null.hpp"
#include "ac_ports.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace mirch {

namespace {
struct Drop {
    int parent = -1;
    Phasor ratio; // (Vchild - Vparent) / Vparent
};

struct Node {
    Phasor y; // subtree admittance, then transfer from parent
    int degree = 0;
    int edge = 0; // XOR of remaining incident device indices
};

Phasor admittance(const Device& d, double omega) {
    return d.kind == Kind::R ? Phasor{1 / d.value, 0} : Phasor{0, omega * d.value};
}

int neighbor(const Device& edge, int i) {
    return edge.pin[0] == i ? edge.pin[1] : edge.pin[0];
}

void store(Vec& x, int i, Phasor v) {
    x[2*i] = v.real();
    x[2*i+1] = v.imag();
}

Phasor voltage(const Vec& x, int i) {
    return i < 0 ? Phasor{} : Phasor{x[2*i], x[2*i+1]};
}

// Check both real and imaginary KCL on the original graph. Source voltage
// is fixed by construction. Use the interleaved system's |A| |x| denominator.
double backward_error(const Circuit& c, const vector<Segment>& ports, double omega, const Vec& x) {
    struct Check { Phasor residual, scale; };
    vector<Check> check(c.nodes + ports.size());
    for (const auto& d : c.devices) {
        const int p = d.pin[0], n = d.pin[1];
        Phasor pos, neg;
        if (d.kind == Kind::V) {
            pos = voltage(x, d.branch);
        } else {
            const auto y = admittance(d, omega);
            pos = y * voltage(x, p);
            neg = y * voltage(x, n);
        }
        const Phasor scale{std::abs(pos.real()) + std::abs(neg.real()),
                           std::abs(pos.imag()) + std::abs(neg.imag())};
        if (p >= 0) {
            check[p].residual += pos - neg;
            check[p].scale += scale;
        }
        if (n >= 0) {
            check[n].residual -= pos - neg;
            check[n].scale += scale;
        }
    }
    // Recheck the hybrid port equations using the original terminal
    // quantities. Scale each real and imaginary product separately.
    auto add = [&](int row, Phasor y, int col) {
        const auto v = voltage(x, col);
        auto& [r, s] = check[row];
        r += y*v;
        s += Phasor{std::abs(y.real()*v.real()) + std::abs(y.imag()*v.imag()),
                    std::abs(y.imag()*v.real()) + std::abs(y.real()*v.imag())};
    };
    for (int k = 0; k < int(ports.size()); ++k) {
        const auto& p = ports[k];
        int row = c.nodes + k, out = c.size() + k;
        add(p.left, p.y, p.left);
        add(p.left, p.t, out);
        add(p.right, -1, out);
        add(row, 1, p.right);
        add(row, -p.t, p.left);
        add(row, p.z, out);
    }
    auto ratio = [](double r, double s) {
        if (!std::isfinite(s) || !std::isfinite(r)) return infinity;
        return r == 0 ? 0 : std::abs(r) / s;
    };
    double worst = 0;
    for (auto [r, s] : check)
        worst = std::max({worst, ratio(r.real(), s.real()), ratio(r.imag(), s.imag())});
    return worst;
}

bool solve(const Circuit& c, const vector<Segment>& ports, double omega, Vec& x, vector<Drop>& drops) {
    vector<Node> node(c.nodes);
    int root = -1;
    const Device* drive = nullptr;
    if (c.devices.size() > std::numeric_limits<int>::max()) return false;
    for (int k = 0; k < int(c.devices.size()); ++k) {
        const auto& d = c.devices[k];
        const int p = d.pin[0], n = d.pin[1];
        if (p == n) return false;
        if (d.kind == Kind::V) {
            if (drive || std::min(p,n) >= 0 || d.source.at(0, d.value) != 0) return false;
            root = std::max(p,n);
            drive = &d;
            continue;
        }
        if (d.kind != Kind::R && d.kind != Kind::C) return false;
        const auto y = admittance(d, omega);
        // Leave headroom for products and sums in the admittance recursion.
        const double m = y.real() + y.imag();
        if (!(m >= 1e-120 && m <= 1e120)) return false;
        if (p < 0 || n < 0) {
            node[std::max(p,n)].y += y;
        } else {
            for (int i : {p, n}) {
                ++node[i].degree;
                node[i].edge ^= k;
            }
        }
    }
    if (!drive) return false;
    // Nonnegative edge IDs refer to explicit devices. Negative IDs encode
    // compact segments. Each segment still connects exactly two nodes.
    for (int k = 0; k < int(ports.size()); ++k) {
        const auto& p = ports[k];
        if (p.left < 0 || p.right < 0 || p.left == p.right) return false;
        for (int i : {p.left, p.right}) {
            ++node[i].degree;
            node[i].edge ^= ~k;
        }
    }
    x.resize(2 * (c.size() + ports.size()));

    vector<int> order;
    order.reserve(c.nodes);
    for (int i = 0; i < c.nodes; ++i)
        if (i != root && node[i].degree == 1) order.push_back(i);

    // At a leaf with subtree admittance Y and edge admittance g,
    // Vleaf = g/(g+Y) Vparent. Add gY/(g+Y) at the parent. This
    // avoids the cancellation of g - g^2/(g+Y) in a long RC ladder.
    for (size_t k = 0; k < order.size(); ++k) {
        const int i = order[k];
        auto& l = node[i];
        if (l.degree != 1) return false;
        int p;
        if (l.edge < 0) {
            const auto& port = ports[~l.edge];
            if (port.right != i) return false;
            p = port.left;
            // Iout = Y Vright, so Vright/Vleft = t/(1+zY).
            // Retain Y to recover the branch current after back substitution.
            store(x, c.size() + ~l.edge, l.y);
            const auto load = port.z * l.y;
            const auto gain = port.t / (1.0 + load);
            if (!drops.empty()) drops[i] = {p, (port.delta - load) / (1.0 + load)};
            node[p].y += port.y + port.t * gain * l.y;
            l.y = gain;
        } else {
            const auto& edge = c.devices[l.edge];
            p = neighbor(edge, i);
            const auto g = admittance(edge, omega);
            const auto sum = g + l.y;
            if (!drops.empty()) drops[i] = {p, -l.y / sum};
            node[p].y += (g * l.y) / sum;
            l.y = g / sum;
        }
        node[p].edge ^= l.edge;
        if (--node[p].degree == 1 && p != root) order.push_back(p);
    }
    if (order.size() + 1 != node.size() || node[root].degree != 0) return false;

    const double amp = drive->source.ac;
    store(x, root, root == drive->pin[0] ? amp : -amp);
    store(x, drive->branch, -node[root].y * amp);
    for (auto it = order.rbegin(); it != order.rend(); ++it) {
        const auto& l = node[*it];
        const int p = l.edge < 0 ? ports[~l.edge].left : neighbor(c.devices[l.edge], *it);
        const auto v = l.y * voltage(x, p);
        store(x, *it, v);
        if (l.edge < 0) {
            int out = c.size() + ~l.edge;
            store(x, out, voltage(x, out) * v);
        }
    }
    return true;
}

} // namespace

bool tree_ac(const Circuit& c, const vector<Segment>& ports, Results& results, Stats& stats) {
    const double omega = 2 * std::numbers::pi * c.opt.freq;
    Vec x;
    vector<Drop> drops;
    for (const auto& q : c.queries) {
        if (q.index >= 0 && q.negative >= 0) {
            drops.resize(c.nodes);
            break;
        }
    }
    if (!solve(c, ports, omega, x, drops)) return false;
    const double error = backward_error(c, ports, omega, x);
    if (error > 1e-10) return false;
    stats.worst_backward_error = std::max(stats.worst_backward_error, error);
    stats.method = ports.empty() ? "ac-tree" : "ac-cascade-tree";
    ++stats.factors;
    ++stats.solves;
    AcNull null(c);
    results.reserve(c.queries.size());
    for (const auto& q : c.queries) {
        // Recover an adjacent voltage difference before subtracting two
        // rounded voltages. This also works for a sub-ulp drop at a tap.
        int a = q.index, b = q.negative;
        Phasor v;
        if (a >= 0 && b >= 0 && drops[a].parent == b)
            v = drops[a].ratio * voltage(x, b);
        else if (a >= 0 && b >= 0 && drops[b].parent == a)
            v = -drops[b].ratio * voltage(x, a);
        else
            v = voltage(x, a) - voltage(x, b);
        results.push_back(measure_phasor(null.voltage(a,b,v), q));
    }
    return true;
}

} // namespace mirch
