#include "mirch.hpp"
#include "extraction/jacobi.hpp"

#include <cmath>

namespace mirch {
namespace {

// Dense setup is only useful for small blocks. Keep guard digits through the
// basis changes and differences between nearly equal voltages.
using Real = long double;
using Row = vector<Real>;
using Matrix = vector<Row>;
constexpr Real eps = std::numeric_limits<Real>::epsilon();

bool cholesky(Matrix& a) {
    const int n = a.size();
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j <= i; ++j) {
            Real v = a[i][j];
            for (int k = 0; k < j; ++k) v -= a[i][k] * a[j][k];
            if (j == i) {
                // A tiny pivot even after diagonal scaling can indicate a
                // floating island or a numerically unresolved time constant.
                if (!(v > (1e10L * eps) * a[i][i])) return false;
                a[i][i] = std::sqrt(v);
            } else {
                a[i][j] = v / a[j][j];
            }
        }
    }
    return true;
}

void forward(const Matrix& l, Row& b) {
    for (int i = 0; i < int(l.size()); ++i) {
        for (int k = 0; k < i; ++k) b[i] -= l[i][k] * b[k];
        b[i] /= l[i][i];
    }
}

void backward(const Matrix& l, Row& b) {
    for (int i = int(l.size()) - 1; i >= 0; --i) {
        for (int k = i + 1; k < int(l.size()); ++k) b[i] -= l[k][i] * b[k];
        b[i] /= l[i][i];
    }
}

bool narrow(Real x, double& y) {
    if (!(std::abs(x) <= std::numeric_limits<double>::max())) return false;
    y = static_cast<double>(x);
    return x == 0 || y != 0;
}

// C dx/dt + G x = b. If C = L L', solve the symmetric eigenproblem
// H = L^-1 G L^-T. The modes z = L^-T u obey G z = rate C z and z' C z = 1.
bool decompose(const Matrix& g, const Matrix& c, const Row& b, const Row& initial,
               Row& dc, Matrix& coeff, Row& rate) {
    const int n = g.size();
    Matrix l = c, r = g;
    if (!cholesky(l) || !cholesky(r)) return false;
    dc = b;
    forward(r, dc);
    backward(r, dc);

    Matrix h = g;
    for (auto& row : h) forward(l, row);
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < i; ++j) std::swap(h[i][j], h[j][i]);
    for (auto& row : h) forward(l, row);

    Matrix z(n, Row(n));
    if (!extraction::diagonalize(h,z)) return false;
    for (int k = 0; k < n; ++k) {
        rate[k] = h[k][k];
        if (!(rate[k] > 0)) return false;
        backward(l, z[k]);
        Real amplitude = 0, norm = 0, largest = 0;
        for (Real x : z[k]) largest = std::max(largest, std::abs(x));
        for (int i = 0; i < n; ++i) {
            Real gz = 0, cz = 0, scale = 0, row_norm = 0;
            for (int j = 0; j < n; ++j) {
                gz += g[i][j] * z[k][j];
                cz += c[i][j] * z[k][j];
                Real term = std::abs(g[i][j]) + rate[k]*std::abs(c[i][j]);
                scale += term * std::abs(z[k][j]);
                row_norm += term;
            }
            // A localized mode can have nearly zero components far from
            // its peak. Allow for mixing at working precision in the rotations.
            Real tolerance = 1e-11L * scale + 2*n*eps * largest * row_norm;
            if (!(std::abs(gz - rate[k]*cz) <= tolerance)) return false;
            amplitude += cz * (initial[i] - dc[i]);
            norm += cz * z[k][i];
        }
        if (!(std::abs(norm - 1) < 1e-10L)) return false;
        for (int i = 0; i < n; ++i) coeff[i][k] = amplitude * z[k][i];
    }
    // Check both endpoints in the original equations.
    for (int i = 0; i < n; ++i) {
        Real residual = -b[i], scale = std::abs(b[i]);
        Real start = dc[i] - initial[i], bound = std::abs(dc[i]) + std::abs(initial[i]);
        for (int j = 0; j < n; ++j) {
            residual += g[i][j]*dc[j];
            scale += std::abs(g[i][j]*dc[j]);
            start += coeff[i][j];
            bound += std::abs(coeff[i][j]);
        }
        if (!(std::abs(residual) <= 1e-11L*scale && std::abs(start) <= 1e-11L*bound))
            return false;
    }
    return true;
}

} // namespace

bool ladder(const Circuit&, Results&, Stats&);

bool modal(const Circuit& circuit, Results& results, Stats& stats) {
    if (circuit.opt.analysis != Analysis::Tran || !circuit.opt.given ||
        circuit.queries.empty()) return false;
    if (ladder(circuit, results, stats)) return true;
    if (circuit.nodes > 128) return false;
    const int ground = circuit.nodes, size = ground + 1;
    auto node = [ground](int p) { return p < 0 ? ground : p; };
    vector<int> rail(size), free;
    Row x0(size), drive(size);
    rail[ground] = 1;
    for (const auto& d : circuit.devices) {
        if (d.source.wave != Wave::DC) return false;
        if (d.kind == Kind::V) {
            int a = node(d.pin[0]), b = node(d.pin[1]);
            if (a != ground && b != ground) return false;
            int p = a == ground ? b : a;
            if (rail[p]) return false;
            rail[p] = a == ground ? -1 : 1;
            x0[p] = rail[p]*d.value;
        } else if (d.kind != Kind::R && d.kind != Kind::C && d.kind != Kind::I) {
            return false;
        }
    }
    for (int i = 0; i < ground; ++i) if (!rail[i]) free.push_back(i);
    if (free.empty() || free.size() > 64) return false;
    const int n = free.size();
    Matrix g(size, Row(size)), c(size, Row(size));
    vector<vector<std::pair<int, Real>>> ic(size);
    for (const auto& d : circuit.devices) {
        int a = node(d.pin[0]), b = node(d.pin[1]);
        if (d.kind == Kind::V) continue;
        if (d.kind == Kind::I) {
            drive[a] -= d.value;
            drive[b] += d.value;
            continue;
        }
        if (!(d.value > 0)) return false;
        if (d.kind == Kind::C) {
            ic[a].emplace_back(b,-d.ic);
            ic[b].emplace_back(a, d.ic);
        }
        if (a == b) continue;
        auto& m = d.kind == Kind::C ? c : g;
        Real y = d.kind == Kind::C ? d.value : 1.L/d.value;
        m[a][a] += y;
        m[b][b] += y;
        m[a][b] -= y;
        m[b][a] -= y;
    }
    // Every capacitor constrains a voltage difference at t=0. Reject floating
    // components and conflicting constraints, including loops through rails.
    auto known = rail;
    vector<int> queue;
    for (int i = 0; i < size; ++i) if (known[i]) queue.push_back(i);
    for (int p = 0; p < int(queue.size()); ++p) {
        int i = queue[p];
        for (auto [j, diff] : ic[i]) {
            if (known[j]) {
                if (x0[j] != x0[i] + diff) return false;
            } else {
                known[j] = 1;
                x0[j] = x0[i] + diff;
                queue.push_back(j);
            }
        }
    }
    if (int(queue.size()) != size) return false;

    Matrix gf(n, Row(n)), cf(n, Row(n)), amplitudes(n, Row(n));
    Row b(n), initial(n), dc;
    for (int i = 0; i < n; ++i) {
        int a = free[i];
        initial[i] = x0[a];
        b[i] = drive[a];
        for (int j = 0; j < size; ++j)
            if (rail[j]) b[i] -= g[a][j]*x0[j];
        for (int j = 0; j < n; ++j) {
            gf[i][j] = g[a][free[j]];
            cf[i][j] = c[a][free[j]];
        }
    }
    Row rates(n);
    if (!decompose(gf,cf,b,initial,dc,amplitudes,rates)) return false;

    // Map back into circuit unknown order. For a grounded ideal source, KCL
    // on its rail includes displacement current from every connected capacitor.
    const int zero = circuit.size();
    Row steady(zero + 1);
    Matrix weight(zero + 1, Row(n));
    for (int i = 0; i < ground; ++i) steady[i] = x0[i];
    for (int i = 0; i < n; ++i) {
        steady[free[i]] = dc[i];
        weight[free[i]] = std::move(amplitudes[i]);
    }
    for (const auto& d : circuit.devices) {
        if (d.kind != Kind::V) continue;
        int a = std::max(d.pin[0], d.pin[1]);
        int r = d.branch;
        steady[r] = rail[a]*drive[a];
        for (int j = 0; j < ground; ++j) {
            steady[r] -= rail[a]*g[a][j]*steady[j];
            if (rail[j] || (g[a][j] == 0 && c[a][j] == 0)) continue;
            for (int k = 0; k < n; ++k)
                weight[r][k] -= rail[a]*(g[a][j] - rates[k]*c[a][j])*weight[j][k];
        }
    }
    Results answer(circuit.queries.size());
    Vec coeff(n), decay(n);
    for (int k = 0; k < n; ++k)
        if (!narrow(rates[k], decay[k])) return false;
    for (size_t i = 0; i < circuit.queries.size(); ++i) {
        const auto& q = circuit.queries[i];
        int a = q.index < 0 ? zero : q.index, d = q.negative < 0 ? zero : q.negative;
        double constant;
        if (!narrow(steady[a] - steady[d], constant)) return false;
        for (int k = 0; k < n; ++k)
            if (!narrow(weight[a][k] - weight[d][k], coeff[k])) return false;
        if (!modes(q, constant, coeff, decay, answer[i])) return false;
    }
    results = std::move(answer);
    stats.method = "modal-rc";
    return true;
}
} // namespace mirch
