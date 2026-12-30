#pragma once

#include "error.hpp"
#include "types.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>

namespace mirch::shooting_detail {

// A finite cycle operator can lose rank during oscillator startup.
// Distinguish that failure from errors evaluating the trajectory.
struct KrylovStall : Error {
    explicit KrylovStall(const string& why) : Error("E_PSS",why) {}
};

// Restarted GMRES for a square real operator. Both sides use the same
// coordinate scales. A fresh application checks the true residual after
// each restart, including early convergence and Arnoldi breakdowns.
template<class Apply>
Vec gmres(Vec b, const Vec& scale, Apply apply, int& products, double& worst) {
    constexpr int width = 32;
    const int n = b.size();
    auto norm = [](const Vec& x) {
        double length = 0;
        for (double a : x) length = std::hypot(length,a);
        if (!std::isfinite(length)) throw Error("E_PSS","Nonfinite shooting Krylov vector.");
        return length;
    };
    auto action = [&](Vec x) {
        ++products;
        for (int i=0; i<n; ++i) x[i] *= scale[i];
        auto y = apply(x);
        for (int i=0; i<n; ++i) y[i] /= scale[i];
        return y;
    };
    for (int i=0; i<n; ++i) b[i] /= scale[i];
    Vec x(n), residual(b);
    double initial = norm(b), error = initial;
    if (!initial) return x;
    const double target = 1e-9*initial;
    for (int restart=0; restart<4; ++restart) {
        vector<Vec> basis{residual};
        for (auto& a : basis.front()) a /= error;
        double h[width+1][width]{}, cs[width], sn[width], g[width+1]{};
        g[0] = error;
        int size = 0;
        for (int j=0; j<std::min(width,n); ++j) {
            auto v = action(basis[j]);
            // A nearly settled circuit can have many almost identical
            // modes. Reorthogonalize before normalizing the next vector.
            for (int pass=0; pass<2; ++pass) {
                for (int i=0; i<=j; ++i) {
                    double dot = std::inner_product(v.begin(),v.end(),basis[i].begin(),0.);
                    h[i][j] += dot;
                    for (int k=0; k<n; ++k) v[k] -= dot*basis[i][k];
                }
            }
            double length = h[j+1][j] = norm(v);
            for (int i=0; i<j; ++i) {
                double a = h[i][j], b = h[i+1][j];
                h[i][j] = cs[i]*a+sn[i]*b;
                h[i+1][j] = cs[i]*b-sn[i]*a;
            }
            double diagonal = std::hypot(h[j][j],length);
            if (!std::isfinite(diagonal)) throw Error("E_PSS","Nonfinite shooting Krylov diagonal.");
            if (!diagonal)
                throw KrylovStall("Singular periodic Krylov system. Check for neutral modes.");
            cs[j] = h[j][j]/diagonal;
            sn[j] = length/diagonal;
            h[j][j] = diagonal;
            g[j+1] = -sn[j]*g[j];
            g[j] *= cs[j];
            ++size;
            if (!length || std::abs(g[j+1]) <= target) break;
            for (auto& a : v) a /= length;
            basis.push_back(std::move(v));
        }
        for (int j=size-1; j>=0; --j) {
            for (int k=j+1; k<size; ++k) g[j] -= h[j][k]*g[k];
            g[j] /= h[j][j];
            for (int i=0; i<n; ++i) x[i] += g[j]*basis[j][i];
        }
        residual = action(x);
        for (int i=0; i<n; ++i) residual[i] = b[i]-residual[i];
        error = norm(residual);
        if (error<=target) {
            worst = std::max(worst,error/initial);
            for (int i=0; i<n; ++i) x[i] *= scale[i];
            return x;
        }
    }
    throw KrylovStall("Periodic GMRES missed its 1e-9 relative residual after four restarts. "
                      "Check near-neutral modes, bias and warmup.");
}
} // namespace mirch::shooting_detail
