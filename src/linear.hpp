#pragma once

#include "stats.hpp"
#include "system.hpp"

namespace mirch {

class Linear {
    struct Data;
    Data* data;
public:
    Linear();
    ~Linear();
    Linear(const Linear&) = delete;
    Linear& operator=(const Linear&) = delete;
    // Solve A*x = rhs in-place. Throw Error on singularity or failed checks.
    void solve(const Entries& a, Vec& rhs, Stats&);
    // Solve (df + alpha*dq)*x = rhs directly from the device derivatives.
    void solve(const System& sys, double alpha, Vec& rhs, Stats&);
    void solve(const Entries& df, const Entries& dq, double alpha, Vec& rhs, Stats&);
    // Solve against the last successful matrix. A failed solve invalidates it.
    void resolve(Vec& rhs, Stats&);
};

} // namespace mirch
