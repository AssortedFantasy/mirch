#pragma once

#include "dc.hpp"

#include <cmath>

namespace mirch {

// Retain a second balance for a set of nodes behind weak returns. The
// current circulating inside the set can exceed its leakage by many
// orders of magnitude. Summing finished KCL rows would lose the leakage.
struct DCBalance {
private:
    vector<int> group;
    Vec low, tail;
    std::unique_ptr<Linear> factor;
    bool screen = false;

public:
    vector<int> roots;
    Vec external, magnitude;

    static std::unique_ptr<DCBalance> make(const Circuit&, double rmin, double rmax, bool current_drive);
    void begin();
    void finish(System&);
    void solve(const Entries&, Vec& dx, Vec& rest, Stats&) const;

    void flow(Vec& f, int p, int n, double value) {
        auto add = [](double& sum, double& error, double v) {
            double next = sum+v;
            error += std::abs(sum) >= std::abs(v) ? (sum-next)+v : (v-next)+sum;
            sum = next;
        };
        if (p >= 0) add(f[p],low[p],value);
        if (n >= 0) add(f[n],low[n],-value);
        if (group.empty()) return;
        int a = p < 0 ? -1 : group[p], b = n < 0 ? -1 : group[n];
        if (a == b) return;
        auto cross = [&](int k, double v) {
            if (k < 0) return;
            add(external[k],tail[k],v);
            magnitude[k] += std::abs(v);
        };
        cross(a,value);
        cross(b,-value);
    }
};

void stamp_balanced(const Circuit&, const Vec&, const DCNodes*, System&, Vec&, DCBalance&);

} // namespace mirch
