#pragma once

#include "linear.hpp"
#include "dc.hpp"

#include <algorithm>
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
    void set_roots();

public:
    bool refine_linear = false;
    bool multiple_drives = false;
    vector<int> roots;
    Vec external, magnitude;

    static std::unique_ptr<DCBalance> node_sums(int nodes);
    // Transient flows have no DC cut transformation.
    static std::unique_ptr<DCBalance> currents(const Circuit&);
    void reset_nodes() { std::fill(low.begin(),low.end(),0); }
    void finish_nodes(Vec& f) const {
        for (size_t i=0; i<low.size(); ++i) f[i] += low[i];
    }
    static std::unique_ptr<DCBalance> make(const Circuit&, bool contrast, bool current_drive);
    static std::unique_ptr<DCBalance> held_windings(const Circuit&);
    bool has_groups() const { return !group.empty(); }
    void begin();
    void finish(System&);
    void solve(const System&, Vec& dx, Vec& rest, Stats&, class NodalLinear&, const Vec&) const;

    // A product remainder belongs to the same physical branch. Keep
    // its sign in both sums without inflating the row or cut scale.
    void flow(Vec& f, int p, int n, double value, double remainder = 0) {
        auto add = [](double& sum, double& error, double v, double rem) {
            double next = sum+v;
            error += std::abs(sum) >= std::abs(v) ? (sum-next)+v : (v-next)+sum;
            error += rem;
            sum = next;
        };
        if (p >= 0) add(f[p],low[p],value,remainder);
        if (n >= 0) add(f[n],low[n],-value,-remainder);
        if (group.empty()) return;
        int a = p < 0 ? -1 : group[p], b = n < 0 ? -1 : group[n];
        if (a == b) return;
        auto cross = [&](int k, double v, double rem) {
            if (k < 0) return;
            add(external[k],tail[k],v,rem);
            magnitude[k] += std::abs(v);
        };
        cross(a,value,remainder);
        cross(b,-value,-remainder);
    }
};

// Compensating the KCL sum cannot recover a low word discarded
// while interpolating each opposing current.
detail::DoubleDouble affine_current(const Device&,double t);
inline detail::DoubleDouble current_value(const Device& d,double dc,double t,const DCBalance* sum) {
    if (sum && sum->multiple_drives &&
        (d.source.wave==Wave::PWL || d.source.wave==Wave::Pulse))
        return affine_current(d,t);
    return d.source.at(t,dc);
}

void stamp_currents(const Circuit&, const Vec&, double time, System&, DCBalance*);
void stamp_dc(const Circuit&, const Vec&, const DCNodes*, System&, Vec&, DCBalance*, Vec* model_scale);

} // namespace mirch
