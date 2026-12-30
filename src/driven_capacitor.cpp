#include "driven_capacitor.hpp"
#include "enclosure.hpp"
#include "linear.hpp"
#include "sine.hpp"
#include "stamp.hpp"
#include "transient_feedback.hpp"

#include <cmath>

namespace mirch {

bool DrivenCapacitor::stable(const Circuit& c, Stats& stats) {
    // Bound the cost of checking the whole inverse. Keep the ordinary
    // feedback tests on larger, nonlinear or time-varying networks.
    if (c.size() > 32 || c.devices.size() > 64 || !c.cascades.empty()) return false;
    const Device* cap = nullptr;
    bool driven = false;
    for (const auto& d : c.devices) {
        if (d.model.relay) return false;
        switch (d.kind) {
        case Kind::C:
            if (cap || d.source.wave != Wave::DC || !(d.value > 0)) return false;
            cap = &d;
            break;
        case Kind::I: case Kind::V:
            driven |= d.source.wave == Wave::Sin;
            break;
        case Kind::R: case Kind::E: case Kind::G: case Kind::F: case Kind::H: break;
        default: return false;
        }
    }
    if (!cap || !driven || !enclosure::outward_supported()) return false;

    // G x + C a (a' x)' = b. For z = a' G^-1, the only possible
    // time constant is C z a. Check its sign even if G is ill-scaled.
    // With approximate inverse B and delta >= ||G B - I||_1, the error
    // in each entry of a' B is at most ||a' B||_inf delta/(1-delta).
    int n = c.size();
    Vec column(n), z(n);
    System sys;
    stamp(c,column,0,sys);
    Linear lu;
    using enclosure::Band;
    vector<Band> residual(n);
    long double delta = 0, norm = 0;
    Band resistance;
    int p = cap->pin[0], m = cap->pin[1];
    for (int j=0; j<n; ++j) {
        column.assign(n,0);
        column[j] = 1;
        try {
            if (!j) lu.solve(sys.df,column,stats);
            else lu.resolve(column,stats);
        } catch (const Error&) {
            return false;
        }
        Band drop = Band(get(column,p))-Band(get(column,m));
        if (!std::isfinite(drop.mag())) return false;
        z[j] = get(column,p)-get(column,m);
        if (j == p) resistance = resistance+drop;
        if (j == m) resistance = resistance-drop;
        norm = std::max(norm,drop.mag());
        residual.assign(n,0);
        residual[j] = -1;
        for (auto [r,i,g] : sys.df)
            residual[r] = residual[r] + Band(g)*column[i];
        long double error = 0;
        for (auto v : residual) error = enclosure::up(error+v.mag());
        if (!(error < .01)) return false;
        delta = std::max(delta,error);
    }
    // Two terminals, each with error <= norm*delta/(1-delta).
    if (!(resistance.lo > enclosure::up(4*norm*delta))) return false;

    plus = p;
    minus = m;
    for (const auto& d : c.devices) if (d.source.wave == Wave::Sin) {
        double gain = d.kind == Kind::V ? z[d.branch] : get(z,d.pin[1])-get(z,d.pin[0]);
        // Only lift the slowly varying forcing relative to the pole.
        const auto& args = d.source.args;
        if (std::isfinite(cap->value*gain) &&
            cap->value*resistance.hi*std::hypot(sine::tau*args[2],sine::damping(args)) < .1)
            sine.push_back({&d.source,cap->value*gain});
    }
    return true;
}

// Instead of differencing the driven charge q = C z b as part of the
// stiff state, integrate C a' x - q using the known derivative of q.
// Transform back at both stages. The stage matrix, pole and homogeneous
// tangent are unchanged. Use the same correction in rounded endpoint KCL.
void DrivenCapacitor::lift(Vec& first, Vec& last, double t, double end, double alpha) {
    double mid = t + sdirk::gamma*(end-t);
    double initial = 0;
    endpoint = 0;
    for (auto [source,gain] : sine) {
        if (end <= sine::delay(source->args)) continue;
        double v = source->at(t,0);
        double a = source->at(mid,0)-v, b = source->at(end,0)-v;
        initial += gain*(alpha*a-source->sin_slope(mid));
        endpoint += gain*(alpha*(b-sdirk::ratio*a)-source->sin_slope(end));
    }
    add(first,initial);
    add(last,endpoint);
}

} // namespace mirch
