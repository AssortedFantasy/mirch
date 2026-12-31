#pragma once

#include "junction_diode.hpp"
#include "rectifier.hpp"
#include "prescribed_bridge.hpp"
#include "switches.hpp"
#include "transient_feedback.hpp"

#include <algorithm>
#include <cmath>

namespace mirch::sdirk {

// Between switch events an LC network can ring much faster than the
// measured output. Estimate local endpoint error for internal variables
// instead of requiring accurate straight-line interpolation of each.
// Keep the original tests for controls and measurements.
class EndpointError {
    vector<bool> interpolate;
    Vec previous, previous_q, prior_flow, trial_flow;
    double last_h = 0, guard = 0;
public:
    bool active() const { return last_h > 0; }

    // Smooth drives can give compact contacts and bipolar junctions
    // high curvature even when only the load voltage is queried.
    // Preserve interpolation on both terminals of every measurement.
    // Regeneration and nonlinear chord checks are independent of this.
    void prepare_smooth(const Circuit& c, bool conduction = false, const vector<bool>* outputs = nullptr) {
        for (const auto& q : c.queries)
            if (q.current || q.power || q.device_current >= 0) return;
        interpolate.resize(c.size());
        if (outputs) {
            for (int i=0; i<c.size(); ++i) interpolate[i] = !(*outputs)[i];
            // A gate overlap carries the same curvature to its other
            // plate. Estimate its endpoint error as a difference, still
            // checking every observed voltage and transistor control.
            for (const auto& d : c.devices)
                if ((d.kind==Kind::NMOS || d.kind==Kind::PMOS) &&
                    d.pin[1]>=0 && (*outputs)[d.pin[1]]) {
                    if (d.model.cgs && d.pin[2]>=0) interpolate[d.pin[2]] = false;
                    if (d.model.cgd && d.pin[0]>=0) interpolate[d.pin[0]] = false;
                }
        }
        for (const auto& q : c.queries) {
            if (q.index >= 0) interpolate[q.index] = true;
            if (q.negative >= 0) interpolate[q.negative] = true;
        }
        if (conduction) {
            prior_flow.resize(c.size());
            trial_flow.resize(c.size());
        }
        previous.resize(c.size());
        guard = std::cbrt(c.opt.rtol);
    }

    void prepare(const Circuit& c, const Switches* switches) {
        // The gate voltage is exact between affine source corners.
        // Retain interpolation for probes and estimate curvature of
        // conduction separately from the displacement of each junction.
        if (!switches && switched_rectifier(c)) return prepare_smooth(c,true);
        bool winding = false, storage = false;
        bool bridge = !switches && prescribed_bridge(c);
        for (const auto& d : c.devices) {
            switch (d.kind) {
            case Kind::NMOS: case Kind::PMOS: if (!bridge) return; break;
            case Kind::L: winding = true; break;
            case Kind::C: case Kind::K: case Kind::R: case Kind::V:
            case Kind::I: case Kind::D: break;
            case Kind::Physics:
                if (!switches && inductive_core(d)) break;
                if (junction_diode(d)) {
                    if (!junction_storage(d)) break;
                    if (!junction_resistance(d,c.opt.temp_c+273.15)) return;
                    storage = true;
                } else if (!d.physics || !d.physics->behavior || d.branch < 0) return;
                break;
            default: return;
            }
        }
        if (!winding || !storage) return;
        if (!switches && !sine_rectifier(c) && !bridge) return;
        // Derived measurements can depend on internal device variables.
        for (const auto& q : c.queries) if (q.device_current >= 0 || q.power) return;
        interpolate = switches ? switches->controls() : vector<bool>(c.size());
        auto protect = [&](int i) { if (i >= 0) interpolate[i] = true; };
        for (const auto& d : c.devices) if (d.physics && d.physics->behavior && !bridge)
            for (int i : d.physics->resolved_pins) protect(i);
        for (const auto& q : c.queries) {
            protect(q.index);
            protect(q.negative);
        }
        if (bridge) {
            prior_flow.resize(c.size());
            trial_flow.resize(c.size());
        }
        previous.resize(c.size());
        if (!switches) previous_q.resize(c.nodes);
        guard = std::cbrt(c.opt.rtol);
    }

private:
    // For y'=Ay the signed SDIRK stage defect D = first - gamma*last
    // satisfies D/h² = (gamma² - gamma/2) y''(t+2 gamma h) + O(h²).
    // The endpoint error is (gamma²(3-2 gamma)-1/6) h³ y''' + O(h⁴).
    // Their coefficient ratio is -2/3. Difference consecutive curvature
    // estimates at their actual separation, in the same units as D.
    double estimate(double h, double delta, double prior) const {
        double full = std::abs(delta);
        double r = h/last_h;
        if (r > 2 || r < .5) return full;
        double change = std::abs(delta-r*r*prior);
        double endpoint = factor*(2./3)*change*r/(1+2*gamma*(r-1));
        // Curvature differences can cancel, particularly on a nonlinear
        // trajectory. Independently bound D at the h² scale of a cubic
        // controller (h ~ cbrt(rtol)). An abrupt change or an unreliable
        // estimate always has the original interpolation test available.
        return std::min(full,std::max(endpoint,guard*full));
    }

public:
    double defect(double h, double delta, int i, int j = -1) const {
        if (!active() || interpolate[i] || (j >= 0 && interpolate[j])) return std::abs(delta);
        return estimate(h,delta,previous[i]-get(previous,j));
    }

    // Across a contact the branch current times Rs gives the drop.
    // Estimate curvature in stored charge independently of the voltage
    // coordinates. Keep the full tests outside the smooth rectifier path.
    double contact(double h, int i, int j, double di, double dq, double amp, double charge) const {
        if (!active() || previous_q.empty() || interpolate[i] || interpolate[j])
            return std::max(std::abs(di)/amp,std::abs(dq)/charge);
        return std::max(estimate(h,di,previous[i])/amp,estimate(h,dq,previous_q[j])/charge);
    }

    // An unobserved source behind a junction contact also carries
    // displacement current. Track curvature of conduction separately
    // to prevent a large resting charge from hiding a load change.
    bool prescribed() const { return !prior_flow.empty(); }
    bool unobserved(int i) const { return prescribed() && !interpolate[i]; }
    double flow(double h, int i, double d) {
        if (prior_flow.empty() || interpolate[i]) return std::abs(d);
        trial_flow[i] = d;
        return active() ? estimate(h,d,prior_flow[i]) : std::abs(d);
    }

    void commit_projected(double h, const Vec& x, const Vec& first, const Vec& last) {
        if (previous.empty()) return;
        last_h = h;
        for (size_t i=0; i<previous.size(); ++i)
            previous[i] = (first[i]-x[i])-gamma*(last[i]-x[i]);
    }

    void commit(double h, const Vec& first, const Vec& last, const Vec& first_q, const Vec& last_q) {
        if (previous.empty()) return;
        last_h = h;
        prior_flow.swap(trial_flow);
        for (size_t i=0; i<previous_q.size(); ++i) previous_q[i] = first_q[i]-gamma*last_q[i];
        for (size_t i=0; i<first.size(); ++i) previous[i] = first[i]-gamma*last[i];
    }
};

} // namespace mirch::sdirk
