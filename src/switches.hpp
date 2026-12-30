#pragma once

#include "analysis.hpp"
#include "dc.hpp"
#include <span>

namespace mirch {

bool has_switches(const Circuit&);
// Hold charge and flux through an ideal switch transition or clamp release.
struct BehaviorRate;
Vec project_event(const Circuit&, const Vec& left, double t, Stats&,
                  std::span<const BehaviorRate> prescribed = {});

// One private circuit per solve. The smooth solver sees an ordinary
// resistor, fixed through every Newton trial and every rejected step.
// Only accepted event boundaries can change the latched states.
class Switches {
    struct Gate {
        size_t index;
        int p, n;
        bool on;
        double read(const Vec& x) const { return get(x,p)-get(x,n); }
    };
    vector<Gate> gates;
    vector<size_t> departing;
    struct Drive { const Device* device; double sign; };
    vector<Drive> prescribed;
    double schedule(double t, double end);
    void set(Gate&, bool);
    bool settle(Vec&, double t, Stats&, DCNodes* dc, bool given);
public:
    Circuit network;
    explicit Switches(const Circuit&, bool delayed = false);

    // With direct PWL/PULSE/DC drives an exact schedule replaces
    // state-dependent event location. Advance only at accepted edges.
    bool affine_controls();
    bool advance(double t, double& end);
    bool rectifier(bool dispatch = false) const;
    vector<bool> controls() const {
        vector<bool> result(network.size());
        for (const auto& g : gates) for (int i : {g.p,g.n}) if (i >= 0) result[i] = true;
        return result;
    }

    // A line's DC short is present only during the latch solve.
    Vec line_start(Circuit dc, Stats&);
    // Apply every incoming wavefront at an accepted time as one event.
    std::function<bool(double)> receive;
    Vec start(Stats&, DCNodes* dc = nullptr);

    // Return a strictly earlier endpoint if this otherwise acceptable
    // step crossed a switching surface. No state is changed by this test.
    double boundary(const Vec& x, const Vec& first, const Vec& last, bool absolute,
                    double t, double end);
    bool update(Vec&, double t, Stats&);
};

void delayed_transient(const Circuit& network, std::span<const Device> histories, Switches* switches,
                       const Sample&, Stats&, const Sample& jump, const UnresolvedSample&);
void switched_transient(Switches&, const Sample&, Stats&, const Sample& jump,
                        const UnresolvedSample&, struct TransientProfile*, class MosSamples*);
} // namespace mirch
