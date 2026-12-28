#pragma once

#include "analysis.hpp"
#include <array>
#include <chrono>

namespace mirch {

// One CLI case. Device and linear counts cover the transient stages,
// including discarded trials. Initial conditions have their own bucket.
struct TransientProfile {
    using Clock = std::chrono::steady_clock;
    struct Phase {
        Clock::duration elapsed{};
        long long calls = 0;
        double seconds() const { return std::chrono::duration<double>(elapsed).count(); }
    };
    Phase initial, device, linear;

    long long osdi_predictions = 0, bsim_predictions = 0;
    enum Test { Zero, State, Difference, Feedback, Body, Chord, Crossing, Projected, Current };
    static constexpr std::array names{"zero","state","difference","feedback","body","chord","crossing","projected","current"};
    using Counts = std::array<long long,names.size()>;
    Counts accepted{}, rejected{};
    long long newton_retries = 0, other_solve_retries = 0, probe_retries = 0;
};

// Clock reads are opt-in. A failed Newton iteration still spent time in
// the device evaluator or the linear solver before it requested a retry.
class TransientTimer {
    TransientProfile::Phase* phase;
    TransientProfile::Clock::time_point start;
public:
    explicit TransientTimer(TransientProfile::Phase* p) : phase(p) {
        if (phase) start = TransientProfile::Clock::now();
    }
    ~TransientTimer() {
        if (phase) {
            phase->elapsed += TransientProfile::Clock::now() - start;
            ++phase->calls;
        }
    }
};

void transient(const Circuit&, const Sample&, Stats&, const Sample& jump, const UnresolvedSample& unresolved,
               TransientProfile*, class MosSamples* = nullptr);
} // namespace mirch
