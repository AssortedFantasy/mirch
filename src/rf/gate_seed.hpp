#pragma once

#include "newton.hpp"

namespace mirch::rf {
// A large-signal gate can move through a narrow tunnelling peak and
// land on a different Newton branch. Project a short transient onto the
// HB basis, then solve the original equations with all acceptance checks.
// Sweep the initial phase of the slower tone. At each instant this is a
// uniform phase grid on the slower axis. The faster phase sweeps one
// complete turn during the last cycle. No common period is needed.
inline Vec gate_seed(const Circuit& original, Balance& equations, const Vec& dc,
                     const vector<int>& kept) {
    const auto& b = equations.b;
    const auto& gates = equations.gates;
    if (!equations.gate_current || original.size() > 2048 ||
        std::find(gates.begin(),gates.end(),Balance::Gate::Loaded) == gates.end()) return {};
    for (const auto& d : original.devices)
        if (d.kind == Kind::T || d.source.wave == Wave::Mix) return {};
    Circuit c = original;
    c.queries.clear();
    auto& o = c.opt;
    o.analysis = Analysis::Tran;
    o.method = TranMethod::Sdirk2;
    o.rtol = 1e-3;
    o.atol = 1e-6;
    // Bound the total work across phase shifts. SDIRK2 checks the
    // cumulative step counter shared by every trajectory.
    o.maxsteps = std::min(o.maxsteps,32768);
    bool second = o.freq2 > o.freq;
    double fast = second ? o.freq2 : o.freq;
    int shifts = second ? 2*o.harmonics+1 : 2*o.harmonics2+1;
    int count = round_grid(std::max(64,4*(o.harmonics+o.harmonics2)+1));
    if (2*count*shifts > o.maxsteps) return {};
    o.stop = 2/fast;
    o.maxstep = 1/fast/count;
    if (!std::isfinite(o.stop) || !(o.maxstep > 0)) return {};
    // Put the first drive on each axis at its rising zero crossing.
    // A crest can bias the static startup on the far side of a gate
    // current peak. Undo both time origins in the projection below.
    auto origin = [&](double freq, int order) {
        for (const auto& d : original.devices) if (d.source.wave == Wave::Tone) {
            const auto& a = d.source.args;
            int k = tone_order(a[2],freq,order);
            if (k && a[1] != 0) return (-90-std::remainder(a[3],360.))/(360*k);
        }
        return 0.;
    };
    double first = origin(o.freq,o.harmonics), other = origin(o.freq2,o.harmonics2);
    Vec seed = dc;
    seed.resize(b.size());
    for (int shift = 0; shift < shifts; ++shift) {
        double offset = double(shift)/shifts;
        double alpha = first + (second ? offset : 0);
        double beta = other + (second ? 0 : offset);
        for (size_t j = 0; j < c.devices.size(); ++j) {
            const auto& s = original.devices[j].source;
            if (s.wave != Wave::Tone) continue;
            const auto& a = s.args;
            int k = tone_order(a[2],o.freq,o.harmonics);
            int l = tone_order(a[2],o.freq2,o.harmonics2);
            auto& signal = c.devices[j].source;
            signal.wave = Wave::Sin;
            signal.args = {a[0],a[1],a[2],0,0,90+std::remainder(a[3],360.)+360*(k*alpha+l*beta)};
        }
        Vec previous(b.n), state(b.n);
        double before = 0;
        int index = 0;
        auto value = [&](const Vec& x, int i) { return x[kept.empty() ? i : kept[i]]; };
        transient(c,[&](double t,const Vec& x) {
            while (index < count && t >= (1+double(index)/count)/fast) {
                double time = (1+double(index)/count)/fast;
                double u = (time-before)/(t-before);
                // Keep a large constant bias out of the harmonic sums.
                for (int i = 0; i < b.n; ++i)
                    state[i] = std::lerp(previous[i],value(x,i),u)-dc[i];
                for (int h = 0; h < b.count(); ++h) {
                    auto m = b.modes[h];
                    double phase = m.omega*time + turn*(m.k*alpha+m.l*beta);
                    Complex weight = std::polar(1./(shifts*count),-phase);
                    for (int i = 0; i < b.n; ++i) b.add(seed,h,i,weight*state[i]);
                }
                ++index;
            }
            before = t;
            for (int i = 0; i < b.n; ++i) previous[i] = value(x,i);
        },equations.stats);
        if (index != count) return {};
    }
    return seed;
}

inline Vec gate_start(const Circuit& c, Balance& equations, Vec initial, Vec& low,
                      const vector<int>& kept = {}) {
    Vec seed;
    try {
        seed = gate_seed(c,equations,initial,kept);
    } catch (const Error&) {
        // A failed warmup gives no prediction. Try the ordinary DC start.
        ++equations.stats.rejected;
    }
    if (!seed.empty()) {
        try {
            return steady(equations,std::move(seed),low);
        } catch (const Error& e) {
            // A different branch must never clear a truncation warning.
            if (e.code == "E_HB_ORDER") throw;
            ++equations.stats.rejected;
        }
    }
    return steady(equations,std::move(initial),low);
}
} // namespace mirch::rf
