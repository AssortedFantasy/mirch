#pragma once

#include "compact_team.hpp"
#include "../models/bsim4/bsim4.h"

#ifndef MIRCH_BSIM_THREADS
#define MIRCH_BSIM_THREADS 8
#endif

namespace mirch {

struct BsimTask : CompactTask<MirchBsim4, MIRCH_BSIM_MAX> {
    bool failed = false;
    bool pmos;
    unsigned char drain = 0, source = 2;
    unsigned char dbody = 0, sbody = 0; // isolated BSIM4.5 junctions only

    void evaluate(const vector<CompactPair>& pairs, const Vec& x, System& s) noexcept {
        double v[MIRCH_BSIM_MAX];
        for (int j = 0; j < n; ++j) v[j] = get(x,node[j]);
        // dQ/dV can jump at a reversal of the intrinsic channel.
        auto reverse = [&](const double* u) {
            return pmos ? u[drain] > u[source] : u[drain] < u[source];
        };
        if (prediction->base && charge_ready && reverse(v) == reverse(bias)) {
            if (prior.ready && reverse(prior.v) != reverse(bias)) prior.ready = false;
            // The stiff private network is sensitive to small
            // departures from the previous direction.
            if (extrapolate(pairs,v,s,n > 4 ? .125 : 1)) return;
        } else age_history();
        charge_ready = false;
        const auto* e = mirch_bsim4_load(handle.get(), v);
        failed = !e;
        if (!e) return; // throw in device order during collection
        for (int j = 0; j < n; ++j) {
            bias[j] = v[j];
            i[j] = e->i[j];
            q[j] = e->q[j];
        }
        charge_ready = true;
        for (unsigned j = 0; j < count; ++j) {
            auto [row, col] = pairs[first+j];
            s.df[df+j].value = e->g[row][col];
            s.dq[dq+j].value = e->c[row][col];
        }
    }
};

struct BsimTeam : CompactTeam<BsimTask, MIRCH_BSIM_THREADS> {};

} // namespace mirch
