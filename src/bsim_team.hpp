#pragma once

#include "compact_team.hpp"
#include "../models/bsim4/bsim4.h"

#ifndef MIRCH_BSIM_THREADS
#define MIRCH_BSIM_THREADS 8
#endif

namespace mirch {

struct BsimTask : CompactTask<MirchBsim4, MIRCH_BSIM_MAX> {
    bool failed;
    bool pmos;
    unsigned char drain = 0, source = 2;

    void evaluate(const vector<CompactPair>& pairs, const Vec& x, System& s) noexcept {
        double v[MIRCH_BSIM_MAX];
        for (int j = 0; j < n; ++j) v[j] = get(x,node[j]);
        const auto* e = mirch_bsim4_load(handle.get(), v);
        failed = !e;
        if (!e) return; // throw in device order during collection
        for (int j = 0; j < n; ++j) {
            i[j] = e->i[j];
            q[j] = e->q[j];
        }
        for (unsigned j = 0; j < count; ++j) {
            auto [row, col] = pairs[first+j];
            s.df[df+j].value = e->g[row][col];
            s.dq[dq+j].value = e->c[row][col];
        }
    }
};

struct BsimTeam : CompactTeam<BsimTask, MIRCH_BSIM_THREADS> {};

} // namespace mirch
