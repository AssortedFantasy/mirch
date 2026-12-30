#pragma once

#include "basis.hpp"
#include "../behavior_events.hpp"
#include "../linear.hpp"

namespace mirch::rf {
// The parser applies the chain rule first. Even in a nonlinear law
// each primitive rate differentiates one control or integral state.
// Keep z - jωu = 0 in the linear solve. Transforming z and u separately
// loses O(eps*ω*|u|) in the residual and can turn DC into spurious rates.
// Likewise the storage term of an integral is exactly jωz, though its
// input can be nonlinear and must still be sampled.
struct BehavioralStates {
    vector<bool> rate, integral;
    Entries matrix;

    void prepare(const Circuit& c, const Basis& b) {
        rate.assign(b.n,false);
        integral.assign(b.n,false);
        matrix.clear();
        System linear;
        for (const auto& d : c.devices) {
            if (!d.physics_count || !d.physics || !d.physics->behavior) continue;
            auto law = d.physics->model->build.target<BehaviorLaw>();
            if (!law || law->initializing) continue;
            for (int i = 0; i < int(law->states.size()); ++i) {
                const auto& s = law->states[i];
                int row = d.physics_start+i;
                if (!s.differentiate) {
                    integral[row] = true;
                    linear.dq.push_back({row,row,1.});
                    continue;
                }
                if (s.prescribed || s.scale >= 0) continue;
                auto add = [&](int id, double sign) {
                    int k = d.physics->resolved_pins[law->graph.node(id).index];
                    if (k >= 0) linear.dq.push_back({row,k,sign});
                };
                const auto& u = law->graph.node(s.input);
                if (u.op == IrOp::Var) add(s.input,-1.);
                else if (u.op == IrOp::Sub && law->graph.node(u.a).op == IrOp::Var &&
                         law->graph.node(u.b).op == IrOp::Var) {
                    add(u.a,-1.);
                    add(u.b,1.);
                } else continue;
                rate[row] = true;
                linear.df.push_back({row,row,1.});
            }
        }
        if (!linear.df.empty() || !linear.dq.empty())
            for (int h = 0; h < b.count(); ++h)
                linear_terms(linear,b,h,b.start(h),matrix);
    }

    // Only attribute a singularity to the integral constraints if
    // replacing their DC equations restores rank. Never return a
    // solution of this diagnostic system.
    bool singular_mean(const Entries& jac, int size, Stats& stats) const {
        if (std::find(integral.begin(),integral.end(),true) == integral.end()) return false;
        Entries test;
        for (auto e : jac)
            if (e.row >= int(integral.size()) || !integral[e.row]) test.push_back(e);
        for (int i = 0; i < int(integral.size()); ++i)
            if (integral[i]) test.push_back({i,i,1.});
        Vec zero(size);
        try {
            Linear().solve(test,zero,stats);
            return true;
        } catch (const Error&) {
            return false;
        }
    }
};
} // namespace mirch::rf
