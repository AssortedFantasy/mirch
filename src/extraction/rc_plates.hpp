#pragma once
#include "extraction/rc_metric.hpp"

namespace mirch::extraction::rc {

// A moving capacitor plate supplies a derivative h. For a reciprocal
// ramp solve, write h=M u+r and subtract u from the ordinary drive.
// Only the dynamic amplitudes change. Check the residual r against the
// original capacitor edges even if the factorization looks accurate.
struct PlateLift {
    Mesh cap;
    vector<int> local;

    using Plates=vector<std::pair<size_t,int>>;
    bool build(const Metric& system,const Plates& plates) {
        if (plates.empty()) return true;
        // Never invert a floating capacitive island. An island without
        // a prescribed plate has zero forcing, including its nullspace.
        NodeGroups parts(system.n+1);
        for (auto [a,b,c]:system.caps) if (b>=0) parts.join(a,b);
        for (auto [k,s]:plates) parts.join(system.caps[k].a,system.n);
        int active=parts.find(system.n), count=0;
        local.assign(system.n,-1);
        for (int i=0; i<system.n; ++i) if (parts.find(i)==active) local[i]=count++;
        vector<Wire> wires;
        for (auto [a,b,c]:system.caps) if (local[a]>=0)
            wires.push_back({local[a],b<0 ? -1 : local[b],-1,c});
        Row gain(count);
        return cap.build(count,wires,gain);
    }

    template<class F>
    bool solve(const Metric& system,const Plates& plates,F change,Row& x) const {
        if (local.empty()) return false;
        Row charge(cap.order.size());
        bool active=false;
        for (auto [k,s]:plates) if (Real v=change(s)) {
            auto [a,b,c]=system.caps[k];
            charge[local[a]]+=c*v;
            active=true;
        }
        if (!active) return false;
        // C x = sum C_plate V_plate. Recover u = B^-1 x by taking
        // normalized drops relative to each node's later neighbors.
        Row potential(charge.size());
        x.assign(system.n,0);
        cap.transpose(cap.base,charge);
        cap.voltage(cap.base,charge,potential);
        for (int i=0; i<system.n; ++i) if (local[i]>=0) x[i]=potential[local[i]];
        return true;
    }

    template<class F>
    Real apply(const Metric& system,const Plates& plates,F change,Row& drive) const {
        Row x;
        if (!solve(system,plates,change,x)) return 0;
        Row known(system.caps.size()), u(system.n);
        for (auto [k,s]:plates) known[k]=change(s);
        system.drops(x,u);
        // Account for the actual rounded change to f. Each residual
        // is a rectangular pulse through a unit-L1 filter in every
        // eigenmode. Charge the value and scaled-derivative errors at
        // both corners in addition to the reciprocal projection bound.
        Row tail(Metric::narrow ? system.n : 0), scale(system.n);
        for (int i=0; i<system.n; ++i) {
            Real old=drive[i];
            drive[i]-=u[i];
            u[i]=old-drive[i];
            if constexpr (Metric::narrow) tail[i]=detail::add_tail(old,-drive[i],u[i]);
        }
        if constexpr (!Metric::narrow) system.voltage(u,x);
        Row residual=system.residual(u,x,0,known,tail);
        for (auto& v:u) v=std::abs(v);
        for (auto& v:known) v=std::abs(v);
        system.voltage(u,x);
        system.mass<true>(x,scale,known.data());
        auto norm=[](const Row& v) {
            return std::sqrt(std::inner_product(v.begin(),v.end(),v.begin(),Real(0)));
        };
        Real round=Metric::residual_eps*
            (8*system.n+4*system.caps.size()+(system.mesh ? 4*system.mesh->spokes.size() : 0));
        return 2*((1+4*Metric::eps)*norm(residual)+round*norm(scale));
    }
};
} // namespace mirch::extraction::rc
