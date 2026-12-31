#pragma once
#include "extraction/rc_projection.hpp"
#include "node_groups.hpp"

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
    Real apply(const Metric& system,const Plates& plates,F change,Row& drive) const {
        if (local.empty()) return 0;
        Row known(system.caps.size()), charge(cap.order.size());
        bool active=false;
        for (auto [k,s]:plates) if (Real v=change(s)) {
            known[k]=v;
            auto [a,b,c]=system.caps[k];
            charge[local[a]]+=c*v;
            active=true;
        }
        if (!active) return 0;
        // C x = sum C_plate V_plate. Recover u = B^-1 x by taking
        // normalized drops relative to each node's later neighbors.
        Row potential(charge.size()), x(system.n), u(system.n);
        cap.transpose(cap.base,charge);
        cap.voltage(cap.base,charge,potential);
        for (int i=0; i<system.n; ++i) if (local[i]>=0) x[i]=potential[local[i]];
        if (system.mesh) {
            const auto& mesh=*system.mesh;
            for (auto [first,_,count]:mesh.order) {
                int i=mesh.spokes[first];
                Real value=x[i];
                for (size_t j=first+1; j<first+count; ++j)
                    value-=mesh.base.weight[j]*x[mesh.neighbor[j]];
                u[i]=value/mesh.base.root[i];
            }
        } else for (int i=0; i<system.n; ++i) {
            int p=system.parent[i];
            u[i]=(x[i]-(p<0 ? 0 : x[p]))/system.root_r[i];
        }
        // Account for the actual rounded change to f. Each residual
        // is a rectangular pulse through a unit-L1 filter in every
        // eigenmode. Charge the value and scaled-derivative errors at
        // both corners in addition to the reciprocal projection bound.
        for (int i=0; i<system.n; ++i) {
            Real old=drive[i];
            drive[i]-=u[i];
            u[i]=old-drive[i];
        }
        Row residual(system.n), scale(system.n);
        system.voltage(u,x);
        system.mass(x,residual,known.data());
        for (auto& v:u) v=std::abs(v);
        for (auto& v:known) v=std::abs(v);
        system.voltage(u,x);
        system.mass<true>(x,scale,known.data());
        auto norm=[](const Row& v) {
            return std::sqrt(std::inner_product(v.begin(),v.end(),v.begin(),Real(0)));
        };
        Real round=std::numeric_limits<Real>::epsilon()*
            (8*system.n+4*system.caps.size()+(system.mesh ? 4*system.mesh->spokes.size() : 0));
        return 2*(norm(residual)+round*norm(scale));
    }
};
} // namespace mirch::extraction::rc
