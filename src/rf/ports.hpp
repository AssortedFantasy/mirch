#pragma once

#include "gate_seed.hpp"
#include "../node_groups.hpp"
#include <algorithm>
#include <cmath>

namespace mirch::rf {
// Keep the nonlinear terminals and ideal voltage constraints between them.
// Sort the terminals to preserve contiguous model-private rows.
struct Ports {
    vector<int> kept, interior, port, inner;
    Circuit circuit;

    Ports(const Circuit& c, const Circuit& active)
        : kept(terminals(active,false)), port(active.size(),-1), inner(active.size(),-1) {
        for (int i = 0; i < int(kept.size()); ++i) port[kept[i]] = i;
        circuit.nodes = int(kept.size());
        auto known = [&](int i) { return i < 0 || port[i] >= 0; };
        // D sees every port voltage held fixed. At DC a path of ideal
        // voltage sources and inductors between fixed nodes would then
        // leave its through current undetermined. Keep the closing
        // branch in Newton, even if one or both ends are interior.
        NodeGroups fixed(c.nodes+1);
        for (int i : kept) fixed.join(i+1,0);
        for (const auto& d : c.devices) if (d.branch >= 0) {
            bool retain = d.kind == Kind::V || d.kind == Kind::L
                ? !fixed.join(d.pin[0]+1,d.pin[1]+1)
                : known(d.pin[0]) && known(d.pin[1]);
            if (retain) {
                port[d.branch] = int(kept.size());
                kept.push_back(d.branch);
            }
        }
#ifdef MIRCH_OSDI
        for (const auto& d : active.devices) if (d.osdi_binding) {
            for (int i : d.osdi_binding->flows) {
                port[i] = int(kept.size());
                kept.push_back(i);
            }
        }
#endif
        // A line directly between retained terminals imposes an ideal
        // voltage constraint at DC. Its two currents alone cannot be
        // eliminated there, so keep them with those terminals.
        int next = c.size();
        for (const auto& d : c.devices) if (d.kind == Kind::T) {
            if (std::all_of(d.pin.begin(),d.pin.end(),known)) {
                for (int i : {next,next+1}) {
                    port[i] = int(kept.size());
                    kept.push_back(i);
                }
            }
            next += 2;
        }
        for (int i = 0; i < active.size(); ++i)
            if (port[i] < 0) {
                inner[i] = int(interior.size());
                interior.push_back(i);
            }
        circuit.opt = c.opt;
        for (int i : kept) circuit.names.push_back(active.names[i]);
        circuit.devices = active.devices;
        bool physics = false;
        for (auto& d : circuit.devices) {
            for (int& i : d.pin) if (i >= 0) i = port[i];
            if (d.physics && !d.physics->extra_pins.empty()) {
                d.physics = std::make_shared<PhysicsDeviceData>(*d.physics);
                for (int& i : d.physics->extra_pins) if (i >= 0) i = port[i];
            }
            if (d.branch >= 0) d.branch = port[d.branch];
            if (d.physics_count) d.physics_start = port[d.physics_start];
            physics |= bool(d.physics);
#ifdef MIRCH_BSIM4
            if (d.bsim_count) d.bsim_start = port[d.bsim_start];
#endif
#ifdef MIRCH_OSDI
            if (d.osdi_binding) {
                d.osdi_binding = std::make_shared<OsdiBinding>(*d.osdi_binding);
                for (int& p : d.osdi_binding->pins) if (p >= 0) p = port[p];
                for (int& p : d.osdi_binding->flows) p = port[p];
            }
            if (d.osdi_count) d.osdi_start = port[d.osdi_start];
#endif
        }
        if (physics) prepare_physics(circuit);
    }

    // For retained x and interior y write [A B; C D] [x; y] = [b; d].
    // Store y0 = D^-1 d and Y = -D^-1 C. Newton sees only A + B Y
    // and b - B y0. Each complex port takes one RHS, even at nonzero
    // frequency. The response to j times that port is j times the response.
    Vec solve(const Circuit& c, const Basis& full, const System& s, const Vec& rhs,
              Vec& tail, Stats& stats, const Vec* seed = nullptr) const {
        Basis small(circuit);
        int p = small.n;
        if (1LL*(p+1)*full.size() > 12000000)
            throw Error("E_HB_SIZE", "Reduce HB ports or harmonic orders for passive recovery.");
        Vec drive(small.size());
        Balance equations(circuit,small,drive,stats,c,port);
        vector<Vec> response(p+1,Vec(full.size()));
        Linear solver;
        Entries block;
        for (int h = 0; h < full.count(); ++h) {
            int n = h ? 2 : 1;
            block.clear();
            PoleCheck pole, interior_pole;
            linear_matrix(s,full,h,0,block,&pole);
            Entries D, B;
            vector<Vec> source(p+1, Vec(interior.size()*n));
            for (int i : interior)
                for (int t = 0; t < n; ++t)
                    source[p][n*inner[i]+t] = rhs[full.real(h,i)+t];
            for (int i : kept)
                small.add(drive,h,port[i],full.get(rhs,h,i));
            for (size_t e = 0; e < block.size(); ++e) {
                auto [r,k,y] = block[e];
                bool weak = !pole.weak.empty() && std::binary_search(pole.weak.begin(),pole.weak.end(),e);
                int i = r/n, j = k/n;
                int a = n*port[i]+r%n, b = n*port[j]+k%n;
                int u = n*inner[i]+r%n, v = n*inner[j]+k%n;
                if (a >= 0) {
                    if (b >= 0) {
                        if (weak) equations.pole.weak.push_back(equations.admittance.size());
                        equations.admittance.push_back({small.start(h)+a,small.start(h)+b,y});
                    } else B.push_back({a,v,y});
                } else if (b < 0) {
                    if (weak) interior_pole.weak.push_back(D.size());
                    D.push_back({u,v,y});
                } else if (k%n == 0) source[port[j]][u] -= y;
            }
            try {
                interior_pole.verify(D,n*int(interior.size()),stats);
            } catch (const Error& e) {
                // A singular passive block can still be anchored by a
                // nonlinear load. Retry without elimination if possible.
                if (e.code != "E_LINE_POLE") throw;
                throw Error("E_HB_PORT", "Line resonance makes passive elimination unreliable.");
            }
            for (int j = 0; j <= p; ++j) {
                auto& v = source[j];
                if (j < p && std::all_of(v.begin(),v.end(),[](double a) { return a == 0; }))
                    continue;
                solver.solve(D,v,stats);
                for (int i : interior)
                    for (int t = 0; t < n; ++t)
                        response[j][full.real(h,i)+t] = v[n*inner[i]+t];
                for (auto [r,k,y] : B) {
                    int row = small.start(h)+r;
                    if (j == p) drive[row] -= y*v[k];
                    else {
                        int col = small.real(h,j);
                        equations.admittance.push_back({row,col,y*v[k]});
                        if (h) equations.admittance.push_back({row,col+1,(k%2 ? y : -y)*v[k^1]});
                    }
                }
                if (equations.admittance.size() > 1000000)
                    throw Error("E_HB_SIZE", "Excessive coupling between passive and HB ports.");
            }
        }
        Vec low, x;
        if (seed) {
            Vec initial(small.size());
            for (int h = 0; h < full.count(); ++h)
                for (int i : kept) small.add(initial,h,port[i],full.get(*seed,h,i));
            x = steady(equations,std::move(initial),low);
        } else {
            Vec op = bias(c,stats), initial;
            for (int i : kept) initial.push_back(op[i]);
            x = gate_start(c,equations,std::move(initial),low,kept);
        }
        Vec y = std::move(response[p]);
        tail.assign(y.size(),0);
        for (int h = 0; h < full.count(); ++h)
            for (int i : kept) {
                int j = port[i];
                Complex v = small.get(x,h,j);
                Complex dv = small.get(low,h,j);
                full.add(y,h,i,v);
                full.add(tail,h,i,dv);
                for (int k : interior) {
                    Complex gain = full.get(response[j],h,k);
                    full.add(y,h,k,gain*v);
                    full.add(tail,h,k,gain*dv);
                }
            }
        // Recheck the recovered solution against the original network.
        // Subtract its predicted port imbalance, including the sources.
        Vec residual = rhs, roundoff(full.size());
        for (int h = 0; h < full.count(); ++h) {
            block.clear();
            linear_matrix(s,full,h,full.start(h),block);
            subtract_matrix(block,y,tail,residual,roundoff);
        }
        for (int i = 0; i < full.size(); ++i) residual[i] += roundoff[i];
        Vec projected = drive;
        roundoff.assign(small.size(),0);
        subtract_matrix(equations.admittance,x,low,projected,roundoff);
        for (int i = 0; i < small.size(); ++i) projected[i] += roundoff[i];
        for (int h = 0; h < full.count(); ++h)
            for (int i = 0; i < full.n; ++i) {
                Complex e = full.get(residual,h,i);
                if (port[i] >= 0) e -= small.get(projected,h,port[i]);
                double limit = 1e-4*c.opt.rtol*(i < c.nodes ? .001 : 1);
                if (!(std::abs(e) <= limit))
                    throw Error("E_HB_PORT", "Inaccurate passive recovery at " +
                                (i < c.size() ? c.names[i] : "line current"));
            }
        stats.method = "hb-ports";
        return y;
    }
};
} // namespace mirch::rf
