#pragma once
#include "extraction/rc_mesh.hpp"

namespace mirch::extraction::rc {
// At an unobserved, unloaded node incident on just two resistors,
// both branch currents are identical at all times. Sum that path's
// resistances once. Retain every plate, current landing and probe.
struct Series {
    vector<int> degree, route, index;

    explicit Series(int n,bool mesh) : degree(n),route(mesh ? n : 0),index(n,-1) {}

    void pin(int i) { if (i>=0) degree[i]=3; }
    void incident(int i,int edge=0) {
        if (i<0) return;
        ++degree[i];
        if (!route.empty()) route[i]^=edge;
    }
    bool internal(int i) const { return i>=0 && degree[i]==2; }
    int map(int i) const { return i<0 ? -1 : index[i]; }
    bool number() {
        int count=0;
        for (int i=0; i<int(index.size()); ++i)
            if (!internal(i)) index[i]=count++;
        return count<int(index.size());
    }

    struct Path {
        Real r=0, tail=0;
        void add(Real g) {
            Real x=1/g, sum=r+x;
            tail+=x>r ? (x-sum)+r : (r-sum)+x;
            r=sum;
        }
        Real conductance() const { return 1/(r+tail); }
    };

    bool fold(vector<Wire>& wires) const {
        vector<Wire> kept;
        kept.reserve(wires.size());
        for (int i=0; i<int(wires.size()); ++i) {
            auto [a,b,rail,g]=wires[i];
            if (internal(a)) std::swap(a,b);
            if (internal(a)) continue; // begin only at a retained end
            if (internal(b)) {
                Path path;
                path.add(g);
                int j=i;
                while (internal(b)) {
                    j^=route[b]; // opposite edge at a degree-two node
                    const auto& w=wires[j];
                    path.add(w.g);
                    b=w.a==b ? w.b : w.a;
                }
                // A path has two ends. Retain the first visit only.
                // A loop returns no net current. A path between two
                // rails affects only the unobserved supply currents.
                if (j<i || a==b) continue;
                if (b<0) rail=wires[j].rail;
                if (a<0) std::swap(a,b);
                g=double(path.conductance());
                if (!(g>0) || !std::isfinite(g)) return false;
            }
            kept.push_back({map(a),map(b),rail,g});
        }
        wires.swap(kept);
        return true;
    }
};
} // namespace mirch::extraction::rc
