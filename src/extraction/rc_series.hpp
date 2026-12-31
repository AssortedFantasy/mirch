#pragma once
#include "extraction/rc_mesh.hpp"
#include "extraction/rc_probe.hpp"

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
        void add(Real x) {
            Real sum=r+x;
            tail+=x>r ? (x-sum)+r : (r-sum)+x;
            r=sum;
        }
        Real conductance() const { return 1/(r+tail); }
    };

    // A current meter does not load a series path. Move each
    // observed drop to the retained endpoints and preserve its
    // orientation and its share of any parallel tree conductance.
    // Cache both directions. A million meters on one chain must
    // not cause a million walks of the whole chain.
    template<class Index,class Stamp>
    bool redirect(Probes& probes,Index local,Stamp stamp) const {
        struct Link {
            int to=-1, end=-1;
            Real edge=0, resistance=0;
        };
        vector<std::array<Link,2>> way(index.size());
        stamp([&](int a,int b,Real edge) {
            auto add=[&](int i,int j) {
                int k=local(i);
                if (internal(k)) {
                    auto& links=way[k];
                    links[links[0].to>=0]={j,-1,edge};
                }
            };
            add(a,b); add(b,a);
        });
        vector<Link*> trail;
        auto walk=[&](int a,int b,Real& contact) {
            trail.clear();
            Path path;
            while (internal(local(a))) {
                auto& links=way[local(a)];
                int entering=links[1].to==b;
                if (trail.empty()) contact=links[entering].edge;
                auto& next=links[1-entering];
                if (next.end>=0) {
                    path.r=next.resistance;
                    a=next.end;
                    break;
                }
                trail.push_back(&next);
                b=a;
                a=next.to;
            }
            for (auto it=trail.rbegin(); it!=trail.rend(); ++it) {
                path.add((*it)->edge);
                (*it)->end=a;
                (*it)->resistance=path.r+path.tail;
            }
            return std::pair{a,path.r+path.tail};
        };
        for (auto& [p,_]:probes) if (p.current) for (auto& [a,b,r]:p.terms) {
            Real contact=0;
            auto [i,x]=walk(a,b,contact);
            auto [j,y]=walk(b,a,contact);
            if (!contact) continue;
            r+=(r/contact)*(x+y);
            if (!std::isfinite(r) || !r) return false;
            a=i;
            b=j;
        }
        return true;
    }

    bool fold(vector<Wire>& wires,const vector<double>& resistance) const {
        vector<Wire> kept;
        kept.reserve(wires.size());
        for (int i=0; i<int(wires.size()); ++i) {
            auto [a,b,rail,g]=wires[i];
            if (internal(a)) std::swap(a,b);
            if (internal(a)) continue; // begin only at a retained end
            if (internal(b)) {
                Path path;
                path.add(resistance.empty() ? 1/Real(g) : resistance[i]);
                int j=i;
                while (internal(b)) {
                    j^=route[b]; // opposite edge at a degree-two node
                    const auto& w=wires[j];
                    path.add(resistance.empty() ? 1/Real(w.g) : resistance[j]);
                    b=w.a==b ? w.b : w.a;
                }
                // A path has two ends. Retain the first visit only.
                // A loop returns no net current. A path between two
                // rails is already accounted for in redirected probes.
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
