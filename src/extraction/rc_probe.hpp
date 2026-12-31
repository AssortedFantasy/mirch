#pragma once
#include "circuit.hpp"
#include "extraction/spectrum.hpp"

namespace mirch::extraction::rc {

// A linear terminal observation is a sum of signed drops. The same
// row determines the graph that must be retained, the forward readout,
// the reciprocal stimulus and the gain on the full-equation residual.
struct Probe {
    struct Drop { int a,b; Real resistance; };
    vector<Drop> terms;
    bool current=false;
    int terminal=-1; // a representative free terminal after joining

    template<class F> void pins(F visit) const {
        for (auto [a,b,_]:terms) { visit(a); visit(b); }
    }

    struct Potential { Real high,low=0; };

    template<class F> Real read(F at) const {
        Real sum=0,tail=0;
        for (auto [a,b,r]:terms) {
            auto [u,h]=at(a);
            auto [v,k]=at(b);
            Real d=u-v;
            if (!current) return d+(h-k);
            // Form the quotient from the card, without rounding a
            // reciprocal first. Two pad currents can cancel to many
            // more digits than are available in either arm alone.
            Real delta=std::abs(u)>=std::abs(v) ? (u-d)-v : (-v-d)+u;
            Real x=d/r, next=sum+x;
            tail+=std::abs(x)>=std::abs(sum) ? (sum-next)+x : (x-next)+sum;
            Real rem=terms.size()>1 ? std::fma(-x,r,d) : 0;
            tail+=(rem+delta+(h-k))/r;
            sum=next;
        }
        return sum+tail;
    }
};
using Probes=vector<std::pair<Probe,vector<size_t>>>;

// Group requests before visiting driver fanout. Repeating an edge
// or an integral should never repeat the construction of a terminal.
inline bool probes(const Circuit& c,Probes& out,const auto& tree,const vector<int>& order) {
    auto node=[&](int i){return i<0 ? c.nodes:i;};
    std::map<std::array<int,4>,vector<size_t>> requests;
    std::map<int,size_t> rails;
    for (size_t i=0; i<c.queries.size(); ++i) {
        auto& q=c.queries[i];
        if (q.power || q.thermal ||
            (q.metric!=mirch::Metric::Value && q.metric!=mirch::Metric::Rise && q.metric!=mirch::Metric::Fall &&
             q.metric!=mirch::Metric::Integral && q.metric!=mirch::Metric::Min && q.metric!=mirch::Metric::Max &&
             q.metric!=mirch::Metric::Settled)) return false;
        if (!q.current) {
            if (q.index>=c.nodes || q.negative>=c.nodes) return false;
            requests[{0,node(q.index),node(q.negative),1}].push_back(i);
        } else if (q.device_current>=0) {
            if (c.devices[q.device_current].kind!=Kind::R) return false;
            requests[{1,q.device_current,0,q.current_copies}].push_back(i);
        } else {
            if (q.index<c.nodes || q.negative!=-1 || q.current_copies!=1) return false;
            requests[{2,q.index,0,1}].push_back(i);
        }
    }
    for (auto& [key,indices]:requests) {
        auto [kind,a,b,copies]=key;
        auto& probe=out.emplace_back(Probe{},std::move(indices)).first;
        probe.current=kind!=0;
        if (!kind) probe.terms.push_back({a,b,1});
        else if (kind==1) {
            const auto& d=c.devices[a];
            probe.terms.push_back({node(d.pin[0]),node(d.pin[1]),Real(d.value)*copies});
        } else rails.emplace(a,out.size()-1);
    }
    if (rails.empty()) return true;
    // Cutting a measured supply edge leaves a subtree of prescribed
    // nodes. Sum KCL over the cut. Links inside it cancel, including
    // capacitors between two pads. Number only measured cuts, with
    // parents first, so each walk costs one visit per emitted term.
    struct Cut { size_t probe; int sign, parent; };
    vector<Cut> cuts(1);
    vector<int> cut(c.nodes+1);
    for (int i:order) if (auto d=tree[i].drive) {
        int root=tree[i].upstream;
        int parent=root<0 ? 0 : cut[root];
        auto it=rails.find(d->branch);
        if (it==rails.end()) cut[i]=parent;
        else {
            cut[i]=int(cuts.size());
            cuts.push_back({it->second,d->pin[0]==i ? 1 : -1,parent});
        }
    }
    if (cuts.size()!=rails.size()+1) return false;
    size_t terms=0;
    for (const auto& d:c.devices) if (d.kind!=Kind::V) {
        int pins[]={node(d.pin[0]),node(d.pin[1])};
        int at[]={cut[pins[0]],cut[pins[1]]};
        while (at[0]!=at[1]) {
            // An injection or displacement current through this cut
            // needs a more general readout than resistor drops.
            if (d.kind!=Kind::R || ++terms>3000000) return false;
            int j=at[0]<at[1];
            auto [k,sign,parent]=cuts[at[j]];
            out[k].first.terms.push_back({pins[1-j],pins[j],sign*d.value});
            at[j]=parent;
        }
    }
    return true;
}

} // namespace mirch::extraction::rc
