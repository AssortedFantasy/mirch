#include "stability.hpp"
#include "enclosure.hpp"
#include "circuit.hpp"
#include "stamp.hpp"
#include "system.hpp"
#include "node_groups.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>

namespace mirch {
namespace {
using enclosure::Band;

// Eliminate independent voltage sources in the *homogeneous* equations.
// The source currents enforce fixed differences. Summing KCL over each
// tree removes them and leaves one potential per ungrounded component.
int index_nodes(NodeGroups& wires, vector<int>& map, int nodes) {
    int n=0;
    for (int i=0;i<nodes;++i) {
        int root=wires.find(i+1);
        map[i]=!root ? -1 : root==i+1 ? n++ : map[root-1];
    }
    return n;
}

// For positive RC networks G+C is positive definite iff the combined
// graph is grounded. In those coordinates G and C are simultaneously
// diagonalizable. Rank(C) counts finite modes, nullity(G) counts DC modes.
Stability passive(const Circuit& c, NodeGroups& wires, int modes) {
    int floating=c.nodes;
    for (int i=1;i<=c.nodes;++i) floating-=wires.find(i)!=i;
    for (const auto& d:c.devices) if (d.kind==Kind::R)
        floating-=wires.join(d.pin[0]+1,d.pin[1]+1);
    if (floating) {
        int free=floating;
        for (const auto& d:c.devices) if (d.kind==Kind::C)
            free-=wires.join(d.pin[0]+1,d.pin[1]+1);
        if (free) return {"singular","passive_rc","floating_component"};
        return {"marginal","passive_rc","zero_mode","unchecked",modes,0};
    }
    return {"stable","passive_rc","","dc_at_t0",modes,0};
}

// Keep automatic work small even on a frequency sweep. Each subset
// names the columns occupied by the first popcount(subset) rows. Store
// its signed minor as a polynomial in s, in increasing degree order.
constexpr int limit=10;
using Polynomial=std::array<Band,limit+1>;
struct EntryPair { Band g, c; };
using Pencil=std::array<std::array<EntryPair,limit>,limit>;
bool zero(Band a) { return a.lo==0 && a.hi==0; }

Polynomial determinant(const Pencil& matrix, int n, int degree) {
    vector<Polynomial> minor(1u<<n);
    minor[0][0]=1;
    for (unsigned mask=0;mask+1<minor.size();++mask) {
        int row=std::popcount(mask);
        for (int j=0;j<n;++j) {
            unsigned bit=1u<<j;
            if (mask&bit) continue;
            auto [g,c]=matrix[row][j];
            if (zero(g) && zero(c)) continue;
            // One inversion per previously occupied column above j.
            bool subtract=std::popcount(mask>>(j+1))&1;
            auto& dst=minor[mask|bit];
            for (int k=0;k<=std::min(row,degree);++k) {
                auto t=minor[mask][k];
                if (zero(t)) continue;
                if (subtract) t={-t.hi,-t.lo};
                if (!zero(g)) dst[k]=dst[k]+g*t;
                if (!zero(c) && k<degree) dst[k+1]=dst[k+1]+c*t;
            }
        }
    }
    return minor.back();
}

int sign(Band a) {
    if (!std::isfinite(a.lo) || !std::isfinite(a.hi) || a.lo>a.hi) return 0;
    return (a.lo>0)-(a.hi<0);
}

// Routh's first-column sign changes count right-half-plane roots. Every
// pivot must have a strict sign. A small pivot is never replaced by epsilon.
int growing(const Polynomial& p,int lo,int hi) {
    Polynomial a{}, b{};
    for (int k=hi;k>=lo;--k)
        ((hi-k)%2 ? b : a)[(hi-k)/2]=p[k];
    int changes=0;
    for (int degree=hi-lo;degree>0;--degree) {
        if (!sign(b[0])) return -1;
        changes+=sign(a[0])!=sign(b[0]);
        Band inv{enclosure::down(1/b[0].hi),enclosure::up(1/b[0].lo)};
        Band ratio=a[0]*inv;
        if (!std::isfinite(ratio.mag())) return -1;
        Polynomial next{};
        for (int j=0;j<degree/2;++j)
            next[j]=a[j+1]-ratio*b[j+1];
        a=b;
        b=next;
    }
    return changes;
}

Stability classify(const Polynomial& p,int degree) {
    Stability s{"unknown","routh","unresolved_degree"};
    while (degree>=0 && zero(p[degree])) --degree;
    if (degree<0) return {"singular","routh","singular_pencil"};
    if (!sign(p[degree])) return s;
    s.finite_modes=degree;
    int lo=0;
    while (zero(p[lo])) ++lo;
    if (sign(p[0])) s.equilibrium="dc_at_t0";
    // In particular a symmetric regenerative pair can have zero trace.
    // Opposite constant and leading signs still prove one growing root.
    if (degree-lo==2 && sign(p[lo])==-sign(p[degree]))
        s.growing_modes=1;
    else if (lo<=1 && degree-lo==2 && zero(p[lo+1]) && sign(p[lo])==sign(p[degree]))
        return {"marginal","routh","imaginary_pair",s.equilibrium,degree,0};
    else
        s.growing_modes=growing(p,lo,degree);
    if (s.growing_modes<0) {
        // A product of real linear and conjugate quadratic factors with
        // all roots in the closed left half plane has one coefficient sign.
        for (int k=lo;k<degree;++k) if (sign(p[k])==-sign(p[degree]))
            return {"unstable","routh","opposite_coefficient",s.equilibrium,degree};
        s.reason="unresolved_pivot";
    } else if (s.growing_modes>0) {
        s.status="unstable";
        s.reason="growing_mode";
    } else if (lo>1) {
        s.reason="repeated_zero";
    } else {
        s.status=lo ? "marginal" : "stable";
        s.reason=lo ? "zero_mode" : "";
    }
    return s;
}

Stability small_block(const Entries& df,const Entries& dq,int n,int rank) {
    Pencil matrix{};
    for (auto [i,j,x]:df) {
        Band g{std::nextafter(x,-infinity),std::nextafter(x,infinity)};
        if (!sign(g)) return {"unknown","routh","arithmetic"};
        matrix[i][j].g=matrix[i][j].g+g;
    }
    for (auto [i,j,x]:dq) matrix[i][j].c=matrix[i][j].c+x;
    // A minor with more than rank(dQ) storage columns vanishes exactly.
    return classify(determinant(matrix,n,rank),rank);
}

struct Block {
    int size=0, rank=0;
    bool dissipative=true;
    Entries df,dq;
};

// A common row and column permutation makes both stamps block triangular.
// Keep every nonzero term, even one that may cancel against another stamp.
// Iterative Kosaraju traversal as in transient.cpp avoids deep recursion.
vector<Block> split(int n,const System& system,vector<int>& id) {
    vector<vector<int>> edge(n),reverse(n);
    for (auto entries:{&system.df,&system.dq}) for (auto [i,j,x]:*entries) {
        edge[i].push_back(j);
        reverse[j].push_back(i);
    }
    vector<int> stack,order,local(n);
    vector<bool> seen(n);
    for (int i=0;i<n;++i) if (!seen[i]) {
        seen[i]=true;
        stack.push_back(i);
        while (!stack.empty()) {
            int j=stack.back();
            if (edge[j].empty()) {
                order.push_back(j);
                stack.pop_back();
            } else {
                int k=edge[j].back();
                edge[j].pop_back();
                if (!seen[k]) { seen[k]=true; stack.push_back(k); }
            }
        }
    }
    vector<Block> blocks;
    for (auto it=order.rbegin();it!=order.rend();++it) if (id[*it]<0) {
        int b=int(blocks.size());
        auto& block=blocks.emplace_back();
        stack.push_back(*it);
        id[*it]=b;
        while (!stack.empty()) {
            int j=stack.back();
            stack.pop_back();
            local[j]=block.size++;
            for (int k:reverse[j]) if (id[k]<0) { id[k]=b; stack.push_back(k); }
        }
    }
    auto collect=[&](const Entries& entries,Entries Block::*field) {
        for (auto [i,j,x]:entries) if (id[i]==id[j])
            (blocks[id[i]].*field).push_back({local[i],local[j],x});
    };
    collect(system.df,&Block::df);
    collect(system.dq,&Block::dq);
    return blocks;
}

// Bound real(x* G x) within each diagonal RC block. Every internal R
// contributes a nonnegative squared drop. Bound a transconductance
// cross term below by -|g| (|xi|^2 + |xj|^2)/2. Each resistive component
// then needs nonnegative weights everywhere and one strictly positive.
void energy(const Circuit& c,const vector<int>& map,const vector<int>& id,vector<Block>& blocks) {
    int n=int(id.size());
    NodeGroups resistors(n+1),capacitors(n+1);
    vector<Band> weight(n);
    auto node=[&](int pin) { return pin<0 ? -1 : map[pin]; };
    auto term=[&](int i,int j,double g) {
        if (i<0 || j<0 || id[i]!=id[j]) return;
        if (i==j) weight[i]=weight[i]+g;
        else {
            Band penalty=std::abs(g)*0.5L;
            weight[i]=weight[i]-penalty;
            weight[j]=weight[j]-penalty;
        }
    };
    for (const auto& d:c.devices) {
        int p=node(d.pin[0]), q=node(d.pin[1]);
        if (d.kind==Kind::E || d.kind==Kind::L) {
            auto& block=blocks[id[map[d.branch]]];
            block.dissipative=false;
            block.rank+=d.kind==Kind::L;
        } else if (p!=q && d.kind==Kind::C) {
            // Non-ground endpoints always share a block by symmetry.
            blocks[id[std::max(p,q)]].rank+=capacitors.join(p+1,q+1);
        } else if (p!=q && d.kind==Kind::R) {
            if (p>=0 && q>=0) resistors.join(p+1,q+1);
            else {
                int i=std::max(p,q);
                weight[i]=weight[i]+std::nextafter(1/d.value,0.);
            }
        } else if (p!=q && d.kind==Kind::G) {
            int u=node(d.pin[2]), v=node(d.pin[3]);
            if (u==v) continue;
            term(p,u,d.value); term(q,v,d.value);
            term(p,v,-d.value); term(q,u,-d.value);
        }
    }
    for (int i=0;i<n;++i) if (weight[i].lo>0) resistors.join(0,i+1);
    for (int i=0;i<n;++i) if (!(weight[i].lo>=0) || resistors.find(i+1)!=0)
        blocks[id[i]].dissipative=false;
}

// For positive diagonal storage and G=D+N with positive diagonal D,
// T = D^-1 |N| bounds the feedback for every Re(s)>=0. If T^k 1 < 1,
// (D+sC)^-1 N is contractive after k steps. For N<=0 the converse
// witness T^k 1 > 1 implies a positive real pole: the Perron root of
// -(D+sC)^-1 N starts above one and tends to zero on the positive axis.
Stability feedback(const Block& b,int& budget) {
    Stability unknown{"unknown","blocks","matrix_limit"};
    if (b.rank!=b.size) return unknown;
    for (auto [i,j,x]:b.dq) if (i!=j || !(x>0)) return unknown;
    vector<Band> diagonal(b.size),x(b.size,1),next(b.size);
    struct Gain { int i,j; Band magnitude; };
    vector<Gain> gates;
    bool positive=true;
    for (auto [i,j,a]:b.df) {
        Band g{std::nextafter(a,-infinity),std::nextafter(a,infinity)};
        if (!sign(g)) return unknown;
        if (i==j) diagonal[i]=diagonal[i]+g;
        else {
            if (a>0) positive=false; // cancellation can defeat a lower bound
            gates.push_back({i,j,a>0 ? g : Band(-g.hi,-g.lo)});
        }
    }
    for (auto& d:diagonal) {
        if (sign(d)!=1) return unknown;
        d={enclosure::down(1/d.hi),enclosure::up(1/d.lo)};
    }
    for (auto& g:gates) g.magnitude=g.magnitude*diagonal[g.i];
    for (int k=0;k<128;++k) {
        budget-=int(gates.size())+b.size;
        if (budget<0) return {"unknown","blocks","work_limit"};
        std::fill(next.begin(),next.end(),Band{});
        for (const auto& g:gates) next[g.i]=next[g.i]+g.magnitude*x[g.j];
        bool contracts=true, expands=positive;
        for (auto y:next) {
            if (!std::isfinite(y.lo) || !std::isfinite(y.hi)) return unknown;
            contracts &= y.hi<1;
            expands &= y.lo>1;
        }
        if (contracts) return {"stable","blocks","","dc_at_t0",b.size,0};
        if (expands) return {"unstable","blocks","positive_feedback","unchecked",b.size};
        x.swap(next);
    }
    unknown.reason="unresolved_feedback";
    return unknown;
}

Stability triangular(const Circuit& c,const vector<int>& map,const System& system,int n) {
    vector<int> id(n,-1);
    auto blocks=split(n,system,id);
    energy(c,map,id,blocks);
    Stability total{"stable","blocks","","dc_at_t0",0,0};
    int marginal=0, budget=1<<20;
    for (const auto& b:blocks) {
        if (b.dissipative) {
            total.finite_modes+=b.rank;
            continue;
        }
        Stability s;
        if (b.size>limit) s=feedback(b,budget);
        else {
            budget-=b.size*(1<<b.size);
            if (budget<0) return {"unknown","blocks","work_limit"};
            s=small_block(b.df,b.dq,b.size,b.rank);
        }
        if (s.status=="singular" || s.status=="unknown") return {s.status,"blocks",s.reason};
        if (s.equilibrium=="unchecked") total.equilibrium="unchecked";
        total.finite_modes+=s.finite_modes;
        if (s.growing_modes<0) total.growing_modes=-1;
        else if (total.growing_modes>=0) total.growing_modes+=s.growing_modes;
        marginal+=s.status=="marginal";
        if (s.status=="unstable" || (s.status=="marginal" && total.status=="stable")) {
            total.status=s.status;
            total.reason=s.reason;
        }
    }
    // Two linked integrators can grow linearly even though each alone
    // is marginal. The determinant cannot identify a Jordan chain.
    if (marginal>1 && total.status=="marginal") return {"unknown","blocks","multiple_marginal"};
    return total;
}

Stability active(const Circuit& c,NodeGroups& wires,int rank) {
    vector<int> map(c.size(),-1);
    int n=index_nodes(wires,map,c.nodes);
    for (const auto& d:c.devices) if (d.kind==Kind::E || d.kind==Kind::L)
        map[d.branch]=n++;
    if (!enclosure::supported() || std::numeric_limits<long double>::max_exponent<16384)
        return {"unknown","none","arithmetic"};
    // All accepted stamps are bias-independent. Keep every algebraic row
    // including feedback via controlled voltage sources.
    System system;
    stamp(c,Vec(c.size()),0,system);
    for (auto entries:{&system.df,&system.dq}) {
        for (auto& e:*entries) { e.row=map[e.row]; e.col=map[e.col]; }
        std::erase_if(*entries,[](const Entry& e) { return e.row<0 || e.col<0 || !e.value; });
    }
    if (n<=limit) return small_block(system.df,system.dq,n,rank);
    return triangular(c,map,system,n);
}

Stability check(const Circuit& c) {
    if (c.has_parallel || !c.cascades.empty()) return {"unknown","none","compact_network"};
    if (c.size()>65536 || c.devices.size()>65536) return {"unknown","none","size_limit"};
    bool rc=true, origin=true;
    int rank=0;
    NodeGroups wires(c.nodes+1);
    for (const auto& d:c.devices) {
        switch (d.kind) {
        case Kind::I: case Kind::V:
            if (d.kind==Kind::V && !wires.join(d.pin[0]+1,d.pin[1]+1))
                return {"singular","none","voltage_loop"};
            origin &= d.source.at(0,d.value)==0;
            break;
        case Kind::L:
            ++rank;
            rc=false;
            [[fallthrough]];
        case Kind::R: case Kind::C:
            if (!(d.value>0 && std::isfinite(d.value)) || d.source.wave!=Wave::DC)
                return {"unknown","none","unsupported_element"};
            break;
        case Kind::E: case Kind::G:
            rc=false;
            break;
        default:
            return {"unknown","none","unsupported_element"};
        }
    }
    NodeGroups capacitors=wires;
    for (const auto& d:c.devices) if (d.kind==Kind::C)
        rank+=capacitors.join(d.pin[0]+1,d.pin[1]+1);
    Stability s=rc ? passive(c,wires,rank) : active(c,wires,rank);
    if (origin && s.status!="singular") s.equilibrium="zero";
    return s;
}
} // namespace

Stability equilibrium_stability(const Circuit& c) {
    try {
        return check(c);
    } catch (const Error&) {
        // A separate stamp can fail on scales an AC specialist accepts.
        return {"unknown","none","stamp_unavailable"};
    }
}
} // namespace mirch
