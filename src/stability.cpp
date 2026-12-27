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

Stability active(const Circuit& c,NodeGroups& wires,int rank) {
    vector<int> map(c.size(),-1);
    int n=index_nodes(wires,map,c.nodes);
    for (const auto& d:c.devices) if (d.kind==Kind::E || d.kind==Kind::L)
        map[d.branch]=n++;
    if (n>limit) return {"unknown","none","matrix_limit"};
    if (!enclosure::supported() || std::numeric_limits<long double>::max_exponent<16384)
        return {"unknown","none","arithmetic"};
    // All accepted stamps are bias-independent. Keep every algebraic row
    // including feedback via controlled voltage sources. Enclose df with
    // one binary64 step to also cover exact 1/R on the parsed resistance.
    System system;
    stamp(c,Vec(c.size()),0,system);
    Pencil matrix{};
    for (auto [row,col,x]:system.df) {
        int i=map[row], j=map[col];
        if (i<0 || j<0 || !x) continue;
        Band g{std::nextafter(x,-infinity),std::nextafter(x,infinity)};
        if (!sign(g)) return {"unknown","routh","arithmetic"};
        matrix[i][j].g=matrix[i][j].g+g;
    }
    for (auto [row,col,x]:system.dq) {
        int i=map[row], j=map[col];
        if (i>=0 && j>=0) matrix[i][j].c=matrix[i][j].c+x;
    }
    // A minor with more than rank(dQ) storage columns vanishes exactly.
    return classify(determinant(matrix,n,rank),rank);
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
