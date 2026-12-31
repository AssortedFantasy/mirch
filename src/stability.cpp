#include "stability.hpp"
#include "enclosure.hpp"
#include "circuit.hpp"
#include "stamp.hpp"
#include "system.hpp"
#include "node_groups.hpp"
#include "ac_ports.hpp"
#include "dc.hpp"
#include "storage.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <climits>
#include <cmath>
#include <cstdint>
#include <tuple>
#include <unordered_map>

namespace mirch {
namespace {
using enclosure::Band;

// The dense proof rounds outwards after every operation. The sparse
// proof bounds all partial products before interpreting their signs.
// Never assume that long double can hold an arbitrary binary64 product.
bool supported() {
#ifdef __FAST_MATH__
    return false;
#else
    return enclosure::outward_supported() && enclosure::gradual<long double>();
#endif
}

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
template<class P>
int growing(const P& p,int lo,int hi) {
    P a{}, b{};
    for (int k=hi;k>=lo;--k)
        ((hi-k)%2 ? b : a)[(hi-k)/2]=p[k];
    int changes=0;
    for (int degree=hi-lo;degree>0;--degree) {
        if (!sign(b[0])) return -1;
        changes+=sign(a[0])!=sign(b[0]);
        Band inv{enclosure::down(1/b[0].hi),enclosure::up(1/b[0].lo)};
        Band ratio=a[0]*inv;
        if (!std::isfinite(ratio.mag())) return -1;
        P next{};
        for (int j=0;j<degree/2;++j)
            next[j]=a[j+1]-ratio*b[j+1];
        a=b;
        b=next;
    }
    return changes;
}

template<class P>
Stability classify(const P& p,int degree) {
    for (int i=0;i<=degree;++i)
        if (!std::isfinite(p[i].lo) || !std::isfinite(p[i].hi) || p[i].lo>p[i].hi)
            return {"unknown","routh","arithmetic"};
    Stability s{"unknown","routh","unresolved_degree"};
    while (degree>=0 && zero(p[degree])) --degree;
    if (degree<0) return {"singular","routh","singular_pencil"};
    if (!sign(p[degree])) {
        // Even when storage cancellation hides the leading degree,
        // strict opposite signs at any two powers still prove growth.
        int prior=0;
        for (int k=0;k<degree;++k) if (int next=sign(p[k])) {
            if (prior && prior!=next)
                return {"unstable","routh","opposite_coefficient",sign(p[0]) ? "dc_at_t0" : "unchecked"};
            prior=next;
        }
        return s;
    }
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
            Band penalty=Band(std::abs(g))*Band(0.5L);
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

// Each equal and opposite pair in a column of dQ multiplies a row
// difference. Unpaired terms are differences to ground. The incidence
// rank bounds rank(dQ) even for nonsymmetric or bias-dependent storage.
// Never drop a small eigenvalue by comparing it with the largest one.
int storage_bound(Entries& dq, int n) {
    std::sort(dq.begin(),dq.end(),[](Entry a,Entry b) {
        if (a.col!=b.col) return a.col<b.col;
        if (std::abs(a.value)!=std::abs(b.value)) return std::abs(a.value)<std::abs(b.value);
        return a.value<b.value;
    });
    NodeGroups groups(n+1);
    int rank=0;
    for (size_t i=0;i<dq.size();) {
        size_t j=i+1;
        while (j<dq.size() && dq[j].col==dq[i].col && std::abs(dq[j].value)==std::abs(dq[i].value)) ++j;
        size_t end=j;
        while (i<end) {
            int other=dq[i].value==-dq[end-1].value ? dq[--end].row+1 : 0;
            rank+=groups.join(dq[i++].row+1,other);
        }
        i=j;
    }
    return rank;
}

// Sum the absolute monomials alongside each determinant coefficient.
// Only the final enclosures need directed rounding. Range checks and
// the error budget for both computations are in linearized_block.
struct Coefficient {
    long double value=0, bound=0;
    void add(Coefficient a,Coefficient b) {
        value+=a.value*b.value;
        bound+=a.bound*b.bound;
    }
};
struct StampPair { Coefficient g,c; };
bool zero(Coefficient a) { return !a.bound; }

void add_minor(Coefficient& out,Coefficient scale,Coefficient term,bool subtract) {
    if (subtract) term.value=-term.value;
    out.add(scale,term);
}
void add_minor(Band& out,Band scale,Band term,bool subtract) {
    if (subtract) term={-term.hi,-term.lo};
    out=out+scale*term;
}
Band enclose(Coefficient c,long double error) {
    return c.bound ? Band(c.value).widen(enclosure::up(c.bound*error)) : Band{};
}
Band enclose(Band b,long double) { return b; }

// A small number of capacitors can hide behind many algebraic equations.
// Extend the minor recurrence to sparse blocks. Process rows introducing
// few new columns. Whenever we pass a column's last possible row, reject
// every partial permutation that has not used it. This also handles ideal
// branch constraints without inverting the (usually singular) dQ matrix.
constexpr int sparse_limit=64;
using Mask=std::uint64_t;
template<int Max,class Pair>
Stability sparse_determinant(const vector<Pair>& matrix, vector<Mask>& rows,
                             int rank, int& budget, long double error) {
    int n=int(rows.size());
    vector<int> remaining(n);
    for (auto row:rows) for (;row;row&=row-1) ++remaining[std::countr_zero(row)];
    Mask seen=0;
    using Minor=std::array<decltype(Pair::g),Max+1>;
    std::unordered_map<Mask,Minor> current,next;
    current[0][0]={1,1};
    int degree=0;
    for (int k=0;k<n;++k) {
        Mask last=0;
        for (int j=0;j<n;++j) if (remaining[j]==1) last|=Mask(1)<<j;
        auto score=[&](Mask row) {
            int added=std::popcount(row&~seen);
            return std::tuple{added-std::popcount(row&last),added,std::popcount(row)};
        };
        int i=-1;
        for (int r=0;r<n;++r) if (rows[r] && (i<0 || score(rows[r])<score(rows[i]))) i=r;
        if (i<0) return {"singular","routh","singular_pencil"};
        Mask row=rows[i], required=row&last;
        rows[i]=0;
        seen|=row;
        bool storage=false;
        for (Mask m=row;m;m&=m-1) {
            int j=std::countr_zero(m);
            --remaining[j];
            storage|=!zero(matrix[i*n+j].c);
        }
        next.clear();
        for (const auto& [mask,poly]:current) {
            Mask must=required&~mask;
            if (must && !std::has_single_bit(must)) continue;
            for (Mask m=must ? must : row&~mask;m;m&=m-1) {
                if ((budget-=degree+1)<0 || next.size()>4096)
                    return {"unknown","routh","work_limit"};
                int j=std::countr_zero(m);
                Mask bit=Mask(1)<<j;
                auto [g,c]=matrix[i*n+j];
                auto& dst=next[mask|bit];
                bool subtract=std::popcount(mask&~(bit-1))&1;
                for (int d=0;d<=degree;++d) {
                    if (!zero(g)) add_minor(dst[d],g,poly[d],subtract);
                    if (!zero(c) && d<rank) add_minor(dst[d+1],c,poly[d],subtract);
                }
            }
        }
        if (next.empty()) return {"singular","routh","singular_pencil"};
        current.swap(next);
        if (storage && degree<rank) ++degree;
    }
    std::array<Band,Max+1> p{};
    for (int d=0;d<=degree;++d) p[d]=enclose(current.begin()->second[d],error);
    return classify(p,degree);
}

// On binary64 the common least-bit grid of even ordinary 64-row
// products can exceed the exponent range. Change time units by a
// power of two, normalize each equation and propagate intervals at
// every operation instead. Outward rounding encloses gradual underflow.
Stability scaled_block(const Block& b,vector<Mask>& rows,int rank,int& budget) {
    const int n=b.size;
    vector<int> g(n,INT_MIN), c(n,INT_MIN), shifts;
    vector<unsigned> count(n);
    for (auto [i,j,x]:b.df) { g[i]=std::max(g[i],std::ilogb(x)); ++count[i]; }
    for (auto [i,j,x]:b.dq) { c[i]=std::max(c[i],std::ilogb(x)); ++count[i]; }
    for (int i=0;i<n;++i)
        if (g[i]!=INT_MIN && c[i]!=INT_MIN) shifts.push_back(g[i]-c[i]);
    std::sort(shifts.begin(),shifts.end());
    int time=shifts.empty() ? 0 : shifts[shifts.size()/2];
    vector<EntryPair> matrix(n*n);
    for (auto entries:{&b.df,&b.dq}) for (auto [i,j,x]:*entries) {
        bool storage=entries==&b.dq;
        int peak=c[i]==INT_MIN ? g[i] : std::max(g[i],c[i]+time);
        // Leave room for the absolute sum of every term in the row.
        // Products of those sums bound all partial minors.
        int scale=peak+1+int(std::bit_width(count[i]));
        auto a=std::ldexp(static_cast<long double>(x),(storage ? time : 0)-scale);
        if (!std::isnormal(a)) return {"unknown","routh","arithmetic"};
        auto& part=storage ? matrix[i*n+j].c : matrix[i*n+j].g;
        part=part+Band(a).widen(enclosure::up(std::abs(a)*std::numeric_limits<double>::epsilon()));
    }
    if (rank<=limit) return sparse_determinant<limit>(matrix,rows,rank,budget,0);
    return sparse_determinant<sparse_limit>(matrix,rows,rank,budget,0);
}

Stability linearized_block(Block& b,int& budget) {
    int n=b.size;
    if (n>sparse_limit) return {"unknown","routh","matrix_limit"};
    if ((budget-=n*n)<0) return {"unknown","routh","work_limit"};
    vector<StampPair> matrix(n*n);
    vector<Mask> rows(n);
    using Range=std::numeric_limits<long double>;
    vector<int> low(n,Range::max_exponent), high(n,Range::min_exponent), shift(n);
    size_t terms=b.df.size()+b.dq.size();
    if (terms>(1u<<20)) return {"unknown","routh","work_limit"};
    for (auto entries:{&b.df,&b.dq}) for (auto [i,j,x]:*entries) {
        if (!std::isnormal(x)) return {"unknown","routh","arithmetic"};
        int exponent=std::ilogb(x);
        low[i]=std::min(low[i],exponent-52);
        high[i]=std::max(high[i],exponent+1);
        rows[i]|=Mask(1)<<j;
    }
    // The least bit in each row is at worst 52 places below its
    // smallest binary exponent. Center this grid and the largest
    // excursion in the available exponent range before aggregating
    // duplicate entries. One positive power-of-two scale per equation
    // multiplies every coefficient by the same factor, preserving roots.
    // Bounding every subset also protects partial minors and sums.
    int lo=0,hi=1;
    for (int i=0;i<n;++i) {
        if (!rows[i]) return {"singular","routh","singular_pencil"};
        high[i]+=int(std::bit_width(terms));
        shift[i]=-(low[i]+high[i])/2;
        lo+=std::min(0,low[i]+shift[i]);
        hi+=std::max(0,high[i]+shift[i]);
    }
    int rank=storage_bound(b.dq,n);
    if (lo < Range::min_exponent-1 || hi >= Range::max_exponent)
        return scaled_block(b,rows,rank,budget);
    for (auto entries:{&b.df,&b.dq}) for (auto [i,j,x]:*entries) {
        auto& element=matrix[i*n+j];
        auto& part=entries==&b.df ? element.g : element.c;
        auto scaled=std::ldexp(static_cast<long double>(x),shift[i]);
        part.value+=scaled;
        part.bound+=std::abs(scaled);
    }

    // Each monomial meets at most 'terms' additions gathering duplicates,
    // then one multiply and at most 2n adds per row. For total relative
    // perturbation a < 1e-8, product errors are below 2a. Allow another
    // factor of two for rounding the absolute sum and the error bound.
    long double error=4*(n*std::numeric_limits<double>::epsilon()+
        (terms+n*(2*n+1))*std::numeric_limits<long double>::epsilon());
    if (rank<=limit) return sparse_determinant<limit>(matrix,rows,rank,budget,error);
    return sparse_determinant<sparse_limit>(matrix,rows,rank,budget,error);
}

Stability triangular(const Circuit& c,const vector<int>& map,const System& system,int n,bool general=false) {
    vector<int> id(n,-1);
    auto blocks=split(n,system,id);
    if (!general) energy(c,map,id,blocks);
    Stability total{"stable","blocks","","dc_at_t0",0,0};
    int marginal=0, budget=1<<20;
    for (auto& b:blocks) {
        if (!general && b.dissipative) {
            if (total.finite_modes>=0) total.finite_modes+=b.rank;
            continue;
        }
        Stability s;
        if (general) s=linearized_block(b,budget);
        else if (b.size>limit) {
            s=feedback(b,budget);
            // Algebraic constraints (notably ideal voltage gains) defeat
            // diagonal feedback bounds. Keep them in the sparse pencil.
            if (s.reason=="matrix_limit" && b.size<=sparse_limit)
                s=linearized_block(b,budget);
        }
        else {
            budget-=b.size*(1<<b.size);
            if (budget<0) return {"unknown","blocks","work_limit"};
            s=small_block(b.df,b.dq,b.size,b.rank);
        }
        if (s.status=="singular" || s.status=="unknown") return {s.status,"blocks",s.reason};
        if (s.equilibrium=="unchecked") total.equilibrium="unchecked";
        if (s.finite_modes<0) total.finite_modes=-1;
        else if (total.finite_modes>=0) total.finite_modes+=s.finite_modes;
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
    if (!supported())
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

// Use the same solved bias and derivatives as the AC or noise analysis.
// A source current controlling another equation must remain an unknown.
Stability linearized(const Circuit& c, const System* derivatives) {
    if (!supported())
        return {"unknown","none","arithmetic"};
    System local;
    if (!derivatives) {
        Stats stats;
        DCNodes wide;
        Vec x=op_refined(c,stats,wide);
        if (wide.v.empty()) stamp(c,x,0,local);
        else {
            Vec currents;
            stamp_refined(c,x,wide,local,currents);
        }
        retain_ac_reciprocals(c,local);
        derivatives=&local;
    }
    NodeGroups wires(c.nodes+1);
    vector<int> map(c.size(),-1), incidences(c.size());
    for (auto entries:{&derivatives->df,&derivatives->dq}) {
        for (auto [i,j,x]:*entries) {
            if (i<0 || j<0 || i>=c.size() || j>=c.size()) return {"unknown","none","stamp_unavailable"};
            if (x) ++incidences[j];
        }
    }
    for (const auto& d:c.devices) if (d.kind==Kind::V &&
            incidences[d.branch]==(d.pin[0]>=0)+(d.pin[1]>=0)) {
        wires.join(d.pin[0]+1,d.pin[1]+1);
        map[d.branch]=-2;
    }
    int n=index_nodes(wires,map,c.nodes);
    for (int k=c.nodes;k<c.size();++k) map[k]=map[k]==-2 ? -1 : n++;
    System system;
    auto collect=[&](const Entries& values,Entries& out) {
        for (auto [i,j,x]:values) if (map[i]>=0 && map[j]>=0 && x)
            out.push_back({map[i],map[j],x});
    };
    collect(derivatives->df,system.df);
    collect(derivatives->dq,system.dq);
    auto s=triangular(c,map,system,n,true);
    s.method="linearized_routh";
    s.equilibrium="linearized_dc";
    return s;
}

Stability check(const Circuit& c,const System* derivatives) {
    if (c.has_parallel || !c.cascades.empty()) return {"unknown","none","compact_network"};
    if (c.size()>65536 || c.devices.size()>65536) return {"unknown","none","size_limit"};
    bool rc=true, origin=true, general=false;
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
            if (d.kind==Kind::T || moving_storage(d)) return {"unknown","none","unsupported_element"};
            general=true;
        }
    }
    if (general) return linearized(c,derivatives);
    NodeGroups capacitors=wires;
    for (const auto& d:c.devices) if (d.kind==Kind::C)
        rank+=capacitors.join(d.pin[0]+1,d.pin[1]+1);
    Stability s=rc ? passive(c,wires,rank) : active(c,wires,rank);
    if (origin && s.status!="singular") s.equilibrium="zero";
    return s;
}
} // namespace

Stability equilibrium_stability(const Circuit& c,const System* derivatives) {
    try {
        return check(c,derivatives);
    } catch (const Error&) {
        // A separate stamp can fail on scales an AC specialist accepts.
        return {"unknown","none","stamp_unavailable"};
    }
}
} // namespace mirch
