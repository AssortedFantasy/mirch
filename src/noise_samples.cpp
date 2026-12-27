#include "noise.hpp"

#include <cmath>
#include <numbers>
#include <numeric>

namespace mirch {
namespace {
using Real = long double;
using Row = vector<Real>;

struct Groups {
    vector<int> parent;
    explicit Groups(int n) : parent(n) { std::iota(parent.begin(),parent.end(),0); }
    int find(int i) {
        while (i!=parent[i]) i=parent[i]=parent[parent[i]];
        return i;
    }
    bool join(int i,int j) {
        i=find(i); j=find(j);
        parent[std::max(i,j)]=std::min(i,j);
        return i!=j;
    }
};

struct Edge {
    int p, n;
    Real y;
    void apply(const Row& x,Row& b,Real scale=1) const {
        Real i=scale*y*(x[p]-x[n]);
        b[p]+=i;
        b[n]-=i;
    }
};
using Edges = vector<Edge>;

Real energy(const Edges& edges,const Row& x) {
    Real total=0;
    for (const auto& [p,n,y]:edges) {
        Real v=x[p]-x[n];
        total+=y*v*v;
    }
    return total;
}

[[noreturn]] void unresolved() {
    throw Error("E_NOISE_RESOLUTION","Cannot resolve the thermal sample difference. "
                "Check extreme RC ratios and return paths to ground.");
}

// Solve one graph Laplacian with a single reference per component. Use
// node zero for ground. Extra anchors in a singular capacitance graph
// choose an arbitrary common voltage which all observations must reject.
struct Laplacian {
    vector<bool> fixed;
    Edges tree;
    const Edges& edges;
    Entries stamps;
    Linear factor;
    bool ready=false;

    Laplacian(int size,const Edges& input,bool require_ground) : fixed(size),edges(input) {
        Groups group(size);
        vector<vector<std::pair<int,Real>>> neighbors(size);
        for (auto [p,n,y]:edges) {
            neighbors[p].emplace_back(n,y);
            neighbors[n].emplace_back(p,y);
            group.join(p,n);
        }
        vector<int> queue;
        for (int i=0;i<size;++i) {
            if (group.find(i)!=i) continue;
            if (require_ground && i!=0)
                throw Error("E_NOISE_BIAS","Each resistor component needs a DC path to ground.");
            fixed[i]=true;
            queue.push_back(i);
            if (i) stamps.push_back({i-1,i-1,1});
        }
        auto seen=fixed;
        for (size_t i=0;i<queue.size();++i)
            for (auto [j,y]:neighbors[queue[i]]) if (!seen[j]) {
                tree.push_back({j,queue[i],y});
                queue.push_back(j);
                seen[j]=true;
            }
        for (auto [p,n,y]:edges) {
            double v=static_cast<double>(y);
            if (!(v>0 && std::isfinite(v))) unresolved();
            if (!fixed[p]) stamps.push_back({p-1,p-1,v});
            if (!fixed[n]) stamps.push_back({n-1,n-1,v});
            if (!fixed[p] && !fixed[n]) {
                stamps.push_back({p-1,n-1,-v});
                stamps.push_back({n-1,p-1,-v});
            }
        }
    }

    // For any residual r, routing its currents to the references along
    // a spanning tree bounds r' A^-1 r by the energy of that flow. Use
    // physical drops here, before assembling duplicate matrix entries.
    Row solve(const Row& rhs,Real& error,Stats& stats) {
        Row x(rhs.size()),r=rhs;
        Vec correction(x.size()-1);
        for (int pass=0;pass<3;++pass) {
            for (size_t i=1;i<x.size();++i) correction[i-1]=fixed[i] ? 0 : r[i];
            if (ready) factor.resolve(correction,stats);
            else factor.solve(stamps,correction,stats);
            ready=true;
            for (size_t i=1;i<x.size();++i) x[i]+=correction[i-1];
            r=rhs;
            for (const auto& e:edges) e.apply(x,r,-1);
            Real bound=0;
            auto flow=r;
            for (auto j=tree.rbegin();j!=tree.rend();++j) {
                bound+=flow[j->p]*flow[j->p]/j->y;
                flow[j->n]+=flow[j->p];
            }
            if (!std::isfinite(bound)) unresolved();
            if (pass==2 || bound<=1e-26L*energy(edges,x)) {
                error=std::sqrt(bound);
                return x;
            }
        }
        unresolved();
    }
};

struct Network {
    int size=1;
    Edges g,c;
    vector<int> node;

    explicit Network(const Circuit& network) : node(network.nodes+1) {
        if (network.opt.analysis!=Analysis::AC || network.has_parallel || !network.cascades.empty())
            throw Error("E_NOISE_UNSUPPORTED","Sample differences need an explicit passive RC AC deck.");
        Groups wires(network.nodes+1);
        for (const auto& d:network.devices) {
            if (d.kind==Kind::V) {
                if (!wires.join(d.pin[0]+1,d.pin[1]+1))
                    throw Error("E_NOISE_BIAS","Voltage-source loop at "+d.name);
            } else if (d.kind!=Kind::I && d.kind!=Kind::C && d.kind!=Kind::R)
                throw Error("E_NOISE_UNSUPPORTED",d.name+" lies outside equilibrium RC noise.");
        }
        // Independent sources have no fluctuations. Ideal voltage sources
        // constrain the voltage differences, even on floating supplies.
        for (int i=1;i<=network.nodes;++i) {
            int root=wires.find(i);
            node[i]=root==i ? size++ : node[root];
        }
        Groups grounded(size);
        for (const auto& d:network.devices) {
            if (d.kind==Kind::V || d.kind==Kind::I) continue;
            int p=node[d.pin[0]+1], n=node[d.pin[1]+1];
            if (!(d.value>0 && std::isfinite(d.value))) unresolved();
            if (p==n) continue;
            if (d.kind==Kind::C) c.push_back({p,n,d.value});
            else {
                g.push_back({p,n,1.L/d.value});
                grounded.join(p,n);
            }
        }
        for (int i=1;i<size;++i) if (grounded.find(i)!=0)
            throw Error("E_NOISE_BIAS","Every free node needs a resistive path to ground.");
    }

    Row tap(const Query& q) const {
        auto valid=[&](int i) {return i>=-1 && i<int(node.size())-1;};
        if (q.current || !valid(q.index) || !valid(q.negative))
            throw Error("E_NOISE_PROBE","Sample differences need voltage probes.");
        Row v(size);
        v[node[q.index+1]]+=1;
        v[node[q.negative+1]]-=1;
        return v;
    }

    Edges shifted(Real alpha) const {
        Edges k=c;
        for (auto [p,n,v]:g) k.push_back({p,n,alpha*v});
        return k;
    }
};

// For x = lag / time_constant use s = (8-x)/(8+x) in [-1,1].
// Square roots let us evaluate sums of nonnegative energies. Removing
// x/(8+x) analytically from 1-exp(-x) avoids cancellation at small lags.
struct Coefficients {
    static constexpr int count=40;
    std::array<Real,count> minus{},plus{};
    Coefficients() {
        for (int j=0;j<count;++j) {
            Real theta=std::numbers::pi_v<Real>*(j+.5L)/count;
            Real t=std::tan(theta/2), x=8*t*t;
            Real h=std::sqrt((1+std::exp(-x))/2);
            Real g=std::sqrt(-std::expm1(-x)*(8+x)/(2*x));
            for (int k=0;k<count;++k) {
                Real a=(k ? 2.L:1.L)*std::cos(k*theta)/count;
                minus[k]+=a*h;
                plus[k]+=a*g;
            }
        }
    }
};

struct Delay {
    const Network& net;
    Real alpha;
    Edges k;
    Laplacian system;
    Stats& stats;

    Delay(const Network& net,double lag,Stats& stats) :
        net(net),alpha(Real(lag)/8),k(net.shifted(alpha)),system(net.size,k,true),stats(stats) {}

    // Clenshaw evaluation with S = 2 (C+alpha G)^-1 C - I. S contracts
    // in the C seminorm, including when C has a null space. An additive
    // recurrence error at step j reaches the result through T_j(S),
    // whose norm is at most one on the entire spectrum.
    Row filter(const Row& x,bool sum,Real& error) {
        static const Coefficients coeffs;
        const auto& a=sum ? coeffs.plus : coeffs.minus;
        Row next(net.size),prev(net.size),rhs(net.size);
        for (int j=Coefficients::count-1;j>=0;--j) {
            if (j==Coefficients::count-1) {
                for (int i=0;i<net.size;++i) next[i]=a[j]*x[i];
                continue;
            }
            std::fill(rhs.begin(),rhs.end(),0);
            for (const auto& e:net.c) e.apply(next,rhs);
            Real err;
            auto y=system.solve(rhs,err,stats);
            Real scale=j ? 2 : 1;
            error+=2*scale*err;
            for (int i=0;i<net.size;++i)
                prev[i]=a[j]*x[i]+scale*(2*y[i]-next[i])-prev[i];
            next.swap(prev);
        }
        return next;
    }

    // u' (C - C K^-1 C) u is the minimum of
    // ||u-y||_C^2 + alpha ||y||_G^2. Solve for the smaller increment
    // when lag is very short. Direct subtraction could lose the result.
    Real innovation(const Row& u,Real& err) {
        bool short_lag=alpha*energy(net.g,u)<energy(net.c,u);
        Row rhs(net.size);
        if (short_lag) for (const auto& e:net.g) e.apply(u,rhs,alpha);
        else for (const auto& e:net.c) e.apply(u,rhs);
        auto y=system.solve(rhs,err,stats);
        Row d=u;
        for (int i=0;i<net.size;++i) d[i]-=y[i];
        if (short_lag) d.swap(y);
        return energy(net.c,d)+alpha*energy(net.g,y);
    }
};

// A common voltage on an entire capacitive island is unconstrained at
// infinite frequency. A sample has finite variance precisely when its
// probe rejects each such offset (including bare resistive nodes).
bool filtered(const Laplacian& cap,Row b) {
    for (auto j=cap.tree.rbegin();j!=cap.tree.rend();++j)
        b[j->n]+=b[j->p];
    for (size_t i=0;i<b.size();++i)
        if (cap.fixed[i] && b[i]!=0) return false;
    return true;
}

// Bound the largest projected decay rate. In each C tree, Cauchy-Schwarz
// gives v_i^2 <= path[i] * ||v||_C,path^2 relative to the anchor. Sum
// 2 G_ij (v_i^2 + v_j^2) over branches and collect by tree edge. Floating
// common voltages can only lower G energy when allowed to equilibrate.
Real rate_bound(const Network& net,const Laplacian& cap) {
    Row path(net.size),weight(net.size);
    for (auto [i,j,c]:cap.tree) path[i]=path[j]+1/c;
    for (auto [i,j,g]:net.g) {
        weight[i]+=2*g*path[i];
        weight[j]+=2*g*path[j];
    }
    Real bound=0;
    for (auto j=cap.tree.rbegin();j!=cap.tree.rend();++j) {
        bound=std::max(bound,weight[j->p]);
        weight[j->n]+=weight[j->p];
    }
    return bound;
}
} // namespace

vector<std::optional<double>> noise_differences(const Circuit& c,double kelvin,
                                                const vector<NoiseDifference>& pairs,Stats& stats) {
    if (!(kelvin>0 && std::isfinite(kelvin)))
        throw Error("E_NOISE","Resistor temperature must be finite and positive in kelvin.");
    Network net(c);
    Laplacian cap(net.size,net.c,false);
    const Real upper=rate_bound(net,cap);
    std::unique_ptr<Delay> delay;
    double last=0;
    vector<size_t> order(pairs.size());
    std::iota(order.begin(),order.end(),0);
    for (const auto& q:pairs) if (!(q.lag>=0 && std::isfinite(q.lag)))
        throw Error("E_NOISE_LAG","Expected a finite nonnegative sample lag in seconds.");
    std::sort(order.begin(),order.end(),[&](size_t i,size_t j){return pairs[i].lag<pairs[j].lag;});
    vector<std::optional<double>> result(pairs.size());
    for (size_t index:order) {
        const auto& q=pairs[index];
        auto x=net.tap(q.first), y=net.tap(q.second);
        Row diff=x,sum=x;
        for (int i=0;i<net.size;++i) {
            diff[i]-=y[i];
            sum[i]+=y[i];
        }
        if (!filtered(cap,diff) || (q.lag && !filtered(cap,sum))) continue;
        if (q.lag!=last) {
            delay=std::make_unique<Delay>(net,q.lag,stats);
            last=q.lag;
        }
        Real variance=0, error=0;
        for (bool add:{false,true}) {
            if (add && !q.lag) break;
            const auto& probe=add ? sum : diff;
            if (std::all_of(probe.begin(),probe.end(),[](Real v){return v==0;})) continue;
            Real err;
            auto u=cap.solve(probe,err,stats);
            if (delay) u=delay->filter(u,add,err);
            if (add) {
                Real correction;
                variance+=delay->innovation(u,correction);
                error+=2*err*std::sqrt(std::min(1.L,delay->alpha*upper))+correction;
            } else {
                variance+=energy(net.c,u);
                error+=err;
            }
        }
        if (!(error<=1e-7L*std::sqrt(variance))) unresolved();
        auto rms=double(std::sqrt(1.380649e-23L*kelvin*variance));
        if (!std::isfinite(rms) || (rms==0 && variance!=0)) unresolved();
        result[index]=rms;
    }
    stats.method="equilibrium-rc";
    return result;
}
} // namespace mirch
