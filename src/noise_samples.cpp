#include "error.hpp"
#include "analysis.hpp"
#include "linear.hpp"
#include "noise.hpp"
#include "node_groups.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <numeric>
#include <map>

namespace mirch {
namespace {
using Real = long double;
using Row = vector<Real>;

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
        NodeGroups group(size);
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
            if (pass==2 || bound<=1e-29L*energy(edges,x)) {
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
        NodeGroups wires(network.nodes+1);
        for (const auto& d:network.devices) {
            if (d.kind==Kind::R && d.model.basic().noise.kf)
                throw Error("E_NOISE_UNSUPPORTED", d.name+" has flicker noise outside thermal equilibrium.");
            if (d.kind==Kind::R && d.model.noiseless)
                throw Error("E_NOISE_UNSUPPORTED", d.name+" is noiseless, violating thermal equilibrium.");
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
        NodeGroups grounded(size);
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

    std::pair<int,int> terminals(const Query& q) const {
        auto valid=[&](int i) {return i>=-1 && i<int(node.size())-1;};
        if (q.current || !valid(q.index) || !valid(q.negative))
            throw Error("E_NOISE_PROBE","Sample differences need voltage probes.");
        return {node[q.index+1],node[q.negative+1]};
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
    using Series = std::array<Real,count>;
    Series minus{},plus{},window{},remaining{},transfer{};
    Coefficients() {
        for (int j=0;j<count;++j) {
            Real theta=std::numbers::pi_v<Real>*(j+.5L)/count;
            Real t=std::tan(theta/2), x=8*t*t;
            Real h=std::sqrt((1+std::exp(-x))/2);
            Real g=std::sqrt(-std::expm1(-x)*(8+x)/(2*x));
            // D is the variance after a boxcar, B its correlation with
            // a sample at its boundary, relative to one RC mode.
            Real b=-std::expm1(-x)/x;
            Real d=2*(x+std::expm1(-x))/(x*x);
            Real residual=d-b*b;
            if (x<.1L) {
                // (2x-3+4 exp(-x)-exp(-2x))/x² starts at 2x/3.
                d=1;
                residual=0;
                Real term=.5L;
                for (int n=1;n<=12;++n) {
                    term*=-x/(n+2);
                    d+=2*term;
                    residual+=(4-(4<<n))*term;
                }
            }
            Real shift=1+x/8;
            Real avg=std::sqrt(d*shift), loss=shift*std::sqrt(4*residual/x);
            for (int k=0;k<count;++k) {
                Real a=(k ? 2.L:1.L)*std::cos(k*theta)/count;
                minus[k]+=a*h;
                plus[k]+=a*g;
                window[k]+=a*avg;
                remaining[k]+=a*loss;
                transfer[k]+=a*shift*b;
            }
        }
    }
};

const Coefficients& weights() {
    static const Coefficients coeffs;
    return coeffs;
}

struct Delay {
    const Network& net;
    Real alpha;
    Edges k;
    Laplacian system;
    Stats& stats;

    Delay(const Network& net,double lag,Stats& stats) :
        net(net),alpha(Real(lag)/8),k(net.shifted(alpha)),system(net.size,k,true),stats(stats) {}

    // Clenshaw evaluation with S = 2 (C+alpha G)^-1 C - I. S contracts
    // in the K norm and the C seminorm, even for singular C. An additive
    // recurrence error at step j reaches the result through T_j(S),
    // whose norm is at most one on the entire spectrum.
    Row filter(const Row& x,const Coefficients::Series& a,Real& error) {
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

    Real changed(const Row& x,Real upper,Real err,Real& error) {
        Real correction;
        auto u=filter(x,weights().plus,err);
        Real value=innovation(u,correction);
        error+=2*err*std::sqrt(std::min(1.L,alpha*upper))+correction;
        return value;
    }

    // Variance of the average itself. The shifted solve remains regular
    // for pure resistor nodes with white noise at arbitrarily high frequency.
    Real average(const Row& probe,Real& error) {
        Real err;
        auto v=system.solve(probe,err,stats);
        auto u=filter(v,weights().window,err);
        error+=2*err;
        return energy(k,u);
    }

    // One half of the variance of two nonoverlapping windows of this
    // width, separated by a gap. D-B² has no dependence on the gap.
    // The remaining B²(1-exp(-gap/tau)) uses the point-sample solver.
    Real decorrelation(const Row& probe,Delay* gap,Real upper,bool proper,Real& error) {
        Real err;
        auto v=system.solve(probe,err,stats);
        Real residual=err;
        auto u=filter(v,weights().remaining,residual);
        // Without a white mode the low-rate bound also applies to G.
        error+=2*residual*(proper ? std::sqrt(std::min(1.L,alpha*upper)) : 1);
        Real total=alpha*energy(net.g,u);
        if (gap) {
            auto effective=filter(v,weights().transfer,err);
            total+=gap->changed(effective,upper,2*err,error);
        }
        return total;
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

// Multiple lags can share all spatial work. For a fixed shift alpha,
// express both variance factors as functions of s=(1-alpha*r)/(1+alpha*r)
// for each modal decay rate r. Only their values at the Chebyshev nodes
// depend on the lag. Precompute the weighted spatial moments once.
struct SampleWeights {
    static constexpr int count=40;
    using Values=std::array<Real,count>;
    Values minus{},plus{};
    Real reference=0;

    struct Nodes {
        Values x{};
        std::array<Values,count> cosines{};
        Nodes() {
            for (int j=0;j<count;++j) {
                Real theta=std::numbers::pi_v<Real>*(j+.5L)/count;
                Real t=std::tan(theta/2);
                x[j]=t*t;
                for (int k=1;k<count;++k) cosines[j][k]=2*std::cos(k*theta);
            }
        }
    };

    static const Nodes& nodes() {
        static const Nodes grid;
        return grid;
    }

    Real eval(Real rho) const {
        const auto& x=nodes().x;
        Real value=0;
        for (int k=0;k<count;++k) {
            Real f=-std::expm1(-rho*x[k]);
            value+=minus[k]*(1-f/2)+plus[k]*(1+x[k])*f/(2*x[k]);
        }
        // Both scalar weights are >= 1/2. The upper bound follows
        // from 1-exp(-z) <= min(1,z). Do not turn overflow or unresolved
        // cancellation into a plausible low noise floor.
        if (!(value>=(.5L-1e-9L)*reference && value<=((1+rho)/2+1e-9L)*reference))
            unresolved();
        return value;
    }

    // Store vectors for the C or M metric where M = C - C K^-1 C.
    // With y = K^-1 C u and d = u - y, u' M u = d' C d + alpha y' G y.
    static Real dot(const Edges& edges,const Row& a,const Row& b) {
        Real result=0;
        for (auto [i,j,v]:edges) result+=v*(a[i]-a[j])*(b[i]-b[j]);
        return result;
    }

    bool project(Delay& op,const Row& u,Real solve_error,Real upper,bool sum) {
        const auto& net=op.net;
        Values moment{};
        Row prev(net.size),v=u,prev_d,prev_y,rhs(net.size);
        Real step=0;
        Real gain=sum ? std::sqrt(std::min(1.L,op.alpha*upper)) : 1;
        Real err=gain*solve_error;
        bool small=sum && op.alpha*energy(net.g,v)<energy(net.c,v);
        for (int j=0;j<=count/2;++j) {
            std::fill(rhs.begin(),rhs.end(),0);
            if (small) for (const auto& e:net.g) e.apply(v,rhs,op.alpha);
            else for (const auto& e:net.c) e.apply(v,rhs);
            Real residual;
            Row y=op.system.solve(rhs,residual,op.stats), d=v;
            for (int i=0;i<net.size;++i) d[i]-=y[i];
            if (small) d.swap(y);

            // T_(2j) = 2 T_j^2 - 1 and T_(2j-1) = 2 T_j T_(j-1) - T_1.
            // Only half as many matrix applications as moments are needed.
            auto product=[&](const Row& a,const Row& b) {
                return sum ? dot(net.c,d,a)+op.alpha*dot(net.g,y,b) : dot(net.c,v,a);
            };
            if (!j) moment[0]=product(sum ? d : v,y);
            else {
                Real cross=product(sum ? prev_d : prev,prev_y);
                moment[2*j-1]=j==1 ? cross : 2*cross-moment[1];
                if (2*j<count) moment[2*j]=2*product(sum ? d : v,y)-moment[0];
            }
            if (!(err+(sum ? residual : 0) <= 1e-12L*std::sqrt(moment[0]))) return false;
            if (j==count/2) break;
            Real scale=j ? 2 : 1;
            for (int i=0;i<net.size;++i) prev[i]=scale*(y[i]-d[i])-prev[i];
            prev.swap(v);
            if (sum) { prev_d.swap(d); prev_y.swap(y); }
            // A local error of size epsilon contributes at most j*epsilon
            // after j further steps (Chebyshev polynomials of the second kind).
            step+=2*scale*gain*residual;
            err+=step;
        }
        if (!(moment[0]>0)) return false;
        reference+=moment[0];
        auto& values=sum ? plus : minus;
        for (int j=0;j<count;++j) {
            Real weight=moment[0];
            for (int k=1;k<count;++k) weight+=nodes().cosines[j][k]*moment[k];
            values[j]=weight/count;
        }
        return true;
    }

    bool build(Delay& op,Laplacian& cap,const Row& diff,const Row& sum,Real upper) {
        for (bool add:{false,true}) {
            const auto& p=add ? sum : diff;
            if (std::all_of(p.begin(),p.end(),[](Real v){return v==0;})) continue;
            Real err;
            auto u=cap.solve(p,err,op.stats);
            if (!project(op,u,err,upper,add)) return false;
        }
        return true;
    }
};
} // namespace

vector<std::optional<double>> noise_differences(const Circuit& c,double kelvin,
                                                const vector<NoiseDifference>& pairs,Stats& stats,
                                                double aperture) {
    if (!(kelvin>0 && std::isfinite(kelvin)))
        throw Error("E_NOISE","Resistor temperature must be finite and positive in kelvin.");
    if (!(aperture>=0 && std::isfinite(aperture)))
        throw Error("E_NOISE_LAG","Expected a finite nonnegative aperture in seconds.");
    Network net(c);
    Laplacian cap(net.size,net.c,false);
    const Real upper=rate_bound(net,cap);
    const bool proper=int(cap.tree.size())==net.size-1;
    std::unique_ptr<Delay> delay,window,overlap;
    std::unique_ptr<Laplacian> white;
    if (aperture && net.c.empty()) white=std::make_unique<Laplacian>(net.size,net.g,true);
    else if (aperture) window=std::make_unique<Delay>(net,aperture,stats);
    double last=0;
    vector<size_t> order(pairs.size());
    std::iota(order.begin(),order.end(),0);
    for (const auto& q:pairs) if (!(q.lag>=0 && std::isfinite(q.lag)))
        throw Error("E_NOISE_LAG","Expected a finite nonnegative sample lag in seconds.");
    std::sort(order.begin(),order.end(),[&](size_t i,size_t j){return pairs[i].lag<pairs[j].lag;});
    vector<std::optional<double>> result(pairs.size());
    std::map<std::array<int,4>,SampleWeights> moments;
    auto rms=[&](Real variance) {
        auto value=double(std::sqrt(1.380649e-23L*kelvin*variance));
        if (!std::isfinite(value) || (value==0 && variance!=0)) unresolved();
        return value;
    };
    for (size_t index:order) {
        const auto& q=pairs[index];
        auto [a,b]=net.terminals(q.first);
        auto [p,n]=net.terminals(q.second);
        const std::array key{a,b,p,n};
        bool reuse=q.lag>0 && !aperture;
        if (reuse && q.lag<=8*Real(last)) {
            auto it=moments.find(key);
            if (it!=moments.end()) {
                result[index]=rms(it->second.eval(q.lag/delay->alpha));
                continue;
            }
        }
        Row diff(net.size),sum(net.size);
        diff[a]++; diff[b]--; diff[p]--; diff[n]++;
        sum[a]++; sum[b]--; sum[p]++; sum[n]--;
        if (!aperture && (!filtered(cap,diff) || (q.lag && !filtered(cap,sum)))) continue;
        if (!white && (reuse ? q.lag>8*Real(last) : q.lag!=last)) {
            moments.clear();
            delay.reset();
            overlap.reset();
            if (q.lag!=aperture)
                delay=std::make_unique<Delay>(net,std::abs(q.lag-aperture),stats);
            if (q.lag<aperture)
                overlap=std::make_unique<Delay>(net,q.lag,stats);
            last=q.lag;
        }
        if (reuse) {
            auto& weights=moments[key];
            if (weights.build(*delay,cap,diff,sum,upper)) {
                ++stats.steps;
                result[index]=rms(weights.eval(q.lag/delay->alpha));
                continue;
            }
            // A poorly resolved forward recurrence can still work in
            // the backward direction with rapidly decaying coefficients.
            ++stats.rejected;
            moments.erase(key);
            if (q.lag!=last) {
                moments.clear();
                last=q.lag;
                delay=std::make_unique<Delay>(net,last,stats);
            }
        }
        Real variance=0, error=0;
        for (bool add:{false,true}) {
            if (add && !q.lag) break;
            const auto& probe=add ? sum : diff;
            if (std::all_of(probe.begin(),probe.end(),[](Real v){return v==0;})) continue;
            if (white) {
                // The correlation coefficient of two rectangular averages
                // of white noise is the fractional overlap.
                Real fraction=std::min(1.L,Real(q.lag)/aperture);
                Real weight=(add ? fraction : 2-fraction)/aperture;
                Real err;
                auto u=white->solve(probe,err,stats);
                variance+=weight*energy(net.g,u);
                error+=std::sqrt(weight)*err;
            } else if (window) {
                // For one probe, subtracting overlapping averages leaves
                // only the two end intervals of width min(lag,aperture).
                // Polarization gives the two-probe result. The subtracted
                // term is at most half the first, so no deep cancellation.
                if (!add) variance=window->average(probe,error);
                if (q.lag) {
                    auto& part=overlap ? *overlap : *window;
                    Real weight=part.alpha/window->alpha, err=0;
                    Real value=weight*weight*part.decorrelation(probe,delay.get(),upper,proper,err);
                    if (!add && value>(.5L+1e-7L)*variance) unresolved();
                    variance+=add ? value : -value;
                    error+=weight*err;
                }
            } else {
                Real err;
                auto u=cap.solve(probe,err,stats);
                if (add) variance+=delay->changed(u,upper,err,error);
                else {
                    if (delay) u=delay->filter(u,weights().minus,err);
                    variance+=energy(net.c,u);
                    error+=err;
                }
            }
        }
        if (!(error<=1e-7L*std::sqrt(variance))) unresolved();
        result[index]=rms(variance);
    }
    stats.method=aperture ? "equilibrium-rc-average" : "equilibrium-rc";
    return result;
}
} // namespace mirch
