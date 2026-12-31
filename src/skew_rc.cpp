#include "skew/decay.hpp"
#include "extraction/rc_plates.hpp"
#include "extraction/rc_projection.hpp"

// A sparse RC proposal is allowed to be wrong. Certify its physical
// voltages with a second pass on the parsed resistor and capacitor values.
// No assumption about the accuracy of a factor, eigenpair, or Krylov
// basis enters the enclosure.
namespace mirch::skew {
namespace {
namespace rc=extraction::rc;
using Potential=extraction::Row;

[[noreturn]] void fail(const string& why) { throw Error("E_SKEW",why); }

R root(R x) {
    if (!x) return 0;
    R y=up(std::sqrt(x));
    // For any positive y, max(y,x/y) is an upper bound.
    return std::max(y,up(x/y));
}

struct Port {
    vector<std::pair<int,Box>> p, q;
    int polarity=1;
    Box direct;
    const Source* stimulus=nullptr;
};

struct System {
    struct Resistor { int a,b; double r; };
    int n;
    vector<Resistor> wires;
    vector<rc::Cap> caps;
    rc::PlateLift::Plates plates;
    vector<int> parent;
    Vec resistance;
    vector<Port> ports;
    Potential probe;

    System(const Circuit& c,int nodes,size_t count)
        : n(nodes),ports(count),probe(n) {
        // Ground and prescribed voltages are one Dirichlet boundary
        // for G and C. Keep the individual P and Q source columns.
        int ground=c.nodes;
        vector<int> fixed(ground+1,-1), index(ground+1,-1);
        auto pin=[&](int a) { return a<0 ? ground : a; };
        size_t j=0;
        for (auto& d:c.devices) {
            if (d.physics || d.ic!=0) fail("Use ordinary R, C, V and I devices without initial conditions.");
            if (d.kind!=Kind::V && d.kind!=Kind::I) {
                if (!(d.value>0 && std::isfinite(d.value))) fail("Require positive, finite R and C.");
                continue;
            }
            auto& port=ports[j];
            port.stimulus=&d.source;
            if (d.kind==Kind::V) {
                fixed[std::max(d.pin[0],d.pin[1])]=int(j);
                port.polarity=d.pin[0]<0 ? -1 : 1;
            }
            ++j;
        }
        auto boundary=[&](int a){return a==ground || fixed[a]>=0;};
        struct Arc { int to; double r; };
        vector<vector<Arc>> edges(ground+1);
        for (auto& d:c.devices) if (d.kind==Kind::R) {
            auto node=[&](int a){ return boundary(pin(a)) ? ground : a; };
            int a=node(d.pin[0]), b=node(d.pin[1]);
            if (a==b) continue;
            edges[a].push_back({b,d.value});
            edges[b].push_back({a,d.value});
        }
        // Any spanning tree gives a feasible current flow and hence
        // an upper bound on dissipated power, even for a dense mesh.
        vector<int> order{ground};
        for (size_t k=0;k<order.size();++k) {
            int a=order[k];
            for (auto [b,r]:edges[a]) if (b!=ground && index[b]<0) {
                index[b]=int(parent.size());
                parent.push_back(index[a]);
                resistance.push_back(r);
                order.push_back(b);
            }
        }
        if (int(parent.size())!=n) fail("Every free node needs a resistive return for RC skew.");
        j=0;
        for (auto& d:c.devices) {
            int u=pin(d.pin[0]), v=pin(d.pin[1]), a=index[u], b=index[v];
            if (d.kind==Kind::I || d.kind==Kind::V) {
                if (d.kind==Kind::I) {
                    if (a>=0) ports[j].p.emplace_back(a,-1);
                    if (b>=0) ports[j].p.emplace_back(b,1);
                }
                ++j;
                continue;
            }
            if (a==b) continue;
            if (a<0) { std::swap(a,b); std::swap(u,v); }
            if (d.kind==Kind::R) wires.push_back({a,b,d.value});
            else caps.push_back({a,b,d.value});
            if (int s=fixed[v]; s>=0) {
                auto& port=ports[s];
                if (d.kind==Kind::R) port.p.emplace_back(a,Box(port.polarity)/d.value);
                else {
                    port.q.emplace_back(a,port.polarity*d.value);
                    plates.emplace_back(caps.size()-1,s);
                }
            }
        }
        auto tap=[&](int a,int sign) {
            if (a<0) return;
            int s=fixed[a];
            if (s>=0) ports[s].direct+=sign*ports[s].polarity;
            else probe[index[a]]+=sign;
        };
        const auto& q=c.queries[0];
        int sign=q.metric==Metric::Max ? 1 : -1;
        tap(q.index,sign);
        tap(q.negative,-sign);
    }

    void setup(rc::Metric& metric) const {
        if (wires.size()==size_t(n)) {
            metric.parent=parent;
            for (int i=0;i<n;++i) metric.root_r[i]=std::sqrt(resistance[i]);
            return;
        }
        vector<rc::Wire> edges;
        for (auto [a,b,r]:wires) edges.push_back({a,b,-1,1/r});
        metric.mesh=std::make_unique<rc::Mesh>();
        Potential scratch(n);
        if (!metric.mesh->build(n,edges,scratch)) fail("RC skew mesh factor exceeds its workspace.");
    }

    template<class T> Row storage(const vector<T>& column) const {
        Row result(n);
        for (auto [a,b,c]:caps) {
            Box charge=c*(Box(column[a])-(b<0 ? Box(0) : Box(column[b])));
            result[a]+=charge;
            if (b>=0) result[b]+=-charge;
        }
        return result;
    }

    Row conductance(const Potential& x) const {
        Row result(n);
        for (auto [a,b,r]:wires) {
            Box flow=(Box(x[a])-(b<0 ? 0 : x[b]))/r;
            result[a]+=flow;
            if (b>=0) result[b]+=-flow;
        }
        return result;
    }

    void route(Row& flow) const {
        for (int i=n-1; i>=0; --i)
            if (parent[i]>=0) flow[parent[i]]+=flow[i];
    }

    R cost(const Row& flow) const {
        Box energy;
        for (int i=0; i<n; ++i) {
            R a=flow[i].mag();
            energy+=Box(a)*a*resistance[i];
        }
        return root(energy.hi);
    }

    R norm(Row flow) const {
        route(flow);
        return cost(flow);
    }
};

struct Candidate {
    Potential dc;
    vector<Potential> modes;

    Candidate(const System& sys,const rc::Metric& metric,vector<R>& tau) : dc(sys.n) {
        if (std::all_of(sys.probe.begin(),sys.probe.end(),[](R x){return x==0;})) return;
        auto seed=sys.probe;
        metric.transpose(seed);
        metric.voltage(seed,dc);
        if (sys.caps.empty()) return;
        rc::Projection proposal;
        {
            rc::Workspace work(metric);
            if (!proposal.build(work,seed,rc::receiver_order))
                fail("RC skew could not construct a receiver projection.");
        }
        proposal.lift();
        auto weights=rc::Projection::coordinates(proposal.basis,seed);
        for (size_t k=0;k<weights.size();++k) if (proposal.tau[k]>0 && weights[k]) {
            auto& row=proposal.basis[k];
            Potential x(row.begin(),row.end());
            for (auto& u:x) u*=weights[k];
            metric.voltage(x,modes.emplace_back(sys.n));
            tau.push_back(proposal.tau[k]);
        }
    }
};

// A rational Krylov basis can leave large, nearly parallel residual
// columns whose time functions cancel. A separate norm per pole then
// loses many orders of magnitude. Isolate one arbitrary shared flow
// direction. Keep its coefficient as a *single* function and bound it
// over the same Taylor slabs as the transfer columns.
struct Shared {
    const System& sys;
    vector<Potential> currents;
    size_t pivot=0;
    R largest=0;
    Box budget;
    explicit Shared(const System& s) : sys(s) {}

    void add(Row& residual) {
        sys.route(residual);
        R energy=0;
        auto& flow=currents.emplace_back(sys.n);
        for (int i=0;i<sys.n;++i) {
            flow[i]=std::midpoint(residual[i].lo,residual[i].hi);
            energy+=flow[i]*flow[i]*sys.resistance[i];
            residual[i]+= -flow[i];
        }
        budget+=sys.cost(residual);
        if (energy>largest) { largest=energy; pivot=currents.size()-1; }
    }

    R bound(const vector<Slab>& slabs) {
        if (currents.empty()) return budget.hi;
        const auto& axis=currents[pivot];
        Row scale, off(sys.n);
        R amplitude=0;
        for (size_t k=0;k<currents.size();++k) {
            auto& current=currents[k];
            R projection=0;
            for (int i=0;i<sys.n;++i) projection+=current[i]*axis[i]*sys.resistance[i];
            R b=k==pivot ? 1 : largest>0 ? projection/largest : 0;
            scale.emplace_back(b);
            amplitude=std::max(amplitude,std::abs(b));
            if (k==pivot) continue;
            for (int i=0;i<sys.n;++i) off[i]=Box(current[i])-Box(b)*axis[i];
            budget+=sys.cost(off);
        }
        R peak=0;
        for (const auto& s:slabs) {
            Box value, dc;
            for (int k=order;k>=1;--k)
                value=value*Box(0,1)+project(s.coefficients[k],scale);
            for (size_t i=0;i<scale.size();++i)
                dc+=scale[i]*(Box(1)-s.coefficients[0][i]);
            Box size=Box((dc-value*Box(0,1)).mag())+Box(amplitude)*s.tail;
            peak=std::max(peak,size.hi);
        }
        return (budget+Box(peak)*sys.cost(Row(axis.begin(),axis.end()))).hi;
    }
};

// Write the reciprocal response to g*t as
//   Y(t) = v*t - sum tau_k u_k (1-exp(-t/tau_k)).
// The full KCL residual g*t - GY - CY' consists of a linear term,
// a constant and bounded scalar functions of time. Diagonalize
// G^(-1/2) C G^(-1/2) conceptually. Every coordinate, including an
// algebraic one, filters each scalar with gain <= 1 in the sup norm.
// Thus each vector coefficient costs at most its G^-1 norm times
// the maximum scalar magnitude. No inverse or rank test on C.
struct Check {
    R slope, dynamic, sensor;
    Row linear;

    Check(const System& sys,const Candidate& y,const vector<R>& tau,const vector<Slab>& slabs) {
        linear=sys.conductance(y.dc);
        Row g(sys.probe.begin(),sys.probe.end());
        sensor=sys.norm(g);
        for (int i=0;i<sys.n;++i) linear[i]=g[i]-linear[i];
        slope=sys.norm(linear);
        Row missing(y.dc.begin(),y.dc.end());
        Shared shared(sys);
        for (size_t k=0;k<tau.size();++k) {
            auto& u=y.modes[k];
            Row c=sys.storage(u), z=sys.conductance(u);
            for (int i=0;i<sys.n;++i) {
                missing[i]+=-u[i];
                z[i]=tau[k]*z[i]-c[i];
            }
            shared.add(z);
        }
        dynamic=(Box(shared.bound(slabs))+sys.norm(sys.storage(missing))).hi;
    }
};

} // namespace

void Network::rc_response(const Circuit& c,const Row& initial) {
    if (physical>32768) fail("RC skew exceeds the 32768-node projection workspace.");
    System sys(c,int(physical),drivers.size());
    rc::Metric metric(sys.caps,sys.n);
    sys.setup(metric);
    Candidate y(sys,metric,tau);
    slabs=decays(tau,c.queries[0].to>0 ? c.queries[0].to : c.opt.stop);
    Check check(sys,y,tau,slabs);
    rc::PlateLift lift;
    if (!lift.build(metric,sys.plates)) fail("RC skew plate solve exceeds its workspace.");
    Box total;
    for (size_t j=0;j<drivers.size();++j) {
        auto& d=drivers[j];
        auto& port=sys.ports[j];
        if (d.edges.empty() && !d.changing && !d.lo && !d.hi && initial[j].zero()) continue;
        d.dc=port.direct;
        Row force(sys.n);
        for (auto [i,p]:port.p) {
            d.dc+=p*y.dc[i];
            force[i]+=p;
        }
        bias+=initial[j]*d.dc;
        R p_norm=sys.norm(force);
        total+=Box(initial[j].mag())*p_norm*check.slope;
        d.deficit.resize(tau.size());
        if (d.edges.empty()) continue;

        // The driven plate term is Q^T Y'. With any proposed z,
        // Q^T Y' = z^T(g*t-GY) + (Q-Cz)^T Y'. The exact derivative
        // is a unit step response and ||Y'||_G <= ||g||_(G^-1).
        // Recheck both the lift and P-Gz in the physical circuit.
        R plate=0;
        if (!port.q.empty()) {
            Potential z;
            auto excitation=[&](int s){return size_t(s)==j ? port.polarity : 0;};
            if (!lift.solve(metric,sys.plates,excitation,z)) fail("Missing RC plate response.");
            Row rem=sys.storage(z), gz=sys.conductance(z);
            for (auto [i,q]:port.q) rem[i]+=-q;
            plate=sys.norm(std::move(rem));
            for (int i=0;i<sys.n;++i) {
                force[i]+=-gz[i];
                d.dc+=check.linear[i]*z[i];
            }
            p_norm=sys.norm(force);
        }
        for (int i=0;i<sys.n;++i) if (!force[i].zero())
            for (size_t k=0;k<tau.size();++k)
                d.deficit[k]+=-force[i]*y.modes[k][i];

        // Combine the linear residual before bounding it. Its scalar
        // multiplier is the input excursion, independent of how long
        // the last plateau lasts. Each nonlinear remainder is driven
        // by one change in slope.
        R excursion=0;
        const auto& v=port.stimulus->args;
        R last=(Box(c.queries[0].to)-d.lo).hi;
        for (size_t k=2;k<v.size() && v[k-2]<last;k+=2) {
            Box end(v[k+1]);
            if (v[k]>last) {
                Box fraction=(Box(last)-v[k-2])/(Box(v[k])-v[k-2]);
                end=Box(v[k-1])+fraction*(end-v[k-1]);
            }
            excursion=std::max(excursion,(end-initial[j]).mag());
        }
        total+=Box(p_norm)*check.slope*excursion;
        Box cost=Box(p_norm)*check.dynamic+Box(plate)*check.sensor;
        for (auto e:d.edges) total+=cost*e.slope.mag();
    }
    uncertainty=total.hi;
    bias+=Box(-uncertainty,uncertainty);
}
} // namespace mirch::skew
