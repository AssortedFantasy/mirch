// RC networks driven through resistive trees. Use voltage drops in
// resistance-normalized coordinates, so the conductance matrix becomes
// the identity without ever subtracting two large contact conductances.
#include "analysis.hpp"
#include "extraction/jacobi.hpp"
#include "extraction/timeline.hpp"
#include "node_groups.hpp"

#include <numeric>

namespace mirch::extraction {
namespace {
using Matrix = vector<Row>;
constexpr Real eps = std::numeric_limits<Real>::epsilon();

Real dot(const Row& a, const Row& b) {
    return std::inner_product(a.begin(),a.end(),b.begin(),Real(0));
}

Real norm(const Row& x) { return std::sqrt(dot(x,x)); }

struct Resistance {
    int parent = -1; // a root is its own parent
    int rail = -1;
    int local = -1;
    Real g = 0;
    const Device* drive = nullptr;

    Real voltage(int node, double t) const {
        if (!drive) return 0;
        Real v=drive->source.at(t,drive->value);
        return node==drive->pin[0] ? v : -v;
    }
};

struct Region {
    struct Cap { int a,b; Real c; };
    vector<int> nodes; // parents before children
    vector<Cap> caps;
    std::map<std::pair<int,int>,vector<size_t>> probes;
};

struct Forest {
    vector<Resistance> tree;
    vector<Region> regions;
    int active = 0, free = 0;

    bool bind(const Circuit& c, bool requested) {
        if (c.opt.given || c.prebias || !c.nodeset.empty() || c.queries.empty()) return false;
        const int ground=c.nodes;
        auto node = [&](int p) { return p<0 ? ground : p; };
        tree.resize(ground+1);
        vector<int> order{ground};
        tree[ground].parent=tree[ground].rail=ground;
        for (const auto& d : c.devices) {
            if (d.pin[0]==d.pin[1] || d.physics) return false;
            if (d.kind==Kind::V) {
                if (std::min(d.pin[0],d.pin[1])>=0 ||
                    (d.source.wave!=Wave::Pulse && d.source.wave!=Wave::PWL && d.source.wave!=Wave::DC))
                    return false;
                // Even an unobserved rail must have representable
                // corners. Keep long schedules on their existing path.
                if (d.source.wave==Wave::Pulse) {
                    double t=0;
                    for (int k=0; t<c.opt.stop; ++k) {
                        if (k>=256) return false;
                        t=d.source.next(t);
                    }
                }
                int i=std::max(d.pin[0],d.pin[1]);
                if (tree[i].drive) return false;
                tree[i]={i,i,-1,0,&d};
                order.push_back(i);
            } else if ((d.kind!=Kind::R && d.kind!=Kind::C) || d.source.wave!=Wave::DC ||
                       !(d.value>0) || !std::isfinite(d.value) || d.ic!=0) return false;
        }
        if (order.size()<2) return false;
        free=int(tree.size()-order.size());
        auto fixed = [&](int i) { return tree[i].parent==i; };
        // A prescribed voltage separates the two sides for voltage
        // observations only. Never split a capacitor between free nodes.
        NodeGroups sets(tree.size());
        struct Arc { int other; Real g; };
        vector<vector<Arc>> edges(tree.size());
        for (const auto& d : c.devices) {
            if (d.kind==Kind::V) continue;
            int a=node(d.pin[0]), b=node(d.pin[1]);
            if (fixed(a) && fixed(b)) return false;
            if (!fixed(a) && !fixed(b)) sets.join(a,b);
            if (d.kind==Kind::R) {
                double g=1/d.value;
                if (!std::isfinite(g)) return false;
                edges[a].push_back({b,g});
                edges[b].push_back({a,g});
            } else if (tree[a].drive || tree[b].drive) return false;
        }
        // Check even unobserved islands. A floating component, loop or
        // competing supply goes back to the ordinary circuit solver.
        for (size_t k=0; k<order.size(); ++k) {
            int p=order[k];
            for (auto [i,g] : edges[p]) {
                if (tree[p].parent==i) continue;
                auto& t=tree[i];
                if (t.parent<0) {
                    t.parent=p;
                    t.rail=tree[p].rail;
                    order.push_back(i);
                }
                if (t.parent!=p) return false;
                t.g+=g; // parallel conductances
                if (!std::isfinite(double(t.g))) return false;
            }
        }
        if (order.size()!=tree.size()) return false;
        for (const auto& q : c.queries) {
            if (q.current || q.power || q.thermal || q.index<0 || fixed(q.index) ||
                (q.metric!=Metric::Value && q.metric!=Metric::Rise && q.metric!=Metric::Fall &&
                 q.metric!=Metric::Integral && q.metric!=Metric::Min && q.metric!=Metric::Max))
                return false;
            if (q.negative>=0) {
                if (fixed(q.negative)) return false;
                sets.join(q.index,q.negative);
            }
        }
        vector<int> region(tree.size(),-1);
        for (size_t k=0; k<c.queries.size(); ++k) {
            const auto& q=c.queries[k];
            int& id=region[sets.find(q.index)];
            if (id<0) {
                id=int(regions.size());
                regions.emplace_back();
            }
            regions[id].probes[{q.index,q.negative}].push_back(k);
        }
        for (int i : order) {
            int id=region[sets.find(i)];
            if (id<0) continue;
            auto& nodes=regions[id].nodes;
            if (nodes.size()>=48) return false; // direct eigensolve cost
            tree[i].local=int(nodes.size());
            nodes.push_back(i);
            ++active;
        }
        if (!requested && active==free) return false;
        for (const auto& d : c.devices) if (d.kind==Kind::C) {
            int a=std::max(d.pin[0],d.pin[1]), b=node(std::min(d.pin[0],d.pin[1]));
            int id=region[sets.find(a)];
            if (id>=0) regions[id].caps.push_back({tree[a].local,tree[b].local,d.value});
        }
        return true;
    }
};

// Let B map the vector y of resistor drops divided by sqrt(R) to
// absolute node voltages. For a root edge the drop is measured from
// zero. B^-T B^-1 is G. In these coordinates the actual equations are
// M y' + y = f, M = B^T C B >= 0, f_root = source / sqrt(R_root).
// M can be singular. Its zero modes follow the input without a delay.
struct Modes {
    const Region& group;
    const vector<Resistance>& tree;
    int n;
    vector<int> parent, rail, sources;
    Row root_r, tau, path, defect;
    Matrix q, volts;

    Modes(const Region& r, const vector<Resistance>& t)
        : group(r), tree(t), n(int(r.nodes.size())), parent(n), rail(n), root_r(n),
          tau(n), path(n), defect(n), q(n,Row(n)), volts(n) {}

    Row voltage(const Row& y) const {
        Row x(n);
        for (int i=0; i<n; ++i)
            x[i]=root_r[i]*y[i]+(parent[i]<0 ? 0 : x[parent[i]]);
        return x;
    }

    Row mass(const Row& v) const {
        Row z(n);
        for (auto [a,b,c] : group.caps) {
            Real charge=c*(v[a]-(b<0 ? 0 : v[b]));
            z[a]+=charge;
            if (b>=0) z[b]-=charge;
        }
        for (int i=n-1; i>=0; --i) {
            if (parent[i]>=0) z[parent[i]]+=z[i];
            z[i]*=root_r[i];
        }
        return z;
    }

    bool decompose() {
        Real trace=0;
        for (int i=0; i<n; ++i) {
            const auto& t=tree[group.nodes[i]];
            parent[i]=tree[t.parent].local;
            rail[i]=t.rail;
            root_r[i]=1/std::sqrt(t.g);
            path[i]=1/t.g+(parent[i]<0 ? 0 : path[parent[i]]);
            if (parent[i]<0 && tree[t.rail].drive) sources.push_back(t.rail);
        }
        std::sort(sources.begin(),sources.end());
        sources.erase(std::unique(sources.begin(),sources.end()),sources.end());
        Matrix m(n);
        for (int i=0; i<n; ++i) {
            Row unit(n);
            unit[i]=1;
            m[i]=mass(voltage(unit));
            trace+=m[i][i];
        }
        if (!(trace>0) || !std::isfinite(trace) || !diagonalize(m,q,eps*trace)) return false;
        // Check against the original tree and capacitors, including
        // algebraic nodes. A negative numerical zero is charged to the
        // defect exactly as if it had been any other approximate mode.
        for (int i=0; i<n; ++i) {
            tau[i]=std::max(Real(0),m[i][i]);
            volts[i]=voltage(q[i]);
            Row r=mass(volts[i]);
            for (int j=0; j<n; ++j) r[j]-=tau[i]*q[i][j];
            defect[i]=norm(r)+eps*(8*n+4*group.caps.size())*trace;
        }
        return true;
    }

    Real dc(int i, double t) const {
        return i<0 ? 0 : tree[rail[i]].voltage(rail[i],t);
    }

    // Response to one ramp. With M positive semidefinite each scalar
    // mode is a unit-gain low pass, including instantaneous feedthrough.
    // For a fixed residual vector r times a bounded scalar h(t), output
    // in y-norm is bounded by ||r|| max|h|. Each modal derivative of
    // a unit ramp is bounded by 1/width. Apply the triangle inequality
    // before summing modes, then convert to volts at the requested pin.
    bool run(const Circuit& c, Timeline& timeline) {
        if (!decompose()) return false;
        vector<Spectrum> state(group.probes.size());
        auto local=[&](int i) { return i<0 ? -1 : tree[i].local; };
        auto read=[&](const Row& x,int i) { return i<0 ? Real(0) : x[i]; };
        double start=0;
        for (int piece=0; start<c.opt.stop; ++piece) {
            if (piece>=256) return false;
            double end=c.opt.stop;
            for (int s : sources) end=std::min(end,tree[s].drive->source.next(start));
            if (!(end>start)) return false;
            // Spectrum::advance accumulates the guards across ramps.
            // Estimate only this increment, never the running sum.
            Real width=Real(end)-start, bound=0;
            Row drive(n), step(n), amplitude(n);
            for (int i=0; i<n; ++i) {
                // An unrelated knot (or stop time) can cut both ramps.
                // Differencing rounded absolute voltages at this point
                // can turn equal slopes into a differential pulse.
                if (parent[i]>=0) step[i]=step[parent[i]];
                else if (const auto* d=tree[rail[i]].drive)
                    step[i]=d->source.right_slope(start)*(rail[i]==d->pin[0] ? width : -width);
                if (parent[i]<0) drive[i]=step[i]/root_r[i];
            }
            const bool changed=std::any_of(drive.begin(),drive.end(),[](Real v){return v!=0;});
            if (changed) {
                Row missing=drive;
                for (int k=0; k<n; ++k) {
                    amplitude[k]=dot(q[k],drive);
                    for (int j=0; j<n; ++j) missing[j]-=amplitude[k]*q[k][j];
                    bound+=std::abs(amplitude[k])*defect[k]/width;
                }
                bound+=norm(mass(voltage(missing)))/width;
            }
            size_t p=0;
            for (const auto& [pins,indices] : group.probes) {
                int a=local(pins.first), b=local(pins.second);
                auto& response=state[p++];
                if (!piece) response.constant=dc(a,0)-dc(b,0);
                Spectrum change;
                if (changed) {
                    change.constant=step[a]-read(step,b);
                    Real initial=change.constant;
                    for (int k=0; k<n; ++k) if (tau[k]>0) {
                        Real v=-amplitude[k]*(volts[k][a]-read(volts[k],b));
                        initial+=v;
                        change.add(1/tau[k],v);
                    }
                    Real error=bound*(std::sqrt(path[a])+std::sqrt(read(path,b)));
                    if (!change.finish(initial,error)) return false;
                }
                response.advance(changed ? &change : nullptr,1,width);
                if (!response.within(c.opt.atol)) return false;
                for (size_t j : indices)
                    if (!timeline.record(j,response,start,end)) return false;
            }
            start=end;
        }
        return true;
    }
};
} // namespace

bool forest(const Circuit& c, Results& results, Stats& stats, bool requested) {
    Forest top;
    if (!top.bind(c,requested)) return false;
    Timeline timeline(c);
    for (auto& group : top.regions)
        if (!Modes(group,top.tree).run(c,timeline)) return false;
    if (!timeline.finish(results)) return false;
    stats.method="rc-forest";
    stats.active_states=top.active;
    stats.dispatch="Ideal voltage boundaries isolate the requested RC trees. Retained "+
                   std::to_string(top.active)+" of "+std::to_string(top.free)+" free nodes.";
    return true;
}
} // namespace mirch::extraction
