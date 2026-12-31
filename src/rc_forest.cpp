// RC networks driven through resistive trees. Use voltage drops in
// resistance-normalized coordinates, so the conductance matrix becomes
// the identity without ever subtracting two large contact conductances.
#include "analysis.hpp"
#include "extraction/rc_projection.hpp"
#include "extraction/rc_bound.hpp"
#include "extraction/rc_boundary.hpp"
#include "extraction/rc_plates.hpp"
#include "extraction/rc_series.hpp"
#include "extraction/rc_probe.hpp"
#include "extraction/rc_snapshot.hpp"
#include "extraction/timeline.hpp"
#include "node_groups.hpp"

#include <numeric>
#include <set>

namespace mirch::extraction {
namespace {
using Matrix = vector<Row>;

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
    int upstream = -1; // other end of the oriented voltage source

    Real voltage(int node, double t) const {
        if (!drive) return 0;
        Real v=drive->source.at(t,drive->value);
        return node==drive->pin[0] ? v : -v;
    }
};

struct Region {
    struct Current { int a,b; const Device* source; };
    vector<Current> loads;
    vector<int> nodes; // parents before children
    vector<rc::Cap> caps;
    bool meshed = false, sensing = false;
    vector<rc::Wire> wires; // populated only for mesh regions
    vector<double> resistance; // original mesh cards until meters are redirected
    vector<std::pair<size_t,int>> plates; // capacitor index and prescribed far node
    rc::Probes probes;

    bool fold(vector<Resistance>& tree) {
        auto cards=std::move(resistance);
        rc::Series series(int(nodes.size()),meshed);
        for (auto [a,b,c]:caps) { series.pin(a); series.pin(b); }
        for (auto [a,b,d]:loads) { series.pin(a); series.pin(b); }
        for (const auto& [probe,_]:probes) if (!probe.current)
            probe.pins([&](int i){series.pin(tree[i].local);});
        if (meshed) {
            for (int k=0; k<int(wires.size()); ++k) {
                series.incident(wires[k].a,k);
                series.incident(wires[k].b,k);
            }
        } else for (int i:nodes) {
            series.incident(tree[i].local);
            series.incident(tree[tree[i].parent].local);
        }
        if (!series.number()) return true;
        if (sensing && !series.redirect(probes,[&](int i){return tree[i].local;},[&](auto add) {
            if (meshed) {
                // A path between two pads can carry large opposing
                // currents. Use the original R instead of 1/(1/R).
                for (size_t k=0; k<wires.size(); ++k) {
                    auto [a,b,rail,g]=wires[k];
                    add(nodes[a],b<0 ? rail : nodes[b],cards[k]);
                }
            } else for (int i:nodes) add(i,tree[i].parent,1/tree[i].g);
        })) return false;

        if (meshed) {
            if (!series.fold(wires,cards)) return false;
        } else for (int i:nodes) {
            // Children visit their unique parent chain once. Leave
            // all old local indices valid until every path is read.
            auto& t=tree[i];
            if (series.internal(t.local) || !series.internal(tree[t.parent].local)) continue;
            rc::Series::Path path;
            path.add(1/t.g);
            while (series.internal(tree[t.parent].local)) {
                const auto& up=tree[t.parent];
                path.add(1/up.g);
                t.parent=up.parent;
            }
            t.g=path.conductance();
            if (!(t.g>0) || !std::isfinite(t.g)) return false;
        }
        for (auto& [a,b,c]:caps) { a=series.map(a); b=series.map(b); }
        for (auto& [a,b,d]:loads) { a=series.map(a); b=series.map(b); }
        size_t count=0;
        for (int i:nodes) {
            int& index=tree[i].local;
            index=series.map(index);
            if (index>=0) nodes[count++]=i;
        }
        nodes.resize(count);
        return true;
    }
};

constexpr int direct_limit=48;

struct Forest {
    bool large=false, meshed=false;
    vector<Resistance> tree;
    vector<Region> regions;
    int active = 0, free = 0;

    bool bind(const Circuit& c, bool requested) {
        if (c.opt.given || c.prebias || !c.nodeset.empty() || c.queries.empty()) return false;
        const int ground=c.nodes;
        auto node = [&](int p) { return p<0 ? ground : p; };
        tree.resize(ground+1);
        vector<int> order{ground};
        vector<const Device*> floating;
        bool currents=false;
        tree[ground].parent=tree[ground].rail=ground;
        for (const auto& d : c.devices) {
            if (d.pin[0]==d.pin[1] || d.physics) return false;
            if (d.kind==Kind::V || d.kind==Kind::I) {
                if (d.source.wave!=Wave::Pulse && d.source.wave!=Wave::PWL && d.source.wave!=Wave::DC)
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
                if (d.kind==Kind::I) { currents=true; continue; }
                if (std::min(d.pin[0],d.pin[1])>=0) { floating.push_back(&d); continue; }
                int i=std::max(d.pin[0],d.pin[1]);
                if (tree[i].drive) return false;
                tree[i]={i,i,-1,0,&d};
                order.push_back(i);
            } else if ((d.kind!=Kind::R && d.kind!=Kind::C) || d.source.wave!=Wave::DC ||
                       !(d.value>0) || !std::isfinite(d.value) || d.ic!=0) return false;
        }
        // Orient ideal sources outwards from ground, before visiting
        // any resistor. A source between two free nodes, or an ideal
        // constraint loop, belongs to the general solver.
        if (!floating.empty()) {
            vector<vector<const Device*>> next(ground);
            for (auto d:floating) for (int j=0;j<2;++j) next[d->pin[j]].push_back(d);
            size_t expected=order.size()+floating.size();
            for (size_t k=1;k<order.size();++k) {
                int parent=order[k];
                for (auto d:next[parent]) if (tree[parent].drive!=d) {
                    int i=d->pin[0]==parent ? d->pin[1] : d->pin[0];
                    if (tree[i].drive) return false;
                    tree[i]={i,i,-1,0,d,parent};
                    order.push_back(i);
                }
            }
            if (order.size()!=expected) return false;
        }
        if (order.size()<2 && !currents) return false;
        free=int(tree.size()-order.size());
        auto fixed = [&](int i) { return tree[i].parent==i; };
        // A prescribed voltage separates the two sides for voltage
        // observations only. Never split a capacitor between free nodes.
        NodeGroups sets(tree.size());
        rc::Boundary boundary(tree.size());
        for (int i:order) boundary.pin[i]=true;
        struct Arc { int other; Real g; };
        vector<vector<Arc>> edges(tree.size());
        for (const auto& d : c.devices) {
            if (d.kind==Kind::V || d.kind==Kind::I) continue;
            int a=node(d.pin[0]), b=node(d.pin[1]);
            // A passive element entirely between prescribed nodes
            // changes only source currents, handled by the probes.
            if (fixed(a) && fixed(b)) {
                if (d.kind==Kind::R && !std::isfinite(1/d.value)) return false;
                continue;
            }
            if (!fixed(a) && !fixed(b)) sets.join(a,b);
            else boundary.pin[fixed(a) ? b : a]=true;
            if (d.kind==Kind::R) {
                double g=1/d.value;
                if (!std::isfinite(g)) return false;
                edges[a].push_back({b,g});
                edges[b].push_back({a,g});
            }
        }
        // Reach every free node from a fixed voltage. A second
        // route, including a competing supply, needs the mesh factor.
        vector<std::pair<int,int>> extra;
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
                if (t.parent!=p) {
                    if (fixed(i) || i<p) extra.emplace_back(p,i);
                    continue;
                }
                t.g+=g; // parallel conductances
                if (!std::isfinite(double(t.g))) return false;
            }
        }
        if (order.size()!=tree.size()) return false;
        edges.clear();
        rc::Probes probes;
        if (!rc::probes(c,probes,tree,order)) return false;
        auto links=[&](auto connect) {
            for (const auto& d:c.devices) if (d.kind==Kind::C || d.kind==Kind::R) {
                int a=node(d.pin[0]), b=node(d.pin[1]);
                if (!fixed(a) && !fixed(b)) connect(a,b);
            }
        };
        // A current meter does not excite a passive one-port.
        // With zero initial charge the entire hanging block follows
        // its junction, so even an internal resistor reads exactly
        // zero. Protect both ends of every injection for this test.
        // A later trim can still transfer unobserved loads upstream.
        if (std::any_of(probes.begin(),probes.end(),[](const auto& p){return p.first.current;})) {
            auto driven=boundary;
            if (currents) for (const auto& d:c.devices) if (d.kind==Kind::I) {
                driven.pin[node(d.pin[0])]=true;
                driven.pin[node(d.pin[1])]=true;
            }
            driven.trim(links);
            for (auto& [p,_]:probes) if (p.current)
                std::erase_if(p.terms,[&](auto d){return driven.port[d.a]==driven.port[d.b];});
        }
        for (auto& [probe,_]:probes) {
            probe.pins([&](int a) {
                boundary.pin[a]=true;
                if (fixed(a)) return;
                if (probe.terminal<0) probe.terminal=a;
                else sets.join(probe.terminal,a);
            });
        }
        // Test the whole circuit for a DC return before trimming.
        // A coupling capacitor, including a grounded shunt, may turn
        // an otherwise invisible branch into a real load.
        boundary.trim(links);
        auto kept=[&](int i) { return boundary.port[i]==i; };
        vector<int> region(tree.size(),-1);
        int prescribed=-1;
        for (auto& item:probes) {
            // Only a measurement that spans components joins them.
            // Observing a pad voltage leaves its branches independent.
            int terminal=item.first.terminal;
            int& id=terminal<0 ? prescribed : region[sets.find(terminal)];
            if (id<0) {
                id=int(regions.size());
                regions.emplace_back();
            }
            regions[id].sensing|=item.first.current;
            regions[id].probes.push_back(std::move(item));
        }
        for (auto [p,i]:extra) if (kept(p) && kept(i)) {
            int id=region[sets.find(fixed(i) ? p : i)];
            if (id>=0) regions[id].meshed=meshed=true;
        }
        for (int i : order) {
            int id=region[sets.find(i)];
            if (id<0 || !kept(i)) continue;
            auto& nodes=regions[id].nodes;
            if (nodes.size()>=direct_limit) large=true;
            tree[i].local=int(nodes.size());
            nodes.push_back(i);
        }
        for (const auto& d : c.devices) if (d.kind==Kind::C || (meshed && d.kind==Kind::R)) {
            int a=node(d.pin[0]), b=node(d.pin[1]);
            if (!kept(a) || !kept(b)) continue;
            if (fixed(a)) std::swap(a,b);
            int id=region[sets.find(a)];
            if (id<0) continue;
            auto& r=regions[id];
            if (d.kind==Kind::R) {
                if (r.meshed) {
                    r.wires.push_back({tree[a].local,tree[b].local,fixed(b) ? b : -1,1/d.value});
                    if (r.sensing) r.resistance.push_back(d.value);
                }
                continue;
            }
            if (tree[b].drive) r.plates.emplace_back(r.caps.size(),b);
            r.caps.push_back({tree[a].local,tree[b].local,d.value});
        }
        // Prescribed currents inject on each side independently.
        // No return path through an ideal current source can feed a
        // voltage change back into the other component.
        if (currents) for (const auto& d:c.devices) if (d.kind==Kind::I) {
            int a=boundary.port[node(d.pin[0])], b=boundary.port[node(d.pin[1])];
            if (a==b) continue;
            int x=region[sets.find(a)], y=region[sets.find(b)];
            if (x>=0) regions[x].loads.push_back({tree[a].local,x==y ? tree[b].local : -1,&d});
            if (y>=0 && x!=y) regions[y].loads.push_back({-1,tree[b].local,&d});
        }
        for (auto& region:regions) {
            if ((region.sensing || region.nodes.size()>=rc::bulk) && !region.fold(tree)) return false;
            if (region.nodes.size()>262144) return false; // bound projection workspace
            active+=int(region.nodes.size());
        }
        return requested || active<free || large ||
               std::any_of(regions.begin(),regions.end(),[](const auto& r) { return !r.plates.empty(); });
    }
};

// Let B map the vector y of resistor drops divided by sqrt(R) to
// absolute node voltages. For a root edge the drop is measured from
// zero. B^-T B^-1 is G. In these coordinates the actual equations are
// M y' + y = f, M = B^T C B >= 0, f_root = source / sqrt(R_root).
// M can be singular. Its zero modes follow the input without a delay.
struct Modes : rc::Metric {
    const Region& group;
    const vector<Resistance>& tree;
    vector<int> rail, sources;
    // Parent-before-child indices in the local vector of drives.
    vector<std::pair<size_t,size_t>> ancestry;
    std::map<double,Row> levels;
    Row tau, path, defect;
    std::unique_ptr<rc::Workspace> workspace;
    size_t proposals_left=0;
    Matrix q, modes; // direct solve only, at most direct_limit rows

    Modes(const Region& r, const vector<Resistance>& t)
        : Metric(r.caps,int(r.nodes.size())),group(r),tree(t),rail(n),path(n) {}

    Row voltage(const Row& y) const {
        Row x(n);
        Metric::voltage(y,x);
        return x;
    }

    Row mass(const Row& v,const Row& plates={}) const {
        Row z(n);
        Metric::mass(v,z,plates.empty() ? nullptr : plates.data());
        return z;
    }

    Real roundoff() const {
        // The longest accumulation chain in the two sweeps for M.
        vector<int> additions(n);
        for (auto [a,b,c] : caps) {
            ++additions[a];
            if (b>=0) ++additions[b];
        }
        // With TwoSum the uncorrected tree depth enters only
        // at second order. Even n^2 * eps < 1e-7 at the node cap
        // in extended precision. Keep the capacitor fan-in term.
        if (long_tree()) return eps*(24+*std::max_element(additions.begin(),additions.end()));
        if (mesh) mesh->depth(additions);
        else {
            for (int p:parent) if (p>=0) ++additions[p];
            for (int i=0; i<n; ++i)
                additions[i]+=4+(parent[i]<0 ? 0 : additions[parent[i]]);
        }
        return residual_eps*(12+*std::max_element(additions.begin(),additions.end()));
    }

    // Bound the rounding in M u - tau u by applying the absolute
    // stencil to |u|. A large common time constant need not couple
    // at all to a fast differential mode.
    Real magnitude(Row u,Real tau) const {
        for (Real& x:u) x=std::abs(x);
        Row z(n);
        Metric::mass<true>(voltage(u),z);
        return norm(z)+tau*norm(u);
    }

    size_t slot(int s) const {
        return std::lower_bound(sources.begin(),sources.end(),s)-sources.begin();
    }

    // Sum the oriented drops, including the low part of each addition.
    // Do this separately for DC values and normalized ramp directions.
    // Differencing large absolute supply voltages can erase an edge.
    void accumulate(Row& v,size_t stride) const {
        if (ancestry.empty()) return;
        v.resize(2*stride);
        for (auto [i,p]:ancestry) {
            Real sum=v[i]+v[p];
            Real tail=v[stride+i]+v[stride+p]+remainder(v[i],v[p],sum);
            v[i]=sum+tail;
            v[stride+i]=remainder(sum,tail,v[i]);
        }
    }

    bool decompose() {
        if (group.meshed) {
            mesh=std::make_unique<rc::Mesh>();
            if (!mesh->build(n,group.wires,path)) return false;
            for (const auto& w:group.wires)
                if (w.rail>=0 && tree[w.rail].drive) sources.push_back(w.rail);
        } else for (int i=0; i<n; ++i) {
            const auto& t=tree[group.nodes[i]];
            parent[i]=tree[t.parent].local;
            rail[i]=t.rail;
            root_r[i]=1/std::sqrt(t.g);
            path[i]=1/t.g+(parent[i]<0 ? 0 : path[parent[i]]);
            if (parent[i]<0 && tree[t.rail].drive) sources.push_back(t.rail);
        }
        for (auto [_,s]:group.plates) sources.push_back(s);
        for (const auto& [probe,_]:group.probes)
            probe.pins([&](int pin){if (tree[pin].drive) sources.push_back(pin);});
        std::sort(sources.begin(),sources.end());
        sources.erase(std::unique(sources.begin(),sources.end()),sources.end());
        if (std::any_of(sources.begin(),sources.end(),[&](int i){return tree[i].upstream>=0;})) {
            // Only include ancestors of this observation region. Shared
            // ancestors contribute one breakpoint and one sum apiece.
            std::set<int> visited;
            vector<int> chain;
            for (int pad:sources) {
                for (int i=pad;i>=0 && visited.insert(i).second;i=tree[i].upstream)
                    if (tree[i].upstream>=0) chain.push_back(i);
                for (auto it=chain.rbegin();it!=chain.rend();++it)
                    ancestry.emplace_back(*it,tree[*it].upstream);
                chain.clear();
            }
            sources.assign(visited.begin(),visited.end());
            for (auto& [i,p]:ancestry) { i=slot(i); p=slot(p); }
        }
        if (!n || caps.empty() || n>direct_limit) return true;
        Real trace=0;
        q.assign(n,Row(n));
        modes.resize(n);
        tau.resize(n);
        defect.resize(n);
        Matrix m(n);
        for (int i=0; i<n; ++i) {
            Row unit(n);
            unit[i]=1;
            m[i]=mass(voltage(unit));
            trace+=m[i][i];
        }
        if (!(trace>0) || !std::isfinite(trace) || !diagonalize(m,q,eps*trace/n)) return false;
        Real rounding=roundoff();
        // Check against the original tree and capacitors, including
        // algebraic nodes. A negative numerical zero is charged to the
        // defect exactly as if it had been any other approximate mode.
        for (int i=0; i<n; ++i) {
            tau[i]=std::max(Real(0),m[i][i]);
            modes[i]=voltage(q[i]);
            Row r=Metric::residual(q[i],modes[i],tau[i]);
            defect[i]=(1+4*eps)*norm(r)+rounding*magnitude(q[i],tau[i]);
        }
        return true;
    }

    // For a unit ramp the DC path in drop coordinates is drive*t.
    // Prescribed plates inject h = B^T sum(C_plate * V_plate') at
    // the free terminals. The lag behind the DC path is forced by
    // J=M*drive-h. Project J, without inverting a possibly singular M.
    // A zero mode contributes no lag. Any unrepresented forcing remains
    // in the full-space residual, including a numerically tiny pole.
    struct Input {
        Row drive, plates, lag;
        const Row& seed() const { return plates.empty() ? drive : lag; }

        Real gain(Real coefficient,Real tau) const {
            if (plates.empty()) return coefficient;
            return tau>0 ? coefficient/tau : 0;
        }
    };

    // Keep the unrepresented forcing in the precision used to
    // check the modes. A rounded dot product can otherwise hide it.
    struct Missing {
        Row value, tail;
        explicit Missing(const Row& drive) : value(drive),tail(narrow ? drive.size() : 0) {}

        void remove(Real a,const Row& u) {
            for (size_t j=0; j<value.size(); ++j) {
                if constexpr (narrow) {
                    using Wide=detail::DoubleDouble;
                    Wide left=Wide(value[j],tail[j])-Wide(a)*Wide(u[j]);
                    value[j]=left.hi;
                    tail[j]=left.lo;
                } else value[j]-=a*u[j];
            }
        }
    };

    Real omitted(const Missing& missing,const Input& input) const {
        Row v;
        if constexpr (!narrow) v=voltage(missing.value);
        return (1+4*eps)*norm(Metric::residual(missing.value,v,0,input.plates,missing.tail));
    }

    // Evaluate a reduced trajectory in the full equations. For a unit
    // unbounded ramp the residual is
    //   M (drive - sum a_k u_k) - h + sum a_k (M u_k-tau_k u_k) (1-exp(-t/tau_k)).
    // This includes all missing directions, inexact shifted solves,
    // approximate eigenvectors and modes clamped to zero. A finite
    // ramp costs at most twice the bound divided by the ramp width.
    template<class Record>
    bool project(const Input& input,rc::Bound& error,int limit,Record record,
                 rc::Projection* keep=nullptr) {
        rc::Projection local;
        auto& proposal=keep ? *keep : local;
        if (!workspace) workspace=std::make_unique<rc::Workspace>(*this);
        if (!proposal.build(*workspace,input.seed(),limit)) return false;
        if (!proposals_left) workspace.reset();
        proposal.lift();
        tau=std::move(proposal.tau);
        const int m=int(tau.size());
        Row amplitude=rc::Projection::coordinates(proposal.basis,input.seed());
        Matrix residual(m);
        Missing missing(input.drive);
        // The slowest physical RC time is at most tr(B^T C B).
        // A capacitor contributes c ||B^T(e_a-e_b)||^2. Use the
        // terminal path bounds, with slack for scalar arithmetic.
        for (auto [a,b,c]:caps)
            error.slow+=Real(4)*c*(path[a]+(b<0 ? 0 : path[b]));
        // After a finite ramp the physical lag equals
        // exp(-age/M)(I-exp(-width/M)) J, J=M drive-h. Algebraic
        // directions contribute zero. Bound ||J|| without subtracting
        // driven plates, then add the projected arms individually.
        error.lag=error.slow*norm(input.drive);
        if (!input.plates.empty()) for (auto [k,s]:group.plates) {
            auto [a,b,c]=caps[k];
            error.lag+=Real(2)*c*std::sqrt(path[a])*std::abs(input.plates[k]);
        }
        int axis=0;
        Real largest=0;
        Real rounding=roundoff();
        for (int k=0; k<m; ++k) {
            auto& axis_k=proposal.basis[k];
            Row u(axis_k.begin(),axis_k.end());
            // Receiver modes are paired with each launch below.
            // Forward modes are consumed once by record().
            if (!keep) Vec().swap(axis_k);
            amplitude[k]=input.gain(amplitude[k],tau[k]);
            error.slow=std::max(error.slow,tau[k]);
            error.lag+=2*tau[k]*std::abs(amplitude[k])*norm(u);
            Row physical=voltage(u);
            record(k,amplitude[k],physical,u);
            auto& r=residual[k];
            r=Metric::residual(u,physical,tau[k]);
            missing.remove(amplitude[k],u);
            Real round=rounding*std::abs(amplitude[k])*magnitude(std::move(u),tau[k]);
            Real length=norm(r);
            if constexpr (narrow) round+=4*eps*length*std::abs(amplitude[k]);
            error.add(round,round);
            if (length>largest) {
                largest=length;
                axis=k;
            }
        }
        error.add(omitted(missing,input));
        if (!m) error.add(rounding*magnitude(missing.value,0));
        if (largest>0) {
            Row direction=residual[axis], beta(m);
            for (Real& x:direction) x/=largest;
            for (int k=0; k<m; ++k) {
                auto& r=residual[k];
                Real p=dot(direction,r);
                beta[k]=p*amplitude[k];
                for (int i=0; i<n; ++i) r[i]-=p*direction[i];
                error.column(std::abs(amplitude[k])*norm(r),tau[k]);
            }
            if (!rc::envelope(tau,beta,error)) return false;
        }
        error.value*=2;
        error.slope*=2;
        return std::isfinite(error.value) && std::isfinite(error.slope);
    }

    // The same source list serves the static solution, the launch
    // direction and its residual. Preserve the low word of prescribed
    // voltages as well as currents when a meter can magnify the drop.
    struct Excitation {
        const Modes& m;
        const Row* key=nullptr;
        double time=-1;
        const Row* dc=nullptr;

        rc::Probe::Potential voltage(int s) const {
            if (s<0 || !m.tree[s].drive) return {};
            if (!key && !dc) return {time<0 ? Real(0) : m.tree[s].voltage(s,time)};
            size_t i=m.slot(s);
            if (dc) return {(*dc)[i],(*dc)[i+m.sources.size()]};
            size_t tail=i+m.sources.size()+m.group.loads.size();
            return {(*key)[i],m.precise() && tail<key->size() ? (*key)[tail] : Real(0)};
        }

        Real operator()(int s) const {return voltage(s).high;}

        std::pair<Real,Real> current(size_t j) const {
            if (!key) {
                auto& d=*m.group.loads[j].source;
                return {d.source.at(time,d.value),0};
            }
            size_t i=m.sources.size()+j;
            size_t tail=i+m.group.loads.size()+(m.precise() ? m.sources.size() : 0);
            return {(*key)[i],tail<key->size() ? (*key)[tail] : Real(0)};
        }
    };

    bool precise() const { return group.sensing || !ancestry.empty(); }

    struct Correction { Row low; Real error=0; };

    // A volt at both ends of a pOhm contact can hide even a mA.
    // Solve again with the actual KCL defects as injections. Apply
    // the correction to the drop, never round it back onto the large
    // common voltage. For the remaining residual, a unit injection
    // with every pad fixed can deliver at most one ampere through
    // any resistor or into any pad (discrete maximum principle).
    Correction refine(Excitation at,const Row& step) const {
        Correction result;
        if (!precise()) return result;
        result.low.resize(n);
        for (int pass=0; pass<2; ++pass) {
            Row residual(n);
            rc::Injections rhs(residual);
            Real work=0;
            auto wire=[&](int a,int b,int root,Real g) {
                auto u=b>=0 ? rc::Probe::Potential{step[b],result.low[b]} : at.voltage(root);
                Real drop=(step[a]-u.high)+(result.low[a]-u.low);
                Real i=g*drop;
                rhs.add(a,-i);
                if (b>=0) rhs.add(b,i);
                work+=std::abs(i);
            };
            if (mesh) {
                for (auto w:group.wires) wire(w.a,w.b,w.rail,w.g);
            } else for (int a=0; a<n; ++a)
                wire(a,parent[a],rail[a],tree[group.nodes[a]].g);
            for (size_t j=0; j<group.loads.size(); ++j) {
                auto [a,b,d]=group.loads[j];
                auto [i,tail]=at.current(j);
                if (a>=0) {rhs.add(a,-i); rhs.add(a,-tail);}
                if (b>=0) {rhs.add(b,i); rhs.add(b,tail);}
            }
            if (!pass) {
                rhs.collect(*this);
                Metric::voltage(residual,result.low);
            } else {
                result.error=8*eps*work;
                for (int i=0; i<n; ++i) result.error+=std::abs(residual[i]+rhs.tail[i]);
            }
        }
        return result;
    }

    // The conductance term at a driven terminal is g*V. For a
    // resistor mesh the DC profile need not equal any single rail.
    Correction bias(Excitation at,Row& step,Row& drive) const {
        if (!mesh && group.loads.empty()) {
            Correction exact;
            if (precise() && (at.key || at.dc)) exact.low.resize(n);
            for (int i=0; i<n; ++i) {
                auto v=parent[i]>=0 ? rc::Probe::Potential{step[parent[i]],
                         exact.low.empty() ? Real(0) : exact.low[parent[i]]} : at.voltage(rail[i]);
                step[i]=v.high;
                if (!exact.low.empty()) exact.low[i]=v.low;
                if (parent[i]<0) drive[i]=step[i]/root_r[i];
            }
            return exact;
        }
        rc::Injections rhs(drive);
        if (mesh) {
            for (const auto& w:group.wires)
                if (w.rail>=0) rhs.add(w.a,w.g*at(w.rail));
        } else {
            for (int i=0; i<n; ++i) if (parent[i]<0)
                drive[i]=tree[group.nodes[i]].g*at(rail[i]);
        }
        for (size_t j=0; j<group.loads.size(); ++j) {
            auto [a,b,d]=group.loads[j];
            auto [i,tail]=at.current(j);
            if (a>=0) { rhs.add(a,-i); if (tail) rhs.add(a,-tail); }
            if (b>=0) { rhs.add(b,i); if (tail) rhs.add(b,tail); }
        }
        rhs.collect(*this);
        Metric::voltage(drive,step);
        return refine(at,step);
    }

    using Pins = const rc::Probe&;

    Real difference(Pins pins,const Row& x,Excitation known,const Row& low={}) const {
        return pins.read([&](int i) -> rc::Probe::Potential {
            if (int j=tree[i].local; j>=0) return {x[j],low.empty() ? Real(0) : low[j]};
            return known.voltage(i);
        });
    }

    std::map<double,Row> plateaus;
    Real dc(Pins pair,size_t probe,double t,Spectrum& state) {
        Excitation at{*this,nullptr,t};
        if (!ancestry.empty()) {
            auto [it,fresh]=levels.try_emplace(t);
            if (fresh) {
                for (int i:sources) it->second.push_back(tree[i].voltage(i,t));
                accumulate(it->second,sources.size());
            }
            at.dc=&it->second;
        }
        if (!mesh && group.loads.empty())
            return pair.read([&](int i){return at.voltage(tree[i].rail);});
        auto [it,fresh]=plateaus.try_emplace(t);
        if (fresh) {
            Row step(n),drive(n);
            auto correction=bias(at,step,drive);
            for (const auto& [pins,_]:group.probes)
                it->second.push_back(difference(pins,step,at,correction.low));
            it->second.push_back(correction.error);
        }
        if (pair.current) state.charge(it->second.back(),0);
        return it->second[probe];
    }

    // One spectrum per distinct input direction. Store weights only at
    // requested pins, then walk one probe history at a time. Additional
    // samples and opposite or repeated edges require no new projections.
    struct Block {
        Row poles, current_error;
        Matrix weights;
        rc::Bound error; // in y per unit slope
    };
    struct Segment { double start,end; int block; Real scale; };

    // Each direct mode's residual interpolates monotonically between
    // zero and its final value. Count its full variation plus any
    // missing initial forcing, including algebraic feedthrough.
    template<class Record>
    void direct(const Input& input,rc::Bound& error,Record record) const {
        Missing missing(input.drive);
        Row coefficients=rc::Projection::coordinates(q,input.seed());
        for (int k=0; k<n; ++k) {
            Real amplitude=input.gain(coefficients[k],tau[k]);
            record(k,amplitude,modes[k],q[k]);
            missing.remove(amplitude,q[k]);
            error.column(std::abs(amplitude)*defect[k],tau[k]);
        }
        error.add(omitted(missing,input));
        error.slope*=2; // two corners of the finite ramp
    }

    // Apply B^T to the signed observation. Injecting equal and
    // opposite currents before the transpose sweep cancels the shared
    // voltage path. In a tree only the measured resistor coordinate
    // survives. In a mesh the strongest pivot branch carries the
    // remainder, even if its relative weight rounded to one.
    Row sensor(Pins pins) const {
        Row result(n);
        rc::Injections rhs(result);
        for (auto [a,b,r]:pins.terms) if (a!=b) {
            Real g=1/r;
            if (int i=tree[a].local; i>=0) rhs.add(i,g);
            if (int i=tree[b].local; i>=0) rhs.add(i,-g);
        }
        rhs.collect(*this);
        return result;
    }

    struct Contact {
        vector<std::pair<int,Real>> terms;
        Real apply(const Row& u) const {
            Real sum=0,tail=0;
            for (auto [i,g]:terms) {
                Real v=g*u[i], next=sum+v;
                tail+=std::abs(v)>=std::abs(sum) ? (v-next)+sum : (sum-next)+v;
                sum=next;
            }
            return sum+tail;
        }
    };
    vector<Contact> contacts;

    bool contact_budget() const {
        if (!mesh) return true;
        size_t meters=std::count_if(group.probes.begin(),group.probes.end(),
                                    [](const auto& p){return p.first.current;});
        return meters*(n+mesh->spokes.size())<=64000000;
    }

    bool prepare_contacts() {
        if (!contact_budget()) return false;
        size_t terms=0;
        for (const auto& [pins,_]:group.probes) {
            auto& out=contacts.emplace_back();
            if (!pins.current) continue;
            // A tree resistor has its own normalized drop. Include
            // the signed fraction of each parallel device without
            // sweeping the whole tree once per ammeter.
            if (!mesh) {
                for (auto [a,b,r]:pins.terms) {
                    int i=tree[a].local,j=tree[b].local;
                    if (i==j) continue;
                    if (i>=0 && parent[i]==j) out.terms.emplace_back(i,root_r[i]/r);
                    else if (j>=0 && parent[j]==i) out.terms.emplace_back(j,-root_r[j]/r);
                    else return false;
                }
                terms+=out.terms.size();
                if (terms>3000000) return false;
                continue;
            }
            Row g=sensor(pins);
            for (int i=0; i<n; ++i) if (g[i]) {
                if (++terms>3000000) return false;
                out.terms.emplace_back(i,g[i]);
            }
        }
        return true;
    }

    bool response(const Row& direction,Block& block,int limit) {
        Excitation change{*this,&direction};
        Row step(n);
        Input input{Row(n),{},{}};
        auto correction=bias(change,step,input.drive);
        block.current_error.assign(group.probes.size(),correction.error);
        for (auto [k,s]:group.plates) if (Real v=change(s)) {
            if (input.plates.empty()) input.plates.resize(caps.size());
            input.plates[k]=v;
        }
        auto affine=[&] {
            for (const auto& [pins,_]:group.probes)
                block.weights.push_back({difference(pins,step,change,correction.low)});
            return true;
        };
        if (caps.empty() || (input.plates.empty() &&
            std::all_of(input.drive.begin(),input.drive.end(),[](Real v){return v==0;})))
            return affine();
        if (!input.plates.empty()) {
            // If both ends move together on every capacitor the DC
            // path already solves the transient. There is no Krylov
            // starting vector in that case.
            bool common=true;
            for (size_t k=0; k<caps.size(); ++k) {
                const auto& e=caps[k];
                if (step[e.a]!=(e.b<0 ? input.plates[k] : step[e.b])) {
                    common=false;
                    break;
                }
            }
            if (common) return affine();
            input.lag=mass(step,input.plates);
            Row scale=step, ports=input.plates, z(n);
            for (auto& v:scale) v=std::abs(v);
            for (auto& v:ports) v=std::abs(v);
            Metric::mass<true>(scale,z,ports.data());
            block.error.add(eps*(8*n+4*caps.size())*norm(z));
        }
        // Keep a voltage only at the requested pins. Projected modes
        // can be discarded once the full residual has been checked.
        auto record=[&](size_t k,Real amplitude,const Row& physical,const Row& u) {
            size_t p=0;
            for (const auto& [pins,_] : group.probes) {
                if (!k) block.weights.emplace_back(tau.size()+1);
                Real value=pins.current ? contacts[p].apply(u) :
                           difference(pins,physical,Excitation{*this});
                block.weights[p++][k]=-amplitude*value;
            }
        };
        if (n>direct_limit) {
            if (!project(input,block.error,limit,record)) return false;
            if (tau.empty()) return affine();
        } else {
            direct(input,block.error,record);
        }
        block.poles=tau;
        size_t p=0;
        for (const auto& [pins,_] : group.probes)
            block.weights[p++].back()=difference(pins,step,change,correction.low);
        return true;
    }

    // With many unrelated launches, transpose the question. A voltage
    // difference is g^T y for g=B^T(e_a-e_b), plus any prescribed rail.
    // Every function of M is symmetric, so g^T r(M) f = f^T r(M) g.
    // Project once at the probe and pair that response with each drive.
    // The same full-equation residual applies, now multiplied by ||f||.
    using Patterns = std::map<Row,int>;
    struct Launches {
        rc::PlateLift plates;
        Row gains, defect;
        Real spread=0;
    };
    bool reciprocal(Pins pins,const Patterns& patterns,Block& block,Launches& inputs,int limit) {
        Input input{sensor(pins),{},{}};
        rc::Projection proposal;
        block.current_error.resize(patterns.size());
        // A purely prescribed drop still has feedthrough. For example,
        // a folded path between pads can carry current without exciting
        // any local mode.
        Row amplitude;
        if (std::any_of(input.drive.begin(),input.drive.end(),[](Real v){return v!=0;})) {
            auto record=[&](int,Real a,const Row&,const Row&) { amplitude.push_back(a); };
            if (n>direct_limit) {
                if (!project(input,block.error,limit,record,&proposal)) return false;
            } else direct(input,block.error,record);
            block.poles=tau;
        }
        block.weights.resize(patterns.size());
        for (const auto& [direction,id]:patterns) {
            Excitation change{*this,&direction};
            Row step(n), drive(n);
            auto correction=bias(change,step,drive);
            block.current_error[id]=correction.error;
            auto& w=block.weights[id];
            w.resize(block.poles.size()+1);
            w.back()=difference(pins,step,change,correction.low);
            inputs.defect[id]=inputs.plates.apply(*this,group.plates,change,drive);
            inputs.gains[id]=norm(drive);
            if (!std::isfinite(inputs.defect[id]+inputs.gains[id])) return false;
            for (int i=0; i<n; ++i) if (drive[i])
                for (size_t k=0; k<block.poles.size(); ++k)
                    w[k]+=(n>direct_limit ? Real(proposal.basis[k][i]) : q[k][i])*drive[i];
            for (size_t k=0; k<block.poles.size(); ++k) w[k]*=-amplitude[k];
        }
        return true;
    }

    Real readout_gain(Pins pins) const {
        // The squared norm of the state error is the sum of
        // g*(error drop)^2 over all resistors. The square of a
        // contact-current error is at most this energy times
        // the incident conductance by Cauchy-Schwarz. This also
        // holds for the observed fraction of a parallel bundle.
        Real gain=0;
        if (pins.current) {
            for (auto [a,b,r]:pins.terms) if (a!=b) gain+=1/std::abs(r);
            gain=std::sqrt(gain);
        } else pins.pins([&](int i){
            if (int j=tree[i].local; j>=0) gain+=std::sqrt(path[j]);
        });
        return gain;
    }

    // A simultaneous read across the layout needs one state at each
    // distinct time. Keep the ordinary continuous trajectory for every
    // other measurement, including a trace with point measurements.
    bool snapshots(const Circuit& c,Timeline& timeline,const vector<Segment>& segments,
                   const Patterns& patterns,size_t max_times,size_t& count) {
        struct Reading { size_t probe,index; Real value=0,error=0; };
        struct Batch { vector<Reading> checks; Row increment, variation; };
        std::map<double,Batch> jobs;
        const size_t limit=std::min<size_t>({8,group.probes.size()/4,max_times});
        for (size_t p=0;p<group.probes.size();++p) {
            for (size_t i:group.probes[p].second) {
                const auto& q=c.queries[i];
                if (q.metric!=mirch::Metric::Value || timeline.sampled(i)) return false;
                jobs[q.at].checks.push_back({p,i});
                if (jobs.size()>limit) return false;
            }
        }
        // In a forest driven only through fixed pads the DC
        // voltage at every tap is its rail voltage. The normalized
        // drive has support only at the roots. Avoid constructing a
        // full state per launch or pairing every launch with every tap.
        bool pads=!mesh && group.loads.empty() && group.plates.empty();
        if (pads && group.sensing) for (const auto& [p,_]:group.probes) if (p.current)
            for (auto [a,b,r]:p.terms) if (tree[a].rail!=tree[b].rail) pads=false;
        vector<int> roots;
        if (pads) {
            for (int i=0;i<n;++i) if (parent[i]<0 && tree[rail[i]].drive) roots.push_back(i);
        }
        if (patterns.size()*(pads ? roots.size() : size_t(n))>32000000) return false;
        for (auto& [t,batch]:jobs) {
            batch.increment.resize(patterns.size());
            batch.variation.resize(patterns.size());
            for (auto [start,end,id,slope]:segments) if (id>=0 && start<t) {
                Real v=slope*(Real(std::min(t,end))-start);
                batch.increment[id]+=v;
                batch.variation[id]+=std::abs(v);
            }
            if (pads) {
                // Sum increments separately from the initial bias.
                // Rounding each absolute rail at t before taking a
                // differential reading can erase a small signal.
                Row move(sources.size()),span(sources.size());
                for (const auto& [direction,id]:patterns)
                    for (size_t k=0;k<sources.size();++k) {
                        move[k]+=batch.increment[id]*direction[k];
                        span[k]+=batch.variation[id]*std::abs(direction[k]);
                    }
                Excitation change{*this,&move}, variation{*this,&span};
                for (auto& r:batch.checks) {
                    const auto& probe=group.probes[r.probe].first;
                    if (probe.current) continue; // no DC drop within one rail
                    auto [a,b,_]=probe.terms.front();
                    int u=tree[a].rail,v=tree[b].rail;
                    r.value=change(u)-change(v);
                    r.error=eps*(4+segments.size()+patterns.size())*(variation(u)+variation(v));
                }
            }
        }
        // A mesh can have a long elimination path for each meter.
        // When storing all the adjoint rows costs too much, use the
        // shared nodal field and charge for cancellation explicitly.
        vector<int> depth;
        if (group.sensing && !prepare_contacts()) {
            if (!mesh) return false;
            contacts.clear();
            depth.assign(n,0);
            mesh->depth(depth);
        }
        rc::PlateLift plates;
        if (!plates.build(*this,group.plates)) return false;
        rc::Snapshot solve(*this,patterns.size());
        for (const auto& [direction,id]:patterns) {
            Excitation change{*this,&direction};
            if (pads) {
                auto drive=[&](int i){return change(rail[i])/root_r[i];};
                if (!solve.add(id,roots,drive,0)) return false;
                continue;
            }
            Row step(n),drive(n);
            auto correction=bias(change,step,drive);
            // The instantaneous DC profile and the lag have distinct
            // drives when an outside capacitor plate moves.
            for (auto& [t,batch]:jobs) if (Real span=batch.variation[id])
                for (auto& r:batch.checks) {
                    const auto& probe=group.probes[r.probe].first;
                    Real gain=difference(probe,step,change,correction.low);
                    Real term=batch.increment[id]*gain;
                    r.error+=eps*(std::abs(r.value)+(4+segments.size())*span*std::abs(gain));
                    if (probe.current) r.error+=span*correction.error;
                    r.value+=term;
                }
            Real defect=plates.apply(*this,group.plates,change,drive);
            if (!solve.add(id,drive,defect)) return false;
        }
        Real rounding=roundoff();
        for (auto& [t,batch]:jobs) {
            Row lag;
            Real error=solve.solve(segments,t,rounding,lag);
            if (!std::isfinite(error)) return false;
            Row x=voltage(lag),uncertainty;
            if (!depth.empty()) {
                // B has nonnegative entries. B |lag| bounds the
                // absolute work at each terminal. Include the longest
                // rounded path and the final drop and division.
                Row magnitude=lag;
                for (auto& v:magnitude) v=std::abs(v);
                uncertainty=voltage(magnitude);
                for (int i=0;i<n;++i) uncertainty[i]*=2*eps*(8+depth[i]);
            }
            for (auto& r:batch.checks) {
                const auto& probe=group.probes[r.probe].first;
                Spectrum state;
                Real before=dc(probe,r.probe,0,state);
                Real drop;
                if (probe.current && depth.empty()) drop=contacts[r.probe].apply(lag);
                else {
                    drop=difference(probe,x,Excitation{*this});
                    if (probe.current) for (auto [a,b,resistance]:probe.terms) {
                        if (int j=tree[a].local;j>=0) r.error+=uncertainty[j]/std::abs(resistance);
                        if (int j=tree[b].local;j>=0) r.error+=uncertainty[j]/std::abs(resistance);
                    }
                }
                r.value=before+(r.value-drop);
                Real tol=c.opt.atol*(probe.current ? 1e-3L : 1);
                state.charge(r.error+error*readout_gain(probe)+
                             4*eps*(std::abs(before)+std::abs(drop)+std::abs(r.value)),0);
                if (!std::isfinite(r.value) || !state.within(tol)) return false;
            }
        }
        // Nothing is published until all readouts pass the checks.
        for (const auto& [t,batch]:jobs) for (auto& r:batch.checks) {
            Spectrum state;
            state.constant=r.value;
            if (!timeline.record(r.index,state,t,t)) return false;
        }
        count+=jobs.size();
        return true;
    }

    bool run(const Circuit& c,Timeline& timeline,int& order,bool& reversed,size_t& count) {
        if (!decompose()) return false;
        vector<Segment> segments;
        Patterns patterns;
        // No later source change can affect a completed observation.
        // Validate the schedule through stop in bind(), but do not build
        // projections for unused future edges.
        double stop=0;
        for (const auto& [_,indices]:group.probes) stop=std::max(stop,timeline.horizon(indices));
        // Many independent launches can have interleaved knots.
        // Allow more in a shared snapshot, where no receiver
        // history is required. Bound the work to scan the sources.
        const size_t outputs=group.probes.size();
        size_t max_segments=256;
        if (n>direct_limit && outputs>=8 && !caps.empty())
            max_segments=std::clamp<size_t>(8000000/(1+sources.size()+group.loads.size()),256,4096);
        for (double start=0; start<stop;) {
            if (segments.size()>=max_segments ||
                (!ancestry.empty() && (1+segments.size())*sources.size()>8000000)) return false;
            double end=stop;
            for (int s:sources) end=std::min(end,tree[s].drive->source.next(start));
            for (const auto& load:group.loads) end=std::min(end,load.source->source.next(start));
            if (!(end>start)) return false;
            // Differencing rounded absolute voltages at unrelated knots
            // can turn equal slopes into a differential pulse.
            DrivePattern pattern;
            for (int rail_id:sources) {
                const auto& d=*tree[rail_id].drive;
                pattern.add(d,start,rail_id==d.pin[0] ? 1 : -1);
            }
            for (const auto& load:group.loads) pattern.add(*load.source,start,1);
            if (!std::isfinite(pattern.scale)) return false;
            int id=-1;
            if (pattern.scale) {
                Row key=precise() ? pattern.current_direction(0) :
                        group.loads.empty() ? pattern.direction() : pattern.current_direction(sources.size());
                accumulate(key,sources.size()+group.loads.size());
                if (!std::isfinite(pattern.scale) || !pattern.scale ||
                    !std::all_of(key.begin(),key.end(),[](Real x){return std::isfinite(x);}))
                    return false;
                auto [it,fresh]=patterns.try_emplace(std::move(key),int(patterns.size()));
                id=it->second;
                if (fresh && patterns.size()*it->first.size()>8000000) return false;
            }
            segments.push_back({start,end,id,pattern.scale});
            start=end;
        }

        // Project on the smaller side of a many-to-many request.
        // Bound actual space and work instead of limiting the number
        // of pads. A reciprocal block lives for just one receiver.
        bool many=!caps.empty() && patterns.size()>4;
        bool dual=many && (outputs<=4 || (n>direct_limit && outputs<=patterns.size()));
        size_t proposals=dual ? outputs : patterns.size();
        bool dynamic=!caps.empty() && !patterns.empty();
        bool meters=dynamic && group.sensing && !dual;
        bool over_budget=segments.size()>256 || outputs*(segments.size()+1)>4000000 ||
            (n>direct_limit && dynamic && proposals*n>4*262144) ||
            (!dual && std::min(n,rc::max_order)*outputs*patterns.size()>4000000) ||
            (meters && !contact_budget());
        // A common clock may have only one input direction. For
        // a single read across most of a large network, avoid
        // projecting a full history onto every tap. Try more times
        // if those histories would exceed the work limits anyway.
        bool dense=n>=rc::bulk && 2*outputs>=size_t(n);
        if (dynamic && n>direct_limit && outputs>=8 && (dense || many || over_budget)) {
            size_t times=over_budget ? 8 : std::max<size_t>(1,patterns.size()/3);
            if (snapshots(c,timeline,segments,patterns,times,count)) return true;
            contacts.clear();
        }
        if (over_budget || (meters && !prepare_contacts())) return false;
        // On large regions the basis and full-space checks dominate
        // time and memory. Try a smaller proposal first. The error
        // and measurement tests are identical at both orders.
        // A receiver projection has to control the variation over
        // many launches. Use its full order from the start.
        if (n>=rc::bulk && !dual && dynamic) {
            if (evaluate(c,timeline,segments,patterns,dual,56,order,reversed)) return true;
            for (const auto& [_,indices]:group.probes)
                for (size_t i:indices) timeline.reset(i);
        }
        return evaluate(c,timeline,segments,patterns,dual,
                        dual ? rc::receiver_order : rc::max_order,order,reversed);
    }

    bool evaluate(const Circuit& c,Timeline& timeline,const vector<Segment>& segments,
                  const Patterns& patterns,bool dual,int limit,int& order,bool& reversed) {
        vector<Block> blocks;
        proposals_left=dual ? group.probes.size() : patterns.size();
        Launches inputs;
        if (dual) {
            if (!inputs.plates.build(*this,group.plates)) return false;
            inputs.gains.resize(patterns.size());
            inputs.defect.resize(patterns.size());
        } else {
            blocks.resize(patterns.size());
            for (const auto& [direction,id]:patterns) {
                --proposals_left;
                if (!response(direction,blocks[id],limit)) return false;
            }
        }
        size_t p=0;
        for (const auto& [pins,indices] : group.probes) {
            Block receiver;
            if (dual) {
                --proposals_left;
                if (!reciprocal(pins,patterns,receiver,inputs,limit)) return false;
                if (n>direct_limit) order=std::max(order,int(receiver.poles.size()));
                // In an orthogonal eigenbasis of M each channel filters
                // the reciprocal residual by a kernel of unit L1 norm.
                // Its step error therefore has L1 <= the variation of the
                // unbounded ramp residual in that channel. Pair with the
                // channel's maximum drive slope and sum by Cauchy-Schwarz.
                // Each coordinate maximum squared is at most the sum of
                // squares over distinct directions. Orthogonality then
                // gives this basis-independent bound, even for a singular M.
                Row rates(patterns.size());
                for (auto [start,end,id,scale]:segments) if (id>=0)
                    rates[id]=std::max(rates[id],std::abs(scale)*inputs.gains[id]);
                inputs.spread=norm(rates);
                if (!std::isfinite(inputs.spread)) return false;
            }
            Real gain=readout_gain(pins);
            Real tolerance=c.opt.atol*(pins.current ? 1e-3L : 1);
            Real remaining=dual ? receiver.error.variation*inputs.spread : infinity;
            Spectrum state;
            state.constant=dc(pins,p,0,state);
            if (!state.within(tolerance)) return false;
            const double last=timeline.horizon(indices);
            if (last==0) {
                for (size_t j:indices)
                    if (!timeline.record(j,state,0,0)) return false;
                ++p;
                continue;
            }
            vector<Spectrum> changes(patterns.size());
            for (size_t j=0; j<patterns.size(); ++j) {
                const auto& z=dual ? receiver : blocks[j];
                auto& change=changes[j];
                const auto& w=z.weights[dual ? j : p];
                change.constant=w.back();
                Real initial=w.back();
                for (size_t k=0; k<z.poles.size(); ++k) if (z.poles[k]>0) {
                    initial+=w[k];
                    change.add(1/z.poles[k],w[k]);
                }
                if (!change.finish(initial,pins.current ? z.current_error[dual ? j : p] : 0)) return false;
            }
            for (auto [start,end,id,scale]:segments) {
                if (start>=last) break;
                Real width=Real(end)-start;
                if (id<0) {
                    // Only the decaying terms depend on the route to
                    // this plateau. Recover its exact static baseline.
                    state.advance(nullptr,0,width);
                    state.constant=dc(pins,p,start,state);
                } else {
                    const auto& err=(dual ? receiver : blocks[id]).error;
                    Real factor=(dual ? inputs.gains[id] : gain)*std::abs(scale);
                    double first=timeline.first(indices,start);
                    state.advance(&changes[id],scale*width,width,Real(first)-end);
                    Real bound=err.after(width,Real(first)-end);
                    // Take the smaller of the cumulative segment
                    // estimates and the bound for the whole schedule.
                    Real increment=std::min(factor*bound,remaining);
                    Real plate=dual ? gain*std::abs(scale)*inputs.defect[id] : 0;
                    state.charge(increment+plate,factor*err.slope+plate);
                    remaining-=increment;
                }
                if (!state.within(tolerance)) return false;
                for (size_t j:indices)
                    if (!timeline.record(j,state,start,end)) return false;
            }
            if (limit<rc::max_order)
                for (size_t j:indices) if (timeline.uncertain(j)) return false;
            ++p;
        }
        if (n>direct_limit)
            for (const auto& b:blocks) order=std::max(order,int(b.poles.size()));
        reversed|=dual;
        return true;
    }
};
} // namespace

bool forest(const Circuit& c, Results& results, Stats& stats, bool requested, Samples* samples) {
    Forest top;
    if (!top.bind(c,requested)) return false;
    Timeline timeline(c,samples);
    int order=0;
    bool reversed=false;
    size_t count=0;
    for (auto& group : top.regions)
        if (!Modes(group,top.tree).run(c,timeline,order,reversed,count)) return false;
    if (!timeline.finish(results)) return false;
    stats.method=top.meshed ? (order ? "rc-mesh-krylov" : "rc-mesh") :
                              (order ? "rc-krylov" : "rc-forest");
    if (count) stats.method="rc-snapshot";
    stats.active_states=top.active;
    stats.dispatch=string(top.meshed ? "Passive RC meshes" : "Passive RC trees")+
                   " behind ideal drives. Retained "+
                   std::to_string(top.active)+" of "+std::to_string(top.free)+" free nodes.";
    if (count) stats.dispatch+=" Shared "+std::to_string(count)+
        " point-in-time RC evaluations across receiver probes.";
    if (order) stats.dispatch+=" Checked up to "+std::to_string(order)+
        (reversed ? " projected modes using reciprocity at receiver probes." : " projected modes per input.");
    else if (reversed) stats.dispatch+=" Used reciprocity at receiver probes.";
    return true;
}
} // namespace mirch::extraction
