#include "cli.hpp"
#include "fault_net.hpp"
#include "frontend.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <map>
#include <set>

namespace mirch::faults {
namespace {

// Endpoints index Graph::nodes (0 is ground). Coordinates are resistances
// along the declared path, with each segment oriented toward the next.
struct Span {
    int id, a, b;
    double r;
    Band start;
};

vector<Span> route(const BoundCase& data, const Graph& g, const string& names) {
    std::map<string,int> index;
    for (int k=0; k<int(g.edges.size()); ++k) index.emplace(data.key(g.edges[k].d.name),k);
    vector<Span> path;
    Band start;
    std::set<int> used;
    for (size_t next=0;;) {
        auto comma = names.find(',',next);
        string name = names.substr(next,comma-next);
        auto found = index.find(data.key(name));
        if (found == index.end())
            throw Error("E_FAULT_WIRE", "missing wire resistor '"+name+"'");
        int id = found->second;
        const auto& edge = g.edges[id];
        Span s{id,edge.d.pin[0]+1,edge.d.pin[1]+1,edge.r,start};
        if (!used.insert(id).second || s.a == s.b)
            throw Error("E_FAULT_WIRE", name+" repeated or shorted wire segment");
        if (!path.empty()) {
            auto& prev = path.back();
            bool left = prev.a == s.a || prev.a == s.b;
            bool right = prev.b == s.a || prev.b == s.b;
            if (left == right || (left && path.size() > 1))
                throw Error("E_FAULT_WIRE", name+" must continue the wire through one shared terminal");
            if (left) std::swap(prev.a,prev.b);
            if (prev.b == s.b) std::swap(s.a,s.b);
        }
        path.push_back(s);
        start = start + s.r;
        if (comma == string::npos) break;
        next = comma + 1;
    }
    finite(start.hi);
    return path;
}

struct Tap {
    Span s;
    double left, right;
    int endpoint() const { return left == 0 ? s.a : right == 0 ? s.b : -1; }
};

// Choose the two resistances for a realizable witness. Round only the
// larger part; by Sterbenz's lemma the complementary subtraction is exact.
// The certified search upper bound still covers every real position.
Tap split(Span s, Real t) {
    if (t <= 0) return {s,0,s.r};
    if (t >= 1) return {s,s.r,0};
    double larger = double(std::max(t,1-t)*s.r);
    double smaller = s.r-larger;
    return t < 0.5L ? Tap{s,smaller,larger} : Tap{s,larger,smaller};
}

class Wires {
    const Circuit& c;
    Graph g;
    Stats stats;
    Solver base;
    Real limit;
    Band nominal, margin, scale;
    vector<Band> x, z;
    std::map<std::pair<int,int>,Band> cache;
    long long solves = 0, pairs = 0, checked = 0, curves = 0;
    Real lower = 0, upper = 0, skipped = 0;
    Tap first{}, second{};
    Band witness, bad, safe;
    double strong = 0, weak = 0;
    bool verified = false;

    Band resistance(int a, int b) {
        int i=g.nodes[a].p, j=g.nodes[b].p;
        if (i == j) return 0;
        if (i > j) std::swap(i,j);
        if (auto f=cache.find({i,j}); f!=cache.end()) return f->second;
        ++solves;
        Band r = base.resistance_range({i,j,0});
        r.hi = std::min(r.hi, up(g.length[i]+g.length[j]));
        if (r.lo > r.hi) throw Error("E_FAULT_CONDITION", "inconsistent port resistance bounds");
        if (cache.size() > 8*g.nodes.size()) cache.clear();
        cache.emplace(std::pair{i,j},r);
        return r;
    }

    Band product(int i, int j) const {
        return (x[i]-x[j])*(z[i]-z[j])*scale;
    }

    // With a fixed contact at k, both the forward voltage x and adjoint
    // voltage z interpolate linearly. Effective resistance to k is
    // (1-t)r_ak + t r_bk + t(1-t)(R-r_ab). Thus the critical bridge
    // resistance is a quadratic q(t) = (1-t) A + t B - t(1-t) C.
    void curve(Span s, Tap fixed, bool reverse) {
        ++curves;
        int k = fixed.endpoint();
        Band a = product(s.a,k)-resistance(s.a,k);
        Band b = product(s.b,k)-resistance(s.b,k);
        Band c2 = product(s.a,s.b)+(Band(s.r)-resistance(s.a,s.b));
        auto test = [&](Real t) {
            Tap p = split(s,t);
            Band u = Band(p.left)/s.r, v = Band(p.right)/s.r;
            Band f = v*a+u*b-u*v*c2;
            if (f.lo > lower) {
                witness = f;
                lower = f.lo;
                first = reverse ? fixed : p;
                second = reverse ? p : fixed;
            }
        };
        test(0);
        test(1);
        upper = std::max({upper,a.hi,b.hi});
        // Pointwise upper envelope q_hi uses the adverse endpoint and
        // curvature bounds. If concave, a tangent anywhere bounds it on
        // [0,1], even when the estimated vertex suffers cancellation.
        if (c2.lo < 0) {
            Band A = a.hi, B = b.hi, C = c2.lo;
            Real t = std::clamp((b.hi-a.hi-c2.lo)/(-2*c2.lo),Real(0),Real(1));
            Band u=t, v=Band(1)-u;
            Band q = v*A+u*B-u*v*C;
            Band derivative = B-A-C+2*u*C;
            upper = std::max(upper, (q+derivative*Band(-t,v.hi)).hi);
            test(t);
        }
    }

    Real bound(Span a, Span b) const {
        auto range = [](Span s, const vector<Band>& v) {
            return Band(std::min(v[s.a].lo,v[s.b].lo),std::max(v[s.a].hi,v[s.b].hi));
        };
        Band dx = range(a,x)-range(b,x), dz = range(a,z)-range(b,z);
        if ((dx*dz).hi <= 0 || dx.mag() <= margin.lo) return 0;
        // Reciprocity and the maximum principle give |dz| <= r.
        return up(dz.mag()*up(up(dx.mag()/margin.lo)-1));
    }

    Band rebuild(double r) {
        Circuit edited = c;
        auto contact = [&](Tap p) -> int {
            if (p.endpoint() >= 0) return p.endpoint()-1;
            int node = edited.nodes++;
            auto& wire = edited.devices[&g.edges[p.s.id].d-c.devices.data()];
            wire.pin[0] = p.s.a-1;
            wire.pin[1] = node;
            wire.value = p.left;
            Device tail;
            tail.name = wire.name+"#tail";
            tail.pin[0] = node;
            tail.pin[1] = p.s.b-1;
            tail.value = p.right;
            edited.devices.push_back(tail);
            return node;
        };
        Device fault;
        fault.name = "R#bridge";
        fault.pin[0] = contact(first);
        fault.pin[1] = contact(second);
        fault.value = r;
        edited.devices.push_back(fault);
        Graph network(edited);
        Solver fresh(network,stats);
        auto v = fresh.solve();
        return fresh.voltage(v,fresh.solve(&network.probe));
    }

    void verify() {
        finite(upper);
        if (lower <= 0) return;
        for (Real radius : {0.01L,0.5L}) {
            strong = double(lower*(1-radius));
            weak = double(upper*(1+radius));
            if (!(strong > 0 && strong < lower && std::isfinite(weak) && weak > upper))
                throw Error("E_FAULT_RANGE", "wire bridge threshold out of range");
            bad = rebuild(strong);
            safe = rebuild(weak);
            if (bad.lo > limit || safe.hi < limit)
                throw Error("E_FAULT_VERIFY", "wire threshold disagrees with full edited solves");
            if (bad.hi < limit && safe.lo > limit) {
                verified = true;
                return;
            }
        }
    }

public:
    Wires(const Circuit& circuit, double minimum)
        : c(circuit), g(c), base(g,stats), limit(minimum) {}

    void run(const BoundCase& data, const vector<string>& paths, const string& to, bool scan) {
        if (c.has_parallel) throw Error("E_FAULT_WIRE", "expand .parallel before selecting physical wire sites");
        auto left = route(data,g,paths[0]);
        vector<Span> right;
        if (paths.size() == 2) right = route(data,g,paths[1]);
        else {
            int node = data.node(to)+1; // graph includes ground at 0
            right.push_back({-1,node,node,0,0});
        }
        g.bypasses();
        auto forward = base.solve();
        auto adjoint = base.solve(&g.probe);
        nominal = base.voltage(forward,adjoint);
        finite(nominal.mag());
        margin = nominal-limit;
        if (margin.lo <= 0) return;
        scale = {down(1/margin.hi),up(1/margin.lo)};
        for (const auto& node : g.nodes) {
            Real path = g.length[node.p];
            x.push_back((node.drop(forward.x)+node.offset).widen(path ? up(path*forward.error) : 0));
            z.push_back(node.drop(adjoint.x).widen(path ? up(path*adjoint.error) : 0));
        }

        // For two distinct spans r(t,u) is concave. Its quadratic part
        // is the minimum energy of routing endpoint currents dt, du
        // minus R dt^2 + S du^2; routing through the two spans directly
        // proves it nonpositive. On any line of constant dx the product
        // dx*dz is affine. The score is convex on that line, hence some
        // boundary point attains the maximum. For two taps on one span,
        // score = d^2 score(0,1) - R d(1-d), d = |t-u|, also covered.
        for (Span a : left) for (Span b : right) {
            ++pairs;
            if (!scan) {
                Real cap = bound(a,b);
                if (cap <= lower) {
                    skipped = std::max(skipped,cap);
                    continue;
                }
            }
            ++checked;
            curve(a,split(b,0),false);
            if (b.id >= 0) {
                curve(a,split(b,1),false);
                curve(b,split(a,0),true);
                curve(b,split(a,1),true);
            }
        }
        verify();
    }

    bool report(Clock::time_point start) const {
        string decision = nominal.hi < limit ? "already_below_limit" :
                          margin.lo <= 0 ? "unresolved_margin" :
                          upper <= 0 ? "no_destructive_bridge" :
                          !verified || upper-lower > 2e-8L*upper ? "unresolved_threshold" : "ok";
        bool ok = decision == "ok";
        auto node = [&](int k) { return json(k ? c.names[k-1] : "0"); };
        std::ostringstream out;
        auto site = [&](Tap p) {
            if (p.s.id < 0) {
                out << R"({"node":)" << node(p.s.a) << "}";
                return;
            }
            out << R"({"segment":)" << json(g.edges[p.s.id].d.name)
                << R"(,"from":)" << node(p.s.a) << R"(,"to":)" << node(p.s.b)
                << R"(,"split_ohm":[)" << p.left << ',' << p.right << ']'
                << R"(,"path_ohm":)" << interval(p.s.start+p.left) << '}';
        };
        out << std::setprecision(17) << R"({"case":"default","solve":"ok","status":)"
            << json(ok ? "ok" : "incomplete") << R"(,"results":{)" << json(c.queries[0].name)
            << R"(:{"unit":"V","status":)" << json(decision);
        if (ok) out << R"(,"value":)" << bad.mid();
        out << R"(}},"fault":{"edit":"bridge","scope":"continuous_wires","minimum_V":)" << limit
            << R"(,"nominal_V":)" << nominal.mid() << R"(,"nominal_range_V":)" << interval(nominal)
            << R"(,"segment_pairs":)" << pairs;
        if (margin.lo > 0)
            out << R"(,"critical_ohm":)" << interval({lower,upper});
        if (lower > 0) {
            out << R"(,"witness":[)";
            site(first);
            out << ',';
            site(second);
            out << R"(],"witness_critical_ohm":)" << interval(witness);
        }
        if (verified)
            out << R"(,"fail_ohm":)" << strong << R"(,"fail_range_V":)" << interval(bad)
                << R"(,"pass_ohm":)" << weak << R"(,"pass_range_V":)" << interval(safe);
        double elapsed = std::chrono::duration<double>(Clock::now()-start).count();
        out << R"(},"stats":{"method":"bridge_wire","checked":)" << checked
            << R"(,"pruned":)" << pairs-checked << R"(,"max_pruned_ohm":)" << outward(skipped,infinity)
            << R"(,"curves":)" << curves << R"(,"leverage_solves":)" << solves
            << R"(,"solves":)" << stats.solves << R"(,"factors":)" << stats.factors
            << R"(,"worst_backward_error":)" << stats.worst_backward_error
            << R"(,"seconds":)" << elapsed << "}}\n";
        std::cout << out.str();
        return ok;
    }
};
} // namespace

bool wire(const BoundCase& data, double limit, const vector<string>& paths, const string& to,
          bool scan, Clock::time_point start) {
    Wires search(data.circuit(),limit);
    search.run(data,paths,to,scan);
    return search.report(start);
}

} // namespace mirch::faults
