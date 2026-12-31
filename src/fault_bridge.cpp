#include "cli.hpp"
#include "fault_net.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>

namespace mirch::faults {
namespace {

// Adding a resistor B across u moves the output down by
//   (u' x)(u' z) / (B + r_u).
// The weakest damaging connection maximizes (u' x)(u' z)/margin - r_u.
// Search unordered pairs of physical nodes, including prescribed rails.
struct Box {
    int first, stop;
    int group = -1; // -1 when the box spans multiple free potentials
    int left = -1, right = -1;
    Band x, z;
    long long size() const { return stop-first; }
};
struct Pair {
    int a, b;
    Real ceiling;
};
struct Witness {
    int i, j;
    Band threshold;
};

class Inverse {
    Graph g;
    Stats stats;
    Solver base;
    Real limit;
    Band nominal, margin;
    bool scan, fresh;
    Vec response;
    int projected = 0;
    vector<int> order;
    vector<Band> x, z;
    vector<Box> boxes;
    vector<Witness> plausible;
    Real lower = 0, upper = 0, skipped = 0;
    long long pairs = 0, checked = 0, pruned = 0, blocks = 0, solves = 0;
    int best = -1, contenders = 0;
    double strong = 0, weak = 0;
    Band bad, safe;
    bool verified = false;

    int build(int first, int stop, bool split_x = true) {
        int k = int(boxes.size());
        Box b{first,stop,-1,-1,-1, x[order[first]], z[order[first]]};
        b.group = g.nodes[order[first]].p;
        for (int i = first+1; i < stop; ++i) {
            int j = order[i];
            if (g.nodes[j].p != b.group) b.group = -1;
            b.x.lo = std::min(b.x.lo,x[j].lo);
            b.x.hi = std::max(b.x.hi,x[j].hi);
            b.z.lo = std::min(b.z.lo,z[j].lo);
            b.z.hi = std::max(b.z.hi,z[j].hi);
        }
        boxes.push_back(b);
        if (stop-first > 1) {
            int mid = first+(stop-first)/2;
            const auto& key = split_x ? x : z;
            std::nth_element(order.begin()+first,order.begin()+mid,order.begin()+stop,
                             [&](int i, int j) { return key[i].mid() < key[j].mid(); });
            boxes[k].left = build(first,mid,!split_x);
            boxes[k].right = build(mid,stop,!split_x);
        }
        return k;
    }

    Pair bound(int a, int b) const {
        const Box& p = boxes[a];
        const Box& n = boxes[b];
        if (p.group >= 0 && p.group == n.group) return {a,b,0};
        Band dx = p.x-n.x, dz = p.z-n.z;
        if ((dx*dz).hi <= 0 || dx.mag() <= margin.lo) return {a,b,0};
        // Reciprocity and the maximum principle imply |u' z| <= r_u.
        Real ceiling = up(dz.mag()*up(up(dx.mag()/margin.lo)-1));
        return {a,b,ceiling};
    }

    void leaf(int i, int j) {
        ++checked;
        int p = g.nodes[i].p, n = g.nodes[j].p;
        if (p == n) return;
        Band product = (x[i]-x[j])*(z[i]-z[j]);
        if (!scan && product.hi <= 0) return;
        ++solves;
        Vec column;
        Band r = base.resistance_range({p,n,0},&column);
        r.hi = std::min(r.hi, up(g.length[p]+g.length[n]));
        if (r.lo > r.hi) throw Error("E_FAULT_CONDITION", "inconsistent port resistance bounds");
        if (product.hi <= 0) return;
        Band critical = Band(down(std::max(product.lo,Real(0))/margin.hi),
                             up(product.hi/margin.lo)) - r;
        if (critical.hi <= 0 || critical.hi < lower) return;
        if (best < 0 || critical.lo > lower) {
            best = int(plausible.size());
            response = std::move(column);
            lower = std::max(Real(0),critical.lo);
        }
        upper = std::max(upper,critical.hi);
        plausible.push_back({i,j,critical});
    }

    void search(Pair pair) {
        const Box& a = boxes[pair.a];
        const Box& b = boxes[pair.b];
        bool same = pair.a == pair.b;
        if (same && a.size() == 1) return;
        ++blocks;
        if (!scan && (pair.ceiling == 0 || pair.ceiling < lower)) {
            pruned += same ? a.size()*(a.size()-1)/2 : a.size()*b.size();
            skipped = std::max(skipped,pair.ceiling);
            return;
        }
        if (a.size() == 1 && b.size() == 1)
            return leaf(order[a.first],order[b.first]);
        // Exactly three disjoint blocks partition an unordered self-pair.
        // Cross blocks split only the larger side. Search promising blocks
        // first and keep just the recursion frontier in memory.
        if (same) {
            std::array<Pair,3> children{bound(a.left,a.left),bound(a.left,a.right),
                                        bound(a.right,a.right)};
            std::sort(children.begin(),children.end(),[](Pair u,Pair v) { return u.ceiling > v.ceiling; });
            for (auto child : children) search(child);
        } else {
            const Box& split = a.size() > b.size() ? a : b;
            int other = a.size() > b.size() ? pair.b : pair.a;
            Pair first = bound(split.left,other), last = bound(split.right,other);
            if (last.ceiling > first.ceiling) std::swap(first,last);
            search(first);
            search(last);
        }
    }

    Band rebuild(const Witness& w, double ohms) {
        Device extra;
        extra.name = "fault";
        auto a = g.nodes[w.i], b = g.nodes[w.j];
        g.edges.push_back({{a.p,b.p,a.offset-b.offset},extra,ohms});
        Solver edited(g,stats);
        auto x1 = edited.solve();
        auto z1 = edited.solve(&g.probe);
        Band v = edited.voltage(x1,z1);
        g.edges.pop_back();
        finite(v.mag());
        return v;
    }

    // A rank-one prediction is merely a trial voltage vector. Verify
    // every KCL row with the actual extra resistor. Rayleigh monotonicity
    // guarantees the nominal probe resistance still bounds the error
    // after adding a positive conductance. No new factorization needed.
    Band project(const Witness& w, double ohms, const Vec& x0, Real probe_bound) {
        auto a = g.nodes[w.i], b = g.nodes[w.j];
        Port link{a.p,b.p,a.offset-b.offset};
        Real r = link.drop(response).mid();
        if (r < 0) return {-infinity,infinity};
        Real amp = (link.drop(x0)+link.offset).mid() / (ohms+r);
        Vec trial(x0.size());
        for (size_t i=0; i<trial.size(); ++i) {
            trial[i] = double(x0[i] - amp*response[i]);
            if (!std::isfinite(trial[i])) return {-infinity,infinity};
        }
        Device extra;
        g.edges.push_back({link,extra,ohms});
        auto checked = base.audit(std::move(trial));
        g.edges.pop_back();
        ++projected;
        return (g.probe.drop(checked.x)+g.probe.offset).widen(up(probe_bound*checked.error));
    }

    void verify(const Vec& x0, Real probe_bound) {
        for (const auto& w : plausible) if (w.threshold.hi >= lower) ++contenders;
        if (lower <= 0) return;
        const auto& w = plausible[best];
        for (Real radius : {0.01L,0.5L}) {
            strong = double(lower*(1-radius));
            weak = double(upper*(1+radius));
            if (!(strong > 0 && strong < lower && std::isfinite(weak) && weak > upper))
                throw Error("E_FAULT_RANGE", "resistance threshold out of range");
            if (!fresh) {
                bad = project(w,strong,x0,probe_bound);
                safe = project(w,weak,x0,probe_bound);
                if (bad.hi < limit && safe.lo > limit) {
                    verified = true;
                    return;
                }
            }
            bad = rebuild(w,strong);
            safe = rebuild(w,weak);
            if (bad.lo > limit || safe.hi < limit)
                throw Error("E_FAULT_VERIFY", "critical resistance disagrees with full edited solves");
            if (bad.hi < limit && safe.lo > limit) {
                verified = true;
                return;
            }
        }
    }

public:
    Inverse(const Circuit& c, double vmin, bool all, bool rebuild)
        : g(c), base(g,stats), limit(vmin), scan(all), fresh(rebuild) {}

    void run(bool ground) {
        g.bypasses();
        auto forward = base.solve();
        auto adjoint = base.solve(&g.probe);
        nominal = base.voltage(forward,adjoint);
        finite(nominal.mag());
        margin = nominal-limit;
        if (margin.lo <= 0) return;
        for (const auto& node : g.nodes) {
            Real path = g.length[node.p];
            Band v = node.drop(forward.x)+node.offset;
            Band sensitivity = node.drop(adjoint.x);
            x.push_back(v.widen(path ? up(path*forward.error) : 0));
            z.push_back(sensitivity.widen(path ? up(path*adjoint.error) : 0));
        }
        int n = int(x.size());
        order.resize(n);
        std::iota(order.begin(),order.end(),0);
        boxes.reserve(2*size_t(n));
        pairs = ground ? n-1 : static_cast<long long>(n)*(n-1)/2;
        if (pairs) {
            int a = build(0,ground ? 1 : n);
            int b = ground ? build(1,n) : a;
            search(bound(a,b));
        }
        if (pruned + checked != pairs) throw Error("E_FAULT_VERIFY", "incomplete bridge partition");
        verify(forward.x, base.probe_bound(adjoint));
    }

    bool report(const Circuit& c, Clock::time_point start) const {
        string decision = nominal.hi < limit ? "already_below_limit" :
                          margin.lo <= 0 ? "unresolved_margin" :
                          best < 0 ? "no_destructive_bridge" :
                          !verified ? "unresolved_threshold" :
                          contenders > 1 ? "ambiguous_winner" : "ok";
        bool ok = decision == "ok";
        auto node = [&](int k) { return json(k ? c.names[k-1] : "0"); };
        std::ostringstream out;
        out << std::setprecision(17) << R"({"case":"default","solve":"ok","status":)"
            << json(ok ? "ok" : "incomplete") << R"(,"results":{)" << json(c.queries[0].name)
            << R"(:{"unit":"V","status":)" << json(decision);
        if (ok) out << R"(,"value":)" << bad.mid();
        out << R"(}},"fault":{"edit":"bridge","minimum_V":)" << limit
            << R"(,"nominal_V":)" << nominal.mid() << (c.has_parallel ? R"(,"scope":"synchronized_aggregates")" : "")
            << R"(,"nominal_range_V":)" << interval(nominal)
            << R"(,"pairs":)" << pairs << R"(,"contenders":)" << contenders;
        if (best >= 0) {
            auto w = plausible[best];
            out << R"(,"witness":[)" << node(w.i) << ',' << node(w.j) << ']'
                << R"(,"critical_ohm":)" << interval({lower,upper});
            if (verified)
                out << R"(,"fail_ohm":)" << strong << R"(,"fail_range_V":)" << interval(bad)
                    << R"(,"pass_ohm":)" << weak << R"(,"pass_range_V":)" << interval(safe);
        }
        double elapsed = std::chrono::duration<double>(Clock::now()-start).count();
        out << R"(},"stats":{"method":)" << json(scan ? "bridge_scan":"bridge_bound")
            << R"(,"checked":)" << checked << R"(,"pruned":)" << pruned
            << R"(,"max_pruned_ohm":)" << outward(skipped,infinity)
            << R"(,"projected_checks":)" << projected
            << R"(,"blocks":)" << blocks << R"(,"leverage_solves":)" << solves
            << R"(,"solves":)" << stats.solves << R"(,"factors":)" << stats.factors
            << R"(,"worst_backward_error":)" << stats.worst_backward_error
            << R"(,"seconds":)" << elapsed << "}}\n";
        std::cout << out.str();
        return ok;
    }
};
} // namespace

bool bridge(const Circuit& c, double limit, bool ground, bool scan, bool fresh, Clock::time_point start) {
    Inverse inverse(c, limit, scan, fresh);
    inverse.run(ground);
    return inverse.report(c, start);
}

} // namespace mirch::faults
