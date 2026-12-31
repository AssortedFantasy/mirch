#include "error.hpp"
#include "simulate.hpp"
#include "physics_models.hpp"
#include "regions_trace.hpp"

#include <algorithm>
#include <cmath>

namespace mirch {
namespace {
// An island is a set of MNA equations whose only shared potential with
// other islands is ground. Every device, including an unprobed device,
// belongs to exactly one island. Sampling and integration distribute
// over subtraction on distinct time grids. A crossing or peak of a
// difference needs either a scalar response for both terminals or a joint solve.
class Islands {
    vector<int> parent;
public:
    int count;
    explicit Islands(int n) : parent(n, -1), count(n) {}
    int root(int x) {
        if (parent[x] < 0) return x;
        return parent[x] = root(parent[x]);
    }
    void join(int x, int y) {
        if (x < 0 || y < 0 || x == y) return;
        x = root(x);
        y = root(y);
        if (x == y) return;
        if (parent[x] > parent[y]) std::swap(x,y);
        parent[x] += parent[y];
        parent[y] = x;
        --count;
    }
};

// Ask the same question of every unknown, including private compact-model
// voltages. Their original contiguous order is preserved during extraction.
template<class F>
void unknowns(const Circuit& c, const Device& d, F visit) {
    if (d.kind == Kind::K)
        for (int i : d.windings) visit(c.devices[i].branch);
    for (int p : d.pin) if (p >= 0) visit(p);
    if (d.physics) for (int p : d.physics->extra_pins) if (p >= 0) visit(p);
    if (d.physics) for (auto entry : d.physics->current_inputs) visit(entry.second);
    if (d.branch >= 0) visit(d.branch);
    if (d.control >= 0) visit(d.control);
    for (int j=0; j<d.physics_count; ++j) visit(d.physics_start+j);
#ifdef MIRCH_BSIM4
    for (int j=0; j<d.bsim_count; ++j) visit(d.bsim_start+j);
#endif
#ifdef MIRCH_OSDI
    if (d.osdi_binding) {
        for (int p : d.osdi_binding->pins) if (p >= 0) visit(p);
        for (int p : d.osdi_binding->flows) visit(p);
    }
    for (int j=0; j<d.osdi_count; ++j) visit(d.osdi_start+j);
#endif
}

void accumulate(RunStats& total, const Stats& s, int width) {
    ++total.regions[s.method];
    total.largest = std::max(total.largest, width);
    total.steps += s.steps;
    total.rejected += s.rejected;
    total.trap_restarts += s.trap_restarts;
    total.newton += s.newton;
    total.dc_shunts += s.dc_shunts;
    total.dc_stack_update = std::max(total.dc_stack_update,s.dc_stack_update);
    total.dc_supply_steps += s.dc_supply_steps;
    total.dc_relaxations += s.dc_relaxations;
    total.solves += s.solves;
    total.factors += s.factors;
    total.factor_columns += s.factor_columns;
    total.underflow_rows += s.underflow_rows;
    total.active_states += s.active_states;
    total.device_evals += s.device_evals;
    total.logic_computed += s.logic_computed;
    total.logic_pruned += s.logic_pruned;
    total.logic_reused += s.logic_reused;
    total.feed_reused += s.feed_reused;
    total.feed_computed += s.feed_computed;
    total.worst_backward_error = std::max(total.worst_backward_error, s.worst_backward_error);
}

// Reverse insertion makes each list traverse in input order. Keep memory
// proportional to the netlist plus one local circuit, even for a large bank.
class Lists {
    vector<int> heads, next;
public:
    Lists(int n, int k) : heads(n,-1), next(k,-1) {}
    void put(int group, int item) {
        next[item] = heads[group];
        heads[group] = item;
    }
    // Merge two lists in input order for a joint retry. In particular,
    // all node voltages must still precede the branch currents.
    template<class F> void each(int group, F f, int other = -1) const {
        int a = heads[group], b = other < 0 ? -1 : heads[other];
        while (a >= 0 || b >= 0) {
            int& i = b < 0 || (a >= 0 && a < b) ? a : b;
            f(i);
            i = next[i];
        }
    }
};
} // namespace

bool independent(const Circuit& c, const Evaluate& evaluate, Results& out, RunStats& total) {
    if (c.size() < 2 || !c.cascades.empty()) return false;
    Islands sets(c.size());
    for (const auto& d : c.devices) {
        int first = -1;
        unknowns(c,d,[&](int i) {
            if (first < 0) first = i;
            else sets.join(first,i);
        });
    }
    if (sets.count == 1) return false;
    vector<int> spanning;
    for (int i=0; i<int(c.queries.size()); ++i) {
        const auto& q = c.queries[i];
        if (q.metric != Metric::Value && q.metric != Metric::Integral &&
            q.index>=0 && q.negative>=0 && sets.root(q.index)!=sets.root(q.negative))
            spanning.push_back(i);
    }
    total.measured_by.resize(c.queries.size());
    out.resize(c.queries.size());
    regional_traces(c,spanning,out,total.measured_by);
    for (int i:spanning) if (total.measured_by[i].empty())
        sets.join(c.queries[i].index,c.queries[i].negative);
    if (sets.count == 1) {
        total.measured_by.clear();
        return false;
    }

    Lists variables(c.size(),c.size()), devices(c.size(),c.devices.size()), probes(c.size(),2*c.queries.size());
    for (int i=c.size(); i-- > 0;) variables.put(sets.root(i),i);
    for (int i=int(c.devices.size()); i-- > 0;) {
        int group = sets.root(0); // grounded on every pin
        unknowns(c,c.devices[i],[&](int j){ group = sets.root(j); });
        devices.put(group,i);
    }
    for (int i=int(c.queries.size()); i-- > 0;) {
        const auto& q = c.queries[i];
        if (!total.measured_by[i].empty()) continue;
        // Use the low bit to distinguish the negative leg. Keep both
        // legs in query order within their own electrical regions.
        if (q.index >= 0 && q.negative >= 0 && sets.root(q.index) != sets.root(q.negative)) {
            probes.put(sets.root(q.negative),2*i+1);
            probes.put(sets.root(q.index),2*i);
        } else probes.put(sets.root(std::max({0,q.index,q.negative})),2*i);
    }
    vector<int> local(c.size()), device_index;
    if (std::any_of(c.devices.begin(),c.devices.end(),[](const Device& d) {return d.kind==Kind::K;}))
        device_index.resize(c.devices.size());
    auto map = [&](int i){ return i < 0 ? -1 : local[i]; };
    Circuit part;
    part.opt = c.opt;
    total.method = "independent";
    auto prepare = [&](int group, int other = -1) {
        part.nodes = 0;
        part.names.clear();
        part.devices.clear();
        part.queries.clear();
        variables.each(group,[&](int i) {
            local[i] = part.size();
            part.names.push_back(c.names[i]);
            if (i < c.nodes) ++part.nodes;
        }, other);
        devices.each(group,[&](int i) {
            if (!device_index.empty()) device_index[i] = int(part.devices.size());
            auto& d = part.devices.emplace_back(c.devices[i]);
            for (int& p : d.pin) p = map(p);
            d.branch = map(d.branch);
            d.control = map(d.control);
            if (d.physics_count) d.physics_start = map(d.physics_start);
            if (d.physics) {
                auto copy = std::make_shared<PhysicsDeviceData>(*d.physics);
                for (int& p : copy->resolved_pins) p = map(p);
                for (int& p : copy->extra_pins) p = map(p);
                for (auto& entry : copy->current_inputs) entry.second = map(entry.second);
                d.physics = std::move(copy);
            }
#ifdef MIRCH_BSIM4
            if (d.bsim_count) d.bsim_start = map(d.bsim_start);
#endif
#ifdef MIRCH_OSDI
            if (d.osdi_binding) {
                d.osdi_binding = std::make_shared<OsdiBinding>(*d.osdi_binding);
                for (int& p : d.osdi_binding->pins) p = map(p);
                for (int& p : d.osdi_binding->flows) p = map(p);
            }
            if (d.osdi_count) d.osdi_start = map(d.osdi_start);
#endif
        }, other);
        if (!device_index.empty())
            for (auto& d : part.devices) if (d.kind == Kind::K)
                for (int& i : d.windings) i = device_index[i];
    };
    auto solve = [&](Stats& work) {
        Results results;
        try {
            results = evaluate(part,work);
        } catch (const Error& e) {
            throw Error(e.code, "In circuit containing " + part.names.front() + ". " + e.what(),e.dc);
        }
        if (results.size() != part.queries.size()) throw Error("E_RESULTS","Missing regional measurement.");
        accumulate(total,work,part.size());
        return results;
    };
    std::map<std::pair<int,int>, vector<int>> retry;
    for (int group=0; group<c.size(); ++group) {
        if (sets.root(group) != group) continue;
        prepare(group);
        probes.each(group,[&](int leg) {
            auto& q = part.queries.emplace_back(c.queries[leg/2]);
            if (leg%2) {
                q.index = q.negative;
                q.negative = -1;
            } else if (q.negative >= 0 && sets.root(q.negative) != group) {
                q.negative = -1;
            }
            q.index = map(q.index);
            q.negative = map(q.negative);
        });
        Stats work;
        auto results = solve(work);
        if (!work.dc_floating.empty()) {
            variables.each(group,[&](int i) {
                if (std::binary_search(work.dc_floating.begin(),work.dc_floating.end(),map(i)))
                    total.dc_floating.push_back(i);
            });
        }
        total.neutral_stack.insert(total.neutral_stack.end(),
                                   work.neutral_stack.begin(),work.neutral_stack.end());
        size_t j = 0;
        probes.each(group,[&](int leg) {
            const int i = leg/2;
            auto& method = total.measured_by[i];
            auto& r = results[j++];
            if (leg%2) r.value = -r.value;
            if (method.empty()) {
                out[i] = std::move(r);
                method = work.method;
                return;
            }
            if (out[i].unit != r.unit)
                throw Error("E_RESULTS","Mismatched units across a differential probe.");
            if (r.status != "ok") out[i].status = r.status;
            if (out[i].status == "ok") {
                double first = out[i].value;
                out[i].value += r.value;
                out[i].sampling[1] = r.sampling[0];
                // A sampled leg may have used a larger relative allowance
                // than the requested difference. Retry at the affected
                // probes' own scale.
                double magnitude = std::abs(out[i].value);
                auto sampled = [](const string& m){ return m == "sdirk2" || m == "bdf"; };
                // Two exact RC responses can lose the entire signal when
                // each sample or area rounds to binary64 before subtraction.
                // A joint RC solve combines their poles before measuring.
                const bool exact_pair = method == "exact-rc" && work.method == method;
                if (((exact_pair || sampled(method)) && std::abs(first) > magnitude) ||
                    ((exact_pair || sampled(work.method)) && std::abs(r.value) > magnitude)) {
                    const auto& q = c.queries[i];
                    int a = sets.root(q.index), b = sets.root(q.negative);
                    retry[std::minmax(a,b)].push_back(i);
                }
            }
            method = "difference(" + (leg%2 ? method + "," + work.method : work.method + "," + method) + ")";
        });
    }
    // Try the scalar laws before a joint retry. The latter may still
    // lose small increments when both absolute endpoints round alike.
    spanning.clear();
    for (const auto& [_,queries] : retry) for (int i : queries) {
        total.measured_by[i].clear();
        spanning.push_back(i);
    }
    regional_traces(c,spanning,out,total.measured_by);
    for (auto& [groups, queries] : retry) {
        std::erase_if(queries,[&](int i){ return !total.measured_by[i].empty(); });
        if (queries.empty()) continue;
        prepare(groups.first, groups.second);
        for (int i : queries) {
            auto& q = part.queries.emplace_back(c.queries[i]);
            q.index = map(q.index);
            q.negative = map(q.negative);
        }
        Stats work;
        auto results = solve(work);
        for (size_t j=0; j<queries.size(); ++j) {
            out[queries[j]] = std::move(results[j]);
            total.measured_by[queries[j]] = "joint(" + work.method + ")";
        }
    }
    return true;
}
} // namespace mirch
