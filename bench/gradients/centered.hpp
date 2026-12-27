#pragma once

#include "error.hpp"
#include "sensitivity.hpp"
#include "feed_tape.hpp"
#include <atomic>
#include <future>

namespace benchmark {
using namespace mirch;

// Competing width sweep. Each worker keeps a parsed circuit and can reuse
// every unchanged gate upstream of a perturbation in a private cache.
inline Sensitivity centered(const Circuit& circuit, int jobs, double eps) {
    Sensitivity ans;
    vector<size_t> parts;
    for (size_t j=0;j<circuit.devices.size();++j) {
        auto& d = circuit.devices[j];
        if (d.kind == Kind::NMOS || d.kind == Kind::PMOS) {
            parts.push_back(j);
            ans.parameters.push_back(d.name+".w");
            ans.nominal.push_back(d.w);
        }
    }
    auto solve = [&](const Circuit& c, FeedCache& cache) {
        Results results;
        Stats counters;
        if (!cache.solve(c,results,counters))
            throw Error("E_REFERENCE","No directed solution for these measurements.");
        for (auto& r : results)
            if (r.status != "ok") throw Error("E_REFERENCE",r.status);
        return results;
    };
    if (parts.empty()) throw Error("E_REFERENCE","No transistor widths.");
    constexpr size_t budget = 4'000'000;
    FeedCache nominal_cache(budget);
    ans.values = solve(circuit,nominal_cache);
    ans.forward.method = "centered";
    ans.gradients.resize(ans.values.size(),Vec(parts.size()));
    std::atomic<size_t> next{0};
    auto work = [&] {
        Circuit c = circuit;
        FeedCache cache(budget);
        for (;;) {
            size_t j = next.fetch_add(1);
            if (j >= parts.size()) return;
            double& w = c.devices[parts[j]].w;
            double nominal = w;
            w = nominal*(1-eps);
            auto lower = solve(c,cache);
            w = nominal*(1+eps);
            auto upper = solve(c,cache);
            w = nominal;
            for (size_t i=0;i<lower.size();++i)
                ans.gradients[i][j] = (upper[i].value-lower[i].value)/(2*eps*nominal);
        }
    };
    vector<std::future<void>> workers;
    for (int k=1;k<std::min<int>(jobs,parts.size());++k)
        workers.push_back(std::async(std::launch::async,work));
    work();
    for (auto& worker : workers) worker.get();
    return ans;
}
} // namespace benchmark
