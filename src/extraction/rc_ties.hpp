#pragma once
#include "circuit.hpp"
#include "node_groups.hpp"

#include <algorithm>
#include <cmath>
#include <optional>

namespace mirch::extraction::rc {

// A zero-ohm SPEF strap is represented by a 0 V branch so a host
// can probe its current. For voltage-only RC calculations sum KCL
// over each such tree. Never hide a cycle of ideal constraints, a
// second source at a fixed node or an initial storage condition.
inline std::optional<Circuit> contract(const Circuit& c) {
    if (c.opt.analysis!=Analysis::Tran || c.opt.given || c.prebias || !c.nodeset.empty() ||
        !c.cascades.empty() || !c.voltage_origin.empty()) return {};
    if (!std::any_of(c.devices.begin(),c.devices.end(),[](const Device& d) {
        return d.kind==Kind::V && d.pin[0]>=0 && d.pin[1]>=0;
    })) return {};
    for (const auto& q:c.queries) {
        if (q.current || q.power || q.thermal || q.device_current>=0 ||
            q.index < -1 || q.negative < -1 || q.index>=c.nodes || q.negative>=c.nodes) return {};
    }
    NodeGroups groups(c.nodes+1);
    auto tie=[](const Device& d) { return d.kind==Kind::V && d.source.wave==Wave::DC && !d.value; };
    size_t count=0;
    for (const auto& d:c.devices) {
        if (d.physics || d.ic!=0) return {};
        if (d.kind==Kind::R || d.kind==Kind::C) {
            if (!(d.value>0 && std::isfinite(d.value)) || d.source.wave!=Wave::DC) return {};
        } else if (d.kind!=Kind::I && d.kind!=Kind::V) return {};
        if (tie(d)) {
            if (!groups.join(d.pin[0]+1,d.pin[1]+1)) return {};
            ++count;
        }
    }
    if (!count) return {};

    // Private input to the voltage kernels only. Neither the parsed
    // deck nor its names, edit handles or current indices are changed.
    Circuit out;
    out.opt=c.opt;
    vector<int> index(c.nodes+1,-1);
    for (int i=1;i<=c.nodes;++i) {
        int root=groups.find(i);
        index[i]=root==i ? out.nodes++ : index[root];
    }
    out.queries=c.queries;
    for (auto& q:out.queries) {
        q.index=index[q.index+1];
        q.negative=index[q.negative+1];
    }
    out.devices.reserve(c.devices.size()-count);
    for (const auto& d:c.devices) {
        if (tie(d)) continue;
        int a=index[d.pin[0]+1], b=index[d.pin[1]+1];
        if (a==b && (d.kind==Kind::R || d.kind==Kind::C)) continue;
        if (d.kind==Kind::V && (a==b || (a>=0 && b>=0))) return {};
        auto& device=out.devices.emplace_back(d);
        device.pin[0]=a;
        device.pin[1]=b;
    }
    return out;
}
} // namespace mirch::extraction::rc
