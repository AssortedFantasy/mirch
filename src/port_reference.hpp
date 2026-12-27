#pragma once

#include "scattering.hpp"
#include <algorithm>

namespace mirch {

// A subnetwork connected through just one node draws zero net current
// through that node, even if a port inside it is driven. All its voltages
// can be measured relative to this contact. With local zeros an idle
// block solves to exactly zero, instead of a difference of nearly equal
// absolute voltages whose roundoff can fail the branch current checks.
//
// Only use this change of basis for two-terminal, shift-invariant laws.
// Treat every port as an edge, including its return and reference load.
// Do not create a ground for a floating component.
inline bool local_references(const Circuit& c, const vector<WavePort>& ports,
                             Circuit& local, vector<WavePort>& shifted) {
    if (!c.cascades.empty() || std::any_of(c.devices.begin(),c.devices.end(),
        [](const Device& d){return d.kind != Kind::R && d.kind != Kind::C;})) return false;

    struct Node {
        vector<size_t> edges;
        size_t cursor = 0, incoming = size_t(-1);
        int order = -1, low = -1;
    };
    struct Edge { int a, b, reference = 0; };
    vector<Node> nodes(size_t(c.nodes)+1); // ground has index 0
    vector<Edge> edges;
    auto connect = [&](int a, int b) {
        if (a != b) {
            nodes[a+1].edges.push_back(edges.size());
            nodes[b+1].edges.push_back(edges.size());
        }
        edges.push_back({a+1,b+1});
    };
    for (const auto& d : c.devices) connect(d.pin[0],d.pin[1]);
    for (const auto& port : ports) connect(port.p,port.n);

    // Iterative depth-first search for biconnected blocks. The incoming
    // edge, rather than the parent vertex, distinguishes parallel branches.
    bool changed = false;
    vector<int> walk{0};
    vector<size_t> open;
    nodes[0].order = nodes[0].low = 0;
    int order = 0;
    while (!walk.empty()) {
        int i = walk.back();
        Node& node = nodes[i];
        if (node.cursor < node.edges.size()) {
            size_t id = node.edges[node.cursor++];
            if (id == node.incoming) continue;
            const auto& e = edges[id];
            int j = e.a == i ? e.b : e.a;
            Node& next = nodes[j];
            if (next.order < 0) {
                open.push_back(id);
                next.order = next.low = ++order;
                next.incoming = id;
                walk.push_back(j);
            } else if (next.order < node.order) {
                node.low = std::min(node.low,next.order);
                open.push_back(id);
            }
            continue;
        }
        walk.pop_back();
        if (walk.empty()) break;
        int p = walk.back();
        nodes[p].low = std::min(nodes[p].low,node.low);
        if (node.low < nodes[p].order) continue;
        for (;;) {
            size_t k = open.back();
            open.pop_back();
            if (p != 0) {
                // The other end of a parallel edge may still be waiting
                // in the parent's adjacency list. Keep both endpoints.
                edges[k].reference = p;
                changed = true;
            }
            if (k == node.incoming) break;
        }
    }
    if (!changed || order != c.nodes) return false;
    for (auto& e : edges) {
        if (e.a == e.reference) e.a = 0;
        if (e.b == e.reference) e.b = 0;
    }
    local = c;
    shifted = ports;
    size_t k = 0;
    for (auto& d : local.devices) {
        const auto& [a,b,ref] = edges[k++];
        d.pin[0] = a-1;
        d.pin[1] = b-1;
    }
    for (auto& port : shifted) {
        const auto& [a,b,ref] = edges[k++];
        port.p = a-1;
        port.n = b-1;
    }
    return true;
}
} // namespace mirch
