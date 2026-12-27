#include "multiplicity.hpp"

#include <bit>
#include <cmath>
#include <cstdint>
#include <numeric>
#include <unordered_map>

namespace mirch {
namespace {

struct Sets {
    vector<int> parent;
    explicit Sets(int n) : parent(n, -1) {}
    int find(int x) {
        if (parent[x] < 0) return x;
        return parent[x] = find(parent[x]);
    }
    void join(int x, int y) {
        x = find(x);
        y = find(y);
        if (x == y) return;
        if (parent[x] > parent[y]) std::swap(x, y);
        parent[x] += parent[y];
        parent[y] = x;
    }
};

struct Part {
    vector<int> nodes, devices;
};

// Encode every parameter affecting the stamps we can scale. Matching the
// vectors (including every numbered pin) proves a terminal-preserving
// bijection. Hash collisions and device-name coincidences cannot cause a fold.
using Key = vector<uint64_t>;
struct Hash {
    size_t operator()(const Key& k) const noexcept {
        uint64_t h = 0;
        for (auto u : k) h ^= u + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
        return h;
    }
};

bool describe(const Device& d, Key& k) {
    auto add = [&](double x) { k.push_back(std::bit_cast<uint64_t>(x)); };
    if (d.branch >= 0) return false;
    k.push_back(static_cast<uint64_t>(d.kind));
    add(d.value);
    const auto& m = d.model;
    switch (d.kind) {
    case Kind::R:
    case Kind::G:
        return true;
    case Kind::C:
        add(d.ic);
        return true;
    case Kind::I:
        k.push_back(static_cast<uint64_t>(d.source.wave));
        k.push_back(d.source.args.size());
        add(d.source.ac);
        for (double x : d.source.args) add(x);
        return true;
    case Kind::D: {
        auto& diode = m.diode();
        for (double x : {diode.is, diode.n, diode.eg, diode.xti, diode.tnom}) add(x);
        return true;
    }
    case Kind::NMOS:
    case Kind::PMOS:
        if (m.level != 1) return false;
        for (double x : {d.w, d.l, m.vto, m.kp, m.lambda, m.gamma, m.phi, m.cgs, m.cgd})
            add(x);
        return true;
    default:
        return false;
    }
}

} // namespace

bool quotient(const Circuit& c, Circuit& reduced) {
    if (c.opt.analysis != Analysis::Tran || c.prebias) return false;
    const int n = c.nodes;
    vector<bool> fixed(n), port(n);
    vector<int> degree(n);
    Sets resistive(n + 1), parts(n); // n represents ground in resistive
    for (const auto& d : c.devices) {
        if (d.kind == Kind::K) return false; // grouping uses electrical pins only
        if (d.physics) return false; // private nodes and cached pin maps
        // Hidden nodes invalidate a decomposition based only on d.pin.
#ifdef MIRCH_BSIM4
        if (d.bsim_count) return false;
#endif
#ifdef MIRCH_OSDI
        if (d.osdi_count) return false;
#endif
        for (int p : d.pin)
            if (p >= 0) ++degree[p];
        int a = d.pin[0], b = d.pin[1];
        if (d.kind == Kind::V && (a < 0 || b < 0) && a != b)
            fixed[std::max(a,b)] = true;
        if (d.kind == Kind::R)
            resistive.join(a < 0 ? n : a, b < 0 ? n : b);
    }
    // The fanout threshold is only a search heuristic. A nonideal port
    // requires the passive uniqueness check below, independent of fanout.
    for (int p = 0; p < n; ++p) {
        port[p] = fixed[p] || (!c.opt.given && degree[p] >= 8);
        if (port[p]) resistive.join(n, p);
    }
    auto local = [&](int p) { return p >= 0 && !port[p]; };
    vector<int> first(c.devices.size(), -1);
    for (size_t i = 0; i < c.devices.size(); ++i) {
        for (int p : c.devices[i].pin) {
            if (!local(p)) continue;
            if (first[i] < 0) first[i] = p;
            else parts.join(first[i], p);
        }
    }
    vector<Part> groups(n);
    vector<int> label(n);
    for (int p = 0; p < n; ++p) {
        if (!local(p)) continue;
        auto& nodes = groups[parts.find(p)].nodes;
        label[p] = static_cast<int>(nodes.size());
        nodes.push_back(p);
    }
    for (size_t i = 0; i < first.size(); ++i)
        if (first[i] >= 0) groups[parts.find(first[i])].devices.push_back(static_cast<int>(i));

    Key key;
    auto eligible = [&](const Part& part) {
        key.clear();
        bool passive = true, fixed_ports = true;
        for (int i : part.devices) {
            const Device& d = c.devices[i];
            if (!describe(d, key)) return false;
            passive &= d.kind == Kind::R || d.kind == Kind::C;
            for (int p : d.pin) {
                if (p >= 0 && port[p] && !fixed[p]) fixed_ports = false;
                // Even tags denote local labels. Odd tags denote distinct
                // external nodes, including ground.
                key.push_back(local(p) ? 2ULL * label[p] : 2ULL * (p + 1) + 1);
            }
        }
        if (fixed_ports) return true;
        // At fixed port voltages the interior G block must be positive
        // definite. Then the discarded RC differences at DC are uniquely
        // zero and remain so for any common port waveform.
        if (!passive) return false;
        for (int p : part.nodes)
            if (resistive.find(p) != resistive.find(n)) return false;
        return true;
    };

    std::unordered_map<Key,int,Hash> known;
    vector<int> representative(c.size()), copies(c.devices.size(), 1);
    std::iota(representative.begin(), representative.end(), 0);
    bool changed = false;
    for (int g = 0; g < n; ++g) {
        const auto& part = groups[g];
        if (part.devices.empty() || !eligible(part)) continue;
        auto [it, fresh] = known.try_emplace(key, g);
        if (fresh) continue;
        const auto& rep = groups[it->second];
        for (size_t i = 0; i < part.nodes.size(); ++i)
            representative[part.nodes[i]] = rep.nodes[i];
        for (int i : part.devices) copies[i] = 0;
        for (int i : rep.devices) ++copies[i];
        changed = true;
    }
    if (!changed) return false;

    Circuit out;
    out.opt = c.opt;
    out.queries = c.queries;
    vector<int> index(c.size());
    for (int p = 0; p < c.size(); ++p) {
        if (representative[p] != p) continue;
        index[p] = out.size();
        out.names.push_back(c.names[p]);
        if (p < n) ++out.nodes;
    }
    auto remap = [&](int& p) {
        if (p >= 0) p = index[representative[p]];
    };
    for (auto& q : out.queries) {
        remap(q.index);
        remap(q.negative);
    }
    for (size_t i = 0; i < copies.size(); ++i) {
        if (!copies[i]) continue;
        auto& d = out.devices.emplace_back(c.devices[i]);
        if (copies[i] > 1 && !scale_parallel(d, copies[i])) return false;
        for (int& p : d.pin) remap(p);
        remap(d.branch);
    }
    reduced = std::move(out);
    return true;
}

} // namespace mirch
