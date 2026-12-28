#include "analysis.hpp"
#include "probe.hpp"
#include "stamp.hpp"
#include "multiplicity.hpp"
#include "diode.hpp"
#include "quotient_refine.hpp"

#include <algorithm>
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
    if (d.branch >= 0 || d.physics) return false;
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

bool project(const Circuit& c, const vector<int>& representative,
             const vector<int>& copies, Circuit& reduced) {
    Circuit out;
    out.opt = c.opt;
    out.has_parallel = c.has_parallel;
    out.queries = c.queries;
    vector<int> index(c.size());
    for (int p = 0; p < c.size(); ++p) {
        if (representative[p] != p) continue;
        index[p] = out.size();
        out.names.push_back(c.names[p]);
        if (p < c.nodes) ++out.nodes;
    }
    auto remap = [&](int& p) {
        if (p >= 0) p = index[representative[p]];
    };
    for (auto& q : out.queries) {
        remap(q.index);
        remap(q.negative);
    }
    bool physics = false;
    for (size_t i = 0; i < copies.size(); ++i) {
        if (!copies[i]) continue;
        auto& d = out.devices.emplace_back(c.devices[i]);
        if (copies[i] > 1) {
            if (!scale_parallel(d, copies[i])) return false;
            if (d.kind == Kind::D && !valid_diode(diode_data(d.model,c.opt.temp_c))) return false;
        }
        for (int& p : d.pin) remap(p);
        remap(d.branch);
        remap(d.control);
        // Private nodes stay distinct, in their original contiguous ranges.
        // Only the range base can change. Refresh any cached IR pin maps
        // on the projected copy after remapping its branch currents.
        if (d.physics_count) remap(d.physics_start);
        physics |= bool(d.physics);
#ifdef MIRCH_BSIM4
        if (d.bsim_count) remap(d.bsim_start);
#endif
#ifdef MIRCH_OSDI
        if (d.osdi_binding) return false;
        if (d.osdi_count) remap(d.osdi_start);
#endif
    }
    if (physics) prepare_physics(out);
    reduced = std::move(out);
    return true;
}

// At given port waveforms the interior current is strongly monotone.
// Each candidate has a resistive path to a port. Diodes are monotone,
// and at fixed G/S/B a level-1 drain slope is either gds or -gs, both
// nonnegative. Controlled current sources see only retained controls.
// Thus the DC solution is unique and so is the trajectory: multiplying
// the difference equation by the voltage difference shows that the
// nonnegative difference energy cannot increase from zero. For an
// explicit start all capacitor voltages are prescribed, so the initial
// difference energy also vanishes. Retain both ends of every nonzero IC.
bool equitable(const Circuit& c, Circuit& reduced) {
    const int n = c.nodes;
    auto node = [n](int p) { return p < 0 ? n : p; };
    vector<bool> port(n+1);
    port[n] = true;
    Sets resistive(n+1);
    for (const Device& d : c.devices) {
        const auto [p, q, a, b] = d.pin;
        if (d.physics) {
            for (int pin : d.pin) port[node(pin)] = true;
            continue;
        }
        switch (d.kind) {
        case Kind::R: resistive.join(node(p), node(q)); break;
        case Kind::C:
            if (d.ic != 0) port[node(p)] = port[node(q)] = true;
            break;
        case Kind::D: case Kind::I: break;
        case Kind::G: port[node(a)] = port[node(b)] = true; break;
        case Kind::NMOS: case Kind::PMOS:
            if (d.model.level == 1) {
                port[node(q)] = port[node(a)] = port[node(b)] = true;
                break;
            }
            [[fallthrough]];
        default: // including every branch-current unknown
            for (int pin : d.pin) port[node(pin)] = true;
        }
    }
    // Private nodes have no explicit resistive edges, hence remain
    // singletons too. Branch unknowns never enter the partition.
    for (int v = 0; v < n; ++v) if (port[v]) resistive.join(v,n);
    for (int v = 0; v < n; ++v) if (resistive.find(v) != resistive.find(n)) port[v] = true;
    if (std::count(port.begin(),port.end(),false) < 2) return false;

    vector<int> rep(c.size());
    std::iota(rep.begin(), rep.end(), 0);
    Key key;
    std::unordered_map<Key,int,Hash> labels;
    {
        fold::Partition graph(port);
        for (const Device& d : c.devices) {
            const auto [p, q, a, b] = d.pin;
            int u = node(p), v = node(q);
            if (port[u] && port[v]) continue;
            key.clear();
            auto label = [&] { return labels.try_emplace(key, int(labels.size())).first->second; };
            if (d.kind == Kind::C || d.kind == Kind::R) {
                // Sum capacitance exactly across each neighboring class.
                // For R = m * 2^e, count conductance in units of 1/m.
                // Keep different mantissas separate to avoid comparing
                // rounded reciprocals.
                key.push_back(uint64_t(d.kind));
                double weight = d.value;
                if (d.kind == Kind::R) {
                    int exponent;
                    key.push_back(std::bit_cast<uint64_t>(std::frexp(d.value,&exponent)));
                    weight = std::ldexp(1.,-exponent);
                }
                int id = label();
                graph.arc(u, v, id, weight);
                graph.arc(v, u, id, weight);
                continue;
            }
            if (!describe(d,key)) return false;
            if (d.kind == Kind::G || d.kind == Kind::I) {
                // A drive injects at each end independently of the other
                // end's voltage. Never cancel it as an internal branch.
                if (d.kind == Kind::G) key.insert(key.end(), {uint64_t(node(a)),uint64_t(node(b))});
                graph.arc(u, n, label());
                key.push_back(1);
                graph.arc(v, n, label());
            } else if (d.kind == Kind::NMOS || d.kind == Kind::PMOS) {
                for (int pin : {q,a,b}) key.push_back(node(pin));
                graph.arc(u, n, label());
            } else if (d.kind == Kind::D) {
                // Keep distinct orientations and all thermal coefficients.
                graph.arc(u, v, label());
                key.push_back(1);
                graph.arc(v, u, label());
            } else return false;
        }
        graph.refine(rep);
    }
    vector<bool> merged(n+1);
    bool changed = false;
    for (int v = 0; v < n; ++v) if (rep[v] != v) {
        merged[rep[v]] = merged[v] = true;
        changed = true;
    }
    if (!changed) return false;

    // All original KCL rows in one class now agree at equal voltages.
    // Sum those rows, keeping every external current, even when a class
    // has a different cardinality from its neighbor.
    labels.clear();
    vector<int> copies(c.devices.size(), 1);
    for (size_t i = 0; i < c.devices.size(); ++i) {
        const Device& d = c.devices[i];
        if (!merged[node(d.pin[0])] && !merged[node(d.pin[1])]) continue;
        auto pin = d.pin;
        for (int& p : pin) if (p >= 0) p = rep[p];
        if (d.kind == Kind::R || d.kind == Kind::C || d.kind == Kind::D) {
            if (pin[0] == pin[1]) {
                copies[i] = 0;
                continue;
            }
            if (d.kind != Kind::D && pin[0] > pin[1]) std::swap(pin[0],pin[1]);
        }
        key.clear();
        if (!describe(d,key)) return false;
        for (int p : pin) key.push_back(node(p));
        auto [it, fresh] = labels.try_emplace(key, int(i));
        if (!fresh) {
            copies[i] = 0;
            ++copies[it->second];
        }
    }
    return project(c,rep,copies,reduced);
}

bool repeated(const Circuit& c, Circuit& reduced) {
    const int n = c.nodes;
    vector<bool> fixed(n), port(n);
    vector<int> degree(n);
    Sets resistive(n + 1), parts(n); // n represents ground in resistive
    for (const auto& d : c.devices) {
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

    return project(c,representative,copies,reduced);
}

} // namespace

bool quotient(const Circuit& c, Circuit& reduced) {
    if (c.opt.analysis != Analysis::Tran || c.prebias || !c.nodeset.empty() || has_device_current(c)) return false;
    if (c.devices.size() > std::numeric_limits<int>::max() / 2) return false;
    for (const auto& d : c.devices) {
        if (d.kind == Kind::K) return false; // grouping uses electrical pins only
        if (d.physics && (!d.physics->extra_pins.empty() || !d.physics->current_inputs.empty())) return false; // grouping uses d.pin only
        if (d.kind == Kind::C && d.source.wave != Wave::DC) return false;
        if (d.kind == Kind::R || d.kind == Kind::C) {
            if (!(d.value > 0) || !std::isfinite(d.value)) return false;
            if (d.kind == Kind::R && !std::isfinite(1 / d.value)) return false;
        }
    }
    Circuit compact;
    if (!equitable(c,compact)) return repeated(c,reduced);
    if (!repeated(compact,reduced)) reduced = std::move(compact);
    return true;
}

} // namespace mirch
