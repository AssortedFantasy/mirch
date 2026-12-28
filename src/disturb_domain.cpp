#include "probe.hpp"
#include "disturb_domain.hpp"
#include "stamp.hpp"
#include "magnetics.hpp"
#include <algorithm>
#include <cmath>
#include <numeric>

namespace mirch {
namespace {

// At DC a resistor joins nodes which *could* sit at the same potential.
// Merge them provisionally. A conflict between anchors invalidates the
// entire group. Never short through a prescribed voltage source.
struct Domain {
    int parent = -1;
    int pin = -2; // -2 unproved, -1 ground, otherwise fixed rail
    int pending = 0;
    double low = -infinity, high = infinity;
    bool unknown = false;
    vector<const Device*> gates;
    vector<int> affected;
};

struct Cut {
    const Circuit& c;
    vector<Domain> node;
    vector<bool> source;
    Vec rail;
    bool local(int i) const { return i >= 0 && !source[i]; }
    double value(int pin) const { return pin < 0 ? 0 : rail[pin]; }
    int root(int i) {
        return node[i].parent < 0 ? i : node[i].parent = root(node[i].parent);
    }

    void join(int x, int y) {
        x = root(x);
        y = root(y);
        if (x == y) return;
        if (node[x].parent > node[y].parent) std::swap(x, y);
        node[x].parent += node[y].parent;
        node[y].parent = x;
    }

    void anchor(int x, int p) {
        auto& d = node[root(x)];
        if (!std::isfinite(value(p)) || (d.pin != -2 && value(p) != value(d.pin)))
            d.unknown = true;
        d.pin = p;
    }
    void link(int x, int y) {
        if (!local(y)) return;
        if (local(x)) node[root(x)].affected.push_back(root(y));
        else if (!std::isfinite(value(x))) node[root(y)].unknown = true;
    }
    void couple(int x, int y) {
        link(x,y);
        link(y,x);
    }

    // At least one channel or resistor must strictly pull the domain to its
    // candidate equilibrium. All other channels must be off there. Requiring
    // the drain to be on the forward side of each tied source also prevents
    // a reverse channel conducting at the proposed equilibrium.
    void drive(const Device& d, int gate) {
        int out = d.pin[0], s = d.pin[2];
        double sign = d.kind == Kind::NMOS ? 1 : -1;
        double over = sign * (value(gate) - value(s) - d.model.vto);
        auto& group = node[root(out)];
        if (sign > 0) group.low = std::max(group.low, value(s));
        else group.high = std::min(group.high, value(s));
        if (!std::isfinite(over)) group.unknown = true;
        else if (over > 0) {
            if (!std::isnormal(over * (d.model.kp * (d.w / d.l)))) group.unknown = true;
            anchor(out, s);
        }
    }

    void device(const Device& d) {
        const auto [a,b,s,bulk] = d.pin;
        if (d.kind == Kind::C) {
            couple(a,b);
            return;
        }
        if (d.kind == Kind::R && std::isnormal(1 / d.value)) {
            if (local(a) && !local(b)) anchor(a,b);
            if (local(b) && !local(a)) anchor(b,a);
            return;
        }
        if ((d.kind == Kind::NMOS || d.kind == Kind::PMOS) &&
            local(a) && !local(s) && s == bulk && std::isfinite(value(s)) &&
            d.model.level == 1 && d.model.lambda >= 0 && d.model.gamma == 0) {
            if (local(b)) {
                // An insulated gate is directional unless there is an
                // explicit feedback capacitance. A fixed gate may drive a
                // disturbed drain without acquiring any terminal current.
                node[root(b)].gates.push_back(&d);
                ++node[root(a)].pending;
                link(b,a);
                if (d.model.cgd != 0) link(a,b);
            } else drive(d,b);
            return;
        }
        // Unrecognized dependencies stay in the full nonlinear solver.
        for (int i : d.pin)
            if (local(i)) node[root(i)].unknown = true;
    }

    bool classify() {
        for (const auto& d : c.devices) {
            if (d.kind == Kind::T || d.model.level == 54 || d.model.uses_osdi()) return false;
            if (d.kind != Kind::V) continue;
            int a = d.pin[0], b = d.pin[1];
            if ((a < 0) == (b < 0)) continue;
            int p = std::max(a,b);
            if (source[p]) return false;
            source[p] = true;
            if (d.source.wave == Wave::DC) rail[p] = a < 0 ? -d.value : d.value;
        }
        for (const auto& d : c.devices)
            if (d.kind == Kind::R && local(d.pin[0]) && local(d.pin[1]))
                join(d.pin[0],d.pin[1]);
        for (const auto& d : c.devices) device(d);

        // First find unique DC equilibria. A feedback cycle cannot certify
        // itself, even if one assignment happens to give zero current.
        vector<int> queue;
        for (int i = 0; i < c.nodes; ++i)
            if (local(i) && root(i) == i && node[i].pending == 0) queue.push_back(i);
        for (size_t j = 0; j < queue.size(); ++j) {
            auto& d = node[queue[j]];
            if (d.unknown || d.pin == -2 || value(d.pin) < d.low || value(d.pin) > d.high) {
                d.unknown = true;
                continue;
            }
            for (const auto* m : d.gates) {
                drive(*m, d.pin);
                int out = root(m->pin[0]);
                if (--node[out].pending == 0) queue.push_back(out);
            }
        }

        // Then close the uncertain set under *every* possible influence.
        // Even a tiny coupling capacitor is a two-way dependency.
        queue.clear();
        for (int i = 0; i < c.nodes; ++i) {
            if (!local(i) || root(i) != i) continue;
            auto& d = node[i];
            if (d.unknown || d.pending || d.pin == -2) {
                d.unknown = true;
                queue.push_back(i);
            }
        }
        for (size_t j = 0; j < queue.size(); ++j) {
            for (int i : node[queue[j]].affected)
                if (!node[i].unknown) {
                    node[i].unknown = true;
                    queue.push_back(i);
                }
        }
        return true;
    }
};

} // namespace

Projection localize(Circuit& c, bool generic) {
    Projection map{vector<int>(c.size()), Vec(c.nodes, infinity)};
    std::iota(map.index.begin(), map.index.end(), 0);
    if (generic || c.opt.given || has_device_current(c)) return map;
    Cut cut{c,vector<Domain>(c.nodes),vector<bool>(c.nodes),Vec(c.nodes,infinity)};
    if (!cut.classify()) return map;
    int removed = 0;
    for (int i = 0; i < c.nodes; ++i) {
        if (!cut.local(i)) continue;
        auto& d = cut.node[cut.root(i)];
        if (d.unknown) continue;
        ++removed;
        map.fixed[i] = cut.value(d.pin);
    }
    if (!removed) return map;

    // A discarded component contributes zero current at every port, including
    // the ideal supply. Replace read-only gate references and probes by their
    // actual fixed rails. No additional source or branch unknown is needed.
    vector<string> names;
    names.reserve(c.size() - removed);
    auto fixed = [&](int p) {
        return p >= 0 && p < c.nodes && std::isfinite(map.fixed[p]);
    };
    for (int i = 0; i < c.size(); ++i) {
        if (fixed(i)) continue;
        map.index[i] = static_cast<int>(names.size());
        names.push_back(std::move(c.names[i]));
    }
    auto remap = [&](int& p) {
        if (p >= 0) p = map.index[p];
    };
    for (int i = 0; i < c.nodes; ++i) {
        if (!fixed(i)) continue;
        int rail = cut.node[cut.root(i)].pin;
        map.index[i] = rail < 0 ? -1 : map.index[rail];
    }
    filter_devices(c, [&](const Device& d) {
        if (d.kind == Kind::NMOS || d.kind == Kind::PMOS) return fixed(d.pin[0]);
        return fixed(d.pin[0]) || fixed(d.pin[1]);
    });
    bool physics = false;
    for (auto& d : c.devices) {
        for (int& p : d.pin) remap(p);
        if (d.physics && (!d.physics->extra_pins.empty() || !d.physics->current_inputs.empty())) {
            d.physics = std::make_shared<PhysicsDeviceData>(*d.physics);
            for (int& p : d.physics->extra_pins) remap(p);
            for (auto& entry : d.physics->current_inputs) remap(entry.second);
        }
        remap(d.branch);
        remap(d.control);
        remap(d.physics_start);
        physics |= bool(d.physics);
    }
    for (auto& q : c.queries) {
        remap(q.index);
        remap(q.negative);
    }
    c.names = std::move(names);
    c.nodes -= removed;
    // The IR stamps use a second pin map, including private nodes and
    // branch currents. Refresh it only after every index has moved.
    if (physics) prepare_physics(c);
    return map;
}
} // namespace mirch
