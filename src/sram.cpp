// Capacitively stored MOS networks with prescribed rails. Topology reduction
// is exact for these device equations. Only time integration is approximate.
#include "error.hpp"
#include "analysis.hpp"
#include "meter.hpp"
#include "capacitor_initial.hpp"
#include "regeneration.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <map>
#include <numeric>

namespace mirch {
namespace {
struct Node {
    const Device *supply = nullptr, *aux = nullptr;
    double cap = 0, init = 0;
    int slot = -1;
};

// Gate = x[bias] + gain*(x[plus]-x[minus]). E sources are permitted only
// with zero load current. Bulk bias is irrelevant when gamma is zero.
struct Channel {
    int d, s, bias, plus, minus;
    double gain, polarity, vt, beta, lambda;

    auto pins() const { return std::array{d,s,bias,plus,minus}; }
    void describe(auto pin, auto bits) const {
        for (int p : pins()) pin(p);
        for (double y : {gain,polarity,vt,beta,lambda}) bits(y);
    }

    double overdrive(const Vec& x) const {
        const double g = x[bias] + gain * (x[plus] - x[minus]);
        const double source = polarity > 0 ? std::min(x[d], x[s]) : std::max(x[d], x[s]);
        return polarity * (g - source - vt);
    }

    double current(const Vec& x) const {
        const double u = overdrive(x);
        if (u <= 0) return 0;
        const double v = x[d] - x[s], a = std::abs(v);
        const double m = std::min(u, a);
        return std::copysign(beta * m * (u - 0.5*m) * (1 + lambda*a), v);
    }
};

struct Join {
    vector<int> parent;
    explicit Join(int n) : parent(n) { std::iota(parent.begin(), parent.end(), 0); }
    int root(int i) {
        while (parent[i] != i) {
            parent[i] = parent[parent[i]];
            i = parent[i];
        }
        return i;
    }
    void merge(int i, int j) { parent[root(i)] = root(j); }
};
struct Group { vector<int> nodes, devices; };
struct Link { int a, b; double c; };
struct Leaf { int child, parent; double ratio; };

struct Network {
    using Key = vector<std::uint64_t>;
    vector<Node> node;          // SPICE id + 1, including ground
    vector<const Device*> rail;
    vector<Channel> channels;
    vector<Leaf> leaves;
    Vec x, inv; // grounded C during compilation, reciprocal pivots after factor()
    vector<std::pair<int,int>> controls;
    double max_inv = 0;

    // Second symmetry, inside a component. Bitlines are dynamic hubs.
    // Holding their trajectories fixed leaves disjoint, possibly identical
    // capacitor-backed systems. On the diagonal where copies coincide,
    // sum their KCL rows and scale ALL contacts with a hub, capacitive as
    // well as conductive. Positive grounded C guarantees unique evolution.
    bool fold_branches(vector<Link>& links) {
        const int n = x.size(), r = rail.size();
        vector<int> degree(n);
        for (const auto& a : channels)
            for (int p : a.pins()) ++degree[p];
        for (auto l : links) { ++degree[l.a]; ++degree[l.b]; }
        // The threshold only controls where we search for symmetries.
        auto local = [&](int p) { return p >= r && degree[p] < 12; };
        Join join(n);
        auto connect = [&](auto pins) {
            int first = 0;
            for (int p : pins) if (local(p)) {
                if (first) join.merge(p,first);
                else first = p;
            }
            return first;
        };
        vector<int> owner, endpoint;
        for (const auto& a : channels) owner.push_back(connect(a.pins()));
        for (auto l : links) endpoint.push_back(connect(std::array{l.a,l.b}));
        struct Branch { vector<int> nodes, channels, links; };
        vector<Branch> groups(n);
        vector<int> label(n), alias(n), count(n,1);
        std::iota(alias.begin(),alias.end(),0);
        for (int i = r; i < n; ++i) if (local(i)) {
            auto& nodes = groups[join.root(i)].nodes;
            label[i] = n + nodes.size();
            nodes.push_back(i);
        }
        for (int k=0; k<int(owner.size()); ++k)
            groups[join.root(owner[k])].channels.push_back(k);
        for (int k=0; k<int(endpoint.size()); ++k)
            groups[join.root(endpoint[k])].links.push_back(k);

        std::map<Key,int> known;
        Key key;
        auto bits = [&](double y) { key.push_back(std::bit_cast<std::uint64_t>(y)); };
        auto pin = [&](int p) { key.push_back(local(p) ? label[p] : p); };
        bool changed = false;
        for (int i = r; i < n; ++i) {
            auto& g = groups[i];
            if (g.nodes.empty()) continue;
            key.clear();
            key.push_back(g.nodes.size());
            for (int p : g.nodes) { bits(x[p]); bits(inv[p]); }
            key.push_back(g.links.size());
            for (int k : g.links) {
                pin(links[k].a); pin(links[k].b); bits(links[k].c);
            }
            for (int k : g.channels) channels[k].describe(pin,bits);
            auto [it, fresh] = known.try_emplace(key,i);
            if (fresh) continue;
            const int other = it->second;
            for (size_t p=0; p<g.nodes.size(); ++p) alias[g.nodes[p]] = groups[other].nodes[p];
            count[i] = 0;
            ++count[other];
            changed = true;
        }
        if (!changed) return true;

        vector<int> index(n);
        int kept = 0;
        for (int i=0; i<n; ++i) if (alias[i] == i) {
            index[i] = kept;
            x[kept] = x[i];
            inv[kept++] = inv[i]*count[join.root(i)];
        }
        x.resize(kept); inv.resize(kept);
        auto remap = [&](int& p) { p = index[alias[p]]; };
        for (auto& a : node) if (a.slot >= 0) remap(a.slot);
        kept = 0;
        for (size_t k=0; k<channels.size(); ++k) {
            int copies = count[join.root(owner[k])];
            if (!copies) continue;
            Channel a = channels[k];
            remap(a.d); remap(a.s); remap(a.bias); remap(a.plus); remap(a.minus);
            a.beta *= copies;
            if (!std::isnormal(a.beta)) return false;
            channels[kept++] = a;
        }
        channels.resize(kept);
        kept = 0;
        for (size_t k=0; k<links.size(); ++k) {
            int copies = count[join.root(endpoint[k])];
            if (!copies) continue;
            Link l = links[k];
            remap(l.a); remap(l.b);
            l.c *= copies;
            links[kept++] = l;
        }
        links.resize(kept);
        return true;
    }

    // Eliminate a forest of coupling capacitors in leaf-first order.
    // Removing child i adds C_ig*C_ij/(C_ig+C_ij) to parent j. This
    // positive series form avoids subtracting nearly equal capacitances.
    bool factor(const vector<Link>& links) {
        for (size_t i = rail.size(); i < x.size(); ++i) max_inv = std::max(max_inv, 1 / inv[i]);
        if (!links.empty()) {
            vector<vector<std::pair<int,double>>> adj(x.size());
            for (auto [i,j,c] : links) {
                adj[i].emplace_back(j,c);
                adj[j].emplace_back(i,c);
            }
            vector<int> degree(x.size()), queue;
            for (int i = rail.size(); i < int(x.size()); ++i) {
                degree[i] = adj[i].size();
                if (degree[i] == 1) queue.push_back(i);
            }
            while (!queue.empty()) {
                int i = queue.back();
                queue.pop_back();
                if (degree[i] == 0) continue;
                for (auto [j,c] : adj[i]) if (degree[j]) {
                    const double ratio = c / (inv[i]+c);
                    leaves.push_back({i,j,ratio});
                    inv[j] += ratio * inv[i];
                    inv[i] += c;
                    degree[i] = 0;
                    if (--degree[j] == 1) queue.push_back(j);
                    break;
                }
            }
            if (leaves.size() != links.size()) return false;
        }
        for (size_t i = rail.size(); i < x.size(); ++i) {
            inv[i] = 1 / inv[i];
            if (!std::isnormal(inv[i])) return false;
        }
        return true;
    }

    bool compile(const Circuit& c) {
        if (c.opt.analysis != Analysis::Tran || !c.opt.given || !c.cascades.empty()) return false;
        node.resize(c.nodes+1);
        node[0].slot = 0;
        rail.push_back(nullptr);
        bool mos = false, coupled = false;
        for (const auto& q : c.queries) if (q.current) return false;

        for (const auto& d : c.devices) {
            const int i = d.pin[0]+1, j = d.pin[1]+1;
            Node& a = node[i];
            const Model& m = d.model;
            switch (d.kind) {
            case Kind::V:
                if (!i || j || a.supply || a.aux || a.cap || d.source.wave == Wave::Tone ||
                    d.source.wave == Wave::Mix || d.source.wave == Wave::Sin) return false;
                a.supply = &d;
                a.slot = rail.size();
                rail.push_back(&d);
                break;
            case Kind::E:
                if (!i || a.supply || a.aux || a.cap) return false;
                a.aux = &d;
                break;
            case Kind::C:
                if (i == j || !(d.value > 0)) return false;
                if (i && j) {
                    coupled = true;
                } else {
                    Node& b = node[i+j];
                    const double init = i ? d.ic : -d.ic;
                    if (b.supply || b.aux || (b.cap && b.init != init)) return false;
                    b.cap += d.value;
                    b.init = init;
                }
                break;
            case Kind::NMOS:
            case Kind::PMOS:
                if (m.level != 1 || m.gamma || m.cgs || m.cgd || m.lambda < 0) return false;
                mos = true;
                break;
            default: return false;
            }
        }
        if (!mos) return false;
        x.resize(rail.size());
        for (size_t i = 1; i < rail.size(); ++i)
            x[i] = rail[i]->source.at(0,rail[i]->value);
        inv.resize(x.size());
        // With diagonal C, every channel carries charge from the higher
        // potential to the lower. No state can leave the convex hull of
        // initial and driven drain/source potentials. A gate-only source
        // never expands that hull. Coupling invalidates this argument.
        double lo = 0, hi = 0;
        auto bound = [&](double v) { lo = std::min(lo,v); hi = std::max(hi,v); };
        for (size_t i = 1; i < node.size(); ++i) {
            const auto& a = node[i];
            if (a.aux) {
                for (int k : {1,2,3}) if (node[a.aux->pin[k]+1].aux) return false;
            } else if (!a.supply) {
                if (!a.cap || !std::isnormal(a.cap)) return false;
                bound(a.init);
            }
        }
        for (const auto& d : c.devices) if (d.kind == Kind::NMOS || d.kind == Kind::PMOS) {
            for (int k : {0,2}) {
                const auto& a = node[d.pin[k]+1];
                if (a.aux) return false;
                if (a.supply) {
                    const auto& source = a.supply->source;
                    if (source.wave == Wave::DC) bound(a.supply->value);
                    else if (source.wave == Wave::Pulse) {
                        bound(source.args[0]); bound(source.args[1]);
                    } else {
                        for (size_t z = 1; z < source.args.size(); z += 2) bound(source.args[z]);
                    }
                }
            }
        }
        // Independent components may share prescribed voltages but no
        // storage, gates driven by storage, or coupling capacitances.
        Join join(node.size());
        vector<std::pair<int,int>> used;
        for (int k = 0; k < int(c.devices.size()); ++k) {
            const Device& d = c.devices[k];
            int i = d.pin[0]+1, j = d.pin[1]+1, l = d.pin[2]+1;
            if (d.kind == Kind::C && i && j) {
                if (!node[i].cap || !node[j].cap ||
                    !consistent_voltage(node[i].init,node[j].init,d.ic)) return false;
                join.merge(i,j);
                used.emplace_back(i,k);
                continue;
            }
            if (d.kind != Kind::NMOS && d.kind != Kind::PMOS) continue;
            if (i == l || (!node[i].cap && !node[l].cap)) continue;
            if (!coupled && node[j].slot >= 0 &&
                (!j || node[j].supply->source.wave == Wave::DC)) {
                const double vg = x[node[j].slot];
                if (d.kind == Kind::NMOS ? vg-lo < d.model.vto : vg-hi > d.model.vto) continue;
            }
            int root = node[i].cap ? i : l;
            auto connect = [&](int p) { if (node[p].cap) join.merge(p,root); };
            connect(i); connect(l);
            if (const auto* a = node[j].aux) {
                for (int n : {1,2,3}) connect(a->pin[n]+1);
            } else connect(j);
            used.emplace_back(root,k);
        }
        vector<Group> groups(node.size());
        for (int i = 1; i < int(node.size()); ++i)
            if (node[i].cap) groups[join.root(i)].nodes.push_back(i);
        for (auto [i,k] : used) groups[join.root(i)].devices.push_back(k);

        vector<Link> links;
        // Structural equality under declaration-order local numbering.
        // Full keys include every physical coefficient and rail identity.
        // A change of declaration order can cost reuse, never correctness.
        std::map<Key,int> known;
        Key key;
        for (auto& g : groups) if (!g.nodes.empty()) {
            const int start = x.size();
            const size_t count = channels.size(), edge = links.size();
            for (int i : g.nodes) {
                node[i].slot = x.size();
                x.push_back(node[i].init);
                inv.push_back(node[i].cap);
            }
            auto slot = [&](int p) { return node[p+1].slot; };
            bool idle = true;
            for (int k : g.devices) {
                const auto& d = c.devices[k];
                auto [p, gate, s, bulk] = d.pin;
                if (d.kind == Kind::C) {
                    links.push_back({slot(p),slot(gate),d.value});
                    continue;
                }
                const auto& m = d.model;
                Channel a{slot(p),slot(s),slot(gate),0,0,0,
                          d.kind == Kind::NMOS ? 1. : -1.,m.vto,m.kp*(d.w/d.l),m.lambda};
                if (const auto* e = node[gate+1].aux) {
                    a.bias = slot(e->pin[1]);
                    a.plus = slot(e->pin[2]);
                    a.minus = slot(e->pin[3]);
                    a.gain = e->value;
                }
                if (!std::isnormal(a.beta)) return false;
                for (int z : a.pins())
                    if (z > 0 && z < int(rail.size()) && rail[z]->source.wave != Wave::DC) idle = false;
                if (x[a.d] != x[a.s] && !(a.overdrive(x) <= 0)) idle = false;
                channels.push_back(a);
            }
            int representative = -1;
            if (!idle) {
                key.clear();
                auto bits = [&](double y) { key.push_back(std::bit_cast<std::uint64_t>(y)); };
                auto pin = [&](int i) { key.push_back(i < start ? i : rail.size() + i - start); };
                key.push_back(g.nodes.size());
                for (int i : g.nodes) { bits(node[i].cap); bits(node[i].init); }
                key.push_back(links.size() - edge);
                for (size_t i = edge; i < links.size(); ++i) {
                    pin(links[i].a); pin(links[i].b); bits(links[i].c);
                }
                for (size_t i = count; i < channels.size(); ++i) channels[i].describe(pin,bits);
                auto [it, inserted] = known.try_emplace(key,start);
                if (inserted) continue;
                representative = it->second;
            }
            for (int i : g.nodes)
                node[i].slot = idle ? -1 : representative + (node[i].slot-start);
            x.resize(start); inv.resize(start);
            channels.resize(count); links.resize(edge);
        }
        if (!links.empty() && !fold_branches(links)) return false;
        const int r = rail.size();
        for (const auto& a : channels) {
            for (int p : {a.bias,a.plus,a.minus}) for (int q : {a.d,a.s})
                if (p >= r && q >= r && p != q) controls.emplace_back(std::min(p,q),std::max(p,q));
        }
        std::sort(controls.begin(),controls.end());
        controls.erase(std::unique(controls.begin(),controls.end()),controls.end());
        return factor(links);
    }

    void derivative(const Vec& v, Vec& f) const {
        std::fill(f.begin(), f.end(), 0.);
        for (const auto& a : channels) {
            const double i = a.current(v);
            f[a.d] -= i;
            f[a.s] += i;
        }
        for (auto l : leaves) f[l.parent] += l.ratio * f[l.child];
        for (size_t i = rail.size(); i < x.size(); ++i) f[i] *= inv[i];
        for (auto it = leaves.rbegin(); it != leaves.rend(); ++it)
            f[it->child] += it->ratio * f[it->parent];
    }

    double voltage(int p, const Vec& v) const {
        auto terminal = [&](int i) {
            const Node& a = node[i+1];
            return a.slot < 0 ? a.init : v[a.slot];
        };
        const auto* a = node[p+1].aux;
        return a ? terminal(a->pin[1]) + a->value*(terminal(a->pin[2])-terminal(a->pin[3]))
                 : terminal(p);
    }
};

// A full post-write audit can ask for every physical storage voltage at
// one instant. Evaluate a point query only on the containing step.
class Readout {
    const Circuit& c;
    const Network& net;
    Circuit continuous;
    vector<int> probes, points, ids;
    Results result;
    size_t next = 0;
    Vec out;
    std::unique_ptr<Meter> meter;
    Sample verify;
public:
    Readout(const Circuit& c, const Network& net) : c(c), net(net), result(c.queries.size()) {
        continuous.opt = c.opt;
        for (int i = 0; i < int(c.queries.size()); ++i) {
            const auto& q = c.queries[i];
            if (q.metric == Metric::Value) {
                points.push_back(i);
            } else {
                for (int p : {q.index,q.negative}) if (p >= 0) probes.push_back(p);
                ids.push_back(i);
                continuous.queries.push_back(q);
            }
        }
        std::sort(points.begin(), points.end(), [&](int i, int j) {
            return c.queries[i].at < c.queries[j].at;
        });
        std::sort(probes.begin(), probes.end());
        probes.erase(std::unique(probes.begin(), probes.end()), probes.end());
        if (!net.channels.empty() && c.nodes+1-int(net.rail.size()) <= max_startup_states)
            verify = nonlinear_regeneration(c);
        if (verify || !ids.empty()) out.resize(c.nodes);
        if (!ids.empty()) meter = std::make_unique<Meter>(continuous);
    }

    void sample(double begin, double end, const Vec& prior) {
        while (next < points.size() && c.queries[points[next]].at <= end) {
            const int id = points[next++];
            const auto& q = c.queries[id];
            auto read = [&](const Vec& v) {
                return net.voltage(q.index,v) - net.voltage(q.negative,v);
            };
            double y = read(net.x);
            if (q.at < end) y = std::lerp(read(prior),y,(q.at-begin)/(end-begin));
            if (!std::isfinite(y)) throw Error("E_TRACE", "Nonfinite value for " + q.name);
            result[id] = Result{"V", y};
        }
        // The startup projection needs the physical voltages, including
        // unobserved nodes that map to a folded representative.
        if (verify) {
            for (int p=0; p<c.nodes; ++p) out[p] = net.voltage(p,net.x);
            if (end > begin) verify(end,out);
        } else if (meter) {
            for (int p : probes) out[p] = net.voltage(p,net.x);
        }
        if (meter) meter->sample(end,out);
    }

    Results finish() {
        if (next != points.size()) throw Error("E_TRACE", "Missing memory checkpoint.");
        if (meter) {
            const auto data = meter->finish();
            for (size_t i = 0; i < ids.size(); ++i) result[ids[i]] = data[i];
        }
        return std::move(result);
    }
};
} // namespace

bool memory(const Circuit& c, Results& results, Stats& stats) {
    Network net;
    if (!net.compile(c)) return false;
    Readout meter(c,net);
    Vec& x = net.x;
    const size_t n = x.size(), r = net.rail.size();
    stats.active_states = n-r;
    stats.method = "memory";
    const auto& opt = c.opt;
    Vec stage(n), y(n), k1(n), k2(n), k3(n), k4(n);
    double t = 0, h = std::min(opt.maxstep,opt.stop);
    meter.sample(0,0,x);
    net.derivative(x,k1);
    stats.device_evals += net.channels.size();
    // Bogacki-Shampine 3(2) with endpoint derivative reuse. Never cross a
    // prescribed source corner. Also limit bend in each linear Meter segment.
    while (t < opt.stop) {
        if (stats.steps >= opt.maxsteps)
            throw Error("E_STEPS", "Memory step limit reached. Increase maxsteps or use --generic.");
        double edge = opt.stop;
        for (size_t i = 1; i < r; ++i) edge = std::min(edge, net.rail[i]->source.next(t));
        double end = std::min(edge,t+std::min(h,opt.maxstep));
        h = end-t;
        if (!(h > 0)) throw Error("E_TIME_RESOLUTION", "Cannot advance memory transient time.");
        for (size_t i = 1; i < r; ++i) {
            const auto* d = net.rail[i];
            y[i] = d->source.at(end,d->value);
            stage[i] = std::midpoint(x[i], y[i]);
        }
        for (size_t i=r; i<n; ++i) stage[i] = x[i] + h*0.5*k1[i];
        net.derivative(stage,k2);
        for (size_t i=1; i<r; ++i) stage[i] = std::lerp(x[i], y[i], 0.75);
        for (size_t i=r; i<n; ++i) stage[i] = x[i] + h*0.75*k2[i];
        net.derivative(stage,k3);
        for (size_t i=r; i<n; ++i)
            y[i] = x[i] + h*((2*k1[i]+3*k2[i]+4*k3[i])/9);
        net.derivative(y,k4);
        stats.device_evals += 3*net.channels.size();
        double error = 0;
        for (size_t i=r; i<n; ++i) {
            const double tol = opt.atol + opt.rtol * std::max(std::abs(x[i]),std::abs(y[i]));
            const double defect = h*std::abs(6*k2[i]+8*k3[i]-5*k1[i]-9*k4[i])/72;
            const double bend = h*std::max(std::abs(k4[i]-k1[i]),std::abs(k3[i]-k2[i]))/8;
            const double ratio = std::max(defect,bend)/tol;
            if (!std::isfinite(ratio) || !std::isfinite(y[i])) { error = infinity; break; }
            error = std::max(error,ratio);
        }
        // A regenerative pair can hide a nanovolt differential beneath
        // a volt of common mode. Control its curvature in differential
        // coordinates, down to roundoff and a small absolute floor.
        for (auto [p,q] : net.controls) {
            const double gap = std::max(std::abs(x[p]-x[q]),std::abs(y[p]-y[q]));
            const double roundoff = std::abs(x[p])+std::abs(x[q])+std::abs(y[p])+std::abs(y[q]);
            const double tol = opt.rtol*(gap + 0.02*opt.atol) +
                               16*std::numeric_limits<double>::epsilon()*roundoff;
            const double bend = std::max(std::abs((k1[p]-k1[q])-(k4[p]-k4[q])),
                                         std::abs((k3[p]-k3[q])-(k2[p]-k2[q])));
            error = std::max(error,h*bend/(8*tol));
        }
        // A gate can turn on after the last interior stage just as its
        // drain reaches the source potential. Every sampled current then
        // vanishes despite a real intervening pulse. At cutoff transitions
        // check a charge envelope along the line between trial endpoints.
        // Overdrive is the maximum of two affine functions. A positive
        // grounded capacitance bounds the infinity norm of C^-1.
        if (error <= 1) for (const auto& a : net.channels) {
            const double u = a.overdrive(x), v = a.overdrive(y);
            if ((u > 0) == (v > 0)) continue;
            const double on = std::max(u,v);
            const double swing = std::max(std::abs(x[a.d]-x[a.s]),std::abs(y[a.d]-y[a.s]));
            const double current = a.beta*on*std::min(swing,0.5*on)*(1+a.lambda*swing);
            error = std::max(error, h * current * net.max_inv / opt.atol);
        }
        h *= error == 0 ? 4 : std::clamp(0.9/std::sqrt(error),0.15,4.);
        if (error > 1) {
            if (!(t+h < end))
                throw Error("E_TIME_RESOLUTION", "Cannot refine the memory transient step.");
            ++stats.rejected;
            continue;
        }
        x.swap(y);
        k1.swap(k4);
        meter.sample(t,end,y);
        t = end;
        ++stats.steps;
    }
    results = meter.finish();
    return true;
}
} // namespace mirch
