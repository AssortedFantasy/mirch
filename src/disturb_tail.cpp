#include "disturb_tail.hpp"
#include "system.hpp"

#include <algorithm>
#include <cmath>
#include <queue>

namespace mirch {
namespace {
// Bounds here concern the continuous equations. Solver integration and
// measurement error are checked separately by repeated acceptance grids.
double up(double v) { return std::nextafter(v, infinity); }
double down(double v) { return std::nextafter(v, 0.); }

struct Channel { int output; double beta, lambda; };
struct Node {
    bool prescribed = false, moving = false, seed = false, keep = false;
    double cap = 0, linked = 0, mass = 0, row = 0, gate = 0, weight = 1, ratio = 0;
    int parents = 0;
    vector<int> neighbors, family;
    vector<Channel> children;
};
} // namespace

bool cut_tail(const Circuit& c, const Projection& map, double threshold, Tail& tail) {
    if (c.opt.given || !c.queries.empty() || c.nodes < 16) return false;
    vector<Node> x(c.nodes);
    auto port = [&](int i) { return i < 0 || x[i].prescribed; };
    auto moving = [&](int i) { return i >= 0 && x[i].moving; };
    double low = 0, high = 0;
    for (const auto& d : c.devices) {
        if (d.kind != Kind::V) continue;
        int a = d.pin[0], b = d.pin[1], p = std::max(a,b);
        if ((a < 0) == (b < 0) || x[p].prescribed) return false;
        x[p].prescribed = true;
        x[p].moving = d.source.wave != Wave::DC;
        auto add = [&](double v) {
            if (a < 0) v = -v;
            low = std::min(low,v);
            high = std::max(high,v);
        };
        const auto& levels = d.source.args;
        if (d.source.wave == Wave::DC) add(d.value);
        else if (d.source.wave == Wave::PWL) {
            for (size_t i = 1; i < levels.size(); i += 2) add(levels[i]);
        } else if (d.source.wave == Wave::Pulse) {
            add(levels[0]);
            add(levels[1]);
        } else return false;
    }
    const double swing = up(high-low);
    vector<Entry> mutual;
    auto capacitor = [&](int i, int j, double value) {
        if (!value || i == j) return;
        if (port(i)) std::swap(i,j);
        if (port(i)) return;
        x[i].cap = down(x[i].cap+value);
        if (!port(j)) {
            x[j].cap = down(x[j].cap+value);
            for (int k : {i,j}) x[k].linked = up(x[k].linked+value);
            x[i].neighbors.push_back(j);
            x[j].neighbors.push_back(i);
            mutual.push_back({i,j,value});
        }
        if (moving(j)) x[i].seed = true;
    };
    for (const auto& d : c.devices) {
        auto [i,j,s,b] = d.pin;
        if (d.kind == Kind::V) continue;
        if (d.kind == Kind::C) {
            capacitor(i,j,d.value);
        } else if (d.kind == Kind::R) {
            if (port(i)) std::swap(i,j);
            if (port(i) || i == j) continue;
            if (!port(j)) return false;
            if (moving(j)) x[i].seed = true;
        } else if (d.kind == Kind::NMOS || d.kind == Kind::PMOS) {
            const auto& m = d.model;
            if (m.level != 1 || m.gamma || m.lambda < 0 ||
                s != b || !port(s) || moving(s) || port(i)) return false;
            // Fixed overlap capacitances stay on the physical pins.
            // A gate family stays together at the cut, so a mutual
            // overlap never needs a substitute boundary capacitor.
            capacitor(j,s,m.cgs);
            capacitor(j,i,m.cgd);
            if (!port(j)) {
                double beta = up(m.kp * up(d.w/d.l));
                x[j].children.push_back({i,beta,m.lambda});
                ++x[i].parents;
                x[i].family.push_back(j);
                x[j].family.push_back(i);
            } else if (moving(j)) x[i].seed = true;
        } else return false;
    }

    vector<int> order, wave;
    double rho = 0;
    int count = 0;
    for (int i = 0; i < c.nodes; ++i) {
        auto& v = x[i];
        if (v.prescribed) continue;
        ++count;
        if (!(v.cap > 0 && std::isfinite(v.cap))) return false;
        v.row = up(up(2*v.linked)/v.cap);
        rho = std::max(rho,v.row);
        if (!v.parents) order.push_back(i);
        // A follower might amplify a quiet input. Retain its capacitive
        // neighbors even when that follower has no direct external drive.
        if (v.seed || (v.parents && v.linked)) {
            v.keep = true;
            wave.push_back(i);
        }
    }
    if (!(rho < 1) || wave.empty()) return false;
    const double envelope = up(up(2*swing)/down(1-rho));
    for (size_t k = 0; k < order.size(); ++k)
        for (const auto& channel : x[order[k]].children)
            if (--x[channel.output].parents == 0) order.push_back(channel.output);
    if (int(order.size()) != count) return false;

    // Weight errors by 2^(-k t/T). The last-zero bound on capacitive
    // coupling is unchanged. The integrated gain of a gate now includes
    // at most T/(k log 2) < 1.5 T/k of effective time. Pay back the full
    // 2^k when selecting the spatial radius. Try ordinary time first.
    auto certify = [&](int k) {
        double largest = 1;
        for (auto& v : x) v.gate = v.mass = 0;
        for (int u : order) {
            auto& source = x[u];
            source.weight = source.gate ? up(1 + source.gate) : 1;
            largest = std::max(largest,source.weight);
            for (auto [i,beta,lambda] : source.children) {
                auto& v = x[i];
                // Bound capacitive overshoot before using the gate slope.
                double span = up(up(swing + up(v.row * envelope)) + (v.seed ? swing : 0));
                double gm = up(up(beta*span) * up(1+up(lambda*span)));
                double ratio = up(up(c.opt.stop * gm)/v.cap);
                if (k) ratio = up(ratio * (1.5/k));
                v.gate = up(v.gate + up(source.weight*ratio));
            }
        }

        // A strict weighted contraction includes both directions of feedback
        // capacitors. A bad weight choice merely requests a larger solve.
        for (auto [i,j,value] : mutual) {
            x[i].mass = up(x[i].mass + up(value * x[j].weight));
            x[j].mass = up(x[j].mass + up(value * x[i].weight));
        }
        for (auto& v : x) {
            if (v.prescribed) continue;
            v.ratio = up(up(v.gate + up(2*v.mass/v.cap)) / v.weight);
            if (!(v.ratio < 1)) return infinity;
        }
        return std::ldexp(largest,k);
    };
    double gain = infinity;
    int bad = 1, good = 0;
    for (int k = 0; k <= 512;) {
        double factor = certify(k);
        if (std::isfinite(factor)) {
            gain = factor;
            tail.discount = good = k;
            if (!k) break;
        } else if (k) bad = k;
        if (good && good-bad <= 1) break;
        k = good ? (bad+good)/2 : 2*bad;
    }
    if (!std::isfinite(gain)) return false;

    // Between the last zero of a voltage displacement and its peak, a
    // stationary shunt only drains charge. Each coupled terminal changes
    // by at most twice its own peak. A driven shunt may move by one swing
    // plus one further swing from capacitors tied to prescribed sources.
    // A(d) <= 2*swing/(1-rho) * rho^d at distance d from any drive.
    double bound = up(gain * envelope);
    const double budget = std::min(c.opt.atol * .01, 1e-10 * std::max(1.,std::abs(threshold)));
    if (!(budget > 0 && std::isfinite(bound))) return false;
    size_t begin = 0;
    for (int hops = 1; ; ++hops) {
        bound = up(bound*rho);
        if (bound <= budget) {
            tail.radius = hops;
            tail.bound = bound;
            break;
        }
        size_t end = wave.size();
        if (begin == end) break;
        while (begin < end) {
            for (int j : x[wave[begin++]].neighbors) {
                if (x[j].keep) continue;
                x[j].keep = true;
                wave.push_back(j);
            }
        }
    }

    // Never split a directed gate dependency. Holding a distant primary
    // fixed at its DC value changes the retained solution by at most the
    // same bound. The weighted maximum error inside must be smaller than
    // the maximum over both sides by the strict contraction test above.
    auto complete = [&] {
        for (size_t i = 0; i < wave.size(); ++i) {
            for (int j : x[wave[i]].family) {
                if (x[j].keep) continue;
                x[j].keep = true;
                wave.push_back(j);
            }
        }
        return wave.size() * 4 < 3u*count;
    };
    if (!tail.radius || !complete()) {
        // Feedback at every site can make all cells provisional seeds.
        // Start again from just actual drives. For each unforced i the
        // weighted displacement is at most ratio_i times the largest
        // predecessor displacement. All ratios are < 1, so a maximum
        // must come from a drive and a max-priority path settles it once.
        auto paths = [&](int k) {
            double factor = certify(k);
            if (!std::isfinite(factor)) return false;
            vector<double> pending(c.nodes);
            vector<int> hops(c.nodes);
            std::priority_queue<std::pair<double,int>> queue;
            wave.clear();
            for (int i : order) {
                x[i].keep = false;
                if (x[i].seed) queue.emplace(pending[i] = up(envelope/x[i].weight),i);
            }
            bool found = false;
            while (!queue.empty()) {
                auto [score,i] = queue.top();
                queue.pop();
                if (x[i].keep) continue;
                if (up(score*factor) <= budget) {
                    tail.radius = hops[i];
                    tail.bound = up(score*factor);
                    tail.paths = found = true;
                    break;
                }
                auto visit = [&](int j, int extra) {
                    if (x[j].keep) return;
                    double next = std::min(score,up(score*x[j].ratio));
                    if (next <= pending[j]) return;
                    hops[j] = hops[i]+extra;
                    queue.emplace(pending[j] = next,j);
                };
                x[i].keep = true;
                wave.push_back(i);
                for (int j : x[i].neighbors) visit(j,1);
                for (const auto& m : x[i].children) visit(m.output,0);
            }
            return found && complete();
        };
        // The smallest valid discount can leave one row arbitrarily
        // close to 1. Try stronger discounts while the retained set
        // remains large. Every candidate pays its own full 2^k factor.
        vector<int> best;
        double bound_best = 0;
        int radius_best = 0;
        for (int k = tail.discount; k <= 512; k = std::max(4,2*k)) {
            if (!paths(k)) continue;
            if (!best.empty() && wave.size() >= best.size()) break;
            best = wave;
            bound_best = tail.bound;
            radius_best = tail.radius;
            tail.discount = k;
            if (best.size()*4 < size_t(count)) break;
        }
        if (best.empty()) return false;
        tail.bound = bound_best;
        tail.radius = radius_best;
        for (int i : order) x[i].keep = false;
        for (int i : best) x[i].keep = true;
    }

    // Prove nominal, zero-current values for omitted nodes at t=0. This
    // prevents hiding a floating component or a competing DC solution.
    Circuit dc = c;
    std::erase_if(dc.devices,[](const Device& d) { return d.kind == Kind::C; });
    for (auto& d : dc.devices) {
        if (d.kind != Kind::V) continue;
        d.value = d.source.at(0,d.value);
        d.source.wave = Wave::DC;
    }
    auto nominal = localize(dc,false);
    auto omit = [&](int i) { return !port(i) && !x[i].keep; };
    Circuit& core = tail.core;
    core.opt = c.opt;
    vector<int> index(c.size(), -1);
    for (int i = 0; i < c.size(); ++i) {
        if (i < c.nodes && !port(i)) {
            if (!std::isfinite(nominal.fixed[i])) return false;
            if (omit(i)) {
                if (std::abs(nominal.fixed[i]-threshold) <= tail.bound) return false;
                continue;
            }
        }
        index[i] = core.size();
        core.names.push_back(c.names[i]);
        if (i < c.nodes) ++core.nodes;
    }
    auto remap = [&](int& i) { if (i >= 0) i = index[i]; };
    for (const auto& d : c.devices) {
        int a = d.pin[0], b = d.pin[1];
        if (d.kind == Kind::C) {
            // At a cut, preserve the diagonal charge derivative on the
            // retained side by replacing the fixed far end with ground.
            if ((omit(a) && (port(b) || omit(b))) || (omit(b) && port(a))) continue;
        } else if (omit(a) || omit(b)) continue;
        auto& kept = core.devices.emplace_back(d);
        for (int& p : kept.pin) remap(p);
        remap(kept.branch);
    }
    tail.map = map;
    tail.approximate.resize(map.fixed.size());
    for (size_t k = 0; k < map.fixed.size(); ++k) {
        if (std::isfinite(map.fixed[k])) continue;
        int i = map.index[k];
        if (omit(i)) {
            tail.map.fixed[k] = nominal.fixed[i];
            tail.approximate[k] = true;
        }
        tail.map.index[k] = index[i];
    }
    return true;
}
}
