#include "error.hpp"
#include "analysis.hpp"
#include "dc.hpp"
#include "race.hpp"
#include "logic/capture.hpp"
#include "logic/charge.hpp"
#include "logic/session.hpp"
#include "logic/graph.hpp"
#include "logic/wave.hpp"
#include <algorithm>
#include <cmath>

namespace mirch {
namespace directed {
namespace {
struct Port {
    int index, drive;
    const Waveform* signal;
    size_t cursor = 0;
    double limit = 0, rate = 0;
    void advance(double t) {
        if (t < limit) return;
        while ((*signal)[cursor].end <= t) ++cursor;
        auto& s = (*signal)[cursor];
        limit = s.next_turn(t);
        rate = s.rate();
    }
};

struct Network {
    const Circuit& c;
    Stats stats;
    Results results;
    vector<Waveform> signals;
    vector<const Device*> clamps;
    vector<Group> groups;
    vector<vector<int>> charges, voltages;
    vector<int> owner, drive;
    Replay replay;
    Vec init, sensitivity;
    const Vec& refinement;
    vector<int> order, retain;
    vector<Waveform> snapshots;
    History* history = nullptr;
    vector<std::uint64_t> identity;
    long long skipped = 0;
    double static_rail = 0;

    Network(const Circuit& c, const Vec& refinement)
        : c(c), results(c.queries.size()), signals(c.nodes), clamps(c.nodes),
          charges(c.nodes), voltages(c.nodes), owner(c.nodes,-1), drive(c.nodes,-1), init(c.nodes),
          sensitivity(c.queries.size()), refinement(refinement) {}

    bool free(int pin) const { return pin >= 0 && !clamps[pin]; }

    bool input(const Device& d) {
        const int p = d.pin[0], m = d.pin[1], i = std::max(p,m);
        if (i < 0 || std::min(p,m) >= 0 || clamps[i]) return false;
        clamps[i] = &d;
        const int sign = p < 0 ? -1 : 1;
        const auto& src = d.source;
        if (src.wave != Wave::Pulse && src.wave != Wave::PWL && src.wave != Wave::DC)
            return false;
        double t = 0, v = sign*src.at(0,d.value);
        while (t < c.opt.stop) {
            double u = std::min(src.next(t),c.opt.stop);
            if (!(u > t) || int(signals[i].size()) >= c.opt.maxsteps) return false;
            double z = sign*src.at(u,d.value);
            signals[i].push_back({t,u,v,z,z-v,z-v});
            t = u;
            v = z;
        }
        return true;
    }

    // Dynamic nodes connected by source/drain paths, resistors or mutual
    // capacitors share one grid. An insulated gate transmits voltage only.
    bool partition(bool automatic) {
        Sets sets(c.nodes);
        vector<bool> given(c.nodes);
        for (auto& d : c.devices) {
            if (d.kind == Kind::V && !input(d)) return false;
        }
        for (auto& d : c.devices) {
            int p = d.pin[0], m = d.pin[1];
            if (d.kind == Kind::V) continue;
            if (d.kind == Kind::NMOS || d.kind == Kind::PMOS) {
                if (d.model.level != 1 || d.model.cgs || d.model.cgd)
                    return false;
                m = d.pin[2];
            } else if (d.kind != Kind::R && d.kind != Kind::C) return false;
            if (p == m || !(free(p) || free(m))) return false;
            if (free(p) && free(m)) {
                sets.join(p,m);
            } else {
                const int rail = free(p) ? m : p;
                if (rail >= 0 && clamps[rail]->source.wave != Wave::DC) return false;
                if (d.kind == Kind::C) {
                    if (rail >= 0) return false;
                    int i = std::max(p,m);
                    double ic = p < 0 ? -d.ic : d.ic;
                    if (given[i] && init[i] != ic) return false;
                    given[i] = true;
                    init[i] = ic;
                }
            }
        }
        for (int i = 0; i < c.nodes; ++i) {
            if (!free(i)) continue;
            if (!given[i]) return false;
            int root = sets.root(i);
            if (owner[root] < 0) {
                owner[root] = int(groups.size());
                groups.emplace_back();
            }
            owner[i] = owner[root];
            auto& g = groups[owner[i]];
            g.nodes.push_back(i);
            if (g.nodes.size() > max_nodes) return false;
        }
        if (groups.empty()) return false;
        for (auto& d : c.devices) {
            if (d.kind == Kind::V) continue;
            int p = d.pin[0], m = d.pin[1];
            bool mos = d.kind == Kind::NMOS || d.kind == Kind::PMOS;
            if (mos) m = d.pin[2];
            int id = owner[free(p) ? p : m];
            auto& g = groups[id];
            g.devices.push_back(&d);
            auto depend = [&](int pin) {
                if (!free(pin) || owner[pin] == id) return;
                groups[owner[pin]].next.push_back(id);
                ++g.needs;
            };
            if (mos) {
                depend(d.pin[1]);
                if (d.model.gamma) depend(d.pin[3]);
            }
            if (d.kind == Kind::C && free(p) && free(m) && c.opt.given &&
                init[p]-init[m] != d.ic) return false;
        }
        if (automatic && !static_cmos()) return false;
        if (!c.opt.given) {
            // Share the off-stack charge convention with both integrators.
            stats.neutral_stack.clear(); // report once across timing refinements
            init = transient_bias(c,stats);
        }
        return true;
    }

    // Automatic dispatch is narrower than the forced numerical path.
    // Require rail-bounded drives and ICs, complementary stacks with
    // anchored bulks and no gate inside its own channel component.
    bool static_cmos() {
        int high = -1;
        double vt_n = 0, vt_p = 0;
        for (const auto& group : groups) {
            bool ground = false, power = false;
            for (auto d : group.devices) {
                if (d->kind == Kind::C) continue;
                auto [p,g,s,b] = d->pin;
                if (free(g) && owner[g] == owner[group.nodes.front()]) return false;
                if (d->kind == Kind::NMOS) {
                    if (b >= 0 || !(d->model.vto > 0)) return false;
                    if ((!free(p) && p >= 0) || (!free(s) && s >= 0)) return false;
                    if (p < 0 || s < 0) ground = true;
                    vt_n = std::max(vt_n,d->model.vto);
                } else if (d->kind == Kind::PMOS) {
                    if (b < 0 || free(b) || !(d->model.vto < 0)) return false;
                    if (high >= 0 && high != b) return false;
                    high = b;
                    if ((!free(p) && p != high) || (!free(s) && s != high)) return false;
                    if (p == high || s == high) power = true;
                    vt_p = std::max(vt_p,-d->model.vto);
                } else return false;
            }
            if (!ground || !power) return false;
        }
        if (high < 0) return false;
        double rail = signals[high].front().y;
        if (!(vt_n+vt_p < rail)) return false;
        for (int i = 0; i < c.nodes; ++i) {
            if (init[i] < 0 || init[i] > rail) return false;
            for (auto& span : signals[i])
                if (span.y < 0 || span.y > rail || span.z < 0 || span.z > rail) return false;
        }
        // Near a rail an arbitrarily small numerical overshoot can invent
        // a crossing of an asymptote. Keep such requests off this path.
        double margin = 4*std::min(2e-4*rail,0.1*(c.opt.rtol*rail+c.opt.atol));
        for (auto& q : c.queries) {
            if ((q.metric == Metric::Rise || q.metric == Metric::Fall) &&
                !(q.level > margin && q.level < rail-margin)) return false;
        }
        static_rail = rail;
        return true;
    }

    bool request() {
        vector<int> supply(c.size(),-1);
        for (int i = 0; i < c.nodes; ++i)
            if (clamps[i]) supply[clamps[i]->branch] = i;
        for (int k = 0; k < int(c.queries.size()); ++k) {
            auto& q = c.queries[k];
            if (q.current) {
                if (q.metric != Metric::Integral || supply[q.index] < 0) return false;
                charges[supply[q.index]].push_back(k);
                results[k] = Result{unit(q)};
            } else {
                if (q.index < 0 || q.negative >= 0 || q.metric == Metric::Integral) return false;
                voltages[q.index].push_back(k);
            }
        }
        return true;
    }

    bool selected(int i) const { return !retain.empty() && retain[i] >= 0; }

    bool observe(int i, const Waveform& w, double tol = 0) {
        if (selected(i)) snapshots[retain[i]] = w;
        for (int k : voltages[i])
            if (!measure(w,c.queries[k],results[k],tol,sensitivity[k])) return false;
        return true;
    }

    struct Local {
        Block block{};
        vector<Port> ports;
        CurrentWindows current;
        CurrentTape* tape = nullptr;
        vector<int> rails;
        Step step;
        double sum_c = 0, swing = 0, tol = 0;
        double low = infinity, high = -infinity;

        bool compile(Network& net, const Group& group) {
            vector<int> ids = group.nodes;
            block.n = int(ids.size());
            for (int i = 0; i < block.n; ++i) step.x[i] = net.init[ids[i]];
            auto pin = [&](int global) {
                auto it = std::find(ids.begin(),ids.end(),global);
                int i = int(it-ids.begin());
                if (it != ids.end()) return i;
                ids.push_back(global);
                if (global >= 0) {
                    int d = net.drive[global];
                    ports.push_back({i,d,&net.signals[d]});
                    for (int k : net.charges[global]) {
                        auto& q = net.c.queries[k];
                        double sign = net.clamps[global]->pin[0] < 0 ? -1. : 1.;
                        current.probes.push_back({i,k,sign,q.from,q.to});
                    }
                }
                return i;
            };
            Matrix cap{};
            for (auto d : group.devices) {
                int p = pin(d->pin[0]), m = pin(d->pin[1]);
                if (d->kind == Kind::C) {
                    if (p < block.n) cap[p][p] += d->value;
                    if (m < block.n) cap[m][m] += d->value;
                    if (p < block.n && m < block.n) {
                        cap[p][m] -= d->value;
                        cap[m][p] -= d->value;
                        block.diagonal = false;
                    }
                    sum_c += d->value;
                } else if (d->kind == Kind::R) {
                    block.channels.push_back({p,-1,m,1/d->value,0,0,0});
                } else {
                    int s = pin(d->pin[2]);
                    double sign = d->kind == Kind::NMOS ? 1 : -1;
                    double beta = d->model.kp*(d->w/d->l);
                    Channel channel{p,m,s,beta,sign,sign*d->model.vto,d->model.lambda};
                    if (!(beta > 0) || !std::isfinite(beta)) return false;
                    if (d->model.gamma) {
                        channel.body = pin(d->pin[3]);
                        channel.gamma = d->model.gamma;
                        channel.phi = d->model.phi;
                        channel.root = std::sqrt(channel.phi);
                    }
                    block.channels.push_back(channel);
                }
            }
            block.pins = int(ids.size());
            if (block.pins > max_pins || !(sum_c > 0) || !std::isfinite(sum_c)) return false;
            // The only nonzero voltage-source currents come from pins
            // incident on a conductive channel. A gate alone draws zero.
            for (auto& p : ports)
                for (auto& m : block.channels) if (p.index == m.d || p.index == m.s) {
                    rails.push_back(p.index);
                    break;
                }
            current.prepare();
            for (int i = 0; i < block.n; ++i) {
                if (!(cap[i][i] > 0)) return false;
                if (block.diagonal) {
                    block.inv[i][i] = 1/cap[i][i];
                } else {
                    auto a = cap;
                    block.inv[i][i] = 1;
                    if (!directed::solve<0>(block.n,a,block.inv[i])) return false;
                    // Bound infinity-norm conditioning. The absolute row sum
                    // of C is at most twice the sum of its branch capacitors.
                    double norm = 0;
                    for (int j = 0; j < block.n; ++j) norm += std::abs(block.inv[i][j]);
                    if (!(2*sum_c*norm < 1e8)) return false;
                }
                if (!std::isfinite(block.inv[i][i])) return false;
            }
            for (auto& p : ports) step.x[p.index] = p.signal->front().y;
            // Scale by this component's energy-storing and driven nodes.
            // An unrelated high-voltage source must not loosen local error.
            auto bound = [&](int pin) {
                low = std::min(low,step.x[pin]);
                high = std::max(high,step.x[pin]);
            };
            for (int i = 0; i < block.n; ++i) bound(i);
            for (auto& m : block.channels) {
                bound(m.d);
                bound(m.s);
            }
            swing = std::max(std::abs(low),std::abs(high));
            if (!swing) swing = 1;
            auto& opt = net.c.opt;
            tol = std::min(2e-4*swing,0.1*(opt.rtol*swing+opt.atol));
            tol *= net.refinement[group.nodes[0]];
            return std::isfinite(tol) && tol > 0;
        }

        // Hold an almost-settled state only inside an invariant box.
        // Nodes sharing one centre exchange current passively. Channels
        // between different centres must be off everywhere in the box.
        // With diagonal C this confines each voltage to its box. Moreover
        // sum C*|x-centre| can only decrease, by at least the total absolute
        // charge delivered to fixed rails over this tail. The entire
        // external gate arc is enclosed by its Bernstein coefficients.
        bool quiet(const Network& net) const {
            if (!block.diagonal || low < 0) return false;
            double radius = std::min({1e-14*swing,tol*0.01,net.c.opt.atol*0.01});
            auto centre = [&](int i) {
                double v = step.x[i];
                if (i < block.n) {
                    if (std::abs(v) <= radius) return 0.;
                    if (std::abs(swing-v) <= radius) return swing;
                }
                return v;
            };
            for (auto& m : block.channels) {
                double d = centre(m.d), s = centre(m.s);
                if (d == s) continue;
                if (m.g < 0 || m.body >= 0) return false;
                double gate = m.sign*centre(m.g);
                if (m.g >= block.n) for (auto& p : ports) if (p.index == m.g) {
                    auto& w = (*p.signal)[p.cursor];
                    gate = std::max({m.sign*w.y,m.sign*(w.y+w.a/3),
                                     m.sign*w.z,m.sign*(w.z-w.b/3)});
                    break;
                }
                double v = std::min(m.sign*d,m.sign*s);
                double guard = 16*std::numeric_limits<double>::epsilon()*swing;
                if (!(gate-v+2*radius+guard < m.threshold)) return false;
            }
            return true;
        }

        // A passive diagonal-C node approaches the enclosing extrema
        // at most exponentially. Starting strictly inside, it cannot
        // hit either boundary in finite time. This also excludes a
        // numerical undershoot through an asymptotic rail.
        void check_boundary(const Query& q, Result& result) const {
            if (!block.diagonal || (q.metric != Metric::Rise && q.metric != Metric::Fall))
                return;
            if (q.level <= low || q.level >= high)
                result = Result{unit(q),0,"no_crossing_in_window"};
            else if (std::min(q.level-low,high-q.level) <= 2e-14*swing)
                result = Result{unit(q),0,"uncertain_crossing"};
        }

        template<int N>
        bool integrate(Network& net, const Group& group) {
            const auto& opt = net.c.opt;
            const int n = N ? N : block.n;
            auto& stats = net.stats;
            if (!block.slope<N>(step.x, step.start_f, step.j1)) return false;
            for (int i = 0; i < block.pins; ++i)
                if (!std::isfinite(step.start_f[i])) return false;
            double t = 0, h = opt.maxstep;
            int failures = 0;
            while (t < opt.stop) {
                double limit = opt.stop, slope = 0;
                for (auto& p : ports) {
                    p.advance(t);
                    limit = std::min(limit,p.limit);
                    slope = std::max(slope,p.rate);
                }
                // With a constant drive and exactly zero residual the
                // continuous solution is stationary all the way to the
                // boundary. Carry any balanced DC current analytically.
                bool stationary = slope == 0 &&
                    std::all_of(step.start_f.begin(),step.start_f.begin()+n,
                                [](double f){ return f == 0; });
                if (stationary || ((slope == 0 || limit-t > opt.maxstep) && quiet(net))) {
                    if (++stats.steps+net.skipped > opt.maxsteps) return false;
                    for (int i = 0; i < n; ++i)
                        net.signals[group.nodes[i]].push_back(
                            {t,limit,step.x[i],step.x[i],0,0});
                    if (stationary) current.accumulate(step,t,limit,true);
                    if (tape) tape->push(step,rails,stationary ? CurrentTape::Rest : CurrentTape::Enclosed);
                    if (slope != 0) {
                        for (auto& p : ports)
                            step.x[p.index] = (*p.signal)[p.cursor].at(limit);
                        if (!block.slope<N>(step.x, step.start_f, step.j1)) return false;
                    }
                    t = limit;
                    h = opt.maxstep;
                    continue;
                }
                double hmax = std::min(opt.maxstep, slope > 0 ? 0.0625*swing/slope : infinity);
                h = std::min(h,hmax);
                double end = std::min(limit,t+h);
                if (!(end > t)) return false;
                h = end-t;
                for (auto& p : ports) {
                    auto& s = (*p.signal)[p.cursor];
                    step.first[p.index] = s.at(t+h/3);
                    step.last[p.index] = s.at(end);
                }
                double e = step.attempt<N>(block,h,tol,stats);
                // Include every clamp in defect control even when the
                // caller did not ask to measure that source's charge.
                for (int i : rails) {
                    double d = step.start_f[i]-1.5*step.first_f[i]+0.5*step.last_f[i];
                    if (!std::isfinite(d)) e = infinity;
                    else e = std::max(e,std::abs(h*d)/(tol*sum_c));
                }
                if (!(e <= 1)) {
                    if (++failures > 30) return false;
                    ++stats.rejected;
                    h *= std::max(0.125,0.8/std::cbrt(e));
                    continue;
                }
                failures = 0;
                if (++stats.steps+net.skipped > opt.maxsteps) return false;
                bool moved = step.collect<N>(block,h);
                for (int i = 0; i < n; ++i) {
                    net.signals[group.nodes[i]].push_back(
                        {t,end,step.x[i],step.last[i],h*step.start_f[i],h*step.last_f[i]});
                }
                current.accumulate(step,t,end,false);
                if (tape) tape->push(step,rails,CurrentTape::Active);
                step.x = step.last;
                if (!moved) step.start_f = step.last_f;
                else if (!block.slope<N>(step.x,step.start_f,step.j1)) return false;
                t = end;
                h *= e > 0.008 ? 0.85/std::cbrt(e) : 4.;
            }
            return true;
        }
    };

    Key persistent(const Local& l) const {
        Key key;
        key.add(l.block,l.step.x);
        key.put(l.sum_c);
        key.put(l.tol);
        key.put(c.opt.maxstep);
        key.put(c.opt.stop);
        key.put(c.opt.rtol);
        key.put(c.opt.atol);
        key.put(l.ports.size());
        for (auto& p : l.ports) {
            key.put(p.index);
            key.data.push_back(identity[p.drive]);
        }
        return key;
    }

    bool process(Group& g) {
        Local l;
        if (!l.compile(*this,g)) return false;
        Key key;
        key.add(l.block,l.step.x);
        key.put(l.sum_c);
        key.put(l.tol);
        key.put(l.ports.size());
        for (auto& p : l.ports) {
            key.put(p.index);
            key.put(p.drive);
        }
        key.put(l.current.probes.size());
        for (auto& p : l.current.probes) {
            key.put(p.pin);
            key.put(p.query);
            key.put(p.sign);
        }
        for (int i : g.nodes) {
            key.put(selected(i));
            key.put(voltages[i].size());
            for (int k : voltages[i]) key.add(c.queries[k]);
        }
        auto [it, fresh] = replay.solved.try_emplace(std::move(key));
        auto& saved = it->second;
        if (fresh) {
            Record* record = nullptr;
            bool reuse = false;
            if (history) {
                int id = owner[g.nodes.front()];
                Key stored = persistent(l);
                record = history->lookup(id,stored);
                reuse = record != nullptr;
                if (reuse) {
                    skipped += record->raw.front().size();
                    if (stats.steps+skipped > c.opt.maxsteps) return false;
                    record->tape.replay(record->raw.front(),l.rails,l.current);
                } else {
                    record = &history->replace(id,std::move(stored),l.block.n);
                    l.tape = &record->tape;
                }
            }
            count_group(stats,reuse);
            if (!reuse) {
                bool ok;
                switch (g.nodes.size()) {
                    case 1: ok = l.integrate<1>(*this,g); break;
                    case 2: ok = l.integrate<2>(*this,g); break;
                    default: ok = l.integrate<0>(*this,g);
                }
                if (!ok) return false;
                if (record && record->tape.dropped) {
                    *record = {};
                    record = nullptr;
                }
            }
            for (size_t j = 0; j < g.nodes.size(); ++j) {
                int i = g.nodes[j];
                if (!observe(i,reuse ? record->raw[j] : signals[i],l.tol)) return false;
                if (selected(i)) saved.retained.push_back(retain[i]);
                for (int k : voltages[i]) {
                    l.check_boundary(c.queries[k],results[k]);
                    saved.voltages.push_back(results[k]);
                    saved.errors.push_back(sensitivity[k]);
                }
                if (reuse) {
                    signals[i] = record->compact[j];
                    identity[i] = record->identity[j];
                } else {
                    if (record) record->raw.push_back(signals[i]);
                    simplify(signals[i],l.tol*0.1);
                    if (history) identity[i] = ++history->next;
                    if (record) {
                        record->identity.push_back(identity[i]);
                        record->compact.push_back(signals[i]);
                    }
                }
                drive[i] = replay.intern(i,signals[i]);
                if (drive[i] != i) Waveform{}.swap(signals[i]);
                else if (history) identity[i] = history->canonical(signals[i],identity[i]);
                saved.signals.push_back(drive[i]);
            }
            if (record && !reuse) history->finish(*record);
            for (auto& p : l.current.probes) saved.charges.push_back(p.total+p.correction);
        } else {
            count_group(stats,true);
            size_t j = 0, v = 0, r = 0;
            for (int i : g.nodes) {
                drive[i] = saved.signals[j++];
                if (selected(i)) snapshots[retain[i]] = snapshots[saved.retained[r++]];
                for (int k : voltages[i]) {
                    results[k] = saved.voltages[v];
                    sensitivity[k] = saved.errors[v++];
                }
            }
        }
        for (size_t j = 0; j < l.current.probes.size(); ++j)
            results[l.current.probes[j].query].value += saved.charges[j];
        return true;
    }

    // Only skip a group after proving unique, bounded startup and
    // dynamics for the *whole* network. With diagonal C, every MOS
    // current is inward at both rail faces. On that invariant box the
    // piecewise channel law is Lipschitz. Source currents are fixed by
    // KCL at uniquely clamped nodes. Only gate dependencies can carry
    // influence out of a group, except for explicitly observed charges.
    vector<bool> demand() {
        if (!c.opt.given || (c.queries.empty() && retain.empty())) return {};
        vector<bool> live(groups.size());
        for (auto it = order.rbegin(); it != order.rend(); ++it) {
            auto& g = groups[*it];
            for (int id : g.next) if (live[id]) live[*it] = true;
            for (int i : g.nodes) if (selected(i) || !voltages[i].empty()) live[*it] = true;
            if (live[*it]) continue;
            for (auto d : g.devices) {
                if (d->kind != Kind::NMOS && d->kind != Kind::PMOS) continue;
                for (int i : {d->pin[0],d->pin[2]})
                    if (i >= 0 && !charges[i].empty()) live[*it] = true;
            }
        }
        if (std::all_of(live.begin(),live.end(),[](bool x){ return x; })) return {};
        if (!static_rail && !static_cmos()) return {};
        for (auto& g : groups) if (!bounded(g,static_rail,c.opt.stop)) return {};
        return live;
    }

    bool run(bool automatic = false) {
        if (!partition(automatic) || !request()) return false;
        if (history && !history->prepare(c.nodes,groups.size())) history = nullptr;
        if (history) identity.resize(c.nodes);
        for (int i = 0; i < c.nodes; ++i) if (clamps[i]) {
            if (!observe(i,signals[i])) return false;
            drive[i] = replay.intern(i,signals[i]);
            if (history && drive[i] == i)
                identity[i] = history->canonical(signals[i],history->input(i,signals[i]));
        }
        auto& ready = order;
        for (int id = 0; id < int(groups.size()); ++id)
            if (!groups[id].needs) ready.push_back(id);
        for (size_t k = 0; k < ready.size(); ++k) {
            auto& g = groups[ready[k]];
            for (int id : g.next) if (!--groups[id].needs) ready.push_back(id);
        }
        if (ready.size() != groups.size()) return false;
        auto live = demand();
        for (int id : ready) {
            if (!live.empty() && !live[id]) {
                count_pruned(stats);
                continue;
            }
            if (!process(groups[id])) return false;
        }
        for (const auto& r : results) if (!std::isfinite(r.value)) return false;
        stats.method = "logic-radau";
        return true;
    }

    // A small absolute error in each time need not give a small error
    // in their difference. Refine both complete upstream cones of each
    // requested close race. Unrelated observations trigger no refinement.
    bool near_ties(const vector<std::pair<int,int>>& pairs, Vec& scale) const {
        vector<bool> refine(groups.size());
        bool any = false;
        for (auto [x,y] : pairs) {
            if (results[x].status != "ok" || results[y].status != "ok") continue;
            auto& a = c.queries[x];
            auto& b = c.queries[y];
            if (drive[a.index] == drive[b.index] && a.level == b.level &&
                a.metric == b.metric && results[x].value == results[y].value) continue;
            double gap = std::abs(results[y].value-results[x].value);
            if (gap > sensitivity[x]+sensitivity[y]) continue;
            for (int j : {a.index,b.index}) {
                if (free(j)) {
                    refine[owner[j]] = true;
                    any = true;
                }
            }
        }
        if (!any) return false;
        for (auto it = order.rbegin(); it != order.rend(); ++it) {
            const auto& g = groups[*it];
            for (int downstream : g.next) if (refine[downstream]) refine[*it] = true;
            if (refine[*it]) for (int i : g.nodes) scale[i] /= 128;
        }
        return true;
    }
};
} // namespace

bool capture(const Circuit& c, const vector<int>& nodes,
             vector<Waveform>& snapshots, Results& results, Stats& stats) {
    if (c.opt.analysis != Analysis::Tran) return false;
    Vec scale(c.nodes,1);
    Network net(c,scale);
    net.retain.assign(c.nodes,-1);
    net.snapshots.resize(nodes.size());
    for (int slot = 0; slot < int(nodes.size()); ++slot) {
        int i = nodes[slot];
        if (i < 0 || i >= c.nodes || net.retain[i] >= 0) return false;
        net.retain[i] = slot;
    }
    if (!net.run()) return false;
    snapshots = std::move(net.snapshots);
    results = std::move(net.results);
    stats = net.stats;
    return true;
}
} // namespace directed

bool logic(const Circuit& c, Results& results, Stats& stats,
           const vector<std::pair<int,int>>& pairs) {
    if (c.opt.analysis != Analysis::Tran) return false;
    auto crossing = [&](int i) {
        if (i < 0 || i >= int(c.queries.size())) return false;
        auto m = c.queries[i].metric;
        return m == Metric::Rise || m == Metric::Fall;
    };
    for (auto [x,y] : pairs)
        if (!crossing(x) || !crossing(y))
            throw Error("E_MEASURE","A timing race requires two crossing measurements.");
    Vec scale(c.nodes,1);
    Stats work;
    for (int pass = 0; ; ++pass) {
        directed::Network net(c,scale);
        net.stats = work;
        if (!net.run()) return false;
        work = net.stats;
        if (!pairs.empty() && pass < 2 && net.near_ties(pairs,scale)) continue;
        results = std::move(net.results);
        stats = work;
        return true;
    }
}
bool logic(const Circuit& c, Results& results, Stats& stats) {
    return logic(c,results,stats,{});
}

static bool candidate(const Circuit& c) {
    if (c.opt.analysis != Analysis::Tran || c.queries.empty()) return false;
    bool n = false, p = false;
    for (auto& d : c.devices) {
        if (d.kind == Kind::NMOS) n = true;
        else if (d.kind == Kind::PMOS) p = true;
        else if (d.kind != Kind::V && d.kind != Kind::C) return false;
    }
    return n && p;
}

bool logic_auto(const Circuit& c, Results& results, Stats& stats) {
    if (!candidate(c)) return false;
    Vec scale(c.nodes,1);
    directed::Network net(c,scale);
    if (!net.run(true)) return false;
    results = std::move(net.results);
    stats = net.stats;
    return true;
}

bool logic_reuse(const Circuit& c, Results& results, Stats& stats, bool automatic) {
    if (c.opt.analysis != Analysis::Tran || (automatic && !candidate(c))) return false;
    static thread_local directed::History history;
    Vec scale(c.nodes,1);
    directed::Network net(c,scale);
    net.history = &history;
    try {
        if (!net.run(automatic)) {
            history = {};
            return false;
        }
    } catch (...) {
        history = {};
        throw;
    }
    results = std::move(net.results);
    stats = net.stats;
    return true;
}
} // namespace mirch
