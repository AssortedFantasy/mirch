#include "analysis.hpp"
#include "feed_internal.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>

namespace mirch {
namespace feed_detail {
void Observations::add(size_t j) {
    if (!meter) {
        meter = std::make_unique<Meter>(circuit);
        samples.resize(circuit.size());
        readings.resize(circuit.queries.size());
    }
    indices.push_back(j);
}

void Observations::sample(double t, const Vec& x, double current, double charge,
                          const Vec& left, const Vec& right) {
    const double h = t-previous;
    const double initial = samples[supply];
    // Evaluate the physical supply law on the same monotone voltage arcs
    // used by voltage probes. Its derivative is with respect to step fraction.
    struct Point { double value, slope; };
    auto at = [&](double s) {
        if (left.empty()) return Point{current,0};
        auto voltage = [&](int pin, double& slope) {
            return interpolate(samples[pin],x[pin],h*left[pin],h*right[pin],s,&slope);
        };
        Point p{};
        for (const auto& g : gates) {
            double du, dy;
            double u = voltage(g.in,du), y = voltage(g.out,dy);
            auto ip = g.p.eval(rail-u,rail-y);
            p.value -= ip.current;
            p.slope += ip.gm*du + ip.gds*dy;
        }
        stats.device_evals += gates.size();
        if (s==0) p.value=initial;
        if (s==1) p.value=current;
        return p;
    };
    for (auto j : indices) {
        const auto& q = circuit.queries[j];
        if (!q.current || q.index!=supply || h==0) continue;
        auto& r = readings[j];
        if (q.metric==Metric::Integral) {
            // dQ/dt = I. Adjacent windows share one cumulative interpolant
            // and recover the original RK quadrature at every accepted knot.
            auto cut = [&](double u) {
                if (u<=previous || u>t) return 0.;
                if (u==t) return charge;
                return interpolate(before,charge,h*initial,h*current,(u-previous)/h);
            };
            r.value += cut(q.to)-cut(q.from);
        } else if (q.metric==Metric::Value && q.at>previous && q.at<=t) {
            r.value = at((q.at-previous)/h).value;
        } else if (q.metric==Metric::Min || q.metric==Metric::Max) {
            double a=std::max(previous,q.from), b=std::min(t,q.to);
            if (a>b || (a==b && q.from!=q.to)) continue;
            bool minimum=q.metric==Metric::Min;
            auto consider = [&](double u, double value) {
                if (r.time<0 || (minimum ? value<r.value : value>r.value))
                    r = {value,u,{previous,t}};
            };
            // Locate turns of the sum, including peaks between grid
            // knots. Clip first so a cut can itself win the extremum.
            double lo=(a-previous)/h, hi=(b-previous)/h;
            auto start=at(lo);
            consider(a,start.value);
            if (a==b || left.empty()) continue;
            auto search = [&](double l, double u, Point first, Point last) {
                if (first.slope==last.slope) return;
                if (minimum ? first.slope>0 || last.slope<0
                            : first.slope<0 || last.slope>0) return;
                for (int k=0; k<32; ++k) {
                    double m=std::midpoint(l,u);
                    if (minimum ? at(m).slope<0 : at(m).slope>0) l=m;
                    else u=m;
                }
                double s=std::midpoint(l,u);
                consider(std::lerp(previous,t,s),at(s).value);
            };
            double mid=std::midpoint(lo,hi);
            auto center=at(mid), stop=at(hi);
            search(lo,mid,start,center);
            consider(std::midpoint(a,b),center.value);
            search(mid,hi,center,stop);
            consider(b,stop.value);
        }
    }
    std::copy_n(x.begin(),circuit.nodes,samples.begin());
    samples[supply] = current;
    meter->sample(t,samples);
    previous=t;
    before=charge;
}

void Observations::apply(Results& results) const {
    if (!meter) return;
    auto supplemental = meter->finish();
    for (auto j : indices) {
        const auto& q = circuit.queries[j];
        const auto& r = readings[j];
        if (q.current && q.index==supply) {
            if (q.metric==Metric::Integral || q.metric==Metric::Value)
                supplemental[j].value=r.value;
            else if (r.time>=0) {
                supplemental[j].value=r.value;
                supplemental[j].extremum_at=r.time;
                supplemental[j].sampling[0]=r.bracket;
            }
        }
        results[j] = std::move(supplemental[j]);
    }
}

struct Node {
    const Device *source = nullptr, *n = nullptr, *p = nullptr;
    double cap = 0;
    int first = -1, last = -1, next = -1;
};

bool Forest::compile() {
    if (!c.cascades.empty()) return false;
    int vdd = -1;
    vector<Node> nodes(c.nodes);
    sources.reserve(2);
    for (const auto& d : c.devices) {
        const auto [out, in, s, b] = d.pin;
        if (d.kind == Kind::V) {
            if (out < 0 || in >= 0 || nodes[out].source) return false;
            nodes[out].source = &d;
            sources.push_back(&d);
        } else if (d.kind == Kind::C) {
            if ((out < 0) == (in < 0)) return false;
            nodes[std::max(out,in)].cap += d.value;
        } else if (d.kind == Kind::NMOS || d.kind == Kind::PMOS) {
            if (out < 0 || in < 0 || b != s || d.model.level != 1 ||
                d.model.cgs != 0 || d.model.cgd != 0) return false;
            if (d.kind == Kind::NMOS) {
                if (s >= 0 || nodes[out].n) return false;
                nodes[out].n = &d;
                // Keep fanout in declaration order without a heap allocation per gate.
                if (nodes[in].last < 0) nodes[in].first = out;
                else nodes[nodes[in].last].next = out;
                nodes[in].last = out;
            } else {
                if (s < 0 || nodes[out].p || (vdd >= 0 && vdd != s)) return false;
                vdd = s;
                nodes[out].p = &d;
            }
        } else return false;
    }
    if (vdd < 0 || !nodes[vdd].source) return false;
    const auto& power = *nodes[vdd].source;
    if (power.source.wave != Wave::DC || !(power.value > 0)) return false;
    rail = power.value;
    supply = power.branch;
    margin = std::min(1e-12*rail, 0.01*c.opt.atol);
    vector<int> todo;
    todo.reserve(nodes.size());
    gates.reserve(nodes.size()-sources.size());
    for (auto d : sources) {
        int i = d->pin[0];
        if (nodes[i].cap || nodes[i].n || nodes[i].p) return false;
        double start = d->source.at(0,d->value);
        if (start != 0 && start != rail) return false;
        if (d->source.wave != Wave::DC && d->source.wave != Wave::PWL) return false;
        double last = start;
        for (size_t j=1; j<d->source.args.size(); j+=2) {
            double u = d->source.args[j];
            if (u < 0 || u > rail || (start == 0 ? u < last : u > last)) return false;
            last = u;
        }
        state[i] = start;
        todo.push_back(i);
    }

    // Every gate must be reachable from a prescribed input. This rules
    // out feedback, floating nodes, series stacks and shared drains.
    auto mos = [](const Device& d) {
        return Mos{d.model.kp*(d.w/d.l),
                   d.kind == Kind::NMOS ? d.model.vto : -d.model.vto, d.model.lambda};
    };
    for (size_t k=0; k<todo.size(); ++k) {
        int i = todo[k];
        for (int j=nodes[i].first; j>=0; j=nodes[j].next) {
            const auto& a = nodes[j];
            if (!(a.cap > 0) || !std::isfinite(a.cap) || !a.p || a.p->pin[1] != i) return false;
            Gate g{i, j, 1/a.cap, mos(*a.n), mos(*a.p)};
            if (!(g.n.threshold > 0 && g.p.threshold > 0 &&
                  g.n.threshold + g.p.threshold < rail)) return false;
            // The inward current divided by distance to either rail is
            // bounded by beta*(Vdd-Vt)*(1+lambda*Vdd). Bound explicit h.
            double slope = std::max(g.n.bound(rail),g.p.bound(rail));
            margin = std::min({margin, g.n.threshold/4, g.p.threshold/4});
            if (!(slope > 0) || !std::isfinite(slope) || !std::isfinite(g.invc)) return false;
            hmax = std::min(hmax, a.cap/slope);
            state[j] = rail - state[i]; // unique, exact zero-current operating point
            gates.push_back(g);
            todo.push_back(j);
        }
    }
    if (todo.size() != nodes.size() || gates.empty()) return false;
    double scale = tolerance_scale(c.opt);
    replay_step = replay_cap(c.opt,hmax);
    hmax = std::min(c.opt.maxstep, 0.8*scale*hmax);
    ramp_step = scale/16;
    return hmax > 0 && std::isfinite(hmax);
}

bool Forest::fixed(int pin) const {
    if (pin<0) return true;
    for (auto* d : sources) if (d->pin[0]==pin)
        return d->source.wave==Wave::DC || d->source.args.back()==state[pin];
    return false;
}

// Subtracting a fixed reference preserves a monotone voltage arc.
// Swapping the pins also reverses the crossing direction.
std::optional<Edge> Forest::interior(const Query& q) const {
    if (q.current || (q.metric!=Metric::Rise && q.metric!=Metric::Fall)) return {};
    Edge e{q.index,q.level,q.metric==Metric::Rise};
    if (fixed(q.negative)) e.level += get(state,q.negative);
    else if (fixed(q.index)) e = {q.negative,get(state,q.index)-q.level,!e.rising};
    else return {};
    if (e.pin<0 || std::min(e.level,rail-e.level)<=edge_guard()) return {};
    return e;
}

// Resolve voltage contacts before any quiet tail can be replaced by its
// limit. At either rail the distance d of a loaded output obeys
// d' >= -g*d/C, using the same global conductance bound as compile().
// Thus once d>0 it remains positive for every finite time, even during
// a changing gate drive. Starting on a rail is not an arrival either.
bool Forest::boundary(const Query& q, Result& r) const {
    if (q.current || (q.metric!=Metric::Rise && q.metric!=Metric::Fall)) return false;
    auto absent = [&] { r.status="no_crossing_in_window"; return true; };
    if (q.index==q.negative || std::abs(q.level)>rail) return absent();
    auto source = [&](int pin) -> const Device* {
        for (auto* d : sources) if (d->pin[0]==pin) return d;
        return nullptr;
    };
    auto* a=source(q.index);
    auto* b=source(q.negative);
    bool left=fixed(q.index), right=fixed(q.negative);
    if (left && right) return absent();
    if (!left && !right) {
        // At a differential extremum both nodes must touch opposite
        // rails. A source can reach its target while an output still
        // holds its initial rail, so do not exclude that case.
        if (std::abs(q.level)==rail) {
            double high=q.level>0 ? rail : 0;
            if ((!a && !b) || (!a && state[q.index]!=high) ||
                (!b && state[q.negative]!=rail-high)) return absent();
        }
        return false;
    }
    // One varying pin against ground or a fixed source, in either order.
    double offset=get(state,left ? q.index : q.negative);
    double low=left ? offset-rail : -offset;
    double high=left ? offset : rail-offset;
    bool rising=q.metric==Metric::Rise;
    if (q.count!=1 || q.level<low || q.level>high) return absent();
    if (auto* drive=left ? b : a) {
        // Prescribed PWL knots really can reach a rail in finite time.
        // Resolve the leading contact exactly, even on a long plateau.
        auto& v=drive->source.args;
        auto probe=[&](double x) { return left ? offset-x : x-offset; };
        for (size_t k=2; k<v.size(); k+=2) {
            double y=probe(v[k-1]), z=probe(v[k+1]);
            if (rising ? y<q.level && z>=q.level : y>q.level && z<=q.level) {
                double t=std::lerp(v[k-2],v[k],(q.level-y)/(z-y));
                if (t<q.from || t>q.to) return absent();
                r.value=t;
                return true;
            }
        }
        return absent();
    }
    if (q.level==low || q.level==high) return absent();
    if (std::min(q.level-low,high-q.level)>edge_guard()) return false;
    if (rising ? read(state,q)>=q.level : read(state,q)<=q.level) return absent();
    // A level just inside the rail may be reached in the portion of the
    // waveform lost to rounding or to the certified voltage approximation.
    r.status="uncertain_crossing";
    return true;
}

// Simultaneously evaluate all slopes and the entering supply current.
double Forest::eval(const Vec& x, Vec& f) const {
    double current = 0;
    for (const auto& g : gates) {
        double u = x[g.in], y = x[g.out];
        if (!(y >= 0 && y <= rail)) return std::numeric_limits<double>::quiet_NaN();
        double up = g.p.current(rail-u, rail-y);
        double down = g.n.current(u, y);
        f[g.out] = (up-down)*g.invc;
        current -= up;
    }
    return current;
}

// A constant input and a unidirectional forest give a box invariant.
// Each gate must be near the *correct* rail, with its opposing channel
// cut off for the whole box. The remaining charge drawn from Vdd is
// bounded by margin times the sum of capacitances targeting high.
bool Forest::settled(const Vec& x) const {
    for (const auto& g : gates) {
        double u = x[g.in], y = x[g.out];
        if (y <= margin && rail-u+margin <= g.p.threshold) continue;
        if (rail-y <= margin && u+margin <= g.n.threshold) continue;
        return false;
    }
    return true;
}

bool Forest::solve(Results& result, Stats& stats) {
    if (!compile()) return false;
    result.reserve(c.queries.size());
    vector<std::pair<size_t,Edge>> edges;
    vector<size_t> samples;
    Observations extra(c,gates,rail,supply,stats);
    for (size_t j=0; j<c.queries.size(); ++j) {
        const Query& q = c.queries[j];
        Result r{unit(q)};
        if (q.metric == Metric::Integral && q.current && q.from == 0 && q.to == c.opt.stop) {
            // Gate drives have zero current, all p-channel sources share Vdd.
        } else if (q.metric == Metric::Value && !q.current) {
            samples.push_back(j);
        } else if (auto edge=interior(q)) {
            r.status = "no_crossing_in_window";
            if (q.count == 1) edges.emplace_back(j,*edge);
        } else if (!boundary(q,r)) extra.add(j);
        result.push_back(std::move(r));
    }
    std::sort(samples.begin(), samples.end(), [&](size_t a, size_t b) {
        return c.queries[a].at > c.queries[b].at;
    });

    Vec a(c.nodes), b(c.nodes), d(c.nodes), e(c.nodes), x(c.nodes), next(c.nodes);
    double t = 0, charge = 0;
    double ia = eval(state, a);
    if (extra) extra.sample(0,state,ia,0);
    while (t < c.opt.stop) {
        double end = c.opt.stop;
        for (auto s : sources) end = std::min(end, s->source.next(t));
        // The source is affine up to the next breakpoint. Independently
        // resolve a fast ramp even if the time constant is much longer.
        double swing = 0;
        for (auto s : sources) {
            double delta = s->source.at(end,s->value) - state[s->pin[0]];
            swing = std::max(swing,std::abs(delta));
        }
        bool skip = swing == 0 && settled(state);
        double limit = hmax;
        if (swing > 0) limit = std::min(limit, (end-t)*(rail/swing)*ramp_step);
        while (t < end) {
            if (++stats.steps > c.opt.maxsteps) return false;
            double u = std::min(end, t + (skip ? c.opt.maxstep : limit));
            if (!(u > t)) return false;
            double h = u-t;
            for (auto s : sources) {
                int i = s->pin[0];
                next[i] = s->source.at(u,s->value);
                a[i] = (next[i] - state[i])/h;
            }
            double inext = ia;
            if (!skip) {
                // Fourth order RK on voltages and integral i(Vdd) together.
                for (auto s : sources) {
                    int i = s->pin[0];
                    x[i] = std::midpoint(state[i],next[i]);
                }
                for (const auto& g : gates) x[g.out] = state[g.out] + h*0.5*a[g.out];
                double ib = eval(x,b);
                for (const auto& g : gates) x[g.out] = state[g.out] + h*0.5*b[g.out];
                double id = eval(x,d);
                for (const auto& g : gates) x[g.out] = state[g.out] + h*d[g.out];
                for (auto s : sources) x[s->pin[0]] = next[s->pin[0]];
                double ie = eval(x,e);
                charge += (ia+2*(ib+id)+ie)*(h/6);
                for (const auto& g : gates) {
                    int i = g.out;
                    next[i] = state[i] + (a[i]+2*(b[i]+d[i])+e[i])*(h/6);
                    if (!(next[i] >= 0 && next[i] <= rail)) return false;
                }
                inext = eval(next,b);
                for (auto s : sources) b[s->pin[0]] = a[s->pin[0]];
            } else {
                next = state;
                b = a;
            }

            for (auto [j,edge] : edges) {
                const auto& q = c.queries[j];
                int i = edge.pin;
                if (edge.rising ? state[i] < edge.level && next[i] >= edge.level
                                : state[i] > edge.level && next[i] <= edge.level) {
                    double hit = invert(state[i],next[i],a[i],b[i],t,u,edge.level);
                    if (hit >= q.from && hit <= q.to) {
                        result[j].value = hit;
                        result[j].status = "ok";
                    }
                }
            }
            while (!samples.empty() && c.queries[samples.back()].at <= u) {
                auto j = samples.back();
                samples.pop_back();
                const auto& q = c.queries[j];
                auto at = [&](int i) {
                    if (i < 0) return 0.0;
                    if (skip || q.at == u) return next[i];
                    return interpolate(state[i], next[i], h*a[i], h*b[i], (q.at-t)/h);
                };
                result[j].value = at(q.index) - at(q.negative);
            }
            bool quiet = skip || (swing==0 && settled(next));
            if (extra) {
                if (skip) extra.sample(u,next,0,charge);
                else extra.sample(u,next,quiet ? 0. : inext,charge,a,b);
            }
            skip = quiet;
            ia = inext;
            a.swap(b);
            state.swap(next);
            t = u;
        }
    }
    if (!std::isfinite(charge)) return false;
    for (size_t j=0; j<c.queries.size(); ++j) {
        const auto& q = c.queries[j];
        if (q.current && q.index == supply) result[j].value = charge;
        if (!std::isfinite(result[j].value)) return false;
    }
    extra.apply(result);
    stats.method = "feed-rk4";
    return true;
}
} // namespace feed_detail

bool feed(const Circuit& c, Results& results, Stats& stats) {
    if (c.opt.analysis != Analysis::Tran || c.opt.given) return false;
    feed_detail::Forest forest(c);
    Results out;
    Stats counters;
    if (!forest.solve(out,counters)) return false;
    results = std::move(out);
    stats = counters;
    return true;
}
} // namespace mirch
