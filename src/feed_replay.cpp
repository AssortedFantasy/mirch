#include "error.hpp"
#include "analysis.hpp"
#include "feed_internal.hpp"
#include <algorithm>
#include <cmath>

namespace mirch {
namespace feed_detail {
namespace {

// A common schedule lets each child consume the parent's actual RK stages,
// including the two different half-step states. No interpolation at the
// interface, and no feedback into the parent when the load changes.
bool schedule(const Device& drive, const Options& opt, double hmax, double ramp_step,
              FeedGrid& grid) {
    if (drive.source.wave != Wave::PWL) return false;
    const auto& a = drive.source.args;
    for (size_t k=2; k<a.size(); k+=2) {
        if (a[k+1] == a[k-1]) continue;
        if (grid.ramp_end != 0) return false;
        grid.start = a[k-2];
        grid.ramp_end = a[k];
    }
    if (grid.ramp_end == 0 || grid.ramp_end > opt.stop || a[1] == a.back() ||
        (a.back() != 0 && a.back() != grid.rail)) return false;
    grid.rising = a[1] == 0;
    grid.stop = opt.stop;
    if (!(hmax > 0) || !std::isfinite(hmax)) return false;
    grid.h = hmax;
    double n = std::ceil(std::max((grid.ramp_end-grid.start)/grid.h,1/ramp_step));
    if (!(n > 0 && n <= 4096 && n <= opt.maxsteps)) return false;
    grid.ramps = int(n);
    return true;
}

bool ramp(const FeedGrid& grid, FeedWave& root) {
    root.initial = grid.rising ? 0 : grid.rail;
    root.final = grid.rail - root.initial;
    root.steps.resize(grid.ramps);
    const double slope = (root.final-root.initial)/(grid.ramp_end-grid.start);
    if (!std::isfinite(slope)) return false;
    double y = root.initial;
    for (int k=0; k<grid.ramps; ++k) {
        double t = grid.time(k), u = grid.time(k+1);
        if (!(u > t)) return false;
        double z = std::lerp(root.initial,root.final,(u-grid.start)/(grid.ramp_end-grid.start));
        double mid = 0.5*y + 0.5*z;
        root.steps[k] = {{y,mid,mid,z},slope};
        y = z;
    }
    return true;
}

struct Record {
    Gate gate{};
    int parent = -1;
    FeedWave wave;
    bool reused = false;
    bool leaf = false;
    bool can_bound = false;
    bool bounded = false;
};

struct Plane {
    FeedGrid grid{};
    FeedWave root;
    vector<Record> records;
};

} // namespace

// Bound retained memory even when sweeps cross many step bins. Reuse needs
// equality of the physical computation, never an object address or just a hash.
struct Cache {
    std::array<Plane,4> planes;
    size_t next = 0;
    size_t budget = 32768;
    Plane* select(const FeedGrid& grid) {
        for (auto& p : planes)
            if (p.grid == grid) return &p;
        auto& p = planes[next++ % planes.size()];
        p.records.clear();
        p.grid = {};
        if (!ramp(grid,p.root)) return nullptr;
        p.grid = grid;
        return &p;
    }
};

namespace {
bool advance(const Gate& g, const FeedGrid& grid, const FeedWave& parent, Record& record,
             size_t available, int maxsteps, Stats& stats) {
    FeedWave& w = record.wave;
    record.bounded = false;
    const double rail = grid.rail;
    w.steps.clear();
    w.charge = 0;
    double tail_charge = 0;
    w.initial = rail-parent.initial;
    const bool rising = w.initial == 0;
    double y = w.initial;
    int k = parent.first;
    // Before the parent can turn on the opposing device, the gate sits at
    // an exact DC rail. Inspect every RK stage to retain the first departure.
    for (; k<parent.end(); ++k) {
        const auto& v = parent.steps[k-parent.first].y;
        if (rising ? rail-std::min({v[0],v[1],v[2],v[3]}) > g.p.threshold :
                     std::max({v[0],v[1],v[2],v[3]}) > g.n.threshold) break;
    }
    w.first = k;
    struct Eval { double dv, ip; };
    auto eval = [&](double u, double v) {
        double p = g.p.current(rail-u,rail-v);
        double n = g.n.current(u,v);
        return Eval{(p-n)*g.invc,p};
    };
    double t = grid.time(k);
    for (; t < grid.stop; ++k) {
        if (k >= maxsteps || w.steps.size() >= available) return false;
        FeedStep drive = parent.at(k);
        double end = grid.time(k+1);
        double h = end-t;
        if (!(h > 0)) return false;
        const auto a = eval(drive.y[0],y);
        const double y2 = y + 0.5*h*a.dv;
        const auto b = eval(drive.y[1],y2);
        const double y3 = y + 0.5*h*b.dv;
        const auto c = eval(drive.y[2],y3);
        const double y4 = y + h*c.dv;
        const auto d = eval(drive.y[3],y4);
        const double z = y + (h/6)*(a.dv+2*(b.dv+c.dv)+d.dv);
        if (!(y2 >= 0 && y2 <= rail && y3 >= 0 && y3 <= rail &&
              y4 >= 0 && y4 <= rail && z >= 0 && z <= rail)) return false;
        if (rising ? z < y : z > y) return false;
        w.steps.push_back({{y,y2,y3,y4}, a.dv});
        w.charge -= (h/6)*(a.ip+2*(b.ip+c.ip)+d.ip);
        y = z;
        t = end;
        // Retire this particular gate as soon as the opposing channel is
        // permanently cut off and no interior threshold can still be hit.
        // The parent moves monotonically towards its opposite rail.
        double input = parent.at(k+1).y[0];
        bool off = rising ? input <= g.n.threshold : rail-input <= g.p.threshold;
        double distance = rising ? rail-y : y;
        if (!off) continue;
        if (distance <= grid.margin) break;

        // Only an unobserved tail of a leaf may be replaced by its limit.
        // After cutoff the opposing channel stays off. For the conducting
        // channel, I/d >= beta*over^2/(2*Vdd) throughout 0 < d <= Vdd.
        // The gate overdrive can only grow, so d decays at least as fast
        // as the corresponding exponential, even as the parent changes.
        if (record.leaf && !record.bounded && distance <= 0.05*rail) {
            const auto& on = rising ? g.p : g.n;
            double over = (rising ? rail-input : input)-on.threshold;
            double rate = 0.5*on.beta*over*over*g.invc/rail;
            if (over > 0 && rate*(grid.stop-t) > std::log(rail/grid.margin)+1) {
                tail_charge = w.charge - (rising ? distance/g.invc : 0);
                record.bounded = true;
                if (record.can_bound) break;
            }
        }
    }
    // The certificate fixes the endpoint and total charge even if a new
    // question also asked to materialize states inside this leaf's tail.
    if (record.bounded) w.charge = tail_charge;
    w.final = y;
    w.final_slope = eval(parent.at(w.end()).y[0],y).dv;
    stats.device_evals += 8*w.steps.size() + 2;
    ++stats.feed_computed;
    return std::isfinite(w.final_slope) && std::isfinite(w.charge);
}

// Find the interval preceding the first endpoint at or beyond the level.
double crossing(const FeedGrid& grid, const FeedWave& w, Edge edge) {
    auto before = [&](double y) { return edge.rising ? y < edge.level : y > edge.level; };
    if (!before(w.initial) || before(w.final)) return infinity;
    auto it = std::lower_bound(w.steps.begin(),w.steps.end(),edge.level,
        [&](const FeedStep& s, double) { return before(s.y[0]); });
    int k = w.first + int(it-w.steps.begin()) - 1;
    auto a = w.at(k), b = w.at(k+1);
    double t = grid.time(k), u = grid.time(k+1);
    return invert(a.y[0],b.y[0],a.slope,b.slope,t,u,edge.level);
}
} // namespace

double invert(double y0, double y1, double s0, double s1, double t, double u, double level) {
    if (y1 == level) return u;
    // Invert the same monotone Hermite segment used at sample times. Work
    // in normalized coordinates so either direction is increasing.
    double scale = (u-t)/(y1-y0);
    double c = std::clamp(s0*scale,0.,3.);
    double d = std::clamp(s1*scale,0.,3.);
    double b2 = 3-2*c-d, b3 = c+d-2;
    double target = (level-y0)/(y1-y0);
    double lo = 0, hi = 1, x = target;
    for (int j=0; j<56; ++j) {
        double r = x*(c+x*(b2+x*b3))-target;
        if (r == 0) break;
        if (r < 0) lo = x;
        else hi = x;
        double slope = c+x*(2*b2+3*x*b3);
        double next = j<8 && slope>0 ? x-r/slope : 0;
        if (j<8 && next==x && slope>0) break;
        x = next>lo && next<hi ? next : 0.5*(lo+hi);
    }
    return std::lerp(t,u,x);
}

bool Forest::replay(Results& result, Stats& stats, FeedTape* tape, Cache* cache,
                    bool certify_tape) {
    if (!compile() || sources.size()!=2 || gates.size()>4096) return false;
    auto input = sources.front()->branch == supply ? sources.back() : sources.front();
    auto power = sources.front()->branch == supply ? sources.front() : sources.back();
    FeedGrid grid{};
    grid.rail = rail;
    grid.margin = margin;
    if (!schedule(*input,c.opt,replay_step,ramp_step,grid)) return false;
    // Finish at a provable asymptote only if every requested crossing must
    // already have occurred, and nobody asks for the waveform in between.
    vector<unsigned char> leaf(c.nodes, (!tape || certify_tape) && margin>0);
    for (const auto& g : gates) leaf[g.in] = false;
    auto can_bound = leaf;
    // A later request can materialize the tail of *every* leaf. Do not
    // rely on a shortcut to squeeze the original request into a smaller
    // storage or step budget than the extended one. If in doubt, walk the
    // complete trajectories for both requests and retire at the margin.
    size_t available = cache ? cache->budget : 4'000'000;
    double ticks = grid.ramps + std::ceil((grid.stop-grid.ramp_end)/grid.h) + 1;
    if (tape || ticks > c.opt.maxsteps)
        std::fill(can_bound.begin(),can_bound.end(),0);
    Observations extra(c,gates,rail,supply,stats);
    result.reserve(c.queries.size());
    for (size_t j=0; j<c.queries.size(); ++j) {
        const auto& q=c.queries[j];
        result.push_back(Result{unit(q)});
        if (!q.current && q.metric == Metric::Value) {
            if (q.at > 0 && q.at < grid.stop) {
                if (q.index >= 0) can_bound[q.index] = false;
                if (q.negative >= 0) can_bound[q.negative] = false;
            }
            continue;
        }
        if (q.current && q.metric == Metric::Integral && q.from==0 && q.to==grid.stop) continue;
        if (auto edge=interior(q)) {
            if (std::min(edge->level,rail-edge->level) <= 0.05*rail) can_bound[edge->pin] = false;
            continue;
        }
        if (boundary(q,result.back())) continue;
        // Adjoint callers only support the original query family.
        if (tape) return false;
        extra.add(j);
    }
    if (extra) std::fill(can_bound.begin(),can_bound.end(),0);
    Cache local;
    auto* plane = (cache ? *cache : local).select(grid);
    if (!plane) return false;
    auto& records = plane->records;
    records.resize(gates.size());
    vector<int> by_pin(c.nodes,-2);
    int source = input->pin[0];
    by_pin[source] = -1;
    double charge = 0;
    stats.steps = grid.ramps;
    for (size_t i=0; i<gates.size(); ++i) {
        const auto& g = gates[i];
        int parent = by_pin[g.in];
        if (parent == -2) { records.clear(); return false; }
        by_pin[g.out] = int(i);
        auto& r = records[i];
        if (ticks > available/(gates.size()-i)) can_bound[g.out] = false;
        r.reused = (parent < 0 || records[parent].reused) && r.parent == parent &&
                   r.gate == g && r.leaf == leaf[g.out] && r.can_bound == can_bound[g.out];
        if (!r.reused) {
            r.leaf = leaf[g.out];
            r.can_bound = can_bound[g.out];
            r.parent = parent;
            r.gate = g;
            auto& drive = parent < 0 ? plane->root : records[parent].wave;
            if (!advance(g,grid,drive,r,available,c.opt.maxsteps,stats)) {
                records.clear();
                return false;
            }
        } else ++stats.feed_reused;
        if (r.wave.steps.size() > available || r.wave.end() > c.opt.maxsteps) {
            records.clear();
            return false;
        }
        // Retain at most a constant factor of the active records. A slow
        // outlier can move between gates over a long sizing sequence.
        auto& points = r.wave.steps;
        if (points.capacity() > 2*points.size()+8) vector<FeedStep>(points).swap(points);
        available -= r.wave.steps.size();
        charge += r.wave.charge;
        stats.steps = std::max<long long>(stats.steps,r.wave.end());
    }

    auto at = [&](int pin,double t) {
        if (pin < 0) return 0.;
        if (pin == source) return input->source.at(t,input->value);
        if (pin == power->pin[0]) return rail;
        const auto& r = records[by_pin[pin]];
        const auto& w = r.wave;
        if (r.bounded && t==grid.stop) return rail-w.initial;
        if (t <= grid.time(w.first)) return w.initial;
        if (t >= grid.time(w.end())) return w.final;
        int lo = w.first, hi = w.end();
        while (hi-lo>1) {
            int m = (lo+hi)/2;
            if (t < grid.time(m)) hi = m;
            else lo = m;
        }
        double begin=grid.time(lo), h=grid.time(hi)-begin;
        auto a=w.at(lo), b=w.at(hi);
        return interpolate(a.y[0],b.y[0],h*a.slope,h*b.slope,(t-begin)/h);
    };
    for (size_t j=0; j<c.queries.size(); ++j) {
        if (extra && extra.has(j)) continue;
        const auto& q=c.queries[j];
        auto& r=result[j];
        if (q.current) {
            r.value = q.index==supply ? charge : 0;
        } else if (q.metric==Metric::Value) {
            r.value = at(q.index,q.at)-at(q.negative,q.at);
        } else if (auto edge=interior(q)) {
            double event = infinity;
            if (q.count==1 && edge->pin == source) {
                if (grid.rising == edge->rising)
                    event = std::lerp(grid.start,grid.ramp_end,
                        (edge->level-plane->root.initial)/(plane->root.final-plane->root.initial));
            } else if (q.count==1 && edge->pin != power->pin[0])
                event = crossing(grid,records[by_pin[edge->pin]].wave,*edge);
            if (event>=q.from && event<=q.to) r.value = event;
            else r.status = "no_crossing_in_window";
        }
        if (!std::isfinite(r.value)) return false;
    }
    if (extra) {
        // Evaluate added probes on the same knots without changing any
        // accepted state or the output rules of previously requested probes.
        Vec x=state, left(c.nodes), right(c.nodes);
        extra.sample(0,x,0,0);
        if (grid.start>0) extra.sample(grid.start,x,0,0);
        double sum=0;
        for (int k=1; k<=stats.steps; ++k) {
            const double t=grid.time(k);
            const double h=t-grid.time(k-1);
            x[source]=plane->root.at(k).y[0];
            left[source]=right[source]=plane->root.at(k-1).slope;
            double current=0;
            for (const auto& r : records) {
                const auto& g=r.gate;
                const auto& w=r.wave;
                x[g.out]=w.at(k).y[0];
                left[g.out]=w.at(k-1).slope;
                right[g.out]=w.at(k).slope;
                if (k<w.end() || t==grid.stop) {
                    current -= g.p.current(rail-x[g.in],rail-x[g.out]);
                    ++stats.device_evals;
                }
                if (k<=w.first || k>w.end()) continue;
                stats.device_evals += 4;
                auto a = w.at(k-1);
                auto b = (r.parent<0 ? plane->root : records[r.parent].wave).at(k-1);
                auto ip = [&](int j) { return g.p.current(rail-b.y[j],rail-a.y[j]); };
                sum -= (h/6)*(ip(0)+2*(ip(1)+ip(2))+ip(3));
            }
            if (k==stats.steps) {
                sum=charge;
                for (const auto& r : records)
                    if (r.bounded) x[r.gate.out]=rail-r.wave.initial;
            }
            extra.sample(t,x,current,sum,left,right);
        }
        if (grid.time(int(stats.steps))<grid.stop) extra.sample(grid.stop,x,0,charge);
        extra.apply(result);
    }
    if (tape) {
        *tape = {grid,source,power->pin[0],plane->root,{}};
        for (const auto& r : records)
            tape->gates.push_back({r.gate.in,r.gate.out,r.parent,r.wave});
    }
    stats.method = "feed-replay";
    stats.feed_ramps = grid.ramps;
    // A cap beyond the horizon does not create a distinct integration
    // grid. A run ending on the ramp has no active post-ramp interval.
    if (stats.steps > grid.ramps)
        stats.feed_step = std::min(grid.h,grid.stop-grid.ramp_end);
    return true;
}
} // namespace feed_detail

bool feed_tape(const Circuit& c, Results& results, Stats& stats, FeedTape& tape) {
    if (c.opt.analysis != Analysis::Tran || c.opt.given) return false;
    feed_detail::Forest forest(c);
    Results out;
    Stats counters;
    if (!forest.replay(out,counters,&tape,nullptr)) return false;
    results = std::move(out);
    stats = counters;
    return true;
}

struct FeedCache::Data {
    feed_detail::Cache cache;
};

FeedCache::FeedCache(size_t budget) : data(std::make_unique<Data>()) {
    if (!budget || budget > 4'000'000)
        throw Error("E_FEED_CACHE", "Expected 1 to 4000000 RK records per schedule.");
    data->cache.budget = budget;
}

FeedCache::~FeedCache() = default;

bool FeedCache::solve(const Circuit& c, Results& results, Stats& stats) {
    if (c.opt.analysis != Analysis::Tran || c.opt.given) return false;
    feed_detail::Forest forest(c);
    Results out;
    Stats counters;
    if (!forest.replay(out,counters,nullptr,&data->cache)) return feed(c,results,stats);
    results = std::move(out);
    stats = counters;
    return true;
}

bool feed_reuse(const Circuit& c, Results& results, Stats& stats) {
    thread_local FeedCache shared;
    return shared.solve(c,results,stats);
}
} // namespace mirch
