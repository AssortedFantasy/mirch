#include "line_periodic.hpp"
#include "settling.hpp"
#include "line_tail.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numeric>

namespace mirch {
namespace {
using Real = long double;
using Index = std::int64_t;

struct Train {
    Real start, first, steady;
};

// Complete source periods comprise M round trips. Each echo class contains
// one pulse per period. Its amplitudes are steady + (first-steady)*beta^k,
// where beta is the round-trip reflection product raised to M.
struct Signal {
    Real bias, period, rise, width, fall, beta;
    Index cycles;
    vector<Train> trains;

    Real amplitude(const Train& p, Index k) const {
        if (k == 0) return p.first;
        return p.steady + (p.first-p.steady)*std::pow(beta,k);
    }
    Real start(const Train& p, Index k) const { return p.start + period*k; }
    Real duration() const { return rise+width+fall; }

    template<class Test>
    Index lower(Index lo, Index hi, Test test) const {
        while (lo < hi) {
            auto mid = std::midpoint(lo,hi);
            if (test(mid)) hi = mid;
            else lo = mid+1;
        }
        return lo;
    }

    // Exact set of cycles whose pulses touch the closed window.
    std::pair<Index,Index> overlap(const Train& p, double from, double to) const {
        auto l = lower(0,cycles,[&](Index k) { return double(start(p,k)+duration()) >= from; });
        auto r = lower(l,cycles,[&](Index k) { return double(start(p,k)) > to; });
        return {l,r};
    }

    // Invert the sign for a falling crossing. If the threshold is above
    // baseline only the leading ramp can hit. Otherwise only the return
    // ramp can hit, with a strict test at its start to exclude a touch.
    bool edge(const Query& q, Result& out) const {
        const Real sign = q.metric == Metric::Rise ? 1 : -1;
        const Real d = sign*(q.level-bias);
        auto hit = [&](const Train& p, Index k) {
            // A finite geometric approach can round to its asymptote.
            // Preserve the side of approach even after underflow.
            if (sign*p.steady == d && beta != 0) {
                bool below = beta < 0 && k%2 ? sign*p.first > d : sign*p.first < d;
                return d > 0 ? !below : below;
            }
            Real v = sign*amplitude(p,k);
            return d > 0 ? v >= d : v < d;
        };
        auto arrival = [&](const Train& p, Index k) {
            Real v = sign*amplitude(p,k);
            Real f = d == 0 ? 0 : std::clamp(d/v,Real(0),Real(1));
            return double(start(p,k) + (d > 0 ? f*rise : duration()-f*fall));
        };
        // Each parity is monotone even when the reflection sign flips.
        // Each range stores global pulse indices, separated by two periods.
        struct Range { Index first, count; };
        vector<Range> ranges;
        const Index m = Index(trains.size());
        for (Index j=0; j<m; ++j) {
            const auto& p = trains[j];
            auto [l,r] = overlap(p,q.from,q.to);
            if (l == r) continue;
            auto boundary = [&](Index k) {
                if (!hit(p,k)) return;
                double t = arrival(p,k);
                if (t >= q.from && t <= q.to) ranges.push_back({k*m+j,1});
            };
            boundary(l);
            if (r-l > 1) boundary(r-1);
            for (Index a=l+1; a<=l+2 && a<r-1; ++a) {
                Index n = (r-a)/2;
                bool yes = hit(p,a);
                Index split = lower(0,n,[&](Index i) { return hit(p,a+2*i) != yes; });
                Index first = yes ? 0 : split;
                Index length = yes ? split : n-split;
                if (length) ranges.push_back({(a+2*first)*m+j,length});
            }
        }
        auto enough = [&](Index i) {
            Index count = 0;
            for (auto range : ranges)
                if (i >= range.first)
                    count += std::min(range.count,1+(i-range.first)/(2*m));
            return count >= q.count;
        };
        Index i = lower(0,m*cycles,enough);
        if (i == m*cycles) out.status = "no_crossing_in_window";
        else out.value = arrival(trains[i%m],i/m);
        return std::isfinite(out.value);
    }

    bool measure(const Query& q, Result& out) const {
        out.unit = unit(q);
        if (q.metric == Metric::Rise || q.metric == Metric::Fall) return edge(q,out);
        bool at = q.metric == Metric::Value, area = q.metric == Metric::Integral;
        bool minimum = q.metric == Metric::Min;
        if (!at && !area && !minimum && q.metric != Metric::Max) return false;
        double from = at ? q.at : q.from, to = at ? q.at : q.to;
        if (area && from == to) return true;
        Real sum = area ? bias*(Real(to)-from) : bias;
        Real extreme = minimum ? infinity : -infinity;
        bool contained = false;
        auto observe = [&](Real y) {
            extreme = minimum ? std::min(extreme,y) : std::max(extreme,y);
        };
        for (const auto& p : trains) {
            auto [l,r] = overlap(p,from,to);
            if (l == r) continue;
            // Clip the two boundary pulses explicitly. All interior pulses
            // are complete, requiring just their sum or parity extrema.
            auto clip = [&](Index k) {
                Real t = start(p,k), h = amplitude(p,k);
                if (double(t) < from && to < double(t+duration())) contained = true;
                auto phase = [&](Real a, Real b, Real ya, Real yb) {
                    if (a >= b || double(t+b) < from || double(t+a) > to) return;
                    auto local = [&](Real time) {
                        return std::clamp(std::fma(-Real(k),period,time)-p.start,a,b);
                    };
                    Real u = from <= double(t+a) ? a : local(from);
                    Real v = to >= double(t+b) ? b : local(to);
                    auto shape = [&](Real w) { return std::lerp(ya,yb,(w-a)/(b-a)); };
                    if (area) sum += h*(v-u)*std::midpoint(shape(u),shape(v));
                    else {
                        observe(h*shape(u));
                        observe(h*shape(v));
                    }
                };
                phase(0,rise,0,1);
                phase(rise,rise+width,1,1);
                phase(rise+width,duration(),1,0);
            };
            clip(l);
            if (r-l > 1) clip(r-1);
            if (r-l <= 2) continue;
            if (area) {
                Index n = r-l-2;
                Real g = (1-std::pow(beta,n))/(1-beta);
                Real total = n*p.steady + (p.first-p.steady)*std::pow(beta,l+1)*g;
                sum += total*(width+(rise+fall)/2);
            } else {
                for (Index i : {l+1,l+2,r-2,r-3})
                    if (i>l && i<r-1) observe(amplitude(p,i));
            }
        }
        if (!area) {
            if (!contained) observe(0);
            sum += extreme;
        }
        out.value = double(sum);
        return std::isfinite(out.value);
    }
};

// A single lossless chain with equal impedances has no internal
// reflections. Keep the travel time to every tap. Mixed impedances,
// branches and inverted connections stay on ordinary propagation.
struct Cable {
    const Device* source = nullptr;
    int drive = -1, near = -1, far = -1;
    Real rs = 0, rl = 0, z = 0;
    vector<Real> flight;
    bool exact = true;

    bool read(const Circuit& c) {
        if (c.nodes < 3 || c.devices.size() != size_t(c.nodes)+1) return false;
        struct End { int node; Real delay; };
        struct Tap { End link[2]; int count = 0; };
        vector<Tap> taps(c.nodes);
        for (const auto& d : c.devices) {
            if (d.kind == Kind::V) {
                if (source || d.source.wave != Wave::Pulse || d.pin[1] != -1) return false;
                source = &d;
                drive = d.pin[0];
            } else if (d.kind == Kind::T) {
                if (z && d.value != z) return false;
                z = d.value;
                auto [a, x, b, y] = d.pin;
                if (a < 0 && b < 0) { std::swap(a,x); std::swap(b,y); }
                if (x >= 0 || y >= 0 || a < 0 || b < 0 || a == b ||
                    taps[a].count == 2 || taps[b].count == 2) return false;
                taps[a].link[taps[a].count++] = {b,d.td};
                taps[b].link[taps[b].count++] = {a,d.td};
            } else if (d.kind != Kind::R) return false;
        }
        if (!source || drive < 0 || taps[drive].count) return false;
        for (const auto& d : c.devices) if (d.kind == Kind::R) {
            int a = d.pin[0], b = d.pin[1];
            if (b == drive || b < 0) std::swap(a,b);
            if (a == drive && !rs) { near = b; rs = d.value; }
            else if (a < 0 && !rl) { far = b; rl = d.value; }
            else return false;
        }
        if (near < 0 || far < 0 || near == far || taps[near].count != 1 ||
            taps[far].count != 1 || !(rs > 0 && rl > 0)) return false;

        flight.assign(c.nodes,-1);
        flight[near] = 0;
        int previous = -1, node = near;
        for (int i=0; i<c.nodes-2; ++i) {
            const auto& tap = taps[node];
            if (tap.count != (i ? 2 : 1)) return false;
            auto [next,h] = tap.link[tap.link[0].node == previous ? 1 : 0];
            if (flight[next] >= 0) return false;
            Real a = flight[node], b = h;
            if (b > a) std::swap(a,b);
            Real sum = a+b;
            if (!(sum > flight[node]) || !std::isfinite(sum)) return false;
            // A rounded path length cannot certify exact clock alignment.
            exact &= sum-a == b;
            flight[next] = sum;
            previous = node;
            node = next;
        }
        return node == far;
    }
};
} // namespace

bool line_periodic(const Circuit& c, Results& results, Stats& stats) {
    if (c.opt.analysis != Analysis::Tran || c.opt.given || c.queries.empty() ||
        !c.cascades.empty()) return false;
    Cable cable;
    if (!cable.read(c)) return false;
    const auto* v = cable.source;
    int drive = cable.drive, near = cable.near, far = cable.far;
    Real rs = cable.rs, rl = cable.rl, z = cable.z, td = cable.flight[far];
    const auto& args = v->source.args;
    Real lo = args[0], delta = Real(args[1])-lo, delay = args[2];
    Real rise = args[3], fall = args[4], width = args[5], period = args[6], trip = 2*td;
    // A matched receiver has no echoes, so its delay need not align
    // with the clock at all. Otherwise even tiny period mismatches can
    // accumulate into real phase drift over many reflections.
    if (rl == z) trip = period;
    Real ratio = std::round(period/trip);
    bool aligned = (cable.exact || rl == z) && ratio >= 1 && ratio <= 64 && ratio*trip == period && rise+fall+width <= trip;
    if (!aligned && c.opt.stop < 128*period) return false;
    const Index m = aligned ? Index(ratio) : 1;
    Real resolution = std::numeric_limits<double>::epsilon()*(c.opt.stop+period+delay);
    Real tol = c.opt.atol + c.opt.rtol*std::max(std::abs(lo),std::abs(lo+delta));
    if (resolution*std::abs(delta) > tol*std::min(rise,fall)) return false;
    for (Real h : {rise,fall,width,(aligned?trip:period)-rise-fall-width})
        if (h && h <= 4*resolution) return false;

    Real source = (rs-z)/(rs+z), load = (rl-z)/(rl+z);
    Real launch = z/(rs+z), q = source*load, beta = std::pow(q,m);
    if (std::abs(beta) > 0.99999L || (q && !beta)) return false;
    // Pulse range indices also encode the echo class within a period.
    if (!(c.opt.stop/period < Real(std::numeric_limits<Index>::max())/(4*m)))
        return false;
    Index count = Index(std::ceil(c.opt.stop/period))+2;
    bool bounded = !aligned;
    Results answer(c.queries.size());
    for (size_t i=0; i<c.queries.size(); ++i) {
        const auto& query = c.queries[i];
        auto pin = [&](int n) -> Real { return (query.index == n) - (query.negative == n); };
        Real a = pin(near), b = pin(far), d = pin(drive);
        if (query.current) {
            if (query.index != v->branch) return false;
            a = 1/rs;
            d = -a;
        }
        auto interior = [&](int node) {
            return node >= 0 && node != drive && node != near && node != far;
        };
        if ((query.metric == Metric::Rise || query.metric == Metric::Fall) && query.count <= 0)
            return false;
        bool taps = !query.current && (interior(query.index) || interior(query.negative));
        Real total = d+a+b;
        Real direct = (d*rs + (d+a)*z)/(rs+z);
        vector<line_detail::PulseTail::Echo> waves;
        auto wave = [&](Real offset, Real gain) {
            if (gain) waves.push_back({offset,delta*gain});
        };
        wave(td,b*launch*(1+load));
        wave(2*td,a*launch*(1+source)*load);
        if (taps) {
            // A tap at flight time h sees the forward wave at h and
            // the load return at 2*TD-h, both repeated each round trip.
            for (int node : {query.index,query.negative}) if (interior(node)) {
                if (node >= c.nodes) return false;
                Real sign = pin(node);
                Real h = cable.flight[node];
                total += sign;
                wave(h,sign*launch);
                wave(2*td-h,sign*launch*load);
            }
        }
        Real dc = (d*rs + total*rl)/(rs+rl);
        auto ask = [&](auto measure) {
            if (query.metric != Metric::Settled) return measure(query,answer[i]);
            Real scale = std::abs(lo*dc) + std::abs(delta*direct);
            for (auto w : waves) scale += std::abs(w.gain)/(1-std::abs(q));
            return settle_suffix(query,answer[i],scale,period,measure);
        };
        if (!aligned || taps || (b && (a || d))) {
            if (c.opt.stop < 128*period) return false;
            bounded = true;
            line_detail::PulseTail tail{period,rise,width,fall,delay,2*td,q};
            if (!ask([&](const Query& probe, Result& r) {
                return tail.measure(probe,lo*dc,delta*direct,waves,
                                    c.opt.atol*(query.current ? 1e-3L : 1.L),r);
            })) return false;
            continue;
        }
        Signal s{lo*dc,period,rise,width,fall,beta,count,{}};
        for (Index j=0; j<m; ++j) {
            // A far arrival occurs TD after the drive. At the near end the
            // direct launch precedes all returns by a full round trip.
            Real first = b*launch*(1+load)*std::pow(q,j);
            Real steady = first/(1-beta);
            Real reflected = a*launch*(1+source)*load;
            if (j == 0) {
                first += direct;
                steady += direct + reflected*std::pow(q,m-1)/(1-beta);
            } else {
                Real wave = reflected*std::pow(q,j-1);
                first += wave;
                steady += wave/(1-beta);
            }
            if (m == 1) steady = dc;
            s.trains.push_back({delay + (b ? td : 0) + j*trip,delta*first,delta*steady});
        }
        if (!ask([&](const Query& probe, Result& r) { return s.measure(probe,r); }))
            return false;
    }
    results = std::move(answer);
    stats.method = bounded ? "line-bounded" : "line-periodic";
    return true;
}
} // namespace mirch
