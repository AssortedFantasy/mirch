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

bool joins(const Device& d, int a, int b) {
    return (d.pin[0] == a && d.pin[1] == b) || (d.pin[1] == a && d.pin[0] == b);
}
} // namespace

bool line_periodic(const Circuit& c, Results& results, Stats& stats) {
    if (c.opt.analysis != Analysis::Tran || c.opt.given || c.nodes != 3 || c.devices.size() != 4 ||
        c.queries.empty() || !c.cascades.empty()) return false;
    const Device *t = nullptr, *v = nullptr;
    for (const auto& d : c.devices) {
        if (d.kind == Kind::T) t = &d;
        if (d.kind == Kind::V) v = &d;
    }
    if (!t || !v || v->source.wave != Wave::Pulse || v->pin[1] != -1 ||
        t->pin[1] != -1 || t->pin[3] != -1) return false;
    const int drive = v->pin[0];
    int near = t->pin[0], far = t->pin[2];
    if (drive < 0 || near < 0 || far < 0 || drive == near || drive == far || near == far) return false;
    Real rs = 0, rl = 0;
    for (const auto& d : c.devices) {
        if (d.kind != Kind::R) continue;
        if (joins(d,drive,far)) std::swap(near,far);
        if (joins(d,drive,near)) rs = d.value;
    }
    for (const auto& d : c.devices)
        if (d.kind == Kind::R && joins(d,far,-1)) rl = d.value;
    if (!(rs > 0 && rl > 0)) return false;

    const auto& args = v->source.args;
    Real lo = args[0], delta = Real(args[1])-lo, delay = args[2];
    Real rise = args[3], fall = args[4], width = args[5], period = args[6], trip = 2*t->td;
    // A matched receiver has no echoes, so its delay need not align
    // with the clock at all. Otherwise even tiny period mismatches can
    // accumulate into real phase drift over many reflections.
    if (rl == t->value) trip = period;
    Real ratio = std::round(period/trip);
    bool aligned = ratio >= 1 && ratio <= 64 && ratio*trip == period && rise+fall+width <= trip;
    if (!aligned && c.opt.stop < 128*period) return false;
    const Index m = aligned ? Index(ratio) : 1;
    Real resolution = std::numeric_limits<double>::epsilon()*(c.opt.stop+period+delay);
    Real tol = c.opt.atol + c.opt.rtol*std::max(std::abs(lo),std::abs(lo+delta));
    if (resolution*std::abs(delta) > tol*std::min(rise,fall)) return false;
    for (Real h : {rise,fall,width,(aligned?trip:period)-rise-fall-width})
        if (h && h <= 4*resolution) return false;

    Real z = t->value, source = (rs-z)/(rs+z), load = (rl-z)/(rl+z);
    Real launch = z/(rs+z), q = source*load, beta = std::pow(q,m);
    if (std::abs(beta) > 0.99999L || (q && !beta)) return false;
    Index count = Index(std::ceil(c.opt.stop/period))+2;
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
        Real dc = (d*rs + (d+a+b)*rl)/(rs+rl);
        auto ask = [&](auto measure) {
            if (query.metric != Metric::Settled) return measure(query,answer[i]);
            Real scale = std::abs(lo*dc) + std::abs(delta)*(
                std::abs((d*rs + (d+a)*z)/(rs+z)) +
                (std::abs(b*launch*(1+load))+std::abs(a*launch*(1+source)*load))/(1-std::abs(q)));
            return settle_suffix(query,answer[i],scale,period,measure);
        };
        if (!aligned) {
            line_detail::PulseTail tail{period,rise,width,fall,delay,trip,q};
            Real direct = (d*rs + (d+a)*z)/(rs+z);
            if (!ask([&](const Query& probe, Result& r) {
                return tail.measure(probe,lo*dc,delta*direct,delta*b*launch*(1+load),
                                    delta*a*launch*(1+source)*load,
                                    c.opt.atol*(query.current ? 1e-3L : 1.L),r);
            })) return false;
            continue;
        }
        if (b && (a || d)) return false;
        Signal s{lo*dc,period,rise,width,fall,beta,count,{}};
        for (Index j=0; j<m; ++j) {
            // A far arrival occurs TD after the drive. At the near end the
            // direct launch precedes all returns by a full round trip.
            Real first = b*launch*(1+load)*std::pow(q,j);
            Real steady = first/(1-beta);
            Real reflected = a*launch*(1+source)*load;
            if (j == 0) {
                Real direct = (d*rs + (d+a)*z)/(rs+z);
                first += direct;
                steady += direct + reflected*std::pow(q,m-1)/(1-beta);
            } else {
                Real wave = reflected*std::pow(q,j-1);
                first += wave;
                steady += wave/(1-beta);
            }
            if (m == 1) steady = dc;
            s.trains.push_back({delay + (b ? t->td : 0) + j*trip,delta*first,delta*steady});
        }
        if (!ask([&](const Query& probe, Result& r) { return s.measure(probe,r); }))
            return false;
    }
    results = std::move(answer);
    stats.method = aligned ? "line-periodic" : "line-bounded";
    return true;
}
} // namespace mirch
