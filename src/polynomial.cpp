// Direct polynomial propagation through a feed-forward network of charged
// nodes. Work scales with source segments, independently of transient h.
#include "analysis.hpp"
#include "skew/interval.hpp"
#include <algorithm>
#include <cmath>

namespace mirch {
namespace {
using skew::Box;
using Poly = vector<Box>;
using Real = skew::R;

void add(Poly& dst, const Poly& src, Box scale) {
    if (dst.size() < src.size()) dst.resize(src.size());
    for (size_t i=0; i<src.size(); ++i) dst[i] += src[i]*scale;
}

// Evaluate the original PWL segments with interval arithmetic, including
// interpolation where a different source introduced the breakpoint.
Box current(const Device& d, double t) {
    if (d.source.wave == Wave::DC) return d.value;
    const Vec& a = d.source.args;
    for (size_t j=2; j<a.size(); j+=2) {
        if (t == a[j-2]) return a[j-1];
        if (t < a[j]) return Box(a[j-1]) + (Box(a[j+1])-a[j-1]) *
                              ((Box(t)-a[j-2])/(Box(a[j])-a[j-2]));
    }
    return a.back();
}

// Restrict sum p[k] s^k to s = u + width*x, then enclose it on [0,1]
// by its Bernstein control polygon. No sampled extremum assumptions.
Poly controls(const Poly& p, Box u, Box width) {
    int n = int(p.size())-1;
    Poly shifted(n+1), b(n+1);
    for (int i=n; i>=0; --i) {
        for (int j=n-i; j>0; --j) shifted[j] = shifted[j]*u + shifted[j-1]*width;
        shifted[0] = shifted[0]*u + p[i];
    }
    for (int i=0; i<=n; ++i) {
        b[i] = shifted[0];
        Box ratio(1);
        for (int j=1; j<=i; ++j) {
            ratio = ratio*Box(i-j+1)/Box(n-j+1);
            b[i] += ratio*shifted[j];
        }
    }
    return b;
}

std::pair<Poly,Poly> split(Poly work) {
    size_t n = work.size();
    Poly left(n), right(n);
    for (size_t k=0; k<n; ++k) {
        left[k] = work.front();
        right[n-1-k] = work[n-1-k];
        for (size_t i=1; i<n-k; ++i) work[i-1] = (work[i-1]+work[i])*.5L;
    }
    return {left,right};
}

struct Observer {
    Result result;
    int count = 0;
    Box value;
    bool started = false;
    int budget = 2048;

    // b is signed so the requested arrival is always rising. A strict
    // derivative bound establishes uniqueness before isolating the root.
    void crossing(const Poly& b, Real a, Real z, int rank, int depth=0) {
        if (result.status != "no_crossing_in_window") return;
        bool above = true, below = true, up = true, down = true;
        for (size_t i=0; i<b.size(); ++i) {
            above &= b[i].lo > 0;
            below &= b[i].hi < 0;
            if (i) {
                up &= b[i].lo > b[i-1].hi;
                down &= b[i].hi < b[i-1].lo;
            }
        }
        if (above || below || (down && b.size()>1)) return;
        if (up && b.front().hi < 0 && b.back().lo > 0) {
            if (++count != rank) return;
            // Drop a quarter at a time. Testing both interior points lets
            // a threshold exactly at a dyadic midpoint remain bracketed.
            auto at = [&](Real s) {
                Poly v = b;
                for (size_t n=v.size(); n>1; --n)
                    for (size_t i=1; i<n; ++i) v[i-1] = v[i-1]*(Box(1)-s)+v[i]*s;
                return v[0];
            };
            Real l = 0, r = 1;
            for (int k=0; k<128; ++k) {
                Real mid = std::midpoint(l,r);
                Real x = std::midpoint(l,mid), y = std::midpoint(mid,r);
                if (x == l || y == r) break;
                auto p = at(x), q = at(y);
                if (p.lo > 0) r = x;
                else if (q.hi < 0) l = y;
                else if (p.hi < 0 && q.lo > 0) { l = x; r = y; }
                else if (p.hi < 0) l = x;
                else if (q.lo > 0) r = y;
                else break;
            }
            if (r-l > 1e-8L) result.status = "uncertain_crossing";
            else {
                result.value = double(std::lerp(a,z,std::midpoint(l,r)));
                result.status = "ok";
            }
            return;
        }
        if (up || depth == 32 || --budget < 0) {
            result.status = "uncertain_crossing";
            return;
        }
        auto [left,right] = split(b);
        Real mid = std::midpoint(a,z);
        crossing(left,a,mid,rank,depth+1);
        crossing(right,mid,z,rank,depth+1);
    }

    void peak(const Poly& b, Real target, int depth=0) {
        if (result.status != "ok") return;
        Real low = std::max(b.front().lo,b.back().lo), high = b.front().hi;
        for (Box v : b) high = std::max(high,v.hi);
        if (started && high <= value.lo) return;
        if (!started) value = low;
        started = true;
        value.lo = std::max(value.lo,low);
        if (high-value.lo <= target) {
            value.hi = std::max(value.hi,high);
            return;
        }
        if (depth == 36 || --budget < 0) {
            result.status = "uncertain_extremum";
            return;
        }
        auto [left,right] = split(b);
        peak(left,target,depth+1);
        peak(right,target,depth+1);
    }

    void visit(const Query& q, const vector<Poly>& x, double start, double end) {
        bool sample = q.metric == Metric::Value;
        double a = sample ? q.at : std::max(q.from,start);
        double z = sample ? q.at : std::min(q.to,end);
        if (a > z || z < start || a > end || (sample && started)) return;
        Poly p(1);
        if (q.index >= 0) add(p,x[q.index],1);
        if (q.negative >= 0) add(p,x[q.negative],-1);
        Box h = Box(end)-start;
        Poly b = controls(p,(Box(a)-start)/h,(Box(z)-a)/h);
        if (sample) {
            value = b.front();
            started = true;
        } else if (q.metric == Metric::Integral) {
            Box sum;
            for (Box v : b) sum += v;
            value += sum*(Box(z)-a)/Box(b.size());
        } else if (q.metric == Metric::Min || q.metric == Metric::Max) {
            Real norm = 0;
            for (auto& v : b) {
                if (q.metric == Metric::Min) v = -v;
                norm = std::max(norm,v.mag());
            }
            peak(b,1e-14L*norm);
        } else {
            for (auto& v : b) v = q.metric == Metric::Rise ? v-q.level : Box(q.level)-v;
            crossing(b,a,z,q.count);
        }
    }
};
} // namespace

// Each node has one explicit grounded initial voltage or a fixed supply.
// Decline feedback, other device laws and high-degree chains rather than
// truncating their equations. PWL corners delimit the exact polynomial spans.
bool polynomial_kcl(const Circuit& c, Results& out, Stats& stats) {
    if (c.opt.analysis != Analysis::Tran || !c.opt.given || c.queries.empty() || !c.cascades.empty() ||
        c.nodes > 32 || c.devices.size() > 256) return false;
    struct Branch { const Device* d; int sign; };
    vector<vector<Branch>> incoming(c.nodes);
    vector<const Device*> owner(c.nodes);
    vector<int> order;
    vector<bool> ready(c.nodes);
    Vec knots{0,c.opt.stop};
    bool pwl = false;
    for (const auto& d : c.devices) {
        auto [p,n,u,v] = d.pin;
        if (d.kind == Kind::C || d.kind == Kind::V) {
            int i = std::max(p,n);
            if (std::min(p,n)>=0 || i<0 || owner[i] || d.source.wave != Wave::DC ||
                (d.kind == Kind::C && !(d.value > 0))) return false;
            owner[i] = &d;
            ready[i] = d.kind == Kind::V;
        } else if (d.kind == Kind::I || d.kind == Kind::G) {
            if (d.kind == Kind::I && d.source.wave == Wave::PWL) {
                pwl = true;
                const auto& args = d.source.args;
                if (args.size() > 512) return false;
                for (size_t k=2; k<args.size() && args[k]<c.opt.stop; k+=2) knots.push_back(args[k]);
            } else if (d.source.wave != Wave::DC) return false;
            if (p >= 0 && p != n) incoming[p].push_back({&d,-1});
            if (n >= 0 && p != n) incoming[n].push_back({&d,1});
        } else return false;
    }
    if (!pwl) return false;
    for (auto d : owner) if (!d) return false;
    auto known = [&](int i){ return i < 0 || ready[i]; };
    for (;;) {
        size_t before = order.size();
        for (int i=0; i<c.nodes; ++i) if (!ready[i]) {
            bool ok = true;
            for (auto [d,sign] : incoming[i])
                if (d->kind == Kind::G && !(known(d->pin[2]) && known(d->pin[3]))) ok = false;
            if (ok) { order.push_back(i); ready[i] = true; }
        }
        if (before == order.size()) break;
    }
    if (order.empty() || !std::all_of(ready.begin(),ready.end(),[](bool v){return v;})) return false;
    for (int i=0; i<c.nodes; ++i) if (owner[i]->kind == Kind::V) order.push_back(i);
    std::sort(knots.begin(),knots.end());
    knots.erase(std::unique(knots.begin(),knots.end()),knots.end());
    if (knots.size()>256) return false;
    // The polynomial observer has its own precision requirements.
    if constexpr (std::numeric_limits<Real>::digits < 64) return false;
    try { skew::arithmetic(); } catch (const Error&) { return false; }

    vector<Observer> probes(c.queries.size());
    for (size_t j=0; j<probes.size(); ++j) {
        const auto& q = c.queries[j];
        probes[j].result.unit = unit(q);
        if (q.metric == Metric::Rise || q.metric == Metric::Fall)
            probes[j].result.status = "no_crossing_in_window";
    }
    vector<Poly> x(c.size());
    for (int i=0; i<c.nodes; ++i) {
        auto d = owner[i];
        x[i] = {Box(d->kind == Kind::V ? d->value : d->ic)*(d->pin[0] == i ? 1 : -1)};
    }
    for (size_t j=1; j<knots.size(); ++j) {
        double start = knots[j-1], end = knots[j];
        for (int i : order) {
            Poly drive(1);
            for (auto [d,sign] : incoming[i]) {
                auto [p,n,u,v] = d->pin;
                if (d->kind == Kind::G) {
                    if (u >= 0) add(drive,x[u],Box(d->value)*sign);
                    if (v >= 0) add(drive,x[v],Box(d->value)*-sign);
                } else if (d->source.wave == Wave::DC) {
                    drive[0] += Box(d->value)*sign;
                } else {
                    Box a = current(*d,start);
                    add(drive,{a,current(*d,end)-a},sign);
                }
            }
            auto d = owner[i];
            if (d->kind == Kind::V) {
                x[d->branch].assign(drive.size(),0);
                add(x[d->branch],drive,d->pin[0] == i ? 1 : -1);
            } else {
                // Integrate terminal current exactly in normalized time.
                Box initial;
                for (Box k : x[i]) initial += k;
                x[i] = {initial};
                Box scale = (Box(end)-start)/d->value;
                for (size_t k=0; k<drive.size(); ++k) x[i].push_back(scale*drive[k]/Box(k+1));
            }
        }
        for (size_t k=0; k<probes.size(); ++k) probes[k].visit(c.queries[k],x,start,end);
    }
    out.clear();
    for (size_t i=0; i<probes.size(); ++i) {
        auto& obs = probes[i];
        const auto& q = c.queries[i];
        if (obs.result.status == "ok" && q.metric != Metric::Rise && q.metric != Metric::Fall) {
            auto mid = std::midpoint(obs.value.lo,obs.value.hi);
            Real floor = c.opt.atol*(q.current ? 1e-3L : 1.L);
            if (q.metric == Metric::Integral) floor *= q.to-q.from;
            if (obs.value.hi-obs.value.lo > floor + c.opt.rtol*std::abs(mid))
                throw Error("E_RANGE", "Polynomial enclosure too wide for " + q.name + ".");
            obs.result.value = double(q.metric == Metric::Min ? -mid : mid);
        }
        out.push_back(obs.result);
    }
    stats.method = "polynomial-kcl";
    return true;
}
} // namespace mirch
