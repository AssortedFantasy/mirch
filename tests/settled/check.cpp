#include "meter.hpp"
#include <algorithm>

#include <cassert>
#include <cmath>
#include <numeric>
#include <random>

using namespace mirch;

namespace {

Circuit band(double stop, double from = 0, double to = -1) {
    Circuit c;
    c.opt.analysis = Analysis::Tran;
    c.opt.stop = stop;
    c.nodes = 1;
    c.names = {"x"};
    Query& q = c.queries.emplace_back();
    q.metric = Metric::Settled;
    q.index = 0;
    q.from = from;
    q.to = to < 0 ? stop : to;
    q.lower = 0;
    q.upper = 1;
    return c;
}

void contacts() {
    auto c = band(4);
    auto replay = [&](const Vec& v) {
        Meter m(c);
        for (int i=0; i<=4; ++i) m.sample(i,{v[i]});
        return m.finish()[0];
    };
    auto enter = replay({-1,0,.25,.5,.5});
    assert(enter.status == "ok" && enter.value == 1 && enter.confirmed_at == 4);
    assert(replay({.5,.5,0,.5,.5}).status == "uncertain_settling");
    assert(replay({.5,.5,1-1e-7,.5,.5}).status == "uncertain_settling");
    assert(replay({.5,.5,1+1e-7,.5,.5}).status == "uncertain_settling");
    assert(replay({-1,0,0,.5,.5}).status == "uncertain_settling");
    assert(replay({.5,.5,.5,.5,1}).status == "uncertain_settling");
    assert(replay({-1,-1,-1,-1,0}).status == "uncertain_settling");
    assert(replay({.5,.5,.5,.5,2}).status == "not_settled");
    // A subsequent clear violation removes the ambiguity of the near touch.
    auto later = replay({.5,1,.5,1.5,.5});
    assert(later.status == "ok" && later.value == 3.5);

    // Rounding when the common voltage dwarfs the differential signal.
    c.queries[0].negative = 1;
    Meter common(c);
    common.sample(0,{1e15+.5,1e15});
    common.sample(4,{1e15+.5,1e15});
    assert(common.finish()[0].status == "uncertain_settling");
}

void unresolved() {
    auto c = band(4,0,.75);
    auto q = c.queries[0];
    q.to = 2;
    c.queries.push_back(q);
    q.to = 4;
    c.queries.push_back(q);
    Meter m(c);
    m.sample(0,{.5});
    m.unresolved(1,{-2});
    m.sample(1,{-1.5});
    m.sample(2,{.5});
    m.unresolved(3,{-.1});
    m.sample(3,{.4});
    m.sample(4,{.5});
    auto r = m.finish();
    assert(r[0].status == "uncertain_settling"); // window cut by first gap
    assert(r[1].status == "ok" && r[1].value == 1.75);
    assert(r[2].status == "uncertain_settling"); // second gap after recovery
}

// Independently find the earliest valid suffix by bisecting the window.
// All values are dyadic. Shift the interior band to keep these cases
// away from the ambiguity of exact contacts.
void histories() {
    std::mt19937 random(1824);
    for (int round=0; round<2048; ++round) {
        Vec v(17);
        for (auto& value : v) value = (int(random()%21)-10)*.25;
        const double from = (random()%64)*.125;
        const double to = 8 + (random()%65)*.125;
        auto c = band(16,from,to);
        auto& q = c.queries[0];
        q.lower = round%3==0 ? -infinity : -.751;
        q.upper = round%3==1 ? infinity : 1.501;
        auto valid = [&](double t) {
            int k = std::min(15,int(t));
            double y = std::lerp(v[k],v[k+1],t-k);
            return y >= q.lower && y <= q.upper;
        };
        auto suffix = [&](double t) {
            if (!valid(t) || !valid(to)) return false;
            for (double knot=std::ceil(t); knot<to; ++knot)
                if (!valid(knot)) return false;
            return true;
        };
        Meter m(c);
        for (int i=0; i<=16; ++i) m.sample(i,{v[i]});
        Result r = m.finish()[0];
        if (!valid(to)) {
            assert(r.status == "not_settled");
            continue;
        }
        assert(r.status == "ok" && r.confirmed_at == std::ceil(to));
        double a = from, b = to;
        for (int i=0; i<60; ++i) {
            const double mid = std::midpoint(a,b);
            if (suffix(mid)) b = mid;
            else a = mid;
        }
        assert(std::abs(b-r.value) < 1e-13);
        assert(r.sampling[0].begin <= r.value && r.value <= r.sampling[0].end);
    }
}
} // namespace

int main() {
    contacts();
    unresolved();
    histories();
}
