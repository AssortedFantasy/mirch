#include "error.hpp"
#include "derived.hpp"
#include <cassert>

using namespace mirch;

int main() {
    DerivedPlan plan{
        {"delay", "elapsed(a, b)", Elapsed{0,1}},
        {"back", "elapsed(b, a)", Elapsed{1,0}},
        {"energy", "delivered(v, q)", Delivered{2,2}}
    };
    auto run = [&](Results in) {
        Circuit c;
        c.queries.resize(3);
        append_derived(plan, c, in);
        assert(c.queries.size() == 6 && in.size() == 6);
        assert(c.queries[3].name == "delay" && c.queries[5].probe == plan[2].probe);
        return in;
    };
    Results r = run({{"s",1}, {"s",3}, {"C",4}});
    assert(r[3].unit == "s" && r[3].value == 2 && r[4].value == -2);
    assert(r[5].unit == "J" && r[5].value == -8);
    r = run({{"s",1,"no_crossing_in_window"}, {"s",3}, {"C",4}});
    assert(r[3].status == r[4].status && r[3].status == "no_crossing_in_window");
    assert(r[5].status == "ok");
    r = run({{"s",1,"no_crossing_in_window"}, {"s",3,"uncertain_crossing"}, {"C",4,"uncertain"}});
    assert(r[3].status == r[4].status && r[3].status == "uncertain_crossing");
    assert(r[5].status == "uncertain");
    r = run({{"s",1}, {"s",1}, {"C",std::numeric_limits<double>::max()}});
    assert(r[3].status == "ok" && r[3].value == 0 && r[5].status == "out_of_range");
    std::get<Delivered>(plan[2].operation).volts = 1e-250;
    r = run({{"s",1}, {"s",3}, {"C",1e-200}});
    assert(r[5].status == "out_of_range");
    try {
        run({{"s",1}, {"s",3}, {"V*s",4}});
        assert(false);
    } catch (const Error& e) {
        assert(e.code == "E_RESULTS");
    }
}
