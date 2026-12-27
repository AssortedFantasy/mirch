#include "analysis.hpp"
#include <cassert>
#include <cmath>

int main() {
    using namespace mirch;
    Result r;
    Query q;
    q.to = 1e9;
    q.metric = Metric::Rise;
    q.level = 1;
    assert(modes(q, 1, {-1}, {1}, r) && r.status == "no_crossing_in_window");
    // Approaches 1 from above after crossing it at log 2.
    assert(modes(q, 1, {-2,1}, {2,1}, r) && r.status == "ok");
    assert(std::abs(r.value - std::log(2.)) < 1e-14);
    // A peak exactly at the requested level is ambiguous in binary64.
    q.level = 0.125;
    assert(modes(q, 0, {0.5,-0.5}, {0.5,1}, r) && r.status == "uncertain_crossing");
    q.level -= 1e-10;
    assert(modes(q, 0, {0.5,-0.5}, {0.5,1}, r) && r.status == "ok");
    assert(r.value < 2*std::log(2.));
    q.metric = Metric::Fall;
    assert(modes(q, 0, {0.5,-0.5}, {0.5,1}, r) && r.status == "ok");
    assert(r.value > 2*std::log(2.));
}
