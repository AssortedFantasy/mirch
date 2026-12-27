#include "error.hpp"
#include "quantity.hpp"
#include <cassert>

using namespace mirch;
using namespace mirch::mi;

int main() {
    assert(require(parse_quantity("298.15K"), temperature_dim, "ambient") == 298.15);
    assert(unit_name(parse_quantity("1[uA/K]").dim) == "A*K^-1");
    assert(require(parse_quantity("1F"), capacitance_dim, "C") == 1);
    assert(require(parse_quantity("1fF"), capacitance_dim, "C") == 1e-15);
    assert(require(parse_quantity("1nF"), capacitance_dim, "C") == 1e-9);
    assert(require(parse_quantity("2MOhm"), resistance_dim, "R") == 2e6);
    assert(require(parse_quantity("2mΩ"), resistance_dim, "R") == 2e-3);
    assert(require(parse_quantity("1aJ"), energy_dim, "decision") == 1e-18);
    assert(require(parse_quantity("0.2fs"), time_dim, "budget") == 2e-16);
    assert(require(parse_quantity("200[uA/V^2]"), kp_dim, "kp") == .0002);
    assert(require(parse_quantity("1000ns"), time_dim, "t") == parse_quantity("1µs").value);
    assert(require(parse_quantity("-.04[1/V]"), {-1}, "lambda") == -.04);
    assert(require(parse_quantity("1[um^2]"), area_dim, "area") == 1e-12);
    assert(parse_quantity("1[V*s]").dim == flux_dim);
    assert(parse_quantity("+1.2e-3kV").value == 1.2);
    for (auto text : {"1f", "1k", "2M", "1nFF", "25.0mOhmV", "2Q", "1e-400s", "1e999V", "nan",
                      "3e+-2A", "", "+-2V", "1[1/]", "10[A/s^]", "2[V^1000]", "4[]", "3[Hz]x"}) {
        try {
            parse_quantity(text);
            assert(false);
        } catch (const Error&) {}
    }
    try {
        require(parse_quantity("1m"), time_dim, "stop");
        assert(false);
    } catch (const Error& e) {
        assert(e.code == "E_UNIT");
    }
}
