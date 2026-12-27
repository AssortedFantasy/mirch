#include "port_balance.hpp"

#include <cassert>
#include <cmath>

using namespace mirch;

int main() {
    Circuit c;
    c.nodes = 4;
    c.names = {"in","left","right","tap"};
    auto part = [&](int p, int n, Kind kind, double value) {
        auto& d = c.devices.emplace_back();
        d.kind = kind;
        d.pin = {p,n,-1,-1};
        d.value = value;
    };
    part(0,1,Kind::R,25);
    part(2,0,Kind::R,25);
    part(1,-1,Kind::C,1e-12);
    part(-1,2,Kind::C,1e-12);
    part(1,3,Kind::R,25);
    part(2,3,Kind::R,100);
    vector<WavePort> ports{{0,-1,50},{3,1,50}};
    Vec x{1,0, 2,3, 4,5, 6,7, 8,9, 10,11}, low(12,1e-18);
    auto reject = [&](int drive) {
        auto high = x, tail = low;
        assert(!balance_null(c,ports,drive,3,high,tail));
        assert(high == x && tail == low);
    };

    reject(1); // cannot erase the incident wave
    c.devices[0].value = std::nextafter(25.,26.);
    reject(0);
    c.devices[0].value = 25;
    c.devices[2].value = std::nextafter(1e-12,1.);
    reject(0);
    c.devices[2].value = 1e-12;
    c.devices[5].kind = Kind::D;
    reject(0);
    c.devices[5].kind = Kind::R;
    ports.push_back({1,-1,50}); // even an unexcited monitor can break balance
    reject(0);
    ports.pop_back();

    // The two exterior admittance vectors differ by a factor of 2/3.
    c.devices[1].value = 37.5;
    c.devices[2].value = 3*0x1p-40;
    c.devices[3].value = std::nextafter(2*0x1p-40,1.);
    reject(0);
    c.devices[3].value = 2*0x1p-40;
    assert(balance_null(c,ports,0,3,x,low));
    assert(x == Vec({1,0, 2,3, 2,3, 2,3, 8,9, 0,0}));
    assert(low[8] == 1e-18 && low[10] == 0 && low[11] == 0);
}
