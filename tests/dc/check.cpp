#include "channel_seed.hpp"

#include <algorithm>
#include <cassert>

using namespace mirch;

namespace {
constexpr int ground = -1, rail = 0, a = 1, b = 2, tap = 3, y = 4, z = 5;
Device mos(int drain, int gate, int source, bool p = false) {
    Device d;
    d.kind = p ? Kind::PMOS : Kind::NMOS;
    d.model.level = 54;
    d.pin = {drain,gate,source,p ? rail : ground};
    return d;
}

Device source(int node, double volts, int ref = ground) {
    Device d;
    d.kind = Kind::V;
    d.value = volts;
    d.pin = {node,ref,ground,ground};
    return d;
}

// AND with inverter listed before NAND, swapped D/S on both stacks,
// resistor in the gate wire and a zero-volt supply ammeter.
Circuit gate(int left, int right) {
    Circuit c;
    c.nodes = 8;
    auto link = source(y,100,6);
    link.kind = Kind::R;
    c.devices = {mos(z,6,ground),mos(rail,6,z,true),link,
                 mos(y,a,tap),mos(ground,b,tap),
                 mos(y,a,rail,true),mos(rail,b,y,true),
                 source(7,1),source(rail,0,7),source(a,left),source(ground,-right,b)};
    return c;
}

void refuses(const Circuit& c) {
    Vec trial(c.nodes,42);
    assert(!channel_seed(c,trial));
    assert(trial == Vec(c.nodes,42)); // even if a later stage failed
}
} // namespace

int main() {
    for (int left : {0,1}) for (int right : {0,1}) {
        auto c = gate(left,right);
        Vec trial(c.nodes,42);
        assert(channel_seed(c,trial));
        assert(trial[rail] == 1 && trial[a] == left && trial[b] == right);
        assert(trial[y] == !(left && right) && trial[z] == (left && right));
        if (!left && !right) assert(trial[tap] > 0 && trial[tap] < .05);
        else assert(trial[tap] == !right);
        std::reverse(c.devices.begin(),c.devices.end());
        Vec reversed(c.nodes);
        assert(channel_seed(c,reversed) && trial == reversed);
    }

    auto c = gate(0,0);
    c.devices.pop_back();
    refuses(c); // undriven b
    c.devices.push_back(source(b,.6));
    refuses(c); // three rails
    c = gate(1,1);
    c.devices.push_back(mos(y,ground,rail,true));
    refuses(c); // direct contention
    c = gate(0,0);
    c.devices[0].pin[1] = tap;
    refuses(c); // floating stack as a control
    c = gate(0,0);
    c.devices[3].pin[1] = z;
    refuses(c); // feedback, even with one forced input
    c = gate(0,0);
    c.devices[0].pin[1] = ground;
    refuses(c); // both off at z
    c = gate(1,0);
    c.devices[0].pin[3] = rail;
    refuses(c); // opposite body bias
    c = gate(1,0);
    c.nodeset.push_back({z,.5,{}});
    refuses(c);
    c = gate(0,0);
    c.devices[1].model.level = 1;
    refuses(c);
}
