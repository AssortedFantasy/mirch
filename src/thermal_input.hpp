#pragma once

#include "circuit.hpp"
#include "deck_source.hpp"
#include "physics_models.hpp"
#include <cmath>

namespace mirch::input {

template<class Read>
void thermal_resistor(Fields& fields, Device& d, double ohms, Read read, double nominal_temp = 27) {
    auto field = [&](const string& key, double fallback, bool required = false) {
        return read(key,fields.take(key,required),fallback);
    };
    for (const auto& [key,_] : fields.items)
        if (key=="tc1" || key=="tc2" || key=="tce")
            fail(d.name + " uses self-heating. " + key + " is a fixed-temperature coefficient. "
                 "Omit rth/cth for that law or use beta for an NTC thermistor.", "E_FIELD");
    double r = positive(field("rth",0,true), "rth");
    double c = field("cth",0), beta = field("beta",0), tnom = field("tnom",nominal_temp);
    fields.finish();
    if (!std::isfinite(1/r) || !std::isfinite(1/ohms) || c < 0 || beta < 0 || tnom <= -273.15)
        fail("thermal resistor requires finite conductances, nonnegative cth and beta, "
             "and tnom above absolute zero", "E_RANGE");
    d.kind = Kind::Physics;
    d.physics = std::make_shared<PhysicsDeviceData>();
    d.physics->model = &thermal_resistor_model();
    d.physics->params = {ohms,r,c,beta,tnom,0};
}

inline void validate_thermal_resistor(const Device& d, double celsius) {
    // In this network a body can warm above ambient, where the NTC
    // conductance only increases. Do not silently start with an open.
    const auto& p = d.physics->params;
    double ref = p[4]+273.15, ambient = celsius+273.15;
    double g = std::exp((p[3]/ref)*((ambient-ref)/ambient))/p[0];
    if (!(g > 0 && std::isfinite(g)))
        fail(d.origin + " " + d.name + " ambient conductance out of range", "E_RANGE");
}

// Ypad D1 D2 rth=35 cth=10u
// Yboard Ypad Xother.D3 rth=70
// Name devices rather than nets so an electrical node can never carry heat.
struct ThermalCases {
    struct Case { size_t index; vector<string> children; };
    vector<Case> pending;

    template<class Read>
    void parse(Cursor& in, const Line& line, Device& d, size_t index, Read read) {
        auto& part = pending.emplace_back(index, vector<string>{});
        while (!in.empty()) {
            auto look = in;
            auto child = look.name();
            if (look.eat('=')) break;
            part.children.push_back(string(line.scope) + string(child));
            in = look;
        }
        if (part.children.empty())
            fail(d.name + " expects a self-heating device or thermal case before rth", "E_THERMAL");
        Fields fields(in);
        double r = positive(read("rth", fields.take("rth", true)), "rth");
        double c = read("cth", fields.take("cth"));
        if (!std::isfinite(1 / r) || c < 0)
            fail("expected finite thermal conductance and nonnegative cth", "E_RANGE");
        fields.finish();
        d.kind = Kind::Physics;
        d.physics = std::make_shared<PhysicsDeviceData>();
        d.physics->model = &thermal_case_model();
        d.physics->params = {r,c,0};
    }

    // Run after allocation of the private temperatures but before final pin
    // resolution. Each part's Rth has one destination. A forest permits
    // arbitrarily many cases to share a sink with a single ambient path.
    void connect(Circuit& circuit, const Map<int>& instances) const {
        if (pending.empty()) return;
        auto& devices = circuit.devices;
        vector<int> parent(devices.size(), -1);
        for (const auto& [index,children] : pending) {
            auto& part = devices[index];
            for (const auto& name : children) {
                auto it = instances.find(lower(name));
                if (it == instances.end() || thermal_sink_pin(devices[it->second]) < 0)
                    fail(part.origin + " " + part.name + " expected a self-heating device or thermal case named " +
                         name, "E_THERMAL");
                int child = it->second;
                if (parent[child] >= 0)
                    fail(part.origin + " " + name + " already sends heat to " +
                         devices[parent[child]].name, "E_THERMAL");
                parent[child] = int(index);
                auto& d = devices[child];
                d.pin[thermal_sink_pin(d)] = part.physics_start;
            }
        }
        // Iterative walk avoids a recursion limit even for very deep stacks.
        enum Mark : char { Fresh, Visiting, Finished };
        vector<Mark> mark(devices.size(), Fresh);
        for (const auto& part : pending) {
            int i = int(part.index);
            while (i >= 0 && mark[i] == Fresh) {
                mark[i] = Visiting;
                i = parent[i];
            }
            if (i >= 0 && mark[i] == Visiting)
                fail(devices[i].origin + " thermal cycle at " + devices[i].name +
                     ". Leave the outer case connected to ambient.", "E_THERMAL");
            i = int(part.index);
            while (i >= 0 && mark[i] == Visiting) {
                mark[i] = Finished;
                i = parent[i];
            }
        }
    }
};

} // namespace mirch::input
