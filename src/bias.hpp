#pragma once

#include "dc.hpp"

namespace mirch {

// Retain each T branch current into the near port in device order.
Vec line_op(const Circuit&, Stats&, Vec& near);

// The electrical rows of one device before projecting onto circuit nodes.
// External pin order follows the card, even with ground or tied pins.
struct BiasPoint {
    string type, law, region, version;
    struct Pin {
        string name, node;
        double v, i, q;
        bool thermal = false;
    };
    vector<Pin> terminals;
    vector<Pin> internal;
    struct Field {
        const char* name;
        double value;
        const char* unit;
    };
    vector<Field> fields, opvars;
};

#ifdef MIRCH_OSDI
void osdi_mos_point(const Device&, const Vec&, const DCNodes*, BiasPoint&);
vector<int> osdi_thermal_rows(const Device&);
#endif

struct BiasSolution {
    const Circuit& circuit;
    Vec x, line_current, switch_resistance;
    DCNodes wide;
    double stack_update = 0; // largest MOS stack bias exception, in volts
    vector<bool> thermal;
    // Generated BJT contact resistors, indexed by their private node.
    vector<const Device*> contact;
    explicit BiasSolution(const Circuit& circuit);
    BiasPoint read(size_t index) const;
};

// Signed current into the external drain at an already solved bias.
double dc_drain_current(const Circuit&, const Device&, const Vec&, const DCNodes*);

// Sum power into the external electrical terminals at the solved bias.
double dc_device_power(const Circuit&, const Device&, const Vec&, const DCNodes*);

bool bipolar_contact(const Device&);
int bias_cli(int argc, char** argv, string& module);

} // namespace mirch
