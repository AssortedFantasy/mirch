#pragma once

#include "circuit.hpp"
#include <functional>
#include <string_view>

namespace mirch::input {
struct Fields;
void parse_bipolar(Model&, Fields&, const std::function<double(std::string_view)>& value,
                   double nominal_temp = 27);
void validate_bipolar(const Bipolar&);

// Expand the fixed terminal topology once. Different experiments may
// reuse it, each starting from the unmodified nominal card.
struct BipolarGroup {
    std::shared_ptr<const Bipolar> nominal;
    vector<size_t> devices;
    struct Contact {
        size_t resistor, owner;
        double Bipolar::*field;
    };
    vector<Contact> contacts;
};
vector<BipolarGroup> bipolar_terminals(Circuit&);
void bipolar_temperature(Circuit&, const vector<BipolarGroup>&, double temp_c);
void expand_bipolar(Circuit&);
} // namespace mirch::input
