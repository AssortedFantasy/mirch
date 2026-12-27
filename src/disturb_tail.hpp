#pragma once
#include "disturb_domain.hpp"

namespace mirch {
struct Tail {
    Circuit core;
    Projection map;
    vector<bool> approximate;
    double bound = 0;
    bool paths = false;
    int radius = 0, discount = 0;
};
bool cut_tail(const Circuit&, const Projection&, double threshold, Tail&);
}
