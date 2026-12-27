#pragma once

#include "logic/step.hpp"
#include <algorithm>
#include <cmath>

namespace mirch::directed {

struct Charge {
    int pin, query;
    double sign, from, to;
    double total = 0, correction = 0;

    void add(double value) {
        double next = total+value;
        correction += std::abs(value) <= std::abs(total) ?
                      (total-next)+value : (value-next)+total;
        total = next;
    }
};

// Observation cannot insert steps into the numerical trajectory. Clip
// the source-current polynomial at window endpoints instead. Sorting a
// separate index keeps replay signatures in physical terminal order.
struct CurrentWindows {
    vector<Charge> probes;
    vector<size_t> order, active;
    size_t next = 0;

    void prepare() {
        for (size_t i = 0; i < probes.size(); ++i) order.push_back(i);
        std::sort(order.begin(),order.end(),[&](size_t i, size_t j){
            return probes[i].from < probes[j].from;
        });
    }

    void accumulate(const Step& step, double t, double end, bool constant) {
        if (probes.empty()) return;
        std::erase_if(active,[&](size_t k){ return probes[k].to <= t; });
        while (next < order.size() && probes[order[next]].from < end)
            active.push_back(order[next++]);
        for (auto k : active) {
            auto& p = probes[k];
            double a = std::max(t,p.from), b = std::min(end,p.to);
            if (!(b > a)) continue;
            int i = p.pin;
            double mean;
            if (constant) {
                mean = step.start_f[i];
            } else if (a == t && b == end) {
                mean = 0.75*step.first_f[i]+0.25*step.last_f[i];
            } else {
                // Average Lagrange basis polynomials for stage times
                // 0, 1/3 and 1 using the subinterval mean and variance.
                double h = end-t, m = 0.5*((a-t)/h+(b-t)/h);
                double width = (b-a)/h, v = width*width/12;
                double w0 = (1-3*m)*(1-m)+3*v;
                double w1 = 4.5*(m*(1-m)-v);
                double w2 = 1.5*(m*(m-1./3)+v);
                mean = w0*step.start_f[i]+w1*step.first_f[i]+w2*step.last_f[i];
            }
            p.add(p.sign*(b-a)*mean);
        }
    }
};
} // namespace mirch::directed
