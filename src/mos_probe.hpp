#pragma once

#include "circuit.hpp"
#include "system.hpp"
#include <map>

namespace mirch {

// Terminal rows before projecting onto the circuit, including grounded
// and tied terminals. Columns use the original circuit's unknown indices.
struct MosPoint {
    using Pins = std::array<double,4>;
    Pins f{}, q{};
    Entries df, dq;
    Pins displacement(const Vec& slope) const {
        Pins rate{};
        for (auto [i,j,v] : dq) rate[i] += v*get(slope,j);
        return rate;
    }
};
MosPoint mos_point(const Circuit&, const Device&, const Vec&, const struct DCNodes* = nullptr);

class MosSamples {
    struct Port {
        MosPoint previous, middle, next;
        MosPoint::Pins left{}, end{}, mean{};
    };
    std::map<const Device*,Port> ports;
    Vec stage;
public:
    explicit inline MosSamples(const Circuit&);
    bool empty() const { return ports.empty(); }
    inline void start(const Circuit&, const Vec&);
    inline bool step(const Circuit&, const Vec&, const Vec& first, const Vec& last, double h, bool restart,
                     const Vec* prescribed_rate);
    inline void commit();
    const MosPoint::Pins& current(const Device& d) const { return ports.at(&d).left; }
    // BDF supplies accepted terminal flows and replaces charge integrals
    // with its own dense-output quadrature after sampling.
    void projected(const Device& d, const MosPoint::Pins& value) {
        auto& p = ports.at(&d);
        p.mean[0] = .5*p.left[0] + .5*value[0];
        p.left = value;
    }
    double mean(const Device& d) const { return ports.at(&d).mean[0]; }
};

} // namespace mirch
