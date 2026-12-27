#pragma once
#include "circuit.hpp"
#include "interval.hpp"
#include "deck_source.hpp"

namespace mirch::skew {
struct Edge {
    R time;
    Box slope;
};
struct Peak {
    R a, b, time, upper;
};
struct Delay {
    double lo=0, hi=0;
    int group=0;
};
struct Driver : Delay {
    string name;
    vector<string> copies;
    Box dc;
    Row deficit;
    vector<Edge> edges;
};

struct Network {
    Matrix h;
    Row probe;
    Box bias;
    vector<Driver> drivers;
    size_t count=0;
    Network(const Circuit& c, input::Map<Delay> shifts);
};

// One adjoint impulse, shared by every port. On slab j use z=(t-j*dt)/dt.
// The kth row encloses probe*exp(H*j*dt)*(H*dt)^k/k!. Integral is the
// response accumulated before the slab. The tail bounds the row 1-norm.
constexpr int order = 18;
struct Slab {
    Row integral;
    Matrix coefficients;
    R tail;
};
struct Impulse {
    R dt;
    vector<Slab> slabs;
    explicit Impulse(const Network&, double);
};
struct Section {
    Box integral;
    std::array<Box,order+1> coeff;
    R tail;
};

struct Curve {
    const Driver& driver;
    R dt;
    vector<Section> sections;
    Curve(const Driver&, const Impulse&);
    Box ramp(Box age, int derivative) const;
    Box sample(Box age, bool derivative) const;
};

// A launch choice may move several different waveforms in lockstep.
struct Response {
    const Delay& window;
    vector<Curve> curves;
    vector<Peak> peaks;
    Response(const vector<const Driver*>&, const Impulse&, R stop, R gap);
    Box sample(Box age, bool derivative=false) const;
    void isolate(R a, R b, R gap, int& budget, int depth=0);
};
} // namespace mirch::skew
