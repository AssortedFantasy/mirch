#pragma once

#include "circuit.hpp"
#include "linear.hpp"

namespace mirch {

// A continuous source can have a discontinuous slope. In a passive RLC
// network only two quantities can jump: potentials of entire islands fed
// through inductors, and currents in ideal voltage sources driving C loops.
// Reuse the two boundary problems for instantaneous algebraic outputs
// when C, L or a source derivative varies. Static networks keep their cached factors.
class SlopeCorners {
    struct Drive {
        const Device* d;
        int plus, minus;
        double next = 0, slope = 0;
    };
    struct Boundary {
        Entries matrix;
        Vec rhs;
        vector<Drive> inputs, moving;
        vector<std::pair<int,int>> balance;
        struct Coil { const Device* d; int a, b; };
        vector<Coil> coils;
        vector<std::pair<int,int>> outputs;
        Linear linear;
        bool factored = false, sinusoidal = false;
        void input(const Device& d, int p, int n) {
            if (d.source.wave == Wave::DC) return;
            inputs.push_back({&d,p,n});
            sinusoidal |= d.source.wave == Wave::Sin;
        }
        bool projects() const { return sinusoidal || !moving.empty(); }
        bool solve(double t, Vec& x, Stats&);
        bool update(double t, bool given, Vec& x, Stats&);
        void project(double t, Vec& x, const Vec& f, Stats&);
    };
    Boundary capacitive, inductive;
    bool given, complete = false;
    void current_jumps(const Circuit&);
    bool voltage_jumps(const Circuit&);
public:
    explicit SlopeCorners(const Circuit&);
    bool update(double t, Vec&, Stats&);
    bool supported() const { return complete; }
    bool projects() const { return capacitive.projects() || inductive.projects(); }
    void project(double t, Vec& x, const Vec& f, Stats&);
};

void check_open_motion(const Circuit&);
} // namespace mirch
