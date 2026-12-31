#pragma once

#include "circuit.hpp"
#include "linear.hpp"
#include "result.hpp"
#include <complex>
#include <functional>
#include <initializer_list>

namespace mirch {
using Phasor = std::complex<double>;

// A reciprocal segment between exposed nodes. The extra MNA unknown Iout
// flows into the external load. Iin = y Vin + t Iout, Vout = t Vin - z Iout.
struct Segment {
    int left, right;
    Phasor y, z, t, delta; // delta = t - 1, retained before rounding t
    double resistance;
};

// One immutable binding apart from opt.freq. The session discards this
// object before changing any other input, including the selected model.
struct PoleCheck;
struct AcSweep {
    // Node to local AC voltage origin, -1 for ground. Empty if all grounded.
    vector<int> reference;
    System derivatives;
    int linearizations = 0;
    // Small-signal coefficients of requested device currents at this bias.
    struct ProbeLaw {
        double terminal = 0, control = 0;
        std::shared_ptr<const struct MosPoint> mos;
    };
    vector<ProbeLaw> differential;
    Entries matrix;
    std::unique_ptr<Linear> factor;
    // Return the number of complex unknowns, including line and ladder
    // ports. A supplied fast path can instead fill answers and return zero.
    int assemble(const Circuit&, Stats&, Results* fast = nullptr, PoleCheck* deferred = nullptr);
    struct Mesh;
    std::shared_ptr<const Mesh> mesh;
    bool mesh_declined = false;
    bool solve_mesh(const Circuit&, double omega, Results&, Stats&);
    Results solve(const Circuit&, Stats&, bool generic);
};

// False when DC existence is known and the AC coefficients need no
// bias values. Noise laws can independently require those values.
bool ac_needs_bias(const Circuit&);

// After stamping, keep low conductance terms where an active element
// can oppose a resistor, including through an ideal voltage constraint.
void retain_ac_reciprocals(const Circuit&, System&);

// One AC drive decomposition for forward solves and sensitivities.
struct AcExcitation {
    Vec x, residual_drive, weak;
    double common = 0; // exact voltage origin of a floating RC mesh between similar drives
    AcExcitation(const Circuit&, int unknowns);
};

// Append dF + j omega dQ. Transpose exchanges complex row and column
// indices before real expansion, retaining the sign of j omega dQ.
void append_ac_matrix(const System&, double omega, Entries&, bool transpose = false);

// Solve and check one linear frequency component. AC uses interleaved
// real/imaginary entries, HB also has one real DC block. The excitation
// is replaced by the solution. An empty low part means exact zero.
Vec solve_ac_linear(const Circuit&, const Entries&, Linear&, Vec&, Stats&, bool dc = false);

// Optional exact constraints on a failed component. The solver still
// checks the corrected high and low parts against every original equation.
using AcProjection = std::function<bool(int, Vec&, Vec&)>;

// One frequency (or one DC Jacobian), several right hand sides. The caller
// keeps the matrix and its solver exclusive to these drives until the last one.
class AcDrives {
    const Circuit& circuit;
    const Entries& matrix;
    Linear& factor;
    vector<int> group;
    bool dc = false;
    bool ready = false;
public:
    AcDrives(const Circuit&, const Entries&, Linear&, bool dc = false);
    Vec solve(Vec&, Stats&, bool refine = false, const AcProjection& = {});
};

void check_ac_returns(const Circuit&, const Entries&, const vector<int>& reference,
                      std::initializer_list<const Vec*> parts);

Result measure_phasor(Phasor value, const Query& q);

vector<Segment> segments(const Circuit& c, double omega);
} // namespace mirch
