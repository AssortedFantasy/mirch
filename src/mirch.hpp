#pragma once

#include "cascade.hpp"

#include <algorithm>
#include <array>
#include <complex>
#include <functional>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

struct MirchBsim4;

namespace mirch {
using std::string;
using std::vector;
using Vec = vector<double>;
constexpr double infinity = std::numeric_limits<double>::infinity();
struct Error : std::runtime_error {
    string code;
    Error(string code, const string& msg) : std::runtime_error(msg), code(std::move(code)) {}
};

enum class Kind { R, C, L, V, I, D, NMOS, PMOS, G, E, T, NPN, PNP, Physics, K };
enum class Wave { DC, PWL, Pulse, Tone, Mix, Sin };
struct Source {
    Wave wave = Wave::DC;
    Vec args;  // PWL alternating times/values, Pulse low high delay tr tf pw period
    double ac = 0; // real phasor
    // DC uses Device.value. For time-varying sources DC operating point uses at(0).
    double at(double t, double dc) const;
    double sin_slope(double t = 0) const; // right derivative of SIN(offset amplitude Hz)
    double next(double t) const; // next breakpoint strictly after t, or infinity
};
#ifdef MIRCH_OSDI
struct OsdiDevice;
#endif
struct Bipolar;
struct PhysicsDeviceData;
struct DiodeCard {
    double is = 1e-14, n = 1; // Shockley IS at TNOM
    double eg = 1.11, xti = 3, tnom = 27; // activation energy (eV), exponent, °C
    bool operator==(const DiodeCard&) const = default;
};
inline bool cmg_level(int level) { return level == 107 || level == 111; }
struct Model {
    bool cmg() const { return cmg_level(level); }
    bool psp() const { return level == 103; }
    bool uses_osdi() const { return cmg() || psp(); }

    std::shared_ptr<const Bipolar> bipolar;
    std::shared_ptr<const PhysicsDeviceData> physics_model;
#ifdef MIRCH_OSDI
    std::shared_ptr<const vector<std::pair<string,double>>> osdi_params;
    double cmg_length() const {
        // The 107 deck can specify a model default for the instance L.
        if (level == 107 && osdi_params)
            for (const auto& [key, value] : *osdi_params) if (key == "l") return value;
        return 30e-9;
    }
#endif
    int level = 1;
#ifdef MIRCH_BSIM4
    std::shared_ptr<const vector<std::pair<string,double>>> bsim_params;
    string bsim_version;
#endif
    double vth0 = std::numeric_limits<double>::quiet_NaN();
    double u0 = std::numeric_limits<double>::quiet_NaN();
    string name;
    // A shared card occupies the original two-double diode slot. The
    // common default needs no allocation, even for anonymous junctions.
    std::shared_ptr<const DiodeCard> diode_card;
    const DiodeCard& diode() const {
        static constexpr DiodeCard defaults;
        return diode_card ? *diode_card : defaults;
    }
    void set_diode(const DiodeCard& d) {
        diode_card = d == DiodeCard{} ? nullptr : std::make_shared<const DiodeCard>(d);
    }
    double vto = 0, kp = 2e-5, lambda = 0; // signed VTO. Level 1 insulated gate
    double gamma = 0, phi = 0.6;
    double cgs = 0, cgd = 0; // lumped constant capacitances in F per device
};
struct Device {
    string name, origin;
    Kind kind = Kind::R;
    std::array<int,4> pin{-1,-1,-1,-1}; // -1 is ground. MOS d g s b. G/E p n cp cn.
    int branch = -1; // extra unknown for V, L, E. positive p to n
    double value = 0; // R,C,L,DC value, controlled gain or signed coupling coefficient
    double ic = 0;    // C voltage or L current under init=given, otherwise unused
    Source source;
    double td = 0; // T flight time in seconds, value is Z0
    Model model;
#ifdef MIRCH_BSIM4
    std::shared_ptr<MirchBsim4> bsim;
    vector<std::pair<string,double>> bsim_params;
    int bsim_start = -1, bsim_count = 0;
    bool bsim_gate_current = true; // conservative until the evaluator reports its enabled paths
#endif
#ifdef MIRCH_OSDI
    std::shared_ptr<OsdiDevice> osdi;
    double nfin = 1;
    int osdi_start = -1, osdi_count = 0;
#endif
    double w = 1e-6, l = 1e-6;
    double mult = 1.0;
    std::shared_ptr<PhysicsDeviceData> physics;
    int physics_start = -1, physics_count = 0;
    std::array<int,2> windings{-1,-1}; // K only, indices in Circuit::devices, no electrical pins
};
enum class Analysis { Op, Tran, AC, HB };
struct Options {
    Analysis analysis = Analysis::Op;
    double stop = 0, maxstep = infinity, rtol = 1e-5, atol = 1e-8;
    double freq = 0; // Hz, AC at a single frequency
    bool given = false;
    int maxsteps = 1000000;
    double temp_c = 27;
    double freq2 = 0;
    int harmonics = 1, harmonics2 = 0, samples = 0;
};
enum class Metric { Value, Rise, Fall, Min, Max, Integral, Real, Imag, Mag, Phase, Settled };
struct Query {
    string name, probe;
    int index = -1, negative = -1; // x[index] - x[negative], branch for i(), -1 for ground
    bool current = false;
    Metric metric = Metric::Value;
    double at = 0, from = 0, to = 0, level = 0;
    int count = 1;
    int k = 0, l = 0; // harmonic indices
    bool thermal = false; // private junction temperature rise, in K
    double lower = -infinity, upper = infinity; // settling band, in probe units
};
struct Prebias {
    struct Clamp { int node; double volts; string origin; };
    vector<Clamp> clamps;
    double current_ramp = 0; // s from clamped DC to zero current
    explicit operator bool() const { return !clamps.empty(); }
};
struct Circuit {
    vector<string> names; // unknowns, node voltages first, then branch currents
    int nodes = 0; // excludes ground
    vector<Device> devices;
    Options opt;
    vector<Query> queries;
    vector<Cascade> cascades;
    bool has_parallel = false; // synchronized replicas cannot represent independent noise
    Prebias prebias;
    int size() const { return static_cast<int>(names.size()); }
};
using Overrides = vector<std::pair<string,string>>;
Circuit parse(const string& path, const Overrides& set = {}, bool legacy = false);

struct Stats {
    string method;
    long long steps = 0, rejected = 0, newton = 0, solves = 0, factors = 0;
    long long factor_columns = 0;
    double worst_backward_error = 0;
    long long underflow_rows = 0, hb_samples = 0;
    long long active_states = 0, device_evals = 0;
    long long logic_reused = 0, logic_computed = 0, logic_pruned = 0;
    long long feed_reused = 0, feed_computed = 0;
    double feed_step = 0;
    int feed_ramps = 0;
    Vec clamp_currents; // signed A from each prebiased node to ground at t=0
};
struct Result {
    string unit;
    double value = 0;
    string status = "ok";
    // Interpolation interval or count of segments contributing to an
    // integral. A difference or elapsed time can have two sampled inputs.
    struct Sampling { double begin = -1, end = -1; int segments = 0; };
    std::array<Sampling,2> sampling{};
    // Last sample needed to confirm a crossing or settlement (or both
    // elapsed inputs), in seconds. Negative when the evidence is unavailable.
    double confirmed_at = -1;
};
using Results = vector<Result>; // in query order
inline double get(const Vec& x, int index) { return index < 0 ? 0 : x[index]; }
inline double read(const Vec& x, const Query& q) { return get(x,q.index) - get(x,q.negative); }
string unit(const Query& q);
using Sample = std::function<void(double, const Vec&)>;
class Meter {
    const Circuit& circuit;
    Vec last, compensation;
    struct Arrival {
        int count = 0;
        bool pending = false;
    };
    vector<Arrival> arrivals;
    // Only a settling request needs to retain the current valid suffix.
    struct Settlement {
        enum State { Start, Outside, Entering, Inside, Ambiguous, Gap } state = Start;
        double last_roundoff = 0;
        int side = 0;
        void segment(const Options&, const Query&, Result&, double begin, double t,
                     double prev, double y, double roundoff, bool jump);
    };
    vector<Settlement> settlements;
    Results results;
    double time = -1;
    void segment(double t, const Vec&, bool jump, const Vec* mean_currents = nullptr);
public:
    explicit Meter(const Circuit&);
    // Optional stage means replace trapezoids for complete branch-current integrals.
    void sample(double t, const Vec& x, const Vec* mean_currents = nullptr);
    void jump(double t, const Vec& right);
    void unresolved(double end, const Vec& exempted);
    Results finish() const;
};
bool rc_pulse(const Circuit&, Results&, Stats&);
bool exact_rc(const Circuit&, Results&, Stats&); // false means unsupported, fall back
bool logic(const Circuit&, Results&, Stats&);
bool analog(const Circuit&, Results&, Stats&);
bool extracted(const Circuit&, Results&, Stats&);
bool memory(const Circuit&, Results&, Stats&);
bool feed_reuse(const Circuit&, Results&, Stats&);
bool feed(const Circuit&, Results&, Stats&);
bool quotient(const Circuit&, Circuit& reduced);
bool modal(const Circuit&, Results&, Stats&);
bool modes(const Query&, double constant, const Vec& coeff, const Vec& rate, Result&);

struct Entry { int row, col; double value; };
using Entries = vector<Entry>;
// A compiled stamper keeps this identity only while the ordered coordinates
// and every marked value are unchanged. An empty mask certifies no values.
struct JacobianLayout {
    vector<unsigned char> fixed_df, fixed_dq;
};
struct CscPattern;
struct CompiledCsc {
    std::shared_ptr<const CscPattern> pattern;
    Vec df_val, dq_val;
    Vec df_abs, dq_abs;
};
struct System {
    Vec f, q; // F(x,t) - B(t), Q(x) for F - B + dQ/dt = 0
    Entries df, dq; // triplets may contain duplicates
    std::shared_ptr<const JacobianLayout> layout;
    std::shared_ptr<CompiledCsc> csc;
};
struct DeviceOutput;
void prepare_physics(Circuit&);
// If requested, collect the sum of absolute terminal currents per node.
// This measures KCL against physical flows even when |J| |x| is enormous.
void stamp(const Circuit&, const Vec& x, double time, System&, Vec* currents = nullptr);
#ifdef MIRCH_BSIM4
void validate_bsim(const Model&);
void prepare_bsim(Circuit&);
void stamp_bsim(const Device&, const Vec&, DeviceOutput&, Vec* currents, const struct DCNodes* = nullptr);
#endif
#ifdef MIRCH_OSDI
void load_osdi(const string& path);
void validate_osdi(const Model&, Kind kind = Kind::NMOS);
void prepare_osdi(Circuit&);
void stamp_osdi(const Device&, const Vec&, DeviceOutput&, Vec* currents, const struct DCNodes* = nullptr);
#endif
class Linear {
    struct Data;
    Data* data;
public:
    Linear();
    ~Linear();
    Linear(const Linear&) = delete;
    Linear& operator=(const Linear&) = delete;
    // Solve A*x = rhs in-place. Throw Error on singularity or failed checks.
    void solve(const Entries& a, Vec& rhs, Stats&);
    // Solve (df + alpha*dq)*x = rhs directly from the device derivatives.
    void solve(const System& sys, double alpha, Vec& rhs, Stats&);
    void solve(const Entries& df, const Entries& dq, double alpha, Vec& rhs, Stats&);
    // Solve against the last successful matrix. A failed solve invalidates it.
    void resolve(Vec& rhs, Stats&);
};
Vec op(const Circuit&, Stats&); // DC operating point
// init=given consistent x(0). Impose IC constraints instead of solving for steady state.
struct InitialTangent;
Vec initial(const Circuit&, Stats&, InitialTangent* = nullptr);
void transient(const Circuit&, const Sample&, Stats&,
               const Sample& jump = {}, const Sample& unresolved = {});
Vec line_op(const Circuit&, Stats&);
void line(const Circuit&, const Sample&, Stats&, bool generic = false);
void transient_stages(const Circuit&, const Sample&, Stats&,
                      const std::function<void(double,const Vec&,const Vec&)>&,
                      InitialTangent* = nullptr);
Results periodic(const Circuit&, Stats&);
Results ac(const Circuit&, Stats&, bool generic = false);
} // namespace mirch
