#pragma once

#include "types.hpp"
#include <array>
#include <memory>

struct MirchBsim4;

namespace mirch {

enum class Kind { R, C, L, V, I, D, NMOS, PMOS, G, E, T, NPN, PNP, Physics, K, F, H, Switch, OSDI };
enum class Wave { DC, PWL, Pulse, Tone, Mix, Sin };
struct Source {
    Wave wave = Wave::DC;
    Vec args;  // PWL alternating times/values, Pulse low high delay tr tf pw period
    double ac = 0; // real phasor
    bool clipped_pulse = false; // one-shot return lies beyond the transient window
    // DC uses Device.value. For time-varying sources DC operating point uses at(0).
    double at(double t, double dc) const;
    double sin_slope(double t = 0) const; // right derivative of SIN(offset amplitude Hz)
    // Keep subtraction tails for sources that cancel in the same KCL row.
    struct Ramp { long double delta=0, width=1, delta_tail=0, width_tail=0; };
    Ramp right_ramp(double t) const; // affine sources, before dividing by duration
    long double right_slope(double t) const; // whole affine segment, including after an interior event
    double next(double t) const; // next breakpoint strictly after t, or infinity
};
#ifdef MIRCH_OSDI
struct OsdiDevice;
struct OsdiInstance;
struct OsdiBinding {
    vector<int> pins, flows;
    vector<std::pair<string,double>> parameters;
    std::shared_ptr<OsdiInstance> instance;
};
#endif
namespace input { struct BinFamily; }
struct Bipolar;
struct PhysicsDeviceData;
struct DiodeCard {
    double is = 1e-14, n = 1; // Shockley IS at TNOM
    double eg = 1.11, xti = 3, tnom = 27; // activation energy (eV), exponent, °C
    bool operator==(const DiodeCard&) const = default;
};
inline bool cmg_level(int level) { return level == 107 || level == 111; }
struct NoiseCard {
    double kf = 0, af = 1;
    // MOS1 noise only. Default oxide capacitance follows SPICE's 100 nm fallback.
    double cox = 3.9 * 8.854214871e-12 / 1e-7;
    // A conducting MOS channel has thermal noise even at Vds = 0.
    int nlev = 3;
    bool operator==(const NoiseCard&) const = default;
};
// Retain dimensions on the immutable model, including in a checked
// library. No geometry or coefficient storage on an unmodeled R or C.
struct PassiveGeometry {
    double sheet = 0, area = 0, edge = 0, dw = 0, dl = 0;
    double length = 0, width = 0, value = 0;
    bool active() const { return sheet || area || edge; }
    bool operator==(const PassiveGeometry&) const = default;
};
// Keep temperature data off the ordinary R/C path. A card holds defaults,
// a bound instance also retains its input value for edits and gradients.
struct PassiveCard {
    double tc1 = 0, tc2 = 0, tce = 0, tnom = 27;
    double dtemp = 0, temp = 0, nominal = 0;
    double mult = 1, scale = 1;
    long double multiplier(Kind kind) const {
        return kind==Kind::R ? (long double)scale/mult : (long double)scale*mult;
    }
    bool polynomial = false, exponential = false, fixed_temp = false;
    bool has_mult = false, has_scale = false;
    bool operator==(const PassiveCard&) const = default;
    double celsius(double ambient) const { return fixed_temp ? temp : ambient + dtemp; }
};
struct BasicCard {
    DiodeCard diode;
    NoiseCard noise;
    PassiveCard passive{};
    PassiveGeometry geometry{};
    bool operator==(const BasicCard&) const = default;
};
struct SwitchCard {
    double ron, roff, lower, upper;
    bool current;
};
struct Model {
    bool cmg() const { return cmg_level(level); }
    bool psp() const { return level == 103; }
    bool uses_osdi() const { return cmg() || psp() || level == -1; }

    std::shared_ptr<const SwitchCard> relay;
    std::shared_ptr<const Bipolar> bipolar;
    std::shared_ptr<const PhysicsDeviceData> physics_model;
#ifdef MIRCH_OSDI
    std::shared_ptr<const string> osdi_module;
    std::shared_ptr<const vector<std::pair<string,double>>> osdi_params;
    double cmg_length() const {
        // The 107 deck can specify a model default for the instance L.
        if (level == 107 && osdi_params)
            for (const auto& [key, value] : *osdi_params) if (key == "l") return value;
        return 30e-9;
    }
#endif
    int level = 1;
    bool noiseless = false; // RES at absolute zero
#ifdef MIRCH_BSIM4
    std::shared_ptr<const vector<std::pair<string,double>>> bsim_params;
    // A local and a global card can have the same dotted display name.
    std::shared_ptr<const string> bsim_origin;
    string bsim_version;
    // Automatic selection only. Exact model references stay pinned.
    std::shared_ptr<const input::BinFamily> bsim_family;
#endif
    double vth0 = std::numeric_limits<double>::quiet_NaN();
    double u0 = std::numeric_limits<double>::quiet_NaN();
    string name;
    // Share junction and noise parameters by card without adding per-device
    // storage. The common default needs no allocation.
    std::shared_ptr<const BasicCard> basic_card;
    const BasicCard& basic() const {
        static constexpr BasicCard defaults;
        return basic_card ? *basic_card : defaults;
    }
    const DiodeCard& diode() const { return basic().diode; }
    void set_basic(const BasicCard& card) {
        basic_card = card == BasicCard{} ? nullptr : std::make_shared<const BasicCard>(card);
    }
    void set_diode(const DiodeCard& d) { set_basic({d, basic().noise}); }
    double vto = 0, kp = 2e-5, lambda = 0; // signed VTO. Level 1 insulated gate
    double gamma = 0, phi = 0.6;
    double cgs = 0, cgd = 0; // lumped constant capacitances in F per device
};
struct Device {
    string name, origin;
    Kind kind = Kind::R;
    std::array<int,4> pin{-1,-1,-1,-1}; // -1 is ground. MOS d g s b. G/E p n cp cn.
    int branch = -1; // extra unknown for V, L, E, H. positive p to n
    double value = 0; // R,C,L,DC value, controlled gain or signed coupling coefficient
    double nominal_value() const {
        if ((kind == Kind::R || kind == Kind::C) && model.basic_card && model.basic().passive.nominal)
            return model.basic().passive.nominal;
        return value;
    }
    double ic = 0;    // C voltage or L current under init=given, or initial switch state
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
    std::shared_ptr<OsdiBinding> osdi_binding;
    double nfin = 1;
    int osdi_start = -1, osdi_count = 0;
#endif
    double w = 1e-6, l = 1e-6;
    double mult = 1.0;
    double delvto = 0; // signed instance threshold shift in V, included in the Level 1 copy of model.vto
    std::shared_ptr<PhysicsDeviceData> physics;
    int physics_start = -1, physics_count = 0;
    std::array<int,2> windings{-1,-1}; // K only, indices in Circuit::devices, no electrical pins
    int control = -1; // F/H/W only, branch unknown of the controlling voltage source
};

} // namespace mirch
