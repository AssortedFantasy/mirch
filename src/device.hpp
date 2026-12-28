#pragma once

#include "types.hpp"
#include <array>
#include <memory>

struct MirchBsim4;

namespace mirch {

enum class Kind { R, C, L, V, I, D, NMOS, PMOS, G, E, T, NPN, PNP, Physics, K, F, H };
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
    int branch = -1; // extra unknown for V, L, E, H. positive p to n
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
    double delvto = 0; // signed instance threshold shift in V, included in the Level 1 copy of model.vto
    std::shared_ptr<PhysicsDeviceData> physics;
    int physics_start = -1, physics_count = 0;
    std::array<int,2> windings{-1,-1}; // K only, indices in Circuit::devices, no electrical pins
    int control = -1; // F/H only, branch unknown of the controlling voltage source
};

} // namespace mirch
