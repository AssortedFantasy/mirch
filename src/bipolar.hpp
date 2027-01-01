#pragma once

#include "device.hpp"

#include <string_view>

namespace mirch {

struct DeviceOutput;

// Level-1 modified Gummel-Poon card. Zero VAF/VAR and IKF/IKR turn
// off the corresponding Early and high-injection corrections.
struct Bipolar {
    double is = 1e-16, bf = 100, nf = 1, vaf = 0, ikf = 0, ise = 0, ne = 1.5, br = 1, nr = 1, var = 0, ikr = 0, isc = 0, nc = 2, nkf = 0.5;
    double rc = 0, rb = 0, re = 0, rbm = 0, irb = 0;
    bool rbm_given = false;
    double cje = 0, vje = 0.75, mje = 0.33, tf = 0, xtf = 0, vtf = 0, itf = 0, tr = 0, cjc = 0, vjc = 0.75, mjc = 0.33, cjs = 0, vjs = 0.75, mjs = 0, fc = 0.5;
    double iss = 0, ns = 1, subs = 0, tnom = 27, xti = 3, xtb = 0, eg = 1.11;
    double vt = 0;
    double tlev = 0, tlevc = 0, cte = 0, ctc = 0, cts = 0, tvje = 0, tvjc = 0, tvjs = 0;

    // Retain only supplied polynomials. Even TBF1=0 overrides XTB.
    struct Scale {
        std::string_view prefix;
        double Bipolar::*field;
        double first, second;
    };
    vector<Scale> temperature;

    // Decide topology on the nominal card, including coefficients
    // that can separate two otherwise equal resistances on a later edit.
    bool variable_base() const {
        if (!rb || !rbm_given) return false;
        if (rbm != rb) return true;
        double first = 0, second = 0;
        for (const auto& tc : temperature) {
            if (tc.field == &Bipolar::rb) { first += tc.first; second += tc.second; }
            if (tc.field == &Bipolar::rbm) { first -= tc.first; second -= tc.second; }
        }
        return first || second;
    }

    bool stores_charge() const { return tf || tr || cje || cjc || cjs; }
};
inline constexpr std::pair<std::string_view, double Bipolar::*> bipolar_fields[] = {
    {"is", &Bipolar::is}, {"bf", &Bipolar::bf}, {"nf", &Bipolar::nf},
    {"vaf", &Bipolar::vaf}, {"ikf", &Bipolar::ikf}, {"ise", &Bipolar::ise},
    {"ne", &Bipolar::ne}, {"br", &Bipolar::br}, {"nr", &Bipolar::nr},
    {"var", &Bipolar::var}, {"ikr", &Bipolar::ikr}, {"isc", &Bipolar::isc},
    {"nc", &Bipolar::nc}, {"nkf", &Bipolar::nkf}, {"rc", &Bipolar::rc},
    {"rbm", &Bipolar::rbm}, {"irb", &Bipolar::irb},
    {"rb", &Bipolar::rb}, {"re", &Bipolar::re}, {"cje", &Bipolar::cje},
    {"vje", &Bipolar::vje}, {"mje", &Bipolar::mje}, {"tf", &Bipolar::tf},
    {"xtf", &Bipolar::xtf}, {"vtf", &Bipolar::vtf}, {"itf", &Bipolar::itf},
    {"tr", &Bipolar::tr}, {"cjc", &Bipolar::cjc}, {"vjc", &Bipolar::vjc},
    {"mjc", &Bipolar::mjc}, {"cjs", &Bipolar::cjs}, {"vjs", &Bipolar::vjs},
    {"mjs", &Bipolar::mjs}, {"fc", &Bipolar::fc}, {"iss", &Bipolar::iss},
    {"ns", &Bipolar::ns}, {"subs", &Bipolar::subs}, {"tnom", &Bipolar::tnom},
    {"xti", &Bipolar::xti}, {"xtb", &Bipolar::xtb}, {"eg", &Bipolar::eg},
    {"tlev", &Bipolar::tlev}, {"tlevc", &Bipolar::tlevc},
    {"cte", &Bipolar::cte}, {"ctc", &Bipolar::ctc}, {"cts", &Bipolar::cts},
    {"tvje", &Bipolar::tvje}, {"tvjc", &Bipolar::tvjc}, {"tvjs", &Bipolar::tvjs},
};

// Unit-aware and SPICE readers share the same explicitly supported
// temperature laws. A missing pair never allocates storage on the card.
template<class Read>
void bipolar_scales(Bipolar& m, Read read) {
    static constexpr std::pair<std::string_view, double Bipolar::*> laws[] = {
        {"tbf",&Bipolar::bf}, {"tbr",&Bipolar::br},
        {"tnf",&Bipolar::nf}, {"tnr",&Bipolar::nr}, {"tne",&Bipolar::ne},
        {"tnc",&Bipolar::nc}, {"tns",&Bipolar::ns},
        {"tvaf",&Bipolar::vaf}, {"tvar",&Bipolar::var},
        {"tikf",&Bipolar::ikf}, {"tikr",&Bipolar::ikr},
        {"trm",&Bipolar::rbm}, {"tirb",&Bipolar::irb},
        {"trb",&Bipolar::rb}, {"tre",&Bipolar::re}, {"trc",&Bipolar::rc},
        {"ttf",&Bipolar::tf}, {"ttr",&Bipolar::tr}, {"titf",&Bipolar::itf},
        {"tmje",&Bipolar::mje}, {"tmjc",&Bipolar::mjc}, {"tmjs",&Bipolar::mjs},
    };
    for (auto [prefix,field] : laws) {
        auto first = read(string(prefix)+"1",1);
        auto second = read(string(prefix)+"2",2);
        if (!first && !second) continue;
        if (field == &Bipolar::rbm && !m.rbm_given) {
            m.rbm = m.rb;
            m.rbm_given = true;
        }
        m.temperature.push_back({prefix,field,first.value_or(0),second.value_or(0)});
    }
}

// Signed intrinsic collector and base currents, including area. The
// substrate junction and expanded series resistors are separate elements.
std::pair<double,double> bipolar_currents(const Device&, const Vec&, const struct DCNodes*);
void stamp_bipolar(const Device&, const Vec& x, DeviceOutput&, Vec* currents,
                   const struct DCNodes* wide = nullptr);
void bipolar_ac_hessian(const Device&, const Vec& x_dc, const Vec& lam_ac,
                        const Vec& x_ac, double omega, Vec& dc_rhs,
                        const struct DCNodes* wide = nullptr,
                        const Vec* lam_tail = nullptr, const Vec* x_tail = nullptr);
double bipolar_damping(const Device&, const Vec& x, const Vec& dx);

} // namespace mirch
