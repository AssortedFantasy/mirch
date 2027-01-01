#include "bipolar_input.hpp"
#include "bipolar.hpp"
#include "bipolar_base.hpp"
#include "deck_source.hpp"
#include <algorithm>
#include <functional>
#include <cmath>
#include <optional>

namespace mirch::input {

void validate_bipolar(const Bipolar& m) {
    for (auto [name,field] : bipolar_fields) {
        double x = m.*field;
        if (!std::isfinite(x)) fail(string(name) + " out of range", "E_RANGE");
        if (name == "tnom" || name == "xtb" || name == "xti" || name == "subs" ||
            name.starts_with("ct") || name.starts_with("tvj")) continue;
        if (x < 0) fail(string(name) + " must be nonnegative", "E_RANGE");
    }
    if ((m.tlev != 0 && m.tlev != 1) || (m.tlevc != 0 && m.tlevc != 1))
        fail("bipolar TLEV and TLEVC must each be 0 or 1", "E_MODEL");
    if (!m.tlevc && (m.cte || m.ctc || m.cts || m.tvje || m.tvjc || m.tvjs))
        fail("bipolar junction temperature coefficients require TLEVC=1", "E_MODEL");
    for (const auto& tc : m.temperature)
        if (!std::isfinite(tc.first) || !std::isfinite(tc.second))
            fail(string(tc.prefix)+" temperature coefficient out of range", "E_RANGE");
    if (m.rbm > m.rb) fail("RBM exceeds RB", "E_RANGE");
    if (m.irb && !m.rb) fail("IRB requires positive RB", "E_MODEL");
    positive(m.is,"is");
    positive(m.bf,"bf"); positive(m.br,"br");
    positive(m.nf,"nf"); positive(m.nr,"nr"); positive(m.ne,"ne"); positive(m.nc,"nc");
    positive(m.ns,"ns"); positive(m.nkf,"nkf");
    positive(m.vje,"vje"); positive(m.vjc,"vjc"); positive(m.vjs,"vjs");
    if (m.fc > 0.9999) fail("fc must not exceed 0.9999", "E_RANGE");
    if (std::max({m.mje,m.mjc,m.mjs}) > 0.999)
        fail("junction grading coefficient must not exceed 0.999", "E_RANGE");
    if (m.tnom <= -273.15) fail("tnom must exceed absolute zero", "E_RANGE");
}

namespace {
// Match the physical constants in the SPICE reference used by this model.
constexpr double kq = 1.38064852e-23 / 1.6021766208e-19;
constexpr double reference = 300.15;

// Temperature shifts of the depletion potential and zero-bias capacitance.
// Evaluate at the silicon reference temperature first so TNOM need not be 27 C.
void junction(double& v, double& cap, double grade, double tn, double t) {
    auto shift = [](double k) {
        double ratio = k/reference;
        return 1.16 - 7.02e-4*k*k/(k + 1108) - 1.1150877*ratio - 3*kq*k*std::log(ratio);
    };
    double v0 = (v-shift(tn))*reference/tn;
    auto correction = [&](double k, double potential) {
        return 1 + grade*(4e-4*(k-reference) - (potential-v0)/v0);
    };
    double old = correction(tn,v);
    v = v0*t/reference + shift(t);
    cap *= correction(t,v)/old;
}

Bipolar adjust(const Bipolar& card, double temp, Kind kind) {
    Bipolar m = card;
    if (m.subs == 0) m.subs = kind == Kind::NPN ? 1 : -1;
    double tn = card.tnom + 273.15, t = temp + 273.15;
    m.vt = kq*t;
    if (!m.rbm_given) m.rbm = m.rb;
    if (t == tn) return m;
    double ratio = t/tn;
    double log_is = (ratio-1)*m.eg/m.vt + m.xti*std::log(ratio);
    // A large nominal value can keep the result in range even when the
    // temperature multiplier alone underflows. Combine leakage and gain
    // shifts before exponentiation, preserving disabled junctions exactly.
    auto scale = [](double& value, double shift, const char* name) {
        if (!value) return;
        value = std::abs(shift) < 700 ? value*std::exp(shift)
                                      : std::exp(std::log(value)+shift);
        if (!value) fail(string(name) + " underflow", "E_RANGE");
    };
    const double dt = t-tn;
    const double log_beta = m.tlev ? std::log1p(m.xtb*dt) : m.xtb*std::log(ratio);
    if (!std::isfinite(log_beta)) fail("invalid bipolar gain temperature factor", "E_RANGE");
    // Leakage scales with nominal emission coefficients and the common
    // beta factor, even when separate forward/reverse gains are fitted.
    scale(m.is,log_is,"is");
    scale(m.iss,log_is,"iss");
    scale(m.ise,log_is/m.ne-log_beta,"ise");
    scale(m.isc,log_is/m.nc-log_beta,"isc");
    bool forward = false, reverse = false;
    for (const auto& tc : card.temperature) {
        forward |= tc.field == &Bipolar::bf;
        reverse |= tc.field == &Bipolar::br;
        if (!(card.*tc.field)) continue;
        double adjusted = (card.*tc.field) * (1 + dt*(tc.first + dt*tc.second));
        if (!(adjusted > 0 && std::isfinite(adjusted)))
            fail(string(tc.prefix)+" temperature law produced a nonpositive or nonfinite value", "E_RANGE");
        m.*tc.field = adjusted;
    }
    if (!forward) scale(m.bf,log_beta,"bf");
    if (!reverse) scale(m.br,log_beta,"br");
    if (m.tlevc == 1) {
        auto linear = [&](double& v, double& cap, double tv, double tc) {
            v -= tv*dt;
            if (cap) cap = positive(cap*(1+tc*dt),"junction capacitance");
        };
        linear(m.vje,m.cje,m.tvje,m.cte);
        linear(m.vjc,m.cjc,m.tvjc,m.ctc);
        linear(m.vjs,m.cjs,m.tvjs,m.cts);
    } else {
        junction(m.vje,m.cje,m.mje,tn,t);
        junction(m.vjc,m.cjc,m.mjc,tn,t);
        junction(m.vjs,m.cjs,m.mjs,tn,t);
    }
    if (!m.rbm_given) m.rbm = m.rb;
    validate_bipolar(m);
    return m;
}

} // namespace

void parse_bipolar(Model& model, Fields& fields, const std::function<double(View)>& value,
                   double nominal_temp) {
    auto m = std::make_shared<Bipolar>();
    m->tnom = nominal_temp;
    auto tref = fields.take("tref");
    if (!tref.empty()) m->tnom = value(tref);
    for (auto [name,field] : bipolar_fields) {
        auto text = fields.take(name);
        if (text.empty()) continue;
        if (name == "tnom" && !tref.empty()) fail("tref duplicates tnom", "E_DUPLICATE");
        if (name == "rbm") m->rbm_given = true;
        m.get()->*field = value(text);
        if (name == "subs" && std::abs(m->subs) != 1)
            fail("subs requires 1 (vertical) or -1 (lateral)", "E_RANGE");
    }
    bipolar_scales(*m, [&](const string& key, int) -> std::optional<double> {
        auto text = fields.take(key);
        if (text.empty()) return {};
        return value(text);
    });
    // These are the level-1 defaults on several foundry cards. Reject
    // active variants until the associated branches are represented.
    for (auto key : {"xcjc","ptf","cbcp","cbep","ccsp"}) {
        auto text = fields.take(key);
        if (!text.empty() && value(text) != (View(key) == "xcjc" ? 1 : 0))
            fail(string("unsupported nondefault bipolar ") + key, "E_MODEL");
    }
    validate_bipolar(*m);
    model.bipolar = std::move(m);
}

vector<BipolarGroup> bipolar_terminals(Circuit& c) {
    vector<BipolarGroup> groups;
    // The same numerical card can be used with opposite polarities.
    // In that case the default substrate attachment differs.
    std::array<std::unordered_map<const Bipolar*, size_t>, 2> index;
    vector<Device> resistors;
    for (size_t i = 0; i < c.devices.size(); ++i) {
        auto& d = c.devices[i];
        if (d.kind != Kind::NPN && d.kind != Kind::PNP) continue;
        const auto& card = d.model.bipolar;
        const auto [it, fresh] = index[d.kind == Kind::PNP].emplace(card.get(), groups.size());
        if (fresh) groups.push_back({card, {}, {}});
        groups[it->second].devices.push_back(i);
        // The solver sees the ordinary resistor and intrinsic terminal.
        // Parentheses reserve internal names outside the deck grammar.
        auto series = [&](int terminal, const char* suffix, double Bipolar::*field) {
            double r = (*card).*field;
            if (!r) return;
            if (!card->temperature.empty() || (terminal == 1 && card->variable_base()))
                groups[it->second].contacts.push_back({c.devices.size()+resistors.size(),i,field});
            auto& part = resistors.emplace_back();
            part.value = r / d.value;
            if (!(part.value > 0 && std::isfinite(part.value) && std::isfinite(1/part.value)))
                fail(d.origin + " " + d.name + " series resistance out of range", "E_RANGE");
            c.names.push_back("q(" + d.name + "." + suffix + ")");
            part.name = "r(" + d.name + "." + suffix + ")";
            part.origin = d.origin;
            part.pin[0] = d.pin[terminal];
            part.pin[1] = d.pin[terminal] = c.nodes++;
        };
        series(0, "c", &Bipolar::rc);
        size_t base = resistors.size();
        series(1, "b", &Bipolar::rb);
        series(2, "e", &Bipolar::re);
        if (card->variable_base())
            bind_base_contact(resistors[base],d,adjust(*card,card->tnom,d.kind));
    }
    for (auto& r : resistors) c.devices.push_back(std::move(r));
    return groups;
}

void bipolar_temperature(Circuit& c, const vector<BipolarGroup>& groups, double temp_c) {
    // Validate all cards before mutating a previously bound design.
    vector<std::shared_ptr<const Bipolar>> adjusted;
    for (const auto& [nominal, devices, contacts] : groups) {
        const auto& d = c.devices[devices.front()];
        try {
            adjusted.push_back(std::make_shared<Bipolar>(adjust(*nominal, temp_c, d.kind)));
            for (auto [_,owner,field] : contacts) {
                double r = ((*adjusted.back()).*field)/c.devices[owner].value;
                if (!(r > 0 && std::isfinite(r) && std::isfinite(1/r)))
                    fail(c.devices[owner].name+" series resistance out of range", "E_RANGE");
            }
        } catch (const Error& e) {
            fail(d.origin + " " + d.name + " temperature-adjusted " + e.what(), e.code);
        }
    }
    for (size_t i = 0; i < groups.size(); ++i) {
        for (auto j : groups[i].devices) c.devices[j].model.bipolar = adjusted[i];
        for (auto [resistor,owner,field] : groups[i].contacts) {
            auto& r = c.devices[resistor];
            r.value = ((*adjusted[i]).*field)/c.devices[owner].value;
            if (r.physics) bind_base_contact(r,c.devices[owner],*adjusted[i]);
        }
    }
}

void expand_bipolar(Circuit& c) {
    bipolar_temperature(c, bipolar_terminals(c), c.opt.temp_c);
}

} // namespace mirch::input
