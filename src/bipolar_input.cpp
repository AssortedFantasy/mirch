#include "bipolar_input.hpp"
#include "bipolar.hpp"
#include <algorithm>
#include <functional>
#include <cmath>

namespace mirch::input {
namespace {

// Match the physical constants in the SPICE reference used by this model.
constexpr double kq = 1.38064852e-23 / 1.6021766208e-19;
constexpr double reference = 300.15;

void validate(const Bipolar& m) {
    for (auto [name,field] : bipolar_fields) {
        double x = m.*field;
        if (!std::isfinite(x)) fail(string(name) + " out of range", "E_RANGE");
        if (name == "tnom" || name == "xtb" || name == "xti" || name == "subs") continue;
        if (x < 0) fail(string(name) + " must be nonnegative", "E_RANGE");
    }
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
    if (t == tn) return m;
    double ratio = t/tn;
    double log_is = (ratio-1)*m.eg/m.vt + m.xti*std::log(ratio);
    double beta = std::pow(ratio,m.xtb);
    m.is *= std::exp(log_is);
    m.iss *= std::exp(log_is);
    m.ise *= std::exp(log_is/m.ne)/beta;
    m.isc *= std::exp(log_is/m.nc)/beta;
    m.bf *= beta;
    m.br *= beta;
    junction(m.vje,m.cje,m.mje,tn,t);
    junction(m.vjc,m.cjc,m.mjc,tn,t);
    junction(m.vjs,m.cjs,m.mjs,tn,t);
    validate(m);
    return m;
}

} // namespace

void parse_bipolar(Model& model, Fields& fields, const std::function<double(View)>& value) {
    auto m = std::make_shared<Bipolar>();
    for (auto [name,field] : bipolar_fields) {
        auto text = fields.take(name);
        if (text.empty()) continue;
        m.get()->*field = value(text);
        if (name == "subs" && std::abs(m->subs) != 1)
            fail("subs requires 1 (vertical) or -1 (lateral)", "E_RANGE");
    }
    validate(*m);
    model.bipolar = std::move(m);
}

void expand_bipolar(Circuit& c) {
    Map<std::shared_ptr<const Bipolar>> adjusted;
    vector<Device> resistors;
    for (auto& d : c.devices) {
        if (d.kind != Kind::NPN && d.kind != Kind::PNP) continue;
        auto& card = adjusted[d.model.name];
        if (!card) {
            try {
                card = std::make_shared<Bipolar>(adjust(*d.model.bipolar, c.opt.temp_c, d.kind));
            } catch (const Error& e) {
                fail(d.origin + " " + d.name + " temperature-adjusted " + e.what(), e.code);
            }
        }
        d.model.bipolar = card;
        // The solver sees the ordinary resistor and intrinsic terminal.
        // Parentheses reserve internal names outside the deck grammar.
        auto series = [&](int terminal, const char* suffix, double r) {
            if (!r) return;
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
        series(0, "c", card->rc);
        series(1, "b", card->rb);
        series(2, "e", card->re);
    }
    for (auto& r : resistors) c.devices.push_back(std::move(r));
}

} // namespace mirch::input
