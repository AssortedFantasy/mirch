#pragma once

#include "device.hpp"
#include "deck_source.hpp"
#include "parameter_arithmetic.hpp"

namespace mirch::input {

// Hierarchical expansion and final binding must agree on which token is
// structural. Prefer the native model-first order for two bare identifiers.
struct PassiveTokens { View model, value; };

inline PassiveTokens passive_tokens(Cursor& in, char tag) {
    Cursor head = in;
    auto first = head.field_value();
    if (head.eat('=')) return {};
    if (tag == 'l' || head.empty()) {
        in = head;
        return {{}, first};
    }
    Cursor look = head;
    auto second = look.field_value();
    if (!look.eat('=')) {
        if (is_numeric_shaped(first) || first.starts_with('{') || first.starts_with('\'') ||
            first.find('(') != View::npos) {
            in = head;
            return {in.name(), first};
        }
        return {in.name(), in.field_value()};
    }
    // Model followed by named value or dimensions, in any order.
    while (true) {
        auto key = lower(second);
        if (key == "l" || key == "w" || key == View(&tag, 1)) return {in.name(), {}};
        look.field_value();
        look.eat(',');
        if (look.empty()) break;
        second = look.name();
        if (!look.eat('=')) break;
    }
    in = head;
    return {{}, first};
}

struct PassiveGeometry {
    double sheet = 0, area = 0, edge = 0, dw = 0, dl = 0;
    bool active() const { return sheet || area || edge; }

    template<class Read>
    void model(Kind kind, Fields& fields, Read read) {
        auto take = [&](View key, View alias = {}) {
            auto token = fields.take(key);
            if (!alias.empty()) {
                auto other = fields.take(alias);
                if (!other.empty() && !token.empty())
                    fail("duplicate field " + string(key) + " via " + string(alias), "E_DUPLICATE");
                if (token.empty()) token = other;
            }
            return token.empty() ? 0. : read(token);
        };
        if (kind == Kind::R) sheet = take("rsh");
        else {
            area = take("cj", "cox");
            edge = take("cjsw", "capsw");
        }
        dw = take("narrow");
        dl = take("short");
        if (area < 0 || edge < 0 || sheet < 0)
            fail("negative sheet resistance, area or perimeter capacitance", "E_RANGE");
        if ((dw || dl) && !active()) fail("NARROW and SHORT require RSH or CJ/CJSW", "E_MODEL");
    }

    // SPICE removes two edge corrections on R but one on C.
    double bind(Device& d, double length, double width) const {
        double edges = d.kind == Kind::R ? 2 : 1;
        d.l = length - edges*dl;
        d.w = width - edges*dw;
        if (!(length > 0 && width > 0 && d.l > 0 && d.w > 0 &&
              std::isfinite(d.l) && std::isfinite(d.w)))
            fail(d.name + " needs positive finite drawn and effective dimensions", "E_RANGE");
        long double l = d.l, w = d.w;
        double value = static_cast<double>(sheet ? sheet*l/w : area*l*w + 2*edge*(l+w));
        if (active() && (!(value > 0 && std::isfinite(value)) || (sheet && !std::isfinite(1/value))))
            fail(d.name + " geometry yields an unrepresentable passive value", "E_RANGE");
        return value;
    }
};

// Inherit each coefficient independently. A mixed polynomial/exponential
// specification would silently discard one of the supplied laws in SPICE.
template<class Read>
void passive_fields(Fields& fields, Model& model, double nominal_temp, bool instance, Read read) {
    auto card = model.basic();
    auto& p = card.passive;
    if (!instance || model.name.empty()) p.tnom = nominal_temp;
    auto assign = [&](const char* field, double& target) {
        auto token = fields.take(field);
        if (token.empty()) return false;
        target = read(field, token);
        return true;
    };
    assign("tnom", p.tnom);
    if (p.tnom <= -273.15) fail("tnom must exceed absolute zero", "E_RANGE");
    bool tc = assign("tc", p.tc1);
    bool tc1 = assign("tc1", p.tc1);
    if (tc && tc1) fail("tc and tc1 set the same coefficient", "E_DUPLICATE");
    bool tc2 = assign("tc2", p.tc2);
    p.polynomial |= tc || tc1 || tc2;
    p.exponential |= assign("tce", p.tce);
    if (p.polynomial && p.exponential)
        fail("choose TC1/TC2 or TCE, including inherited coefficients", "E_MODEL");
    if (instance) {
        p.fixed_temp = assign("temp", p.temp);
        if (assign("dtemp", p.dtemp) && p.fixed_temp)
            fail("choose TEMP or DTEMP for a passive", "E_MODEL");
    }
    if (model.noiseless && (p.fixed_temp || p.dtemp || p.tc1 || p.tc2 || p.tce))
        fail("T_ABS=-273.15 requires a fixed noiseless resistance", "E_MODEL");
    model.set_basic(card);
}

// Apply device edits after inheritance. Never mutate the shared model
// or turn one law into another through a misspelled coefficient.
inline void passive_edits(Model& model, const string& name, Map<double>& edits) {
    auto card = model.basic();
    auto& p = card.passive;
    auto edit = [&](const char* key, double& v) {
        auto match = edits.extract(name + "." + key);
        if (!match) return false;
        v = match.mapped();
        return true;
    };
    if (p.polynomial) {
        if (edit("tc",p.tc1) && edits.contains(name+".tc1"))
            fail("tc and tc1 set the same coefficient", "E_DUPLICATE");
        edit("tc1",p.tc1);
        edit("tc2",p.tc2);
    }
    if (p.exponential) edit("tce",p.tce);
    if (p.polynomial || p.exponential) edit("tnom",p.tnom);
    if (p.fixed_temp) edit("temp",p.temp);
    else if (p.polynomial || p.exponential || p.dtemp) edit("dtemp",p.dtemp);
    if (p.tnom <= -273.15) fail("tnom must exceed absolute zero", "E_RANGE");
    if (model.noiseless && (p.dtemp || p.tc1 || p.tc2 || p.tce))
        fail("T_ABS=-273.15 requires a fixed noiseless resistance", "E_MODEL");
    model.set_basic(card);
}

// Keep the ordinary R and C stamps. Compute once per binding, after .temp
// and replica scaling. A card shared with other instances stays immutable.
inline void bind_passive_temperature(Device& d, double ambient) {
    auto card = d.model.basic();
    auto& p = card.passive;
    double temperature = p.celsius(ambient);
    if (!(temperature > -273.15 && std::isfinite(temperature)))
        fail(d.origin + " " + d.name + " temperature must be finite and exceed absolute zero", "E_RANGE");
    if (!p.polynomial && !p.exponential) return;
    // The factor alone can overflow binary64 while the final component
    // value remains representable. Round only the completed product.
    long double dt = static_cast<long double>(temperature) - p.tnom;
    long double factor = p.exponential ? std::pow(1.01L, p.tce*dt)
                                       : 1 + dt*(p.tc1 + dt*p.tc2);
    p.nominal = d.value;
    d.value = static_cast<double>(p.nominal*factor);
    if (!(d.value > 0 && std::isfinite(d.value)) ||
        (d.kind == Kind::R && !std::isfinite(1/d.value)))
        fail(d.origin + " " + d.name + " temperature-adjusted value must be positive and finite" +
             (d.kind == Kind::R ? " with representable conductance" : ""), "E_RANGE");
    d.model.set_basic(card);
}

} // namespace mirch::input
