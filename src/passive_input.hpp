#pragma once

#include "device.hpp"
#include <optional>
#include "deck_source.hpp"
#include "parameter_arithmetic.hpp"

namespace mirch::input {

// Hierarchical expansion and final binding must agree on which token is
// structural. Prefer the native model-first order for two bare identifiers.
struct PassiveTokens { View model, value; };

inline PassiveTokens passive_tokens(Cursor& in, char tag, bool known_model=false) {
    if (known_model && tag!='l') {
        Cursor look = in;
        auto name = look.name();
        if (look.empty()) { in=look; return {name,{}}; }
        look.field_value();
        if (look.eat('=')) return {in.name(),{}};
    }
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

// Consume aliases together so a conflicting spelling never wins by order.
inline View passive_token(Fields& fields, View key, View alias={}) {
    auto token = fields.take(key);
    if (alias.empty()) return token;
    auto other = fields.take(alias);
    if (!other.empty() && !token.empty())
        fail("duplicate field " + string(key) + " via " + string(alias), "E_DUPLICATE");
    return token.empty() ? other : token;
}

template<class Read>
void passive_geometry(Model& model, Kind kind, Fields& fields, Read read) {
    auto card = model.basic();
    auto& g = card.geometry;
    auto take = [&](View key, View alias={}, bool positive=false) {
        auto token = passive_token(fields,key,alias);
        if (token.empty()) return 0.;
        auto v = read(token);
        if (!std::isfinite(v) || (positive && !(v>0)))
            fail("invalid passive model " + string(key),"E_RANGE");
        return v;
    };
    g.length = take("defl","l",true);
    g.width = take("defw","w",true);
    if (kind==Kind::R) {
        g.sheet = take("rsh");
        g.value = take("r","res",true);
        g.dw = take("narrow","dw");
        g.dl = take("short","dlr");
    } else {
        g.value = take("cap","c",true);
        g.edge = take("cjsw","capsw");
        auto cj = passive_token(fields,"cj","cox");
        auto di = take("di",{},true), thickness = take("thick",{},true);
        if (!cj.empty() && (di || thickness)) fail("choose CJ or THICK with optional DI","E_MODEL");
        if (di && !thickness) fail("DI requires THICK in metres","E_MODEL");
        constexpr double epsilon0 = 8.8541878128e-12;
        if (thickness) g.area = (di ? di : 3.9)*epsilon0/thickness;
        else if (!cj.empty()) g.area = read(cj);
        auto del = fields.take("del");
        if (del.empty()) {
            g.dw = take("narrow");
            g.dl = take("short");
        } else {
            if (!fields.take("narrow").empty() || !fields.take("short").empty())
                fail("choose DEL or separate NARROW and SHORT corrections","E_MODEL");
            g.dw = g.dl = 2*read(del);
        }
    }
    if (g.area<0 || g.edge<0 || g.sheet<0 || !std::isfinite(g.area))
        fail("invalid sheet resistance, area or perimeter capacitance", "E_RANGE");
    if ((g.dw || g.dl) && !g.active()) fail("NARROW and SHORT require RSH or CJ/CJSW", "E_MODEL");
    if (g.value && g.active()) fail("choose a default passive value or a geometry law","E_MODEL");
    model.set_basic(card);
}

// Shared by checked imports and native cards. A missing dimension is
// distinct from an explicit zero, which must never select a default.
inline double passive_value(Device& d, std::optional<double> value,
                            std::optional<double> length, std::optional<double> width) {
    const auto& card = d.model.basic();
    const auto& g = card.geometry;
    bool compute = g.active() && !value;
    if (g.active() && value && (length || width))
        fail(d.name + " combines geometry and an explicit passive value", "E_MODEL");
    if (!g.active() && !card.noise.kf && (length || width))
        fail(d.name + " needs a sheet, area, edge or noise model for L and W", "E_MODEL");
    if (compute || length || width || (card.noise.kf && (g.length || g.width))) {
        if ((!length && !g.length) || (!width && !g.width))
            fail(d.name + " needs both L and W for passive geometry", "E_MODEL");
        double l = length.value_or(g.length), w = width.value_or(g.width);
        double edges = d.kind==Kind::R ? 2 : 1;
        d.l = l-edges*g.dl;
        d.w = w-edges*g.dw;
        if (!(l>0 && w>0 && d.l>0 && d.w>0 && std::isfinite(d.l) && std::isfinite(d.w)))
            fail(d.name + " needs positive finite drawn and effective dimensions", "E_RANGE");
        if (compute) {
            long double le = d.l, we = d.w;
            value = double(g.sheet ? g.sheet*le/we : g.area*le*we + 2*g.edge*(le+we));
        }
    } else if (card.noise.kf) d.l = d.w = 1;
    if (!value && !g.value) fail(d.name + " needs a value or model geometry", "E_MODEL");
    auto result = value.value_or(g.value);
    if (!(result>0 && std::isfinite(result)) || (d.kind==Kind::R && !std::isfinite(1/result)))
        fail(d.name + " needs a positive, representable passive value", "E_RANGE");
    if (!compute && g.active()) {
        // An explicit nominal value overrides a model's dimension
        // defaults. Keep an unused drawing out of inspect and gradients.
        auto bound = card;
        bound.geometry = {};
        d.model.set_basic(bound);
    }
    return result;
}

// d(nominal value)/d(drawn dimension), in SI units.
inline double passive_slope(const Device& d, bool length) {
    auto& g = d.model.basic().geometry;
    if (g.sheet) return d.nominal_value()/(length ? d.l : -d.w);
    return g.area*(length ? d.w : d.l)+2*g.edge;
}

// Inherit each coefficient independently. A mixed polynomial/exponential
// specification would silently discard one of the supplied laws in SPICE.
template<class Assign>
void passive_coefficients(PassiveCard& p, Assign assign) {
    assign("tnom", p.tnom);
    if (p.tnom <= -273.15) fail("tnom must exceed absolute zero", "E_RANGE");
    bool tc = assign("tc", p.tc1);
    bool tc1 = assign("tc1", p.tc1,"tc1r");
    if (tc && tc1) fail("tc and tc1 set the same coefficient", "E_DUPLICATE");
    bool tc2 = assign("tc2", p.tc2,"tc2r");
    p.polynomial |= tc || tc1 || tc2;
    p.exponential |= assign("tce", p.tce);
    if (p.polynomial && p.exponential)
        fail("choose TC1/TC2 or TCE, including inherited coefficients", "E_MODEL");
}

template<class Read>
void passive_fields(Fields& fields, Model& model, double nominal_temp, bool instance, Read read) {
    auto card = model.basic();
    auto& p = card.passive;
    if (!instance || model.name.empty()) p.tnom = nominal_temp;
    auto assign = [&](const char* field, double& target, View alias={}) {
        auto token = passive_token(fields,field,alias);
        if (token.empty()) return false;
        target = read(field, token);
        return true;
    };
    passive_coefficients(p,assign);
    if (instance) {
        p.has_mult = assign("m",p.mult);
        p.has_scale = assign("scale",p.scale);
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
    p.has_mult |= edit("m",p.mult);
    p.has_scale |= edit("scale",p.scale);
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
inline double passive_at(const Device& d, double ambient) {
    const auto& p = d.model.basic().passive;
    double temperature = p.celsius(ambient);
    if (!(temperature > -273.15 && std::isfinite(temperature)))
        fail(d.origin + " " + d.name + " temperature must be finite and exceed absolute zero", "E_RANGE");
    if (!(p.mult>0 && p.scale>0 && std::isfinite(p.mult) && std::isfinite(p.scale)))
        fail(d.name + " M and SCALE must be positive and finite","E_RANGE");
    if (!p.polynomial && !p.exponential && p.mult==1 && p.scale==1) return d.nominal_value();
    // The factor alone can overflow binary64 while the final component
    // value remains representable. Round only the completed product.
    long double dt = static_cast<long double>(temperature) - p.tnom;
    long double factor = p.exponential ? std::pow(1.01L, p.tce*dt)
                                       : 1 + dt*(p.tc1 + dt*p.tc2);
    auto value = double(d.nominal_value()*p.multiplier(d.kind)*factor);
    if (!(value > 0 && std::isfinite(value)) ||
        (d.kind == Kind::R && !std::isfinite(1/value)))
        fail(d.origin + " " + d.name + " temperature-adjusted value must be positive and finite" +
             (d.kind == Kind::R ? " with representable conductance" : ""), "E_RANGE");
    return value;
}

inline void bind_passive_temperature(Device& d, double ambient) {
    auto value = passive_at(d,ambient);
    auto card = d.model.basic();
    auto& p = card.passive;
    if (!p.polynomial && !p.exponential && p.mult==1 && p.scale==1) return;
    p.nominal = d.nominal_value();
    d.value = value;
    d.model.set_basic(card);
}

} // namespace mirch::input
