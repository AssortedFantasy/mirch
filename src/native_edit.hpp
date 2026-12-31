#pragma once
#include "frontend.hpp"
#include "passive_input.hpp"
#include "stamp.hpp"
#include "physics_models.hpp"
#include "threshold_shift.hpp"
#include <cmath>

namespace mirch {

// Resolve one independent physical coordinate after elaboration. Reuse the
// checked direction projection so inactive and unsupported fields fail
// before a solve and only the requested compact stencil is prepared.
inline CheckedEdit native_edit(const BoundCase& data, const string& name, ExperimentLinks& links) {
    const auto& c = data.circuit();
    auto dot = name.rfind('.');
    if (!dot || dot == string::npos || dot+1 == name.size())
        throw Error("E_SENSITIVITY", "Expected a device.field for --wrt, got "+name);
    if (data.key(name) == "ac.freq" && c.opt.analysis == Analysis::AC) {
        links.push_back({"ac.freq","ac","frequency",ExperimentUse::Frequency,1});
        return {"ac.freq","Hz",c.opt.freq,{}};
    }
    const auto& d = c.devices.at(data.device(name.substr(0,dot)));
    const auto key = data.key(name.substr(dot+1));
    auto bind = [&](double value, string unit, string internal = "", double scale = 1) {
        string field = d.name+"."+key;
        return CheckedEdit{field,unit,value,{{internal.empty() ? field : d.name+"."+internal,scale}}};
    };
    switch (d.kind) {
    case Kind::R: case Kind::L: case Kind::C: {
        bool r = d.kind == Kind::R, l = d.kind == Kind::L;
        if (key == (r ? "r" : l ? "l" : "c")) {
            double nominal = d.nominal_value();
            return bind(nominal,r ? "Ohm" : l ? "H" : "F","value",d.value/nominal);
        }
        const auto& p = d.model.basic().passive;
        const auto& g = d.model.basic().geometry;
        if (!l && g.active() && d.l && d.w && (key=="w" || key=="l")) {
            bool length = key=="l";
            auto drawn = (length ? d.l : d.w) + (r ? 2 : 1)*(length ? g.dl : g.dw);
            return bind(drawn,"m","value",input::passive_slope(d,length)*d.value/d.nominal_value());
        }
        if (!l && key=="m" && p.has_mult)
            return bind(p.mult,"1","value",(r ? -d.value : d.value)/p.mult);
        if (!l && key=="scale" && p.has_scale)
            return bind(p.scale,"1","value",d.value/p.scale);
        if (!l && (p.polynomial || p.exponential) && !d.model.noiseless) {
            double base = double(p.nominal*p.multiplier(d.kind));
            double dt = p.celsius(c.opt.temp_c) - p.tnom;
            if (p.polynomial && (key == "tc1" || key == "tc"))
                return bind(p.tc1,"1/K","value",base*dt);
            if (p.polynomial && key == "tc2")
                return bind(p.tc2,"1/K^2","value",base*dt*dt);
            if (p.exponential && key == "tce")
                return bind(p.tce,"%/K","value",d.value*std::log1p(.01)*dt);
            double slope = p.exponential ? d.value*std::log1p(.01)*p.tce
                                         : base*(p.tc1 + 2*p.tc2*dt);
            if (key == "tnom") return bind(p.tnom,"degC","value",-slope);
            if (p.fixed_temp && key == "temp") return bind(p.temp,"degC","value",slope);
            if (!p.fixed_temp && key == "dtemp") return bind(p.dtemp,"K","value",slope);
        }
        break;
    }
#ifdef MIRCH_OSDI
    case Kind::OSDI:
        for (const auto& [k,v] : d.osdi_binding->parameters)
            if (key == k && osdi_real_parameter(d,key)) return bind(v,"SI");
        break;
#endif
    case Kind::NMOS: case Kind::PMOS:
        if (key == "delvto" && supports_threshold_shift(d)) return bind(d.delvto,"V");
        if (key == "w" && !d.model.cmg()) return bind(d.w,"m");
        if (key == "l") return bind(d.l,"m");
#ifdef MIRCH_OSDI
        if (key == "nfin" && d.model.cmg()) return bind(d.nfin,"1");
#endif
#ifdef MIRCH_BSIM4
        if (d.model.level == 54) for (const auto& [k,v] : d.bsim_params)
            if (key == k) return bind(v, (k == "ad" || k == "as") ? "m^2" :
                (k == "m" || k == "nrd" || k == "nrs") ? "1" : "m");
#endif
        break;
    case Kind::I: case Kind::V:
        if (key == "dc") return bind(d.value, d.kind == Kind::I ? "A" : "V", "value");
        if (key == "ac" && c.opt.analysis == Analysis::AC)
            return bind(d.source.ac, d.kind == Kind::I ? "A" : "V");
        break;
    case Kind::F: case Kind::H:
        if (key == "gain")
            return bind(d.value,d.kind == Kind::H ? "Ohm" : "1","value");
        break;
    case Kind::E: case Kind::G:
        if (key == "gain") return bind(d.value,d.kind == Kind::G ? "S" : "1","value");
        break;
    case Kind::T:
        if (key == "z0") return bind(d.value,"Ohm");
        if (key == "td") return bind(d.td,"s");
        break;
    case Kind::K:
        if (key == "k") return bind(d.value,"1");
        break;
    default: break;
    }
    if (d.physics && d.physics->model) {
        const auto& data = *d.physics;
        for (const auto& [label,i] : data.exposed_params)
            if (key == label) return bind(data.params.at(i),"SI");
        if (data.exposed_params.empty())
            for (size_t i=0; i<data.model->params.size(); ++i)
                if (const auto& p = data.model->params[i]; p.differentiable && p.name == key)
                    return bind(data.params.at(i),"SI");
    }
    throw Error("E_SENSITIVITY", name+" is not an active differentiable device field.");
}

} // namespace mirch
