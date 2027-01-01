#include "bipolar_base.hpp"
#include "junction_diode.hpp"
#include "vswitch.hpp"
#include "bias.hpp"
#include "constitutive.hpp"
#include "mos_probe.hpp"
#include "switches.hpp"
#include "error.hpp"
#include "linear.hpp"
#include "stamp.hpp"
#include "compiled_plan.hpp"
#include "level1_bias.hpp"
#include "simulate.hpp"
#include "dc_sweep.hpp"
#ifdef MIRCH_BSIM4
#include "../models/bsim4/bsim4.h"
#endif

#include <algorithm>
#include <cmath>

namespace mirch {
namespace {

[[noreturn]] void unsupported(const Device& d) {
    throw Error("E_BIAS", d.origin + " " + d.name + " has no supported DC terminal readout.");
}

struct Layout {
    const char* type;
    vector<string> pins;
};

Layout layout(const Device& d) {
    switch (d.kind) {
    case Kind::Switch: return d.control >= 0 ? Layout{"w",{"p","n"}} : Layout{"s",{"p","n","cp","cn"}};
    case Kind::R: return {"r",{"p","n"}};
    case Kind::C: return {"c",{"p","n"}};
    case Kind::K: return {"k",{}};
    case Kind::L: return {"l",{"p","n"}};
    case Kind::V: return {"v",{"p","n"}};
    case Kind::I: return {"i",{"p","n"}};
    case Kind::D: return {"d",{"p","n"}};
    case Kind::F: return {"f",{"p","n"}};
    case Kind::H: return {"h",{"p","n"}};
    case Kind::G: return {"g",{"p","n","cp","cn"}};
    case Kind::E: return {"e",{"p","n","cp","cn"}};
    case Kind::T: return {"t",{"p1","n1","p2","n2"}};
    case Kind::NMOS: return {"nmos",{"d","g","s","b"}};
    case Kind::PMOS: return {"pmos",{"d","g","s","b"}};
    case Kind::NPN: return {"npn",{"c","b","e","s"}};
    case Kind::PNP: return {"pnp",{"c","b","e","s"}};
    case Kind::OSDI:
#ifdef MIRCH_OSDI
        return {"osdi",osdi_terminals(d)};
#else
        unsupported(d);
#endif
    case Kind::Physics: {
        if (!d.physics || !d.physics->model) unsupported(d);
        const auto& law = *d.physics->model;
        if (spreading_contact(d)) return {law.id.c_str(),{"external","base","collector","emitter"}};
        if (continuous_switch(d)) return {"s",{"p","n","cp","cn"}};
        if (junction_diode(d)) return {"d",{"p","n"}};
        if (d.physics->constitutive) return {d.branch >= 0 ? "flux_inductor" : "charge_cap",{"p","n"}};
        if (law.id == "thermal_case") return {law.id.c_str(),{}};
        if (d.physics->behavior) {
            Layout result{d.branch >= 0 ? "behavior_v" : "behavior_i", {}};
            for (const auto& pin : law.ports)
                if (!pin.is_branch && !pin.is_internal) result.pins.push_back(pin.name);
            return result;
        }
        if (&law == &jfet_model()) return {d.physics->params[0] > 0 ? "njf" : "pjf",{"d","g","s"}};
        if (thermal_sink_pin(d) < 0 && (law.num_external_ports() != 2 || law.num_internal_nodes()))
            unsupported(d);
        return {law.id.c_str(),{"p","n"}};
    }
    }
    unsupported(d);
}

// Y(s) = G + s C. Hold each external pin independently and eliminate
// private nodes through first order in s. The private voltage response
// X + s Z satisfies Gii X = -Gip and Gii Z = -(Cip + Cii X).
// In particular a purely resistive gate contact has a *nonzero* input
// capacitance even when its own charge row vanishes.
struct Slopes {
    long double g[4][4]{}, c[4][4]{};

    explicit Slopes(const System& s) {
        for (auto [r,k,v] : s.df) if (r<4 && k<4) g[r][k] += v;
        for (auto [r,k,v] : s.dq) if (r<4 && k<4) c[r][k] += v;
        int count = int(s.f.size())-4;
        if (!count) return;
        Entries internal;
        for (auto [r,k,v] : s.df)
            if (r>=4 && k>=4) internal.push_back({r-4,k-4,v});
        Linear lu;
        Stats work;
        for (int p=0; p<4; ++p) {
            Vec x(count), z(count);
            for (auto [r,k,v] : s.df)
                if (r>=4 && k==p) x[r-4] -= v;
            if (p==0) lu.solve(internal,x,work);
            else lu.resolve(x,work);
            for (auto [r,k,v] : s.dq) {
                if (r>=4) z[r-4] -= v * (k>=4 ? x[k-4] : double(k==p));
                else if (k>=4) c[r][p] += (long double)v * x[k-4];
            }
            lu.resolve(z,work);
            for (auto [r,k,v] : s.df) if (r<4 && k>=4) {
                g[r][p] += (long double)v * x[k-4];
                c[r][p] += (long double)v * z[k-4];
            }
        }
    }
};

void transistor(const Device& d, const Vec& v, const System& s, BiasPoint& result) {
    auto field = [&](const char* name, double value, const char* unit = "") {
        result.fields.push_back({name,value,unit});
    };
    Slopes slope(s);
    bool mos = d.kind==Kind::NMOS || d.kind==Kind::PMOS;
    if (mos) {
        if (d.physics && d.physics->model) result.law = d.physics->model->id;
        else field("level",d.model.level);
        field("l",d.l,"m");
        if (d.delvto != 0) field("delvto",d.delvto,"V");
#ifdef MIRCH_OSDI
        if (d.model.cmg()) field("nfin",d.nfin);
        else
#endif
            field("w",d.w,"m");
        if (result.law=="ekv_mos") field("m",d.mult);
        field("vgs",v[1]-v[2],"V");
        field("vds",v[0]-v[2],"V");
        field("vbs",v[3]-v[2],"V");
        if (d.model.level == 1) {
            auto b = level1_bias(d,v);
            field("vth",b.threshold,"V");
            field("overdrive",b.over,"V");
            field("vdsat",std::max(b.over,0.),"V");
            result.region = b.over<=0 ? "cutoff" : std::abs(b.vds)<b.over ? "triode" : "saturation";
            if (b.vds < 0) result.region = "reverse " + result.region;
        }
#ifdef MIRCH_BSIM4
        if (d.model.level == 54) {
            MirchBsim4Point b;
            if (mirch_bsim4_point(d.bsim.get(),v.data(),&b))
                throw Error("E_BIAS",d.name + " could not read intrinsic BSIM4 voltages.");
            result.version = mirch_bsim4_version(d.bsim.get());
            for (const auto& [name,value] : d.bsim_params) {
                if (name=="nf") field("nf",value);
                if (name=="m") field("m",value);
            }
            field("vth",b.vth,"V");
            field("vdsat",b.vdsat,"V");
            field("intrinsic_vds",b.vds,"V");
            field("saturation_margin",std::abs(b.vds)-b.vdsat,"V");
        }
#endif
        field("gds",slope.g[0][0],"S");
        field("gmb",slope.g[0][3],"S");
        field("cgs",-slope.c[1][2],"F");
        field("cgd",-slope.c[1][0],"F");
    } else {
        field("area",d.value);
        field("vbe",v[1]-v[2],"V");
        field("vbc",v[1]-v[0],"V");
        field("vce",v[0]-v[2],"V");
        field("go",slope.g[0][0],"S");
    }
    field("gm",slope.g[0][1],"S");
    if (mos && s.f[0]!=0) field("gm_over_id",slope.g[0][1]/s.f[0],"1/V");
}

} // namespace

bool bipolar_contact(const Device& d) {
    // expand_bipolar reserves parentheses outside the input grammar.
    return (d.kind == Kind::R && d.name.starts_with("r(")) || spreading_contact(d);
}

BiasSolution::BiasSolution(const Circuit& c) : circuit(c), thermal(c.nodes), contact(c.nodes) {
    if (c.opt.analysis == Analysis::DC)
        throw Error("E_BIAS","For terminal bias, select one .op with a fixed source value.");
    if (!c.cascades.empty())
        throw Error("E_BIAS","Distributed AC cascades have no DC terminal model.");
    for (const auto& d : c.devices) {
        if (d.kind == Kind::Physics) {
            layout(d); // Check units of private states before solving.
            if (thermal_sink_pin(d) >= 0) thermal.at(d.physics_start) = true;
        }
#ifdef MIRCH_OSDI
        if (d.osdi_binding) for (int j : osdi_thermal_rows(d)) thermal.at(j) = true;
#endif
        if (bipolar_contact(d)) contact.at(d.pin[1]) = &d;
    }
    Stats stats;
    Vec near;
    if (has_switches(c)) {
        Switches switches(has_line(c) ? dc_network(c) : c);
        x = switches.start(stats,&wide);
        for (const auto& d : switches.network.devices) switch_resistance.push_back(d.value);
        near.assign(x.begin()+c.size(),x.end());
        x.resize(c.size());
    } else if (!has_line(c)) x = op_refined(c,stats,wide);
    else x = line_op(c,stats,near);
    if (!near.empty()) {
        size_t k = 0;
        line_current.resize(c.devices.size());
        for (size_t i=0; i<c.devices.size(); ++i)
            if (c.devices[i].kind == Kind::T) line_current[i] = near.at(k++);
    }
    stack_update = stats.dc_stack_update;
}

namespace {
struct TerminalRows {
    Circuit local;
    Vec v;
    DCNodes precise;
    System s;
    TerminalRows(const Circuit&, const Device&, const Vec&, const DCNodes*, size_t,
                 const vector<const Device*>& = {}, double line_current = 0);
};

TerminalRows::TerminalRows(const Circuit& circuit, const Device& original, const Vec& x,
                           const DCNodes* wide, size_t pins, const vector<const Device*>& contact,
                           double line_current) {
    // Re-evaluate the solved device with one row per pin, so even tied
    // or grounded terminals have individual currents and charge. Reuse
    // its prepared model and *all* its private voltages at this bias.
    const int sink = thermal_sink_pin(original);
    local.opt = circuit.opt;
    const bool bjt = original.kind == Kind::NPN || original.kind == Kind::PNP;
    local.devices.reserve(bjt ? 4 : 1); // one intrinsic device and up to three contacts
    auto& d = local.devices.emplace_back(original);
    auto append = [&](int node) {
        int row = int(v.size());
        local.names.push_back(node < 0 ? "0" : circuit.names.at(node));
        v.push_back(get(x,node));
        if (wide && !wide->v.empty() && node < circuit.nodes)
            precise.v.push_back(node < 0 ? 0.L : wide->v.at(node));
        return row;
    };
    if (d.physics) d.physics = std::make_shared<PhysicsDeviceData>(*d.physics);
#ifdef MIRCH_OSDI
    if (d.osdi_binding) {
        d.osdi_binding = std::make_shared<OsdiBinding>(*d.osdi_binding);
        for (int& p : d.osdi_binding->pins) p = append(p);
        for (size_t j = 0; j < std::min(pins,d.pin.size()); ++j) d.pin[j] = int(j);
    } else
#endif
    for (size_t j=0; j<pins; ++j) {
        if (j >= d.pin.size()) {
            d.physics->extra_pins.at(j-4) = append(original.physics->extra_pins.at(j-4));
            continue;
        }
        int node = original.pin[j];
        auto r = bjt && node>=0 ? contact[node] : nullptr;
        d.pin[j] = append(r ? r->pin[0] : node);
    }
    if (sink >= 0 && original.pin[sink] >= 0) d.pin[sink] = append(original.pin[sink]);
    // Include the elaborated contact network when computing both DC
    // terminal currents and external slopes. Preserve the intrinsic Q.
    if (bjt) for (int j=0; j<3; ++j) {
        int node = original.pin[j];
        if (node<0 || !contact[node]) continue;
        auto& r = local.devices.emplace_back(*contact[node]);
        r.pin[0] = j;
        r.pin[1] = d.pin[j] = append(node);
    }
    // The spreading contact senses intrinsic collector and emitter.
    // Their rows are known only after both fixed contacts are attached.
    if (bjt) for (auto& r : local.devices) if (spreading_contact(r)) {
        r.pin[2] = d.pin[0];
        r.pin[3] = d.pin[2];
        r.physics = std::make_shared<PhysicsDeviceData>(*r.physics);
        resolve_physics_pins(r,r.physics->resolved_pins);
    }
    auto remap = [&](int& start, int count) {
        int old = start;
        if (count) start = int(v.size());
        for (int j=0; j<count; ++j) append(old+j);
    };
#ifdef MIRCH_BSIM4
    remap(d.bsim_start,d.bsim_count);
#endif
#ifdef MIRCH_OSDI
    remap(d.osdi_start,d.osdi_count);
#endif
    remap(d.physics_start,d.physics_count);
    local.nodes = int(v.size());
#ifdef MIRCH_OSDI
    if (d.osdi_binding) for (int& p : d.osdi_binding->flows) p = append(p);
#endif
    if (d.branch>=0) d.branch = append(original.branch);
    if (d.control>=0) d.control = append(original.control);
    if (d.physics)
        for (auto& entry : d.physics->current_inputs) entry.second = append(entry.second);
    if (d.physics) resolve_physics_pins(d,d.physics->resolved_pins);

    if (d.kind == Kind::T) {
        double i = line_current;
        s.f = {i,-i,-i,i};
        s.q.resize(4);
    } else if (!precise.v.empty()) {
        Vec currents;
        stamp_refined(local,v,precise,s,currents);
    } else stamp(local,v,0,s);
}
} // namespace

MosPoint mos_point(const Circuit& c, const Device& d, const Vec& x, const DCNodes* wide) {
    auto local = TerminalRows(c,d,x,wide,4);
    auto column = [&](int k) {
        if (k < 4) return d.pin.at(k);
        k -= 4;
#ifdef MIRCH_BSIM4
        if (k < d.bsim_count) return d.bsim_start+k;
        k -= d.bsim_count;
#endif
#ifdef MIRCH_OSDI
        if (k < d.osdi_count) return d.osdi_start+k;
        k -= d.osdi_count;
#endif
        if (k < d.physics_count) return d.physics_start+k;
        throw Error("E_PROBE", d.name+" has an unsupported MOS current coordinate");
    };
    MosPoint point;
    std::copy_n(local.s.f.begin(),4,point.f.begin());
    std::copy_n(local.s.q.begin(),4,point.q.begin());
    auto project = [&](Entries& rows) {
        std::erase_if(rows,[](const Entry& e) { return e.row >= 4; });
        for (auto& e : rows) e.col = column(e.col);
        return std::move(rows);
    };
    point.df = project(local.s.df);
    point.dq = project(local.s.dq);
    return point;
}

double dc_drain_current(const Circuit& c, const Device& d, const Vec& x, const DCNodes* wide) {
    // Keep the external card orientation even when the model reverses
    // its intrinsic channel. No small-signal elimination is needed.
    return TerminalRows(c,d,x,wide,4).s.f.at(0);
}

double dc_device_power(const Circuit& c, const Device& d, const Vec& x, const DCNodes* wide) {
    const auto pins = layout(d).pins.size();
    vector<const Device*> contact;
    if (d.kind == Kind::NPN || d.kind == Kind::PNP) {
        contact.resize(c.nodes);
        for (const auto& r : c.devices) if (bipolar_contact(r)) contact.at(r.pin[1]) = &r;
    }
    // External rows separate even tied pins. Refer terminal potentials
    // to the source/emitter (or second terminal) so shifting the whole
    // device by a common bias cannot magnify a KCL residual into power.
    TerminalRows rows(c,d,x,wide,pins,contact);
    const size_t ref = pins >= 3 && !(d.physics && d.physics->behavior) ? 2 : 1;
    long double sum = 0;
    for (size_t j=0; j<pins; ++j) {
        if (j == ref) continue;
        const double v = rows.precise.v.empty() ? rows.v[j]-rows.v[ref] : rows.precise.drop(j,ref);
        sum += static_cast<long double>(v)*rows.s.f.at(j);
    }
    return sum;
}

BiasPoint BiasSolution::read(size_t index) const {
    const auto& original = circuit.devices.at(index);
    auto [type,pins] = layout(original);
    BiasPoint result;
    result.type = type;
    int sink = thermal_sink_pin(original);
    if (sink >= 0) {
        double rise = x.at(original.physics_start);
        double parent = get(x,original.pin[sink]);
        const auto& data = *original.physics;
        double rth = data.params.at(data.model->find_param("rth"));
        double delta = wide.v.empty() ? rise-parent : wide.drop(original.physics_start,original.pin[sink]);
        double watts = delta/rth;
        if (!std::isfinite(watts)) throw Error("E_BIAS",original.name+" nonfinite heat flow.");
        result.fields.push_back({"rise",rise,"K"});
        result.fields.push_back({"sink_rise",parent,"K"});
        result.fields.push_back({"heat",watts,"W"});
        if (pins.empty()) return result;
    }
    if (pins.empty()) {
        // Mutual coupling has no electrical terminals of its own.
        result.fields.push_back({"k",original.value,""});
        return result;
    }

    Device resistor;
    if (original.kind == Kind::Switch) {
        resistor = original;
        resistor.kind = Kind::R;
        resistor.value = switch_resistance.at(index);
        result.fields.push_back({"r",resistor.value,"Ohm"});
    }
    auto [local,v,precise,s] = TerminalRows(circuit,original.kind == Kind::Switch ? resistor : original,
        x,&wide,pins.size(),contact,
        original.kind == Kind::T ? line_current.at(index) : 0);
    const auto& d = local.devices.front();
    bool bjt = d.kind == Kind::NPN || d.kind == Kind::PNP;
    for (size_t j=0; j<pins.size(); ++j) {
        if (original.physics && original.physics->behavior &&
            (pins[j].starts_with("sense") || pins[j].starts_with("ref"))) continue;
        result.terminals.push_back({pins[j],local.names[j],v[j],s.f[j],s.q[j]});
    }
    if (original.physics) for (auto [port,branch] : original.physics->current_inputs)
        result.fields.push_back({original.physics->model->ports.at(port).name.c_str(),x.at(branch),"A"});
    if (junction_diode(d)) {
        result.law = d.physics->model->id;
        result.fields.push_back({"vj",v[d.physics_start],"V"});
        // Pull charge on the differential state back to both terminals.
        result.terminals[0].q = s.q[d.physics_start];
        result.terminals[1].q = -s.q[d.physics_start];
    }
    if (!d.physics_count)
        for (int j=int(pins.size()); j<local.nodes; ++j)
            result.internal.push_back({{},local.names[j],v[j],s.f[j],s.q[j]});
#ifdef MIRCH_OSDI
    if (d.osdi) osdi_mos_point(d,v,precise.v.empty() ? nullptr : &precise,result);
    if (d.osdi_binding) {
        for (auto j : osdi_thermal_rows(d)) {
            auto& pin = size_t(j) < pins.size() ? result.terminals.at(j) : result.internal.at(j-pins.size());
            pin.thermal = true;
        }
        result.law = *d.model.osdi_module;
        return result; // A descriptor need not contain even one voltage pair.
    }
#endif
    if (bjt || d.kind == Kind::NMOS || d.kind == Kind::PMOS) {
        try {
            // Report the same source-centered bias used by the BSIM4
            // evaluator. The absolute pin voltages above remain unchanged.
            if (!precise.v.empty())
                for (int j=0; j<local.nodes; ++j) v[j] = precise.drop(j,2);
            transistor(d,v,s,result);
        } catch (const Error& e) {
            throw Error(e.code,d.name + " DC terminal derivatives failed. " + e.what());
        }
    } else if (d.physics && d.physics->model == &jfet_model()) {
        result.fields.push_back({"vgs",v[1]-v[2],"V"});
        result.fields.push_back({"vds",v[0]-v[2],"V"});
        for (auto e : s.df)
            if (e.row == 0 && e.col == 1) result.fields.push_back({"gm",e.value,"S"});
    } else {
        auto drop = [&](int i, int j) { return precise.v.empty() ? v[i]-v[j] : precise.drop(i,j); };
        result.fields.push_back({"v",drop(0,1),"V"});
        if (pins.size()==4 && !(d.physics && d.physics->behavior))
            result.fields.push_back({"v2",drop(2,3),"V"});
        if (original.physics && original.physics->constitutive) {
            bool flux = original.branch >= 0;
            auto [stored, slope] = constitutive_bias(original,flux ? x.at(original.branch) : drop(0,1));
            if (flux) {
                result.fields.push_back({"flux",stored,"Wb"});
                result.fields.push_back({"l",slope,"H"});
            } else {
                result.terminals[0].q = stored;
                result.terminals[1].q = -stored;
                result.fields.push_back({"c",slope,"F"});
            }
        }
        if (d.physics && d.physics->model == &thermal_resistor_model()) {
            // At fixed body temperature this law is ohmic. The diagonal
            // gives G even at zero bias where V/I would be undefined.
            double g = 0;
            for (const auto& e : s.df) if (e.row == 0 && e.col == 0) g += e.value;
            result.fields.push_back({"resistance",1/g,"Ohm"});
        }
    }
    for (auto f : result.fields) if (!std::isfinite(f.value))
        throw Error("E_BIAS",d.name + " nonfinite " + f.name + " at this operating point.");
    return result;
}

} // namespace mirch
