#include "bipolar_base.hpp"

#include <cmath>
#include <numbers>

namespace mirch {
namespace {

// The dimensionless distributed-base law tends to one at zero current.
// Rationalize the square-root difference and use the series in u^2
// where tan(u)-u loses digits. The rounded SPICE constants would put
// the limiting angle slightly beyond pi/2, giving a negative resistance.
Expr spreading(Expr x) {
    constexpr double a = 14.59025, b = 2.4317;
    Expr r = ir_max(x,0.);
    Expr root = ir_sqrt(1.+a*ir_min(r,1.));
    Expr z = (a/b)*(a/b)*ir_min(r,1.)/((1.+root)*(1.+root));
    Expr small = 1.-z*(4./15+z*(4./105+z*(8./1575+z*(4./6237))));
    Expr inv = 1./ir_max(r,1e-5);
    Expr u = ir_min((a/b)/(ir_sqrt(inv+a)+ir_sqrt(inv)),std::numbers::pi/2);
    Expr t = u.graph()->unary(IrOp::Tan,u.id());
    return ir_select(z<.004,small,3.*(t-u)/(u*t*t));
}

// Match the intrinsic Gummel-Poon exponential and reverse cubic. The
// inactive reciprocal must also stay defined at zero bias.
Expr junction(Expr voltage, Expr scale, Expr sat) {
    // IR evaluates both arms. A disabled leakage junction cannot let
    // a tiny emission coefficient inject 0 * infinity into the law.
    Expr x = ir_select(sat>0.,voltage,0.)/ir_select(sat>0.,scale,1.);
    Expr r = -3./ir_min(x,-3.);
    Expr normal = sat*ir_expm1(ir_min(x,700.));
    Expr large = ir_exp(ir_log(ir_select(sat>0.,sat,1.))+ir_select(x<700.,0.,x))-sat;
    return ir_select(x < -3., sat*(std::exp(-3.)*r*r*r-1.),ir_select(x<700.,normal,large));
}

PhysicsModel make_base(bool crowding) {
    PhysicsModel law;
    law.id = crowding ? "bjt_base_current" : "bjt_base_charge";
    law.ports = {{"external"}, {"base"}, {"collector"}, {"emitter"}};
    // These parameters belong to the original card. They are not
    // independent knobs on a synthetic device in sensitivity output.
    auto add = [&](const char* name) {
        law.params.push_back({name,Stage::Instance,0,false,false,false});
    };
    for (auto s : {"area","sign","rb","rbm","vt","is","nf","nr"}) add(s);
    if (crowding) {
        for (auto s : {"irb","bf","br","ise","isc","ne","nc"}) add(s);
    } else {
        for (auto s : {"vaf","var","ikf","ikr","nkf"}) add(s);
    }
    law.finalize();
    law.build = [crowding](PhysicsBuilder& b) {
        auto p = [&](const char* name) { return b.param(name); };
        Expr be = p("sign")*(b.var(1)-b.var(3)), bc = p("sign")*(b.var(1)-b.var(2));
        Expr f = junction(be,p("nf")*p("vt"),p("is"));
        Expr r = junction(bc,p("nr")*p("vt"),p("is"));
        Expr factor;
        if (crowding) {
            Expr ib = f/p("bf")+junction(be,p("ne")*p("vt"),p("ise"))
                    + r/p("br")+junction(bc,p("nc")*p("vt"),p("isc"));
            factor = spreading(ib/p("irb"));
        } else {
            auto ratio = [](Expr x, Expr y) {
                return ir_select(y>0.,x/ir_select(y>0.,y,1.),0.);
            };
            Expr early = 1.-ratio(bc,p("vaf"))-ratio(be,p("var"));
            Expr high = 1.+4.*(ratio(f,p("ikf"))+ratio(r,p("ikr")));
            factor = 2.*early/(1.+ir_pow(high,p("nkf")));
        }
        Expr resistance = p("rbm")+(p("rb")-p("rbm"))*factor;
        b.add_branch_F(0,1,(b.var(0)-b.var(1))*(p("area")/resistance));
    };
    return law;
}
} // namespace

const PhysicsModel& base_model(bool crowding) {
    static const auto current = make_base(true);
    static const auto charge = make_base(false);
    return crowding ? current : charge;
}

void bind_base_contact(Device& contact, const Device& transistor, const Bipolar& m) {
    contact.kind = Kind::Physics;
    contact.pin[2] = transistor.pin[0];
    contact.pin[3] = transistor.pin[2];
    auto data = std::make_shared<PhysicsDeviceData>();
    data->model = &base_model(m.irb != 0);
    data->params = {transistor.value,transistor.kind == Kind::NPN ? 1. : -1.,
                    m.rb,m.rbm,m.vt,m.is,m.nf,m.nr};
    if (m.irb)
        data->params.insert(data->params.end(),{m.irb,m.bf,m.br,m.ise,m.isc,m.ne,m.nc});
    else
        data->params.insert(data->params.end(),{m.vaf,m.var,m.ikf,m.ikr,m.nkf});
    data->params.push_back(0); // reserved temperature slot
    data->resolved_pins.assign(contact.pin.begin(),contact.pin.end());
    contact.physics = std::move(data);
}
} // namespace mirch
