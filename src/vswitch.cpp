#include "vswitch.hpp"
#include <cmath>

namespace mirch {
namespace {

// Interpolate log resistance with zero derivative on both plateaus.
template<class T>
T blend(T t) { return t*t*(3.-2.*t); }

PhysicsModel make_vswitch() {
    PhysicsModel m;
    m.id = "vswitch";
    m.ports = {{"p"}, {"n"}, {"cp"}, {"cn"}};
    m.params = {
        {"ron",  Stage::Model, 1, true},
        {"roff", Stage::Model, 1e6, true},
        {"von",  Stage::Model, 1},
        {"voff", Stage::Model, 0}
    };
    m.finalize();
    m.build = [](PhysicsBuilder& b) {
        Expr control = b.var(2)-b.var(3);
        Expr ron = b.param("ron"), roff = b.param("roff");
        Expr von = b.param("von"), voff = b.param("voff");
        Expr t = (control-voff)/(von-voff);
        Expr h = blend(ir_clamp(t,0.,1.));
        Expr interpolated = ir_exp(-(1.-h)*ir_log(roff)-h*ir_log(ron));
        Expr g = ir_select(t <= 0.,1./roff,ir_select(t >= 1.,1./ron,interpolated));
        b.add_branch_F(0,1,g*(b.var(0)-b.var(1)));
    };
    return m;
}
} // namespace

const PhysicsModel& vswitch_model() {
    static const auto m = make_vswitch();
    return m;
}

double vswitch_conductance(const Device& d, double control) {
    const auto& p = d.physics->params;
    const double t = (control-p[3])/(p[2]-p[3]);
    if (t <= 0) return 1/p[1];
    if (t >= 1) return 1/p[0];
    const double h = blend(t);
    return std::exp(-(1-h)*std::log(p[1])-h*std::log(p[0]));
}

double vswitch_control_slope(const Device& d, double control, double current) {
    const auto& p = d.physics->params;
    const double span = p[2]-p[3];
    const double t = (control-p[3])/span;
    if (t <= 0 || t >= 1) return 0;
    return current * (std::log(p[1])-std::log(p[0])) * 6*t*(1-t)/span;
}
} // namespace mirch
