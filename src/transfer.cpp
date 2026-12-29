#include "ac_ports.hpp"
#include "stamp.hpp"
#include "switches.hpp"

#include <cmath>

namespace mirch {
namespace {

Result quantity(const string& unit, double value) {
    if (!std::isfinite(value)) return {unit,0,"out_of_range"};
    return {unit,value};
}

Result resistance(double slope, bool conductance) {
    // Source current points *out* of the network and into the source.
    if (conductance && slope == 0) return {"Ohm",0,"zero_conductance"};
    return quantity("Ohm",conductance ? -1/slope : -slope);
}

Results at_bias(const Circuit& c, const Vec& x, const DCNodes& wide, Stats& stats) {
    const auto& source = c.devices.at(c.opt.tf_source);
    const auto& output = c.queries.at(0);
    System jac;
    if (wide.v.empty()) stamp(c,x,0,jac);
    else {
        Vec currents;
        stamp_refined(c,x,wide,jac,currents);
    }

    // Differentiate the drive at the DC bias. All other independent
    // sources have zero increment regardless of any AC fields.
    const bool voltage = source.kind == Kind::V;
    int p = source.pin[0], n = source.pin[1];
    Vec rhs(c.size());
    if (voltage) rhs[source.branch] = 1;
    else {
        if (p >= 0) rhs[p] -= 1;
        if (n >= 0) rhs[n] += 1;
    }
    // Check both drives against the individual device stamps. Preserve
    // the low parts for drops that vanish if both ends round to one rail.
    retain_ac_reciprocals(c,jac);
    Linear factor;
    AcDrives drives(c,jac.df,factor,true);
    auto tail = drives.solve(rhs,stats);
    auto drop = [&](int a, int b = -1) {
        return (get(rhs,a)-get(rhs,b)) + (tail.empty() ? 0 : get(tail,a)-get(tail,b));
    };
    Result gain = quantity(unit(output),drop(output.index,output.negative));
    Result rin = resistance(voltage ? drop(source.branch) : drop(p,n),voltage);

    // For a voltage output inject a test ampere from negative to
    // positive. A current output already has a sensing voltage source.
    // Drive it by a test volt and measure the current it supplies.
    rhs.assign(c.size(),0);
    if (output.index >= 0) rhs[output.index] += 1;
    if (output.negative >= 0) rhs[output.negative] -= 1;
    tail = drives.solve(rhs,stats);
    double response = drop(output.index,output.negative);
    Result rout = output.current ? resistance(response,true) : quantity("Ohm",response);
    stats.method = "tf";
    return {gain,rin,rout};
}
} // namespace

Results transfer(const Circuit& c, Stats& stats) {
    DCNodes wide;
    if (has_switches(c)) {
        Switches switches(c);
        Vec x = switches.start(stats,&wide);
        return at_bias(switches.network,x,wide,stats);
    }
    Vec x = op_refined(c,stats,wide);
    return at_bias(c,x,wide,stats);
}

} // namespace mirch
