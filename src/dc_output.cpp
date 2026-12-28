#include "dc_output.hpp"
#include "diode.hpp"
#include "mos_probe.hpp"
#include "probe.hpp"

namespace mirch::detail {

DcOutput dc_output(const Circuit& c, const Query& q, const Vec& x, double gain, Vec& rhs) {
    const auto& d = c.devices.at(q.device_current);
    gain /= q.current_copies;
    auto seed = [&](int pin, double slope) { if (pin >= 0) rhs.at(pin) += slope; };
    auto pair = [&](int p, int n, double slope) {
        if (p == n) return;
        seed(p,slope);
        seed(n,-slope);
    };
    auto drop = [&](int p, int n) { return get(x,p)-get(x,n); };
    DcOutput out{&d};
    if (mos_drain(d)) {
        auto point = mos_point(c,d,x);
        if (q.power) {
            // Source-referenced power uses the external gate and body
            // currents as well as the drain, including private contacts.
            for (int j : {0,1,3}) {
                out.terminal[j] = gain*drop(d.pin[j],d.pin[2]);
                pair(d.pin[j],d.pin[2],gain*point.f[j]);
            }
        } else out.terminal[0] = gain;
        for (auto e : point.df) seed(e.col,out.terminal[e.row]*e.value);
        return out;
    }
    if (d.kind == Kind::C || voltage_cap(d)) return {};
    const auto [p,n,cp,cn] = d.pin;
    const bool branch = d.branch >= 0;
    if (!branch && !continuous_switch(d) && d.kind != Kind::R && d.kind != Kind::I &&
        d.kind != Kind::G && d.kind != Kind::F && d.kind != Kind::D)
        throw Error("E_SENSITIVITY",q.name+" needs terminal derivatives unavailable for "+d.name+".");
    auto current = [&] {
        if (branch) return x.at(d.branch);
        Query i = q;
        i.power = false;
        i.current_copies = 1;
        return read_probe(c,i,x,0);
    };
    if (q.power) {
        pair(p,n,gain*current());
        gain *= drop(p,n);
    }
    if (branch) {
        seed(d.branch,gain);
        return {};
    }
    out.terminal[0] = gain;
    if (d.kind == Kind::R) pair(p,n,gain/d.value);
    if (d.kind == Kind::G) pair(cp,cn,gain*d.value);
    if (d.kind == Kind::F) seed(d.control,gain*d.value);
    if (d.kind == Kind::D) {
        const auto [is,scale] = diode_data(d.model,c.opt.temp_c);
        const double z = drop(p,n)/scale;
        const double slope = (z < 700 ? is*std::exp(z) : std::exp(std::log(is)+z))/scale;
        pair(p,n,gain*slope);
    }
    if (continuous_switch(d)) {
        double control = drop(cp,cn);
        pair(p,n,gain*vswitch_conductance(d,control));
        pair(cp,cn,gain*vswitch_control_slope(d,control,current()));
    }
    return out;
}

} // namespace mirch::detail
