#include "analysis.hpp"
#include "stamp.hpp"
#include "magnetics.hpp"
#include "storage.hpp"
#include "ac_ports.hpp"
#include "rf/ports.hpp"
#include <algorithm>
#include <complex>
#include <cmath>

namespace mirch {

namespace rf {
namespace {
// A passive or controlled linear network has block diagonal Fourier
// equations. A high-Q pole changes conditioning, never the number of cycles.
Vec direct(const Circuit& c, const Basis& b, const System& s, const Vec& rhs,
           Vec& tail, Stats& stats) {
    Linear solver;
    Entries matrix;
    Vec x(rhs);
    for (int h = 0; h < b.count(); ++h) {
        int lo = b.start(h), hi = b.start(h+1);
        Vec v(rhs.begin()+lo, rhs.begin()+hi);
        matrix.clear();
        PoleCheck pole;
        linear_matrix(s,b,h,0,matrix,&pole);
        pole.verify(matrix,int(v.size()),stats);
        auto low = solve_ac_linear(c,matrix,solver,v,stats,h == 0);
        if (!low.empty()) {
            if (tail.empty()) tail.resize(x.size());
            std::copy(low.begin(),low.end(),tail.begin()+lo);
        }
        std::copy(v.begin(),v.end(),x.begin()+lo);
    }
    stats.method = "hb-linear";
    return x;
}

Results measure(const Circuit& c, const Basis& b, const Vec& x, const Vec& tail = {}) {
    Results out;
    for (auto& q : c.queries) {
        if (std::abs(q.k) > c.opt.harmonics || std::abs(q.l) > c.opt.harmonics2)
            throw Error("E_HB_MODE", q.name + " lies outside the retained harmonic rectangle.");
        bool conjugate = q.k < 0 || (q.k == 0 && q.l < 0);
        int k = conjugate ? -q.k : q.k, l = conjugate ? -q.l : q.l;
        int h = k*(2*c.opt.harmonics2+1)+l;
        auto difference = [&](const Vec& values) {
            auto get = [&](int i) { return i < 0 ? Complex{} : b.get(values,h,i); };
            return get(q.index) - get(q.negative);
        };
        Complex value = difference(x);
        if (!tail.empty()) value += difference(tail);
        if (conjugate) value = std::conj(value);
        // Convert two-sided Fourier coefficients to peak phasors.
        out.push_back(measure_phasor(h ? 2.*value : value,q));
    }
    return out;
}
} // namespace
} // namespace rf

Results periodic(const Circuit& c, Stats& stats) {
    for (const auto& d : c.devices)
        if (moving_storage(d))
            throw Error("E_ANALYSIS", d.name + " has time-varying storage. HB requires a time-invariant law.");
    for (const auto& d : c.devices)
        if (d.physics && (d.physics->reads_time || !d.physics->current_inputs.empty()))
            throw Error("E_HB_DEVICE", d.name + " uses a clock or senses a branch. Use .tran.");
    if (!c.cascades.empty())
        throw Error("E_HB_DEVICE", "HB needs explicit elements for a cascade.");
    rf::Basis basis(c);
    auto rhs = rf::drive(c,basis);
    Circuit linear = c, nonlinear;
    nonlinear.opt = c.opt;
    nonlinear.nodes = c.nodes;
    nonlinear.names = c.names;
    filter_devices(linear, [&](const Device& d) {
        switch (d.kind) {
        case Kind::R: case Kind::C: case Kind::L: case Kind::K: case Kind::V:
        case Kind::I: case Kind::G: case Kind::E: case Kind::F: case Kind::H:
            return false;
        case Kind::T:
            nonlinear.names.push_back(d.name+" near current");
            nonlinear.names.push_back(d.name+" far current");
            return true;
        default:
            // New device models use the full F, Q and derivative path.
            nonlinear.devices.push_back(d);
            return true;
        }
    });
    for (auto& d : linear.devices) {
        if (d.kind == Kind::V || d.kind == Kind::I) {
            d.source = {};
            d.value = 0;
        }
    }
    System s;
    stamp(linear, Vec(c.size()), 0, s);
    if (nonlinear.devices.empty()) {
        Vec tail;
        auto state = rf::direct(c,basis,s,rhs,tail,stats);
        return rf::measure(c,basis,state,tail);
    }
    // Even a modest reduction can bring all retained modes under the
    // coupled solve limit. Otherwise reduce only a large linear interior.
    const bool prefer_ports = basis.size() > rf::Balance::reduce_above;
    if (basis.n > 16 || prefer_ports) {
        rf::Ports ports(c,nonlinear);
        if (!ports.kept.empty() && (prefer_ports || ports.interior.size() > ports.kept.size())) {
            try {
                Vec tail;
                auto x = ports.solve(c,basis,s,rhs,tail,stats);
                return rf::measure(c,basis,x,tail);
            } catch (const Error& e) {
                // The passive interior can be singular even when nonlinear
                // terminals anchor the full system. Retry it without reduction.
                if (basis.size() > rf::Balance::max_coefficients ||
                    (e.code != "E_SINGULAR" && e.code != "E_HB_PORT" && e.code != "E_HB_SIZE"))
                    throw;
                ++stats.rejected;
            }
        }
    }
    rf::Balance equations(nonlinear,basis,rhs,stats,c);
    if ((s.df.size()+s.dq.size()+16*basis.lines.size())*basis.count() > 1000000)
        throw Error("E_HB_SIZE", "Reduce the number of harmonics or linear elements.");
    for (int h = 0; h < basis.count(); ++h)
        rf::linear_matrix(s,basis,h,basis.start(h),equations.admittance,&equations.pole);
    Vec tail;
    auto x = rf::gate_start(c,equations,rf::bias(c,stats),tail);
    return rf::measure(c,basis,x,tail);
}
} // namespace mirch
