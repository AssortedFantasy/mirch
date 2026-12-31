#include "analysis.hpp"
#include "stamp.hpp"
#include "magnetics.hpp"
#include "storage.hpp"
#include "ac_ports.hpp"
#include "rf/ports.hpp"
#include <algorithm>
#include <complex>
#include <cmath>
#include <sstream>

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

Spectrum phasors(const Circuit& c, const Basis& b, const Vec& x, const Vec& tail) {
    Spectrum out;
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
        out.push_back(h ? 2.*value : value);
    }
    return out;
}

Vec coupled(const Circuit& c, const Circuit& nonlinear, const Basis& basis, const System& s,
            const Vec& rhs, Vec& tail, Stats& stats, Vec* seed = nullptr) {
    constexpr int probe_limit = 1024;
    // Even a modest reduction can bring all retained modes under the
    // coupled solve limit. Otherwise reduce only a large linear interior.
    const bool prefer_ports = basis.size() > (seed ? probe_limit : Balance::reduce_above);
    if (basis.n > 16 || prefer_ports) {
        Ports ports(c,nonlinear);
        if (!ports.kept.empty() && (prefer_ports || ports.interior.size() > ports.kept.size())) {
            try {
                if (seed && ports.kept.size()*(2*basis.count()-1) > probe_limit)
                    throw Error("E_HB_SIZE","Order probe exceeds coupled solve budget.");
                return ports.solve(c,basis,s,rhs,tail,stats,seed);
            } catch (const Error& e) {
                // The passive interior can be singular even when nonlinear
                // terminals anchor the full system. Retry it without reduction.
                if (basis.size() > (seed ? probe_limit : Balance::max_coefficients) ||
                    (e.code != "E_SINGULAR" && e.code != "E_HB_PORT" && e.code != "E_HB_SIZE"))
                    throw;
                ++stats.rejected;
            }
        }
    }
    if (seed && basis.size() > probe_limit)
        throw Error("E_HB_SIZE","Order probe exceeds coupled solve budget.");
    Balance equations(nonlinear,basis,rhs,stats,c);
    if ((s.df.size()+s.dq.size()+16*basis.lines.size())*basis.count() > 1000000)
        throw Error("E_HB_SIZE", "Reduce the number of harmonics or linear elements.");
    for (int h = 0; h < basis.count(); ++h)
        linear_matrix(s,basis,h,basis.start(h),equations.admittance,&equations.pole);
    if (seed) return steady(equations,std::move(*seed),tail);
    return gate_start(c,equations,bias(c,stats),tail);
}

// Increasing the phase grid only checks quadrature within a fixed basis.
// Lift the orbit into a larger basis, including two additional harmonics
// per driven axis so that a vanishing even harmonic cannot hide the next
// odd one. Re-solve with F + jωQ and compare the actual requested phasors,
// including differences and branch currents recovered from passive ports.
void check_order(const Circuit& c, Circuit& nonlinear, const Basis& b, const System& s,
                 const Vec& x, const Spectrum& coarse, Stats& stats) {
    Circuit fine = c;
    auto& opt = fine.opt;
    opt.harmonics += 2;
    if (opt.harmonics2) opt.harmonics2 += 2;
    if (opt.samples) opt.samples = std::max(opt.samples,2*std::max(opt.harmonics,opt.harmonics2)+1);
    nonlinear.opt = opt;
    Spectrum check;
    string method = stats.method;
    try {
        Basis expanded(fine);
        Vec seed(expanded.size()), tail;
        for (int h = 0; h < b.count(); ++h) {
            auto m = b.modes[h];
            int j = m.k*(2*opt.harmonics2+1)+m.l;
            std::copy(x.begin()+b.start(h),x.begin()+b.start(h+1),seed.begin()+expanded.start(j));
        }
        auto rhs = drive(fine,expanded);
        auto y = coupled(fine,nonlinear,expanded,s,rhs,tail,stats,&seed);
        check = phasors(fine,expanded,y,tail);
    } catch (const Error& e) {
        // The comparison can exceed the coupled budget, hit a frequency
        // collision, or fail to converge independently. Preserve the
        // requested projection and identify the missing evidence.
        stats.method = method;
        if (e.code == "E_HB_ORDER")
            throw Error(e.code,string("Increasing each harmonic order by two still leaves omitted current. ") + e.what());
        stats.hb_order_probe = e.code;
        return;
    }
    stats.method = method;
    stats.hb_order_probe = "compared";
    double worst = 0;
    size_t index = 0;
    for (size_t i = 0; i < coarse.size(); ++i) {
        const auto& q = c.queries[i];
        double floor = std::max(1e-9,8e-4*opt.rtol)*(q.current ? .001 : 1.);
        double scale = std::max(std::abs(coarse[i]),std::abs(check[i]));
        double ratio = std::abs(coarse[i]-check[i])/(floor+.02*scale);
        if (ratio > worst) { worst = ratio; index = i; }
    }
    if (worst > 1) {
        const auto& q = c.queries[index];
        std::ostringstream out;
        out << q.name << " (k=" << q.k << ", l=" << q.l << ") changes from "
            << coarse[index] << " to " << check[index] << " " << q.signal_unit()
            << " (real,imag) at harmonics=" << opt.harmonics;
        if (opt.harmonics2) out << " harmonics2=" << opt.harmonics2;
        out << ". Increase harmonic orders or check a settled .tran with .four.";
        throw Error("E_HB_ORDER",out.str());
    }
}
} // namespace
} // namespace rf

// Harmonic balance solves each frequency independently for linear circuits.
// Nonlinear devices couple the harmonics and require an order check.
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
    Vec tail;
    bool active = !nonlinear.devices.empty();
    auto state = active ? rf::coupled(c,nonlinear,basis,s,rhs,tail,stats)
                        : rf::direct(c,basis,s,rhs,tail,stats);
    auto values = rf::phasors(c,basis,state,tail);
    if (active && !values.empty()) rf::check_order(c,nonlinear,basis,s,state,values,stats);
    Results out;
    for (size_t i = 0; i < values.size(); ++i)
        out.push_back(measure_phasor(values[i],c.queries[i]));
    return out;
}
} // namespace mirch
