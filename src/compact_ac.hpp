#pragma once

#include "dc.hpp"
#include "geometry_partials.hpp"
#include <array>

namespace mirch::detail {

// A local partial of the compact model stamp, in volts for a bias or
// threshold shift, fractional dimensions for geometry. Carry the two
// discrepancy tests separately through the DC transpose solve.
struct AcSlope {
    long double fine, correction, split;

    void add(long double k, AcSlope s) {
        fine += k*s.fine;
        correction += k*s.correction;
        split += k*s.split;
    }
    long double error() const { return std::max(std::abs(correction),std::abs(split)); }
};

class CompactAc {
    struct Partial {
        int row, col;
        bool storage;
        AcSlope slope;
    };
    struct Changes {
        vector<Partial> jac;
        vector<AcSlope> current;
    };
    struct Pin {
        int node, reference; // explicit CMG 107 contact drops have no common mode
        bool operator==(const Pin&) const = default;
    };
    struct Bias { Pin pin; Changes changes; };
    struct Param {
        Geometry::Field field;
        size_t col;
        Changes changes;
        size_t descriptor_index = 0;
    };
    const Device* device;
    vector<Pin> pins;
    vector<Bias> bias;
    vector<Param> params;

    // Subtract stamp entries before projecting. A large constant contact
    // conductance must not set a resolution floor for a channel derivative.
    void differences(Changes& out, const std::array<System,5>& s, double step,
                     bool include_current) const {
        auto slope = [&](auto value) {
            long double lo = value(0), left = value(1), zero = value(2),
                        right = value(3), hi = value(4);
            long double fine = (right-left)/step;
            long double correction = (hi-lo)/(2*step) - fine;
            long double split = (4*((right-zero)+(left-zero))-((hi-zero)+(lo-zero)))/(2*step);
            return AcSlope{fine,correction,split};
        };
        if (include_current)
            for (size_t i=0; i<pins.size(); ++i)
                out.current.push_back(slope([&](int k) { return s[k].f[i]; }));
        auto compare = [&](Entries System::*entries, bool storage) {
            const auto& nominal = s[2].*entries;
            auto mismatch = [&] {
                throw Error("E_SENSITIVITY",device->name+" changed compact Jacobian structure.");
            };
            for (const auto& p : s) if ((p.*entries).size() != nominal.size()) mismatch();
            for (size_t i=0; i<nominal.size(); ++i) {
                auto [r,c,v] = nominal[i];
                AcSlope partial = slope([&](int k) {
                    const auto& e = (s[k].*entries)[i];
                    if (e.row != r || e.col != c) mismatch();
                    return e.value;
                });
                if (partial.fine || partial.correction || partial.split)
                    out.jac.push_back({r,c,storage,partial});
            }
        };
        compare(&System::df,false);
        compare(&System::dq,true);
    }

public:
    explicit CompactAc(const Device& d) : device(&d) {}
    void add(Geometry::Field field, size_t col) { params.push_back({field,col,{}}); }

    void add_descriptor(size_t index, size_t col) { params.push_back({{},col,{},index}); }

    // Work once per operating point, using only this device at the converged
    // voltages. No circuit solve for a perturbed voltage or device parameter.
    void bind(const Circuit& c, const Vec& dc, const DCNodes* wide, Geometry::Cache& cache, auto refuse) {
        const auto& d = *device;
        Circuit cell;
        int drain = 0, source = 2;
#ifdef MIRCH_OSDI
        if (d.osdi_binding) {
            // The generic evaluator reads absolute binary64 biases. Flow
            // unknowns do not belong to the refined voltage vector.
            wide = nullptr;
            for (int node : Geometry::descriptor_cell(cell,c,d)) pins.push_back({node,-1});
        } else
#endif
        {
            cell.opt = c.opt;
            auto& m = cell.devices.emplace_back(d);
            m.pin = {0,1,2,3};
            int start = -1, count = 0;
#ifdef MIRCH_BSIM4
            if (d.model.level == 54 && d.bsim) {
                start = d.bsim_start;
                count = d.bsim_count;
                m.bsim_start = 4;
            } else
#endif
#ifdef MIRCH_OSDI
            if (d.model.uses_osdi() && d.osdi) {
                start = d.osdi_start;
                count = d.osdi_count;
                m.osdi_start = 4;
            } else
#endif
            throw Error("E_SENSITIVITY",d.name+" requires a prepared compact model.");
            cell.nodes = 4+count;
            cell.names.resize(cell.nodes);
            for (int node : d.pin) pins.push_back({node,d.pin[2]});
            for (int j=0; j<count; ++j) {
                const auto& name = c.names.at(start+j);
                if (name.ends_with("[drain]")) drain = 4+j;
                if (name.ends_with("[source]")) source = 4+j;
                bool drop = d.model.level == 107 && (name.ends_with("[ddrop]") || name.ends_with("[sdrop]"));
                pins.push_back({start+j,drop ? -1 : d.pin[2]});
            }
        }
        Vec local;
        DCNodes exact;
        for (auto p : pins) {
            local.push_back(get(dc,p.node));
            if (wide) exact.v.push_back(wide->wide_drop(p.node,-1));
        }
        // Perturb tied terminals together. One source-referenced coordinate
        // per independent terminal drop keeps dJ invariant to common shifts.
        // BSIM4 swaps intrinsic terminals at Vds=0. Use the same rounded
        // voltages as stamp_bsim, including hidden source/drain contacts.
        // A wide centered stencil can reverse even the sign of dC/dV.
        auto terminal = [&](int i) {
            return wide ? wide->drop(pins[i].node,d.pin[2]) : local[i];
        };
        const double vds = d.model.level == 54 ? std::abs(terminal(drain) - terminal(source)) : 0;
        std::array<System,5> samples;
        Vec currents;
        auto stamp_at = [&](int k) {
            if (wide) stamp_refined(cell,local,exact,samples[k],currents);
            else stamp(cell,local,0,samples[k]);
        };
        stamp_at(2);
        for (size_t i=0; i<pins.size(); ++i) {
            Pin p = pins[i];
            if (p.node == p.reference ||
                std::find(pins.begin(),pins.begin()+i,p) != pins.begin()+i) continue;
            double step = 1./32768;
            if (d.model.level == 54 && (p == pins[drain] || p == pins[source]) &&
                vds > 0 && vds <= step) {
                // A binary fraction below Vds leaves both sides on the
                // same branch. Below 1 nV prefer the original jump test
                // to a stencil that could lose all differences to rounding.
                if (vds >= 1e-9) step = std::ldexp(.5,std::ilogb(vds));
            }
            auto shift = [&](double delta) {
                for (size_t j=i; j<pins.size(); ++j) if (pins[j] == p) {
                    local[j] = get(dc,p.node)+delta;
                    if (wide) exact.v[j] = wide->wide_drop(p.node,-1)+delta;
                }
            };
            for (int k : {0,1,3,4}) {
                double delta = (k-2)*(step/2);
                shift(delta);
                double actual = wide ? double(exact.v[i]-wide->wide_drop(p.node,-1))
                                     : local[i]-get(dc,p.node);
                if (std::abs(actual-delta) > 1e-7*step)
                    throw Error("E_SENSITIVITY",d.name+" has no resolved AC bias stencil.");
                stamp_at(k);
            }
            shift(0);
            auto& b = bias.emplace_back(p,Changes{});
            differences(b.changes,samples,step,false);
        }
        std::erase_if(params,[&](Param& p) {
            try {
#ifdef MIRCH_OSDI
                Geometry g = d.osdi_binding ? Geometry(c,d,p.descriptor_index) : Geometry(c,d,p.field,cache);
#else
                Geometry g(c,d,p.field,cache);
#endif
                const auto& trial = g.ac_samples(local,wide ? &exact : nullptr);
                differences(p.changes,trial,g.ac_step(),true);
                return false;
            } catch (const Error& e) {
                if (p.field == Geometry::Field::Delvto) throw;
                refuse(p.col,e);
                return true;
            }
        });
    }

    void project_ac(const Vec& lam, const Vec& ltail, const Vec& x, const Vec& xtail, double omega,
                    Vec& rhs, Vec& correction, Vec& split, vector<long double>& grad,
                    vector<long double>& error) const {
        auto drop = [&](const Vec& v, const Vec& tail, int loc, int part) {
            auto [p,n] = pins[loc];
            auto diff = [&](const Vec& a) {
                return (p<0 ? 0.L : a[2*p+part]) - (n<0 ? 0.L : a[2*n+part]);
            };
            return diff(v) + (tail.empty() ? 0.L : diff(tail));
        };
        auto contract = [&](const Changes& changes) {
            AcSlope slope{};
            for (auto [r,c,storage,s] : changes.jac) {
                auto lr = drop(lam,ltail,r,0), li = drop(lam,ltail,r,1);
                auto xr = drop(x,xtail,c,0), xi = drop(x,xtail,c,1);
                slope.add(storage ? omega*(lr*xi-li*xr) : -(lr*xr+li*xi),s);
            }
            return slope;
        };
        for (const auto& b : bias) {
            auto s = contract(b.changes);
            auto apply = [&](Vec& target, long double value) {
                if (b.pin.node >= 0) target[b.pin.node] += value;
                if (b.pin.reference >= 0) target[b.pin.reference] -= value;
            };
            apply(rhs,s.fine);
            apply(correction,s.correction);
            apply(split,s.split);
        }
        for (const auto& p : params) {
            auto s = contract(p.changes);
            grad[p.col] += s.fine;
            error[p.col] += s.error();
        }
    }

    void project_dc(const Vec& lam, const Vec& tail, vector<long double>& grad,
                    vector<long double>* error) const {
        for (const auto& p : params) {
            AcSlope slope{};
            for (size_t i=0; i<pins.size(); ++i) {
                auto [node,ref] = pins[i];
                auto diff = [&](const Vec& v) { return (long double)get(v,ref) - get(v,node); };
                slope.add(diff(lam)+(tail.empty() ? 0.L : diff(tail)),p.changes.current[i]);
            }
            grad[p.col] += slope.fine;
            if (error) (*error)[p.col] += slope.error();
        }
    }
};

} // namespace mirch::detail
