#pragma once

#include "circuit.hpp"
#include "dc.hpp"
#include "dc_output.hpp"
#include "error.hpp"
#include "stamp.hpp"
#include "system.hpp"
#include "geometry_domain.hpp"
#include <algorithm>
#include <cmath>
#include <map>

namespace mirch::detail {

// Derivatives per fractional geometry change or per volt of signed threshold shift.
// The two centered steps and the difference between opposing second-order
// one-sided derivatives diagnose unresolved and nonsmooth parameter edits.
struct Estimate {
    long double fine = 0, disagreement = 0;
    void add(long double factor, const Estimate& x) {
        fine += factor*x.fine;
        // A conserved terminal can lose most digits in a small residual.
        // Weight discrepancies by their impact on this observation and
        // never let opposing errors cancel across terminals or time.
        disagreement += std::abs(factor)*x.disagreement;
    }
};

// Bind the *device*, never a neighboring complete trajectory. The models
// keep private mutable scratch, so evaluations are serial. External pins
// stay distinct even when tied. Projection back to KCL sums them later.
class Geometry {
    double step = compact_step;
    const Device* owner;
    string name;
    bool descriptor = false;
    vector<int> index;
    struct Stencil {
        std::array<Circuit,5> trial;
    };
    std::shared_ptr<Stencil> stencil;
    std::array<System,5> samples;
    Vec local;
    vector<Estimate> current, charge;

    [[noreturn]] void reject(const string& reason) const {
        throw Error("E_SENSITIVITY", name + " " + reason +
                    (descriptor ? ". Check finite edits and model bounds." :
                     name.ends_with(".delvto") ? "." : ". Retry with --no-compact-geometry."));
    }

    Estimate slope(size_t row, Vec System::*field) const {
        auto at = [&](int i) -> long double { return (samples[i].*field)[row]; };
        long double lo = at(0), left = at(1), zero = at(2), right = at(3), hi = at(4);
        long double coarse = (hi-lo)/(2*step);
        long double fine = (right-left)/step;
        long double split = (4*((right-zero)+(left-zero))-((hi-zero)+(lo-zero)))/(2*step);
        return {fine,std::max(std::abs(coarse-fine),std::abs(split))};
    }

public:
    enum class Field { Length, Width, Delvto, Fins, Ad, As, Pd, Ps, Sa, Sb, Sd, Sc, Nrd, Nrs, M };
    static constexpr std::array keys = {"l","w","delvto","nfin","ad","as","pd","ps",
                                        "sa","sb","sd","sc","nrd","nrs","m"};

    // Explicit instance fields only. A missing field can select a model
    // default. NF changes discrete geometry and has no centered derivative.
    static void diffusion_fields([[maybe_unused]] const Device& d, [[maybe_unused]] auto append) {
#ifdef MIRCH_BSIM4
        for (const auto& [key, x] : d.bsim_params)
            for (size_t i = static_cast<size_t>(Field::Ad); i < keys.size(); ++i)
                if (key == keys[i]) append(static_cast<Field>(i), key, x);
#endif
    }

    // Compact model setup shares a handle only for identical physical
    // inputs. Its identity is valid while this frozen circuit is alive.
    // Keep device bindings per handle, but terminal mappings, evaluated
    // samples and partial derivatives per instance.
    using Cache = std::map<const void*, std::array<std::shared_ptr<Stencil>,keys.size()>>;

    Geometry(const Circuit& c, const Device& d, bool width, Cache& cache)
        : Geometry(c, d, width ? Field::Width : Field::Length, cache) {}

    Geometry(const Circuit& c, const Device& d, Field field, Cache& cache)
        : owner(&d), name(d.name + "." + keys[static_cast<size_t>(field)]),
          index(d.pin.begin(),d.pin.end()) {
        const bool width = field == Field::Width;
        const bool shift = field == Field::Delvto;
        int start = -1, count = 0;
        const void* handle = nullptr;
        [[maybe_unused]] const auto& m = d.model;
#ifdef MIRCH_BSIM4
        if (m.level == 54) {
            // The exact and automatic references can share a setup.
            // Check every binding, even on a stencil cache hit.
            if (width || field == Field::Length) check_bin(d, width, !width);
            // Gate tunneling can vary sharply with geometry, especially
            // during source/drain reversal. Keep the full bin check and
            // both consistency tests, sampling closer to the bias point.
            if (d.bsim_gate_current && (width || field == Field::Length) &&
                c.opt.analysis == Analysis::Tran)
                step /= 64;
            handle = d.bsim.get();
            start = d.bsim_start;
            count = d.bsim_count;
        }
#endif
#ifdef MIRCH_OSDI
        if (m.uses_osdi()) {
            if (!shift && m.psp()) reject("uses a fixed-geometry PSP card. Regenerate the card for each geometry");
            if (width) reject("cannot vary fin count as a continuous width");
            if (field == Field::Length && m.osdi_params) for (const auto& [key,x] : *m.osdi_params)
                if (key == "lmin" || key == "lmax") reject("uses a length-bounded card");
            handle = d.osdi.get();
            start = d.osdi_start;
            count = d.osdi_count;
        }
#endif
        for (int k=0; k<count; ++k) index.push_back(start+k);
        local.resize(index.size());
        current.resize(index.size());
        charge.resize(index.size());
        if (!handle) reject("requires a prepared compact model");
        auto& saved = cache[handle][static_cast<size_t>(field)];
        if (saved) {
            if (saved->trial[0].nodes != int(index.size())) reject("has incompatible internal nodes");
            stencil = saved;
            return;
        }
        stencil = std::make_shared<Stencil>();
        for (int k=0; k<5; ++k) {
            auto& cell = stencil->trial[k];
            cell.opt = c.opt;
            cell.nodes = 4;
            cell.names.resize(4);
            auto& device = cell.devices.emplace_back(d);
            device.pin = {0,1,2,3};
            auto coordinate = [&]() -> double& {
                if (shift) return device.delvto;
                if (width) return device.w;
                if (field == Field::Length) return device.l;
#ifdef MIRCH_OSDI
                if (field == Field::Fins) return device.nfin;
#endif
#ifdef MIRCH_BSIM4
                for (auto& [key, value] : device.bsim_params)
                    if (key == keys[static_cast<size_t>(field)]) return value;
#endif
                reject("has no explicit instance field");
            };
            double& value = coordinate();
            const double nominal = value;
            const double offset = (k-2)*(step/2);
            // Use absolute voltage steps, including at the zero-shift default.
            value = shift ? nominal + offset : nominal * (1 + offset);
            if ((!shift && value <= 0) || !std::isfinite(value) || (k != 2 && value == nominal))
                reject("has no representable centered stencil");
            try {
#ifdef MIRCH_BSIM4
                if (m.level == 54) {
                    device.bsim_start = -1;
                    device.bsim_count = 0;
                    prepare_bsim(cell);
                }
#endif
#ifdef MIRCH_OSDI
                if (m.uses_osdi()) {
                    device.osdi_start = -1;
                    device.osdi_count = 0;
                    prepare_osdi(cell);
                }
#endif
            } catch (const Error& e) { reject("cannot bind stencil point " + std::to_string(k) + " " + e.what()); }
            if (cell.nodes != 4+count) reject("changes internal node count");
            for (int j=0; j<count; ++j)
                if (cell.names[j+4] != c.names.at(start+j)) reject("changes internal node identity");
        }
        saved = stencil;
    }

#ifdef MIRCH_OSDI
    // External terminals remain distinct in the stencil even if tied in
    // the circuit. Flow equations follow all voltage rows as in the solver.
    static vector<int> descriptor_cell(Circuit& cell, const Circuit& c, const Device& d) {
        cell.opt = c.opt;
        auto& m = cell.devices.emplace_back(d);
        m.osdi_binding = std::make_shared<OsdiBinding>(*d.osdi_binding);
        auto& b = *m.osdi_binding;
        vector<int> global = b.pins;
        for (int& p : b.pins) p = cell.nodes++;
        for (size_t j=0; j<m.pin.size(); ++j) m.pin[j] = j<b.pins.size() ? int(j) : -1;
        m.osdi_start = cell.nodes;
        for (int j=0; j<d.osdi_count; ++j) global.push_back(d.osdi_start+j);
        cell.nodes += d.osdi_count;
        for (int& p : b.flows) {
            int old = p;
            p = int(global.size());
            global.push_back(old);
        }
        cell.names.resize(global.size());
        return global;
    }

    Geometry(const Circuit& c, const Device& d, size_t parameter)
        : owner(&d), name(d.name + "." + d.osdi_binding->parameters.at(parameter).first),
          descriptor(true), stencil(std::make_shared<Stencil>()) {
        for (int k=0; k<5; ++k) {
            auto& cell = stencil->trial[k];
            index = descriptor_cell(cell,c,d);
            double& v = cell.devices.front().osdi_binding->parameters[parameter].second;
            double original = v;
            v += (v ? v : 1.) * ((k-2)*(step/2));
            if (!std::isfinite(v) || (k != 2 && v == original))
                reject("has no representable centered stencil");
            try { prepare_osdi(cell); }
            catch (const Error& e) { reject("cannot bind stencil point " + std::to_string(k) + " " + e.what()); }
        }
        local.resize(index.size());
        current.resize(index.size());
        charge.resize(index.size());
    }
#endif

    void evaluate(const Vec& x, double t = 0) {
        for (size_t i=0; i<index.size(); ++i) local[i] = get(x,index[i]);
        for (int k=0; k<5; ++k) stamp(stencil->trial[k],local,t,samples[k]);
        for (size_t i=0; i<index.size(); ++i) {
            current[i] = slope(i,&System::f);
            charge[i] = slope(i,&System::q);
        }
    }

    void project(Estimate& sum, const Vec& lambda, double alpha,
                 const Vec& downstream, double gain, const DcOutput& out = {}) const {
        for (size_t i=0; i<index.size(); ++i) {
            long double l = get(lambda,index[i]);
            long double next = gain ? get(downstream,index[i]) : 0;
            sum.add(out.direct(owner,i)-l,current[i]);
            sum.add(gain*next-alpha*l,charge[i]);
        }
    }

    // AC also differentiates the two local Jacobians at a fixed DC bias.
    double ac_step() const { return step; }
    const auto& ac_samples(const Vec& x, const DCNodes* wide) {
        Vec currents;
        for (int k=0; k<5; ++k) {
            if (wide) stamp_refined(stencil->trial[k],x,*wide,samples[k],currents);
            else stamp(stencil->trial[k],x,0,samples[k]);
        }
        return samples;
    }

    double checked(const Estimate& p, const string& observation, double value) const {
        if (!(p.disagreement <= .002L*std::abs(p.fine) + 1e-10L*std::abs(value)))
            reject("has inconsistent projected derivatives for " + observation);
        return static_cast<double>(p.fine);
    }
};

} // namespace mirch::detail
