#pragma once

#include "mirch.hpp"
#include <cmath>
#include <map>

namespace mirch::detail {

// Derivatives with respect to a *fractional* change of one resolved field.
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
    static constexpr double step = 1./16384;
    string name;
    vector<int> index;
    struct Stencil {
        std::array<Circuit,5> trial;
        std::array<System,5> samples;
        Vec local;
    };
    std::shared_ptr<Stencil> stencil;
    vector<Estimate> current, charge;

    [[noreturn]] void reject(const string& reason) const {
        throw Error("E_SENSITIVITY",name + " " + reason + ". Retry without --compact-geometry.");
    }

    Estimate slope(size_t row, Vec System::*field) const {
        auto at = [&](int i) -> long double { return (stencil->samples[i].*field)[row]; };
        long double lo = at(0), left = at(1), zero = at(2), right = at(3), hi = at(4);
        long double coarse = (hi-lo)/(2*step);
        long double fine = (right-left)/step;
        long double split = (4*((right-zero)+(left-zero))-((hi-zero)+(lo-zero)))/(2*step);
        return {fine,std::max(std::abs(coarse-fine),std::abs(split))};
    }

public:
    // Compact model setup shares a handle only for identical physical
    // inputs. Its identity is valid while this frozen circuit is alive.
    // Keep device bindings per handle, but terminal mappings and partial
    // derivatives per instance, even for different biases on one card.
    using Cache = std::map<const void*, std::array<std::shared_ptr<Stencil>,2>>;

    Geometry(const Circuit& c, const Device& d, bool width, Cache& cache)
        : name(d.name + (width ? ".w" : ".l")), index(d.pin.begin(),d.pin.end()) {
        int start = -1, count = 0;
        const void* handle = nullptr;
        [[maybe_unused]] const auto& m = d.model;
#ifdef MIRCH_BSIM4
        if (m.level == 54) {
            // Automatic selection discards family provenance after binding.
            // Decline even an explicitly selected card resembling a bin.
            auto dot = m.name.rfind('.');
            if (dot != string::npos && m.name.find_first_not_of("0123456789",dot+1) == string::npos)
                reject("uses a numbered model card");
            if (m.bsim_params) for (const auto& [key,x] : *m.bsim_params)
                if (key == "wmin" || key == "wmax" || key == "lmin" || key == "lmax")
                    reject("uses a geometry-bounded card");
            handle = d.bsim.get();
            start = d.bsim_start;
            count = d.bsim_count;
        }
#endif
#ifdef MIRCH_OSDI
        if (m.uses_osdi()) {
            if (m.psp()) reject("uses a fixed-geometry PSP card. Regenerate the card for each geometry");
            if (width) reject("cannot vary fin count as a continuous width");
            if (m.osdi_params) for (const auto& [key,x] : *m.osdi_params)
                if (key == "lmin" || key == "lmax") reject("uses a length-bounded card");
            handle = d.osdi.get();
            start = d.osdi_start;
            count = d.osdi_count;
        }
#endif
        for (int k=0; k<count; ++k) index.push_back(start+k);
        current.resize(index.size());
        charge.resize(index.size());
        if (!handle) reject("requires a prepared compact model");
        auto& saved = cache[handle][width];
        if (saved) {
            if (saved->local.size() != index.size()) reject("has incompatible internal nodes");
            stencil = saved;
            return;
        }
        stencil = std::make_shared<Stencil>();
        stencil->local.resize(index.size());
        for (int k=0; k<5; ++k) {
            auto& cell = stencil->trial[k];
            cell.opt = c.opt;
            cell.nodes = 4;
            cell.names.resize(4);
            auto& device = cell.devices.emplace_back(d);
            device.pin = {0,1,2,3};
            double& value = width ? device.w : device.l;
            const double nominal = value;
            value *= 1 + (k-2)*(step/2);
            if (!(value > 0 && std::isfinite(value)) || (k != 2 && value == nominal))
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

    void evaluate(const Vec& x) {
        auto& local = stencil->local;
        for (size_t i=0; i<index.size(); ++i) local[i] = get(x,index[i]);
        for (int k=0; k<5; ++k) stamp(stencil->trial[k],local,0,stencil->samples[k]);
        for (size_t i=0; i<index.size(); ++i) {
            current[i] = slope(i,&System::f);
            charge[i] = slope(i,&System::q);
        }
    }

    void project(Estimate& sum, const Vec& lambda, double alpha,
                 const Vec& downstream, double gain) const {
        for (size_t i=0; i<index.size(); ++i) {
            long double l = get(lambda,index[i]);
            long double next = gain ? get(downstream,index[i]) : 0;
            sum.add(-l,current[i]);
            sum.add(gain*next-alpha*l,charge[i]);
        }
    }

    void project_ac(Estimate& sum, const Vec& lam_ac, const Vec& x_ac,
                    double omega, const Vec* lam_dc) const {
        auto re = [&](const Vec& v, size_t local) {
            int k = index[local];
            return k < 0 ? 0.0L : static_cast<long double>(v[2*k]);
        };
        auto im = [&](const Vec& v, size_t local) {
            int k = index[local];
            return k < 0 ? 0.0L : static_cast<long double>(v[2*k+1]);
        };
        if (lam_dc) {
            for (size_t i=0; i<index.size(); ++i)
                sum.add(-static_cast<long double>(get(*lam_dc,index[i])), current[i]);
        }
        std::array<long double,5> ac_val{};
        for (int k=0; k<5; ++k) {
            long double s = 0;
            for (auto [r, col, g] : stencil->samples[k].df)
                s -= (re(lam_ac,r)*re(x_ac,col) + im(lam_ac,r)*im(x_ac,col)) * g;
            for (auto [r, col, c] : stencil->samples[k].dq)
                s -= omega * (im(lam_ac,r)*re(x_ac,col) - re(lam_ac,r)*im(x_ac,col)) * c;
            ac_val[k] = s;
        }
        long double lo = ac_val[0], left = ac_val[1], zero = ac_val[2], right = ac_val[3], hi = ac_val[4];
        long double coarse = (hi - lo)/(2*step);
        long double fine = (right - left)/step;
        long double split = (4*((right-zero)+(left-zero)) - ((hi-zero)+(lo-zero)))/(2*step);
        sum.add(1.0L, {fine, std::max(std::abs(coarse-fine), std::abs(split))});
    }

    double checked(const Estimate& p, const string& observation, double value) const {
        if (!(p.disagreement <= .002L*std::abs(p.fine) + 1e-10L*std::abs(value)))
            reject("has inconsistent projected derivatives for " + observation);
        return static_cast<double>(p.fine);
    }
};

} // namespace mirch::detail
