#pragma once

#include "error.hpp"
#include "dc_output.hpp"
#include "compiled_plan.hpp"
#include "device.hpp"
#include "coil.hpp"
#include <algorithm>
#include <map>

namespace mirch::detail {

// Bind exposed parameter columns once. Each objective contributes a
// multiplier of F and a multiplier of Q at the same physical state.
class PhysicsPartials {
    const Device* owner;
    const AdjointKernel& kernel;
    const AdjointKernel* projection = nullptr;
    vector<int> pins;
    Vec params;
    size_t first;
    vector<size_t> fields;
    Vec values, f, q, df, dq;

public:
    PhysicsPartials(const Device& d, const PhysicsDeviceData& data, double temp_c, size_t first)
        : owner(&d), kernel(cached_adjoint_kernel(*data.model)), pins(data.resolved_pins),
          params(data.params), first(first) {
        const auto& law = *data.model;
        if (pins.empty()) resolve_physics_pins(d,pins);
        params.at(law.temp_k_param) = temp_c + 273.15;
        values.resize(pins.size());
        f.resize(pins.size());
        q.resize(pins.size());
        for (const auto& [name,index] : data.exposed_params) {
            const auto& indices = kernel.diff_params;
            auto it = std::find(indices.begin(),indices.end(),index);
            if (it == indices.end())
                throw Error("E_SENSITIVITY",d.name+"."+name+" has no parameter derivative.");
            fields.push_back(it-indices.begin());
        }
        if (fields.empty())
            for (size_t i=0; i<kernel.diff_params.size(); ++i) fields.push_back(i);
    }

    // Bind the nominal card *after* differentiation. The reverse sweep
    // needs parameter gradients only. Temperature, selectors and card
    // constants need not be interpreted at every stage of every step.
    // Identical cards in this solve share one specialization.
    using Cache = std::map<const AdjointKernel*,std::map<Vec,AdjointKernel>>;
    void bind(Cache& cache) {
        auto [it,fresh] = cache[&kernel].try_emplace(params);
        auto& bound = it->second;
        if (fresh) {
            bound.num_ports = kernel.num_ports;
            bound.diff_params = kernel.diff_params;
            auto roots = kernel.out_grad_f_p;
            roots.insert(roots.end(),kernel.out_grad_q_p.begin(),kernel.out_grad_q_p.end());
            PhysicsGraph::Specialization spec;
            spec.has_param_val.assign(params.size(),1);
            spec.param_val = params;
            spec.hoist_recip = false;
            PhysicsGraph folded;
            roots = kernel.graph.specialize_into(folded,spec,roots);
            // Prune the inactive arms of now-constant conditionals.
            spec.has_param_val.clear();
            roots = folded.specialize_into(bound.graph,spec,roots);
            auto split = roots.begin() + kernel.out_grad_f_p.size();
            bound.out_grad_f_p.assign(roots.begin(),split);
            bound.out_grad_q_p.assign(split,roots.end());
        }
        projection = &bound;
    }

    // At an endpoint the next step contributes +gain * other^T dQ/dp.
    // At stage one the second stage makes the same contribution with
    // gain = ratio * alpha. Include it even when lambda is exactly zero.
    void project(Vec& gradient, const Vec& x, double t, const Vec& lambda,
                 double alpha, const Vec& other, double gain, const Vec& start,
                 const Vec& delta, bool stage, const DcOutput& out = {}) {
        bool coil = saturating_coil(*owner);
        for (size_t i=0; i<pins.size(); ++i) {
            values[i] = get(x,pins[i]);
            f[i] = -get(lambda,pins[i]);
            q[i] = coil ? 0 : alpha*f[i] + (gain ? gain*get(other,pins[i]) : 0.);
            f[i] += out.direct(owner,i);
        }
        (projection ? *projection : kernel).evaluate(values,t,params,f,q,nullptr,nullptr,&df,&dq);
        // For saturated cores two absolute Q partials can be identical
        // even when their difference drives the entire response. Attach
        // each increment to its own stage, including the second stage's
        // dependence on the first. The initial state has no increment.
        if (coil && alpha) {
            int k = owner->branch;
            double weight = alpha*lambda[k] - (stage ? gain*other[k] : 0);
            auto partial = coil_flux_partials(*owner,start[k],x[k],delta[k]);
            for (size_t i=0; i<dq.size(); ++i)
                dq[i] = weight*partial.at(kernel.diff_params[i]);
        }
        for (size_t i=0; i<fields.size(); ++i)
            gradient[first+i] += df[fields[i]] + dq[fields[i]];
    }
};

} // namespace mirch::detail
