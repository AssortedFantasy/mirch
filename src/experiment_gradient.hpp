#pragma once
#include "error.hpp"
#include "experiment_links.hpp"
#include "geometry_domain.hpp"
#include "initial_tangent.hpp"
#include "sensitivity.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <optional>

namespace mirch::detail {

// Changes in an observation definition compose with the numerical
// trajectory's derivatives. They never change the primal solution.
class ExperimentGradient {
    struct Term {
        size_t column;
        long double derivative;
        ExperimentUse use;
        const Device* state = nullptr;
        bool upper = false;
    };
    vector<std::pair<size_t,long double>> direction;
    vector<Term> initial;
    vector<Term> frequency;
    vector<vector<Term>> probes;
    vector<const Source*> waveforms;
    vector<vector<std::pair<size_t,long double>>> increments;

    // A secant estimates the time slope at the bracket midpoint, an
    // O(h) displacement from a moving sample. Use accepted endpoints
    // so this also works for algebraic voltages and branch currents.
    double sample_slope(const auto& points, auto b, const Query& q, double secant) const {
        const auto a = b-1;
        const double h = b->t-a->t, u = (q.at-a->t)/h;
        auto curvature = [&](auto end) -> std::optional<double> {
            const auto start = end-1;
            const double width = end->t-start->t;
            // Avoid ill-conditioned fits, unresolved jumps and source
            // corners at the shared endpoint of the two intervals.
            if (width<h/8 || width>8*h || (!end->jumps.empty() && read(end->jumps,q)!=0)) return {};
            const auto join = end<b ? a : b;
            for (auto source : waveforms)
                if (source->next((join-1)->t)==join->t) return {};
            double adjacent = (read(end->x,q)-read(start->x,q))/width;
            return (end<b ? secant-adjacent : adjacent-secant)*(h/(h+width));
        };
        std::optional<double> left, right;
        if (a!=points.begin()) left = curvature(a);
        if (b+1!=points.end()) right = curvature(b+1);
        // Differentiate the chord plus h*u*(u-1)*curvature.
        // One extra point gives a quadratic, two give a cubic.
        if (!left || !right) return secant + (2*u-1)*left.value_or(right.value_or(0));
        const double span = (b+1)->t-(a-1)->t;
        const double k = std::lerp(*left,*right,(q.at-(a-1)->t)/span);
        return secant + (2*u-1)*k + u*(u-1)*(h/span)*(*right-*left);
    }

public:
    void bind(const Circuit& c, const ExperimentLinks* links, Sensitivity& out, bool directed,
              InitialTangent& tangent) {
        out.checked = links != nullptr;
        if (!links || (links->empty() && out.edit.name.empty())) return;
        std::map<string,size_t> columns, queries;
        std::map<string,const Device*> storage;
        for (size_t j=0; j<c.queries.size(); ++j) queries.emplace(c.queries[j].name,j);
        std::map<string,string> passives;
        for (const auto& d : c.devices) {
#ifdef MIRCH_BSIM4
            // Both partials can exist while a shared edit enters a new
            // bin diagonally. Require the joint neighborhood as well.
            if (d.model.bsim_family && out.edit.fields.contains(d.name+".w") &&
                out.edit.fields.contains(d.name+".l"))
                check_bin(d, true, true);
#endif
            if ((d.kind == Kind::V || d.kind == Kind::I || d.kind == Kind::E || d.kind == Kind::G) &&
                out.edit.fields.contains(d.name+".value")) {
                if (directed)
                    throw Error("E_SENSITIVITY",out.edit.name+" changes "+d.name+". Retry without --feed.");
                if (d.kind == Kind::V && c.opt.given) tangent.moving.emplace(&d,d.branch);
            }
            if (d.source.wave != Wave::DC) waveforms.push_back(&d.source);
            if (d.kind == Kind::C || d.kind == Kind::L) storage.emplace(d.name,&d);
            if (d.kind == Kind::R || d.kind == Kind::C || d.kind == Kind::L) {
                auto suffix = d.kind == Kind::R ? ".r" : d.kind == Kind::C ? ".c" : ".l";
                passives.emplace(d.name+suffix,d.name+".value");
            }
        }
        for (size_t k=0; k<out.parameters.size(); ++k) {
            auto it = passives.find(out.parameters[k]);
            columns.emplace(it == passives.end() ? out.parameters[k] : it->second,k);
        }
        // Project the physical adjoint onto an explicit checked override.
        // A single unsupported leaf invalidates the requested direction,
        // even if several other paths have perfectly valid derivatives.
        if (!out.edit.name.empty()) {
            for (const auto& [field,partial] : out.edit.fields) {
                auto k = columns.find(field);
                if (k == columns.end()) {
                    string reason = ". This property has no supported derivative.";
                    if (field.ends_with(".w") || field.ends_with(".l") || field.ends_with(".nfin"))
                        reason = ". Enable compact MOS geometry by omitting --no-compact-geometry.";
                    if (field.ends_with(".delvto"))
                        reason = ". MOS threshold shifts require --delvto.";
                    throw Error("E_SENSITIVITY",out.edit.name+" changes "+field+reason);
                }
                if (!std::isfinite(static_cast<double>(partial)))
                    throw Error("E_SENSITIVITY",out.edit.name+" has no finite continuous derivative through "+field);
                direction.emplace_back(k->second,partial);
            }
            if (direction.empty() && links->empty())
                throw Error("E_SENSITIVITY",out.edit.name+
                    " has no active path to a device or experiment input. Check downstream overrides.");
            columns = {{out.edit.name,0}};
        }
        probes.resize(c.queries.size());
        increments.resize(c.queries.size());
        for (const auto& link : *links) {
            auto it = columns.find(link.field);
            if (it == columns.end()) continue;
            if (directed)
                throw Error("E_SENSITIVITY",link.field+" changes "+link.role+". Retry without --feed.");
            if (link.use == ExperimentUse::Control || !std::isfinite(link.derivative) ||
                (link.use == ExperimentUse::Frequency && c.opt.analysis != Analysis::AC))
                throw Error("E_SENSITIVITY",link.field+" enters "+link.role+
                            ". Hold this control or discrete expression fixed to request a partial.");
            Term term{it->second,link.derivative,link.use};
            term.upper = link.role == "upper";
            if (link.use == ExperimentUse::State) {
                term.state = storage.at(link.target);
                if (term.state->kind == Kind::C) tangent.moving.emplace(term.state,-1);
                initial.push_back(term);
            } else if (link.use == ExperimentUse::Frequency) {
                frequency.push_back(term);
            } else probes.at(queries.at(link.target)).push_back(term);
            out.links.push_back(link);
        }
    }

    bool moving_initial() const { return !initial.empty(); }
    bool moving_frequency() const { return !frequency.empty(); }
    bool has_direction() const { return !direction.empty(); }
    std::pair<long double, long double> project_direction(const vector<long double>& g) const {
        long double sum = 0.0L, abs_sum = 0.0L;
        for (auto [col, gain] : direction) {
            long double term = gain * g[col];
            sum += term;
            abs_sum += std::abs(term);
        }
        return {sum, abs_sum};
    }

    void initial_contribution(size_t result, const Vec& lambda, const InitialTangent& tangent) {
        // In the constrained initial Jacobian, a requested voltage or
        // current enters its defining equation with derivative -1.
        for (const auto& t : initial) {
            int row = t.state->kind == Kind::C ? tangent.moving.at(t.state) : t.state->branch;
            increments[result].emplace_back(t.column,t.derivative*lambda.at(row));
        }
    }

    void frequency_contribution(size_t result, long double dphi_df) {
        for (const auto& t : frequency)
            increments[result].emplace_back(t.column, t.derivative * dphi_df);
    }

    void observation(size_t i, const auto& points, const Query& q, const Result& value) {
        if (probes.empty() || probes[i].empty()) return;
        auto ambiguous = [&](const string& reason) {
            throw Error("E_SENSITIVITY",q.name + " " + reason + ". Hold the measurement definition fixed.");
        };
        auto interpolate = [&](double t, bool slope) {
            auto b = std::lower_bound(points.begin(),points.end(),t,
                                      [](const auto& p, double t){return p.t < t;});
            if (b == points.end()) ambiguous("lies beyond the integration interval");
            if (!slope && b->t == t) {
                // Either infinitesimal edit may clip a restart step whose
                // integral was available only as a complete stage mean.
                auto jumps = [&](const auto& p) {
                    return !p.jumps.empty() && read(p.jumps,q) != 0;
                };
                if (q.metric == Metric::Integral &&
                    (jumps(*b) || (b+1 != points.end() && jumps(*(b+1)))))
                    ambiguous("has a moving window touching an unresolved jump");
                return read(b->x,q);
            }
            if (b == points.begin()) ambiguous("lies on the integration boundary");
            const auto& a = *(b-1);
            double y = read(a.x,q), z = read(b->x,q);
            double h = b->t-a.t;
            if (!slope) return std::lerp(y,z,(t-a.t)/h);
            double tol = 64*std::numeric_limits<double>::epsilon()*b->t;
            if (t-a.t <= tol || b->t-t <= tol) ambiguous("moves across an interpolation knot");
            if (q.metric == Metric::Value) return sample_slope(points,b,q,(z-y)/h);
            return (z-y)/h;
        };
        for (const auto& term : probes[i]) {
            double factor = 0;
            if (term.use == ExperimentUse::Sample) factor = interpolate(q.at,true);
            else if (term.use == ExperimentUse::Threshold) {
                // For y(t,p) = level(p), implicit differentiation gives
                // dt/dlevel = 1/y'. The state term already has -1/y'.
                double slope = interpolate(value.value,true);
                // A falling final entry activates only the upper bound,
                // a rising final entry only the lower one.
                if (q.metric != Metric::Settled || term.upper == (slope < 0)) factor = 1/slope;
            } else {
                bool lower = term.use == ExperimentUse::From;
                double t = lower ? q.from : q.to;
                if (q.from == q.to || t == 0 || t == points.back().t)
                    ambiguous("has a moving window tied to a boundary");
                double y = interpolate(t,false);
                if (q.metric == Metric::Integral) factor = lower ? -y : y;
                else if ((q.metric == Metric::Rise || q.metric == Metric::Fall) && y == q.level)
                    ambiguous("has a crossing tied to a moving window");
                // With event selection unchanged, window motion contributes zero.
            }
            increments[i].emplace_back(term.column,term.derivative*factor);
        }
    }

    void complete(Sensitivity& out) {
        if (!out.edit.name.empty()) {
            for (size_t i=0; i<out.gradients.size(); ++i) {
                if (out.values[i].status != "ok") continue;
                auto& row = out.gradients[i];
                long double value = 0;
                for (auto [col,partial] : direction) value += row.at(col)*partial;
                row.assign(1,static_cast<double>(value));
                if (!std::isfinite(row[0]))
                    throw Error("E_SENSITIVITY","Nonfinite derivative for "+out.edit.name);
            }
            out.parameters = {out.edit.name};
            out.nominal = {out.edit.nominal};
        }
        if (out.links.empty()) return;
        out.fixed_gradients = out.gradients;
        for (size_t i=0; i<increments.size(); ++i) {
            std::map<size_t,long double> extra;
            for (auto [col,contribution] : increments[i]) extra[col] += contribution;
            for (auto [col,change] : extra) {
                auto& g = out.gradients[i].at(col);
                g = static_cast<double>(g+change);
                if (!std::isfinite(g))
                    throw Error("E_SENSITIVITY","Nonfinite experiment derivative for "+out.parameters[col]);
            }
        }
    }
};

} // namespace mirch::detail
