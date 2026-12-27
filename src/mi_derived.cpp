#include "mi_derived.hpp"
#include "error.hpp"

namespace mirch::mi {
namespace {
[[noreturn]] void invalid(const Expr& e, const string& message) {
    throw Error("E_MEASURE", e.source.location() + " " + message);
}
} // namespace

bool derived_observation(const Expr& e) {
    return e.kind == Expr::Kind::Call && (e.text == "elapsed" || e.text == "delivered");
}

DerivedPlan bind_derived(const Program& program, const Design& design,
                         const vector<Query>& primitive, Analysis analysis) {
    DerivedPlan plan;
    if (primitive.size() == program.top.queries.size()) return plan;

    // Event times and signed branch charge are the only valid inputs.
    // Durations and energies cannot recursively name each other.
    std::map<string, size_t> index;
    for (size_t i = 0; i < primitive.size(); ++i) index.emplace(primitive[i].name, i);
    auto observation = [&](const Expr& ref) {
        auto it = index.find(ref.text);
        if (it == index.end())
            invalid(ref, "Expected a named observation of this trajectory, got " + ref.text);
        return it->second;
    };
    auto event = [&](const Expr& ref) {
        size_t i = observation(ref);
        if (primitive[i].metric != Metric::Rise && primitive[i].metric != Metric::Fall &&
            primitive[i].metric != Metric::Settled)
            invalid(ref, "elapsed requires crossing or settling times. Check " + ref.text);
        return i;
    };
    for (const auto& named : program.top.queries) {
        const Expr& e = named.expr;
        if (!derived_observation(e)) continue;
        if (analysis != Analysis::Tran) invalid(e, e.text + " requires a transient trajectory");
        if (e.args.size() != 2)
            invalid(e, "Use elapsed(launch, arrival) or delivered(source, charge)");
        for (const auto& arg : e.args)
            if (!arg.key.empty() || arg.expr.kind != Expr::Kind::Name)
                invalid(arg.expr, e.text + " expects two positional names");
        const Expr& a = e.args[0].expr;
        const Expr& b = e.args[1].expr;
        const string probe = e.text + "(" + a.text + ", " + b.text + ")";
        if (e.text == "elapsed") {
            plan.push_back({named.name, probe, Elapsed{event(a), event(b)}});
            continue;
        }
        // Factoring voltage out of the power integral is exact only for
        // constant voltage. A charge in coulombs alone proves no provenance.
        auto it = design.devices.find(a.text);
        if (it == design.devices.end()) invalid(a, "Unknown voltage source " + a.text);
        const Device& d = design.circuit.devices.at(it->second);
        if (d.kind != Kind::V || d.source.wave != Wave::DC)
            invalid(a, "delivered requires a constant independent voltage source, got " + a.text);
        size_t i = observation(b);
        const Query& q = primitive[i];
        if (q.metric != Metric::Integral || !q.current || d.branch < 0 ||
            q.index != d.branch || q.negative != -1)
            invalid(b, "Expected the integral of current entering " + a.text + ".p, got " + b.text);
        plan.push_back({named.name, probe, Delivered{i, d.value}});
    }
    return plan;
}
} // namespace mirch::mi
