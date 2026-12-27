#include "derived.hpp"
#include "error.hpp"
#include "quantity.hpp"

#include <algorithm>
#include <cmath>

namespace mirch {

string Derived::unit() const {
    return mi::unit_name(std::holds_alternative<Elapsed>(operation) ? mi::time_dim : mi::energy_dim);
}

void append_derived(const DerivedPlan& plan, Circuit& c, Results& results) {
    if (plan.empty()) return;
    const size_t count = c.queries.size();
    if (results.size() != count) throw Error("E_RESULTS", "Incomplete primitive results");
    c.queries.reserve(count + plan.size());
    results.reserve(count + plan.size());
    for (const auto& item : plan) {
        Result out{item.unit()};
        auto input = [&](size_t i, mi::Dimension dim) {
            if (i >= count || results[i].unit != mi::unit_name(dim))
                throw Error("E_RESULTS", "Missing or mistyped input for " + item.name);
            const auto& r = results[i];
            // An uncertain dependency takes precedence over a known absence.
            if (r.status != "ok" && (out.status == "ok" || out.status == "no_crossing_in_window" ||
                                     out.status == "not_settled"))
                out.status = r.status;
            return r.value;
        };
        if (auto e = std::get_if<Elapsed>(&item.operation)) {
            double launch = input(e->launch, mi::time_dim);
            double arrival = input(e->arrival, mi::time_dim);
            if (out.status == "ok") {
                out.value = arrival - launch;
                const auto& a = results[e->launch];
                const auto& b = results[e->arrival];
                out.sampling = {a.sampling[0], b.sampling[0]};
                if (a.confirmed_at >= 0 && b.confirmed_at >= 0)
                    out.confirmed_at = std::max(a.confirmed_at, b.confirmed_at);
            }
        } else {
            const auto& d = std::get<Delivered>(item.operation);
            double charge = input(d.charge, mi::charge_dim);
            if (out.status == "ok") {
                out.value = -d.volts * charge;
                out.sampling = results[d.charge].sampling;
                out.jump_quadratures = results[d.charge].jump_quadratures;
                if (out.value == 0 && d.volts != 0 && charge != 0)
                    out.status = "out_of_range";
            }
        }
        if (!std::isfinite(out.value)) out = {item.unit(), 0, "out_of_range"};
        auto& label = c.queries.emplace_back();
        label.name = item.name;
        label.probe = item.probe;
        results.push_back(std::move(out));
    }
}

} // namespace mirch
