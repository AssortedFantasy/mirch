#include "meter.hpp"
#include "corner.hpp"
#include "probe.hpp"
#include "bias.hpp"
#include "diode.hpp"
#include "error.hpp"
#include <algorithm>
#include <cmath>
#include <map>
#include <numeric>

namespace mirch {
namespace {

double device_current(const Circuit& c, const Device& d, const Vec& x, double t,
                      const DCNodes* wide, const CapacitorCurrents* capacitors) {
    auto drop = [&](int p, int n) {
        return wide ? wide->drop(p,n) : get(x,p)-get(x,n);
    };
    const auto [p,n,cp,cn] = d.pin;
    if (d.kind == Kind::C || voltage_cap(d)) {
        if (capacitors) return capacitors->current(d,x);
        if (c.opt.analysis == Analysis::Op) return 0;
        throw Error("E_PROBE", "Transient capacitor current needs the endpoint slope solve.");
    }
    if (continuous_switch(d)) return vswitch_conductance(d,drop(cp,cn))*drop(p,n);
    switch (d.kind) {
    case Kind::NMOS: case Kind::PMOS:
        if (c.opt.analysis != Analysis::Op)
            throw Error("E_PROBE","A MOS drain current probe requires an operating point.");
        return dc_drain_current(c,d,x,wide);
    case Kind::R:
        if (d.branch >= 0) return x.at(d.branch);
        return p == n ? 0 : (1/d.value)*drop(p,n);
    case Kind::D: {
        const auto [is, scale] = diode_data(d.model,c.opt.temp_c);
        return diode_current(is,drop(p,n)/scale);
    }
    // These sources can still carry a terminal current when their
    // output pins coincide, even though they then make no net KCL stamp.
    case Kind::I: return d.source.at(t,d.value);
    case Kind::G: return d.value*drop(cp,cn);
    case Kind::F: return d.value*x.at(d.control);
    default: throw Error("E_PROBE", "Unsupported current through " + d.name);
    }
}

// A small device current can result from a drop between nearly equal
// voltages. Translate the existing subtraction allowance to amperes.
double current_roundoff(const Circuit& c, const Device& d, const Vec& x, double y, int copies) {
    auto magnitude = [&](int p, int n) {
        return p == n ? 0 : std::abs(get(x,p)) + std::abs(get(x,n));
    };
    const auto [p,n,cp,cn] = d.pin;
    double scale = std::abs(y);
    if (d.kind == Kind::R && d.branch < 0) scale += magnitude(p,n)/d.value/copies;
    if (continuous_switch(d)) {
        double control = get(x,cp)-get(x,cn);
        scale += magnitude(p,n)*vswitch_conductance(d,control)/copies;
        scale += magnitude(cp,cn)*std::abs(vswitch_control_slope(d,control,y));
    }
    if (d.kind == Kind::G) scale += std::abs(d.value)*magnitude(cp,cn);
    if (d.kind == Kind::D) {
        const auto data = diode_data(d.model,c.opt.temp_c);
        scale += magnitude(p,n)*((y+data.is/copies)/data.scale);
    }
    return 8 * std::numeric_limits<double>::epsilon() * scale;
}

// A current defined by a voltage drop inherits any unresolved change
// in that drop. A prescribed current is independent of all solved nodes.
bool affected(const Circuit& c, const Query& q, const Vec& exempted) {
    if (q.device_current < 0) return read(exempted,q) != 0;
    const auto& d = c.devices.at(q.device_current);
    const auto [p,n,cp,cn] = d.pin;
    if (d.kind == Kind::I) return false;
    // Even a remote branch can contribute to the derivative network.
    if (capacitor_device(d))
        return std::any_of(exempted.begin(),exempted.end(),[](double v) { return v != 0; });
    if (d.kind == Kind::F) return d.value && exempted.at(d.control) != 0;
    if (d.kind == Kind::G) return d.value && get(exempted,cp) != get(exempted,cn);
    return get(exempted,p) != get(exempted,n) ||
           (continuous_switch(d) && get(exempted,cp) != get(exempted,cn));
}

} // namespace

double read_probe(const Circuit& c, const Query& q, const Vec& x, double t,
                  const DCNodes* wide, const CapacitorCurrents* capacitors) {
    double y;
    if (q.device_current >= 0)
        y = device_current(c,c.devices.at(q.device_current),x,t,wide,capacitors) / q.current_copies;
    else if (wide && !q.current) y = wide->drop(q.index,q.negative);
    else y = read(x,q);
    if (!std::isfinite(y)) throw Error("E_TRACE", "Nonfinite sample for " + q.name);
    return y;
}

string unit(const Query& q) {
    switch (q.metric) {
    case Metric::Rise:
    case Metric::Fall:
    case Metric::Settled: return "s";
    case Metric::Integral: return q.current ? "C" : q.thermal ? "K*s" : "V*s";
    case Metric::Phase: return "deg";
    default: return q.current ? "A" : q.thermal ? "K" : "V";
    }
}

double Meter::Junction::at(double u) const {
    return diode_current(is,std::lerp(left,right,u)/scale)/copies;
}

double Meter::Junction::contact(double level) const {
    // Solve in volts. In reverse bias the current can round to -IS,
    // an asymptote which no finite junction voltage can reach.
    const long double ratio = static_cast<long double>(level)*copies/is;
    if (ratio <= -1) return infinity;
    const long double drop = scale*std::log1p(ratio);
    return (drop-left)/(static_cast<long double>(right)-left);
}

double Meter::Junction::mean(double a, double b) const {
    const double u = std::lerp(left,right,a), v = std::lerp(left,right,b);
    if (u == v) return diode_current(is,u/scale)/copies;
    const double width = std::abs(u-v)/scale;
    if (width < .1) {
        // Average exp(z) = exp(midpoint) * sinh(h)/h, h = half-width.
        // Evaluate the small correction separately so a symmetric ramp
        // through zero retains its positive second-order charge.
        const double m = diode_current(is,std::midpoint(u,v)/scale);
        const double h2 = .25*width*width;
        const double correction = h2/6*(1+h2/20*(1+h2/42*(1+h2/72*(1+h2/110))));
        return (m + (m*correction + is*correction))/copies;
    }
    // Scale down from the high endpoint. exp(width) may overflow in
    // reverse bias even when the two currents are perfectly ordinary.
    const double upper = diode_current(is,std::max(u,v)/scale);
    const double weight = -std::expm1(-width)/width;
    return (weight*upper - (1-weight)*is)/copies;
}

Meter::~Meter() = default;

Meter::Meter(const Circuit& c, Stats* stats, const vector<int>& trace)
    : circuit(c), last(c.queries.size()), compensation(last.size()), arrivals(last.size()) {
    // A selected trace always shows the instantaneous physical signal,
    // including when the named measurement asks for a charge integral.
    for (int i : trace) {
        const auto& q = c.queries.at(i);
        if (q.device_current >= 0 && capacitor_device(c.devices[q.device_current])) {
            capacitors = std::make_unique<CapacitorCurrents>(c,stats);
            break;
        }
    }
    vector<bool> traced(last.size());
    for (int i : trace) traced.at(i) = true;
    std::map<std::pair<int,int>,size_t> channels;
    for (const auto& d : c.devices) if (d.kind == Kind::R && d.branch >= 0) {
        for (size_t j=0; j<c.queries.size(); ++j) {
            const auto& q = c.queries[j];
            if (q.current || q.negative < 0) continue;
            bool forward = d.pin[0] == q.index && d.pin[1] == q.negative;
            if (!forward && !(d.pin[1] == q.index && d.pin[0] == q.negative)) continue;
            arrivals[j].contact = d.branch;
            arrivals[j].ohms = forward ? d.value : -d.value;
        }
    }
    results.reserve(last.size());
    for (const auto& q : c.queries) {
        const size_t j = results.size();
        if (q.metric == Metric::Value && q.device_current < 0 && arrivals[j].contact < 0 && !traced[j]) {
            auto [pos,added] = channels.try_emplace({q.index,q.negative},strobes.size());
            if (added) strobes.emplace_back();
            strobes[pos->second].queries.push_back(j);
        } else continuous.push_back(j);
        if (c.opt.analysis == Analysis::Tran && q.device_current >= 0 &&
            capacitor_device(c.devices[q.device_current])) {
            // Stored charge alone needs only the two endpoint voltages.
            if (q.metric == Metric::Integral) charge.emplace_back();
            if (!capacitors && q.metric != Metric::Integral)
                capacitors = std::make_unique<CapacitorCurrents>(c,stats);
        }
        if (q.device_current >= 0 && c.devices[q.device_current].kind == Kind::D) {
            const auto data = diode_data(c.devices[q.device_current].model,c.opt.temp_c);
            junctions.push_back({data.is,data.scale,q.current_copies});
        }
        Result r{unit(q)};
        if (q.metric == Metric::Rise || q.metric == Metric::Fall)
            r.status = "no_crossing_in_window";
        if (q.metric == Metric::Settled) {
            r.status = "uncertain_settling";
            settlements.emplace_back();
        }
        if (q.metric == Metric::Min) r.value = infinity;
        if (q.metric == Metric::Max) r.value = -infinity;
        results.push_back(std::move(r));
    }
    for (auto& group : strobes)
        std::sort(group.queries.begin(),group.queries.end(),[&](size_t i, size_t j){
            return c.queries[i].at < c.queries[j].at;
        });
}

void Meter::sample(double t, const Vec& x, const Vec* mean_currents) {
    if (!std::isfinite(t) || (time < 0 ? t != 0 : t <= time))
        throw Error("E_TRACE", "Expected accepted samples starting at zero and increasing in time.");
    segment(t,x,false,mean_currents);
}

void Meter::jump(double t, const Vec& right) {
    if (time < 0 || t != time) throw Error("E_TRACE", "Right limit without matching left sample.");
    segment(t,right,true);
}

// The step was valid for integration but certain algebraic components
// did not meet the ordinary interpolation test at a source breakpoint
// or between adjacent representable times. Do not infer an event from
// the chord, even if its interpolated arrival rounds to a window edge.
void Meter::unresolved(double end, const Vec& exempted, const Vec& mean) {
    size_t settling = 0;
    for (size_t j = 0; j < results.size(); ++j) {
        const auto& q = circuit.queries[j];
        // Fixed C charge depends only on the two window voltages. Only
        // a clipped endpoint with an unresolved drop can affect the result.
        if (q.metric == Metric::Integral && q.device_current >= 0 &&
            capacitor_device(circuit.devices[q.device_current])) {
            const auto& pin = circuit.devices[q.device_current].pin;
            auto inside = [&](double t) { return time < t && t < end; };
            if (q.from < q.to && (inside(q.from) || inside(q.to)) &&
                get(exempted,pin[0]) != get(exempted,pin[1]))
                results[j].status = "unresolved_jump";
            continue;
        }
        const bool gap = affected(circuit,q,exempted);
        if (q.metric == Metric::Settled) {
            auto& suffix = settlements[settling++];
            if (gap && q.to > time && q.from < end) suffix.state = Settlement::Gap;
            continue;
        }
        if (!gap) continue;
        if (q.metric == Metric::Value && time < q.at && q.at < end)
            results[j].status = "unresolved_jump";
        if (arrivals[j].count >= q.count || q.to < time || end < q.from) continue;
        // An area needs every overlapping segment. A sampled extremum
        // only needs interpolation where its window clips a segment.
        if (q.metric == Metric::Integral) {
            if (q.from < end && q.to > time && q.from < q.to) {
                // A complete SDIRK interval needs no interpolation. Its
                // weights are valid for solved quantities, not device laws.
                auto& interval = arrivals[j];
                interval.unresolved = true;
                interval.stage_mean = !mean.empty() && q.device_current < 0 &&
                                      q.from <= time && end <= q.to ? read(mean,q) : infinity;
            }
            continue;
        }
        if (q.metric == Metric::Min || q.metric == Metric::Max) {
            if ((time < q.from && q.from < end) || (time < q.to && q.to < end))
                results[j].status = "unresolved_jump";
            continue;
        }
        // For a nonlinear current the voltage increment is insufficient.
        // Test the actual current at the next accepted endpoint.
        if (q.device_current >= 0) {
            if (q.metric == Metric::Rise || q.metric == Metric::Fall)
                arrivals[j].unresolved = true;
            continue;
        }
        double delta = read(exempted,q);
        bool rise = q.metric == Metric::Rise && last[j] < q.level && last[j]+delta >= q.level;
        bool fall = q.metric == Metric::Fall && last[j] > q.level && last[j]+delta <= q.level;
        if (!rise && !fall) continue;
        // If a window edge cuts through this step, the ordinal inside
        // that window is also uncertain, even for a later arrival.
        if (arrivals[j].count+1 == q.count || q.from > time || q.to < end)
            results[j].status = "uncertain_crossing";
    }
}

void Meter::segment(double t, const Vec& x, bool jump, const Vec* mean_currents) {
    const double begin = time < 0 ? 0 : time;
    if (capacitors) capacitors->sample(circuit,x,begin,t,jump);
    for (auto& group : strobes) {
        if (group.next == group.queries.size()) continue;
        const auto& probe = circuit.queries[group.queries[group.next]];
        const double y = read_probe(circuit,probe,x,t);
        // Consume samples at t on arrival, including the initial point.
        // A jump at the same t sets the left endpoint for the next step.
        while (group.next < group.queries.size()) {
            const size_t j = group.queries[group.next];
            const double s = circuit.queries[j].at;
            if (s > t) break;
            results[j].value = s == t ? y : std::lerp(group.previous,y,(s-begin)/(t-begin));
            results[j].sampling[0] = {begin,t};
            ++group.next;
        }
        group.previous = y;
    }
    size_t settling = 0, stored = 0, diode = 0;
    for (size_t j : continuous) {
        const auto& q = circuit.queries[j];
        auto& r = results[j];
        const double a = std::max(begin, q.from), b = std::min(t, q.to);
        if (q.metric == Metric::Integral && q.device_current >= 0 &&
            capacitor_device(circuit.devices[q.device_current])) {
            // Charge is an endpoint observable. Keep the voltage difference
            // until the final subtraction, even over many complete cycles.
            if (capacitors) last[j] = read_probe(circuit,q,x,t,nullptr,capacitors.get());
            auto& window = charge[stored++];
            const auto& d = circuit.devices[q.device_current];
            long double volts = static_cast<long double>(get(x,d.pin[0])) - get(x,d.pin[1]);
            auto voltage = [&](double s) {
                if (s == t) return volts;
                return std::lerp(window.previous,volts,(s-begin)/(t-begin));
            };
            if (b > a) {
                ++r.sampling[0].segments;
                if (a == q.from) window.start = voltage(a);
                if (b == q.to) {
                    const long double u = window.start, v = voltage(b);
                    long double mean = d.value;
                    if (voltage_cap(d)) {
                        // Factor the charge difference by v-u to retain small
                        // changes at high bias. C is differential capacitance.
                        const auto& p = d.physics->params;
                        mean = p[0]*(1 + p[1]*(u+v)/2 + p[2]*(u*u+u*v+v*v)/3);
                    }
                    r.value = mean*(v-u)/q.current_copies;
                }
            }
            window.previous = volts;
            continue;
        }
        double y;
        if (arrivals[j].contact >= 0) {
            y = arrivals[j].ohms * x[arrivals[j].contact];
            if (!std::isfinite(y)) throw Error("E_TRACE", "Nonfinite sample for " + q.name);
        } else y = read_probe(circuit,q,x,t,nullptr,capacitors.get());
        Junction* junction = nullptr;
        if (q.device_current >= 0 && circuit.devices[q.device_current].kind == Kind::D) {
            junction = &junctions[diode++];
            const auto& pin = circuit.devices[q.device_current].pin;
            junction->left = std::exchange(junction->right,get(x,pin[0])-get(x,pin[1]));
        }
        auto roundoff = [&] {
            if (q.device_current >= 0)
                return current_roundoff(circuit,circuit.devices[q.device_current],x,y,q.current_copies);
            return 8 * std::numeric_limits<double>::epsilon() *
                   (std::abs(get(x,q.index)) + std::abs(get(x,q.negative)));
        };
        const double prev = time < 0 ? y : last[j];
        last[j] = y;
        if (q.metric == Metric::Settled) {
            settlements[settling++].segment(circuit.opt,q,r,begin,t,prev,y,roundoff(),jump,junction);
            continue;
        }

        auto at = [&](double s) {
            if (s == t) return y;
            const double u = (s - begin) / (t - begin);
            return junction ? junction->at(u) : std::lerp(prev,y,u);
        };
        if (q.metric == Metric::Value) {
            // A point exactly at a corner keeps its accepted left limit.
            if (time < q.at && q.at <= t) {
                r.value = at(q.at);
                r.sampling[0] = {begin, t};
            }
            continue;
        }
        if (q.metric == Metric::Rise || q.metric == Metric::Fall) {
            auto& edge = arrivals[j];
            if (r.status == "uncertain_crossing") continue;
            // L-stable integration damps a stiff real mode but can alternate
            // across its limiting value. A contact inside the error scale
            // may be a tiny numerical overshoot. Keep the interpolated time
            // and seek evidence on the far side, even past the window.
            auto margin = [&] {
                return circuit.opt.atol * (q.current ? 1e-3 : 1) +
                       circuit.opt.rtol * std::abs(q.level) + roundoff();
            };
            const bool gap = std::exchange(edge.unresolved,false);
            if (edge.pending) {
                double offset = q.metric == Metric::Rise ? y - q.level : q.level - y;
                if (offset < 0) {
                    r.status = "uncertain_crossing";
                    continue;
                }
                if (offset <= margin()) continue;
                edge.pending = false;
                if (edge.count == q.count) {
                    r.status = "ok";
                    r.confirmed_at = t;
                }
            }
            if (a > b || edge.count >= q.count) continue;
            // Count the arrival once, including a plateau's leading knot.
            // Intersect the event time with the closed window *after* testing
            // direction on the entire segment. Clipping first loses left hits.
            bool hit = q.metric == Metric::Rise ? prev < q.level && y >= q.level
                                                : prev > q.level && y <= q.level;
            if (!hit) continue;
            if (gap && (edge.count+1 == q.count || q.from > begin || q.to < t)) {
                r.status = "uncertain_crossing";
                continue;
            }
            const double fraction = junction ? junction->contact(q.level) :
                (static_cast<long double>(q.level) - prev)/(static_cast<long double>(y) - prev);
            if (fraction == infinity) continue; // unreachable reverse saturation
            const double event = q.level == y ? t : std::lerp(begin,t,std::clamp(fraction,0.,1.));
            if (event >= a && event <= b) {
                const double limit = margin();
                edge.pending = !jump && std::abs(y - q.level) <= limit &&
                               std::abs(prev - q.level) <= 4 * limit;
                if (++edge.count == q.count) {
                    r.value = event;
                    r.sampling[0] = {begin, t};
                    if (!edge.pending) {
                        r.status = "ok";
                        r.confirmed_at = t;
                    }
                }
            }
            continue;
        }
        if (a > b) continue;
        // A window ending at the corner does not extend to the right.
        if (time >= 0 && b == begin && (!jump || q.to == begin)) continue;
        const double ya = at(a), yb = at(b);
        switch (q.metric) {
        case Metric::Min: case Metric::Max: {
            const double value = q.metric == Metric::Min ? std::min(ya, yb) : std::max(ya, yb);
            // Prefer the segment leaving a winning initial sample only
            // if the departing value also wins. After a jump at the left
            // boundary a later tie must preserve the arriving limit.
            if ((q.metric == Metric::Min ? value < r.value : value > r.value) ||
                (value == r.value && value == ya && a == q.from && b > a)) {
                r.value = value;
                r.extremum_at = value == ya ? a : b;
                r.sampling[0] = {begin, t};
            }
            break;
        }
        case Metric::Integral: {
            if (r.status != "ok") break;
            if (b > a) ++r.sampling[0].segments;
            // Neumaier compensation preserves small signed contributions
            // between much larger charge and discharge pulses.
            double mean = junction && b > a ?
                junction->mean((a-begin)/(t-begin),(b-begin)/(t-begin)) : std::midpoint(ya,yb);
            bool gap = std::exchange(arrivals[j].unresolved,false);
            if (mean_currents && q.current && b > a) {
                if (a != begin || b != t)
                    throw Error("E_TRACE", "Cannot clip a stage current average for " + q.name);
                mean = read(*mean_currents,q);
            } else if (gap) {
                mean = arrivals[j].stage_mean;
                if (!std::isfinite(mean)) {
                    r.status = "unresolved_jump";
                    break;
                }
                ++r.jump_quadratures;
            }
            const double area = (b - a) * mean;
            const double sum = r.value + area;
            compensation[j] += std::abs(r.value) >= std::abs(area)
                             ? (r.value - sum) + area : (area - sum) + r.value;
            r.value = sum;
            break;
        }
        default: throw Error("E_TRACE", "Unexpected time-domain operation for " + q.name);
        }
    }
    time = t;
}

Results Meter::finish() const {
    if (time != circuit.opt.stop)
        throw Error("E_TRACE", "Missing final sample at the requested stop time.");
    Results out = results;
    for (size_t j = 0; j < out.size(); ++j) {
        if (arrivals[j].pending) out[j].status = "uncertain_crossing";
        out[j].value += compensation[j];
        if (!std::isfinite(out[j].value))
            throw Error("E_TRACE", "Nonfinite result for " + circuit.queries[j].name);
    }
    return out;
}
} // namespace mirch
