#include "meter.hpp"
#include "magnetics.hpp"
#include "harmonic_meter.hpp"
#include "node_groups.hpp"
#include "mos_probe.hpp"
#include "corner.hpp"
#include "probe.hpp"
#include "power.hpp"
#include "bias.hpp"
#include "diode.hpp"
#include "error.hpp"
#include <algorithm>
#include <cmath>
#include <map>
#include <numeric>

namespace mirch {
namespace {

// With a memoryless monotone Q(v) or Φ(i), net charge and work are
// endpoint observables. The pure flux winding has no winding loss.
bool storage_area(const Circuit& c, const Query& q) {
    if (!q.area() || q.device_current < 0) return false;
    const auto& d = c.devices[q.device_current];
    return capacitor_device(d) || (q.power && flux_coil(d));
}

double device_current(const Circuit& c, const Device& d, const Vec& x, double t,
                      const DCNodes* wide, const CapacitorCurrents* capacitors) {
    auto drop = [&](int p, int n) {
        return wide ? wide->drop(p,n) : get(x,p)-get(x,n);
    };
    const auto [p,n,cp,cn] = d.pin;
    if (d.branch >= 0) return x.at(d.branch);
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

PowerPoint power_point(const Circuit& c, const Query& q, const Vec& x, double t,
                       const DCNodes* wide, const CapacitorCurrents* capacitors,
                       const MosSamples* mos = nullptr) {
    const auto& d = c.devices.at(q.device_current);
    PowerPoint result;
    auto voltage = [&](int p, int n) {
        return wide ? wide->drop(p,n) : get(x,p)-get(x,n);
    };
    if (mos_drain(d)) {
        if (!mos) throw Error("E_PROBE", "Transient MOS power requires all terminal currents.");
        const auto& currents = mos->current(d);
        result.ports = 3;
        for (int k : {0,1,3}) {
            int j = k == 3 ? 2 : k;
            result.v[j] = voltage(d.pin[k],d.pin[2]);
            result.i[j] = currents[k]/q.current_copies;
        }
    } else {
        result.i[0] = device_current(c,d,x,t,wide,capacitors)/q.current_copies;
        // A lifted contact can have a sub-ULP drop across a large bias.
        result.v[0] = d.kind == Kind::R && d.branch >= 0 ? d.value*x.at(d.branch)
                                                        : voltage(d.pin[0],d.pin[1]) + c.power_offset(q.device_current);
    }
    return result;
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

// Convert terminal allowances to watts before testing a close arrival.
// A resistor or a Shockley junction derives its current from the same
// voltage drop. An imposed current is independent of the voltage solve.
double power_guard(const Circuit& c, const Query& q, const Vec& x, const PowerPoint& p) {
    const auto& d = c.devices[q.device_current];
    double margin = 0;
    for (int k=0; k<p.ports; ++k) {
        int a = d.pin[k == 2 ? 3 : k], b = d.pin[p.ports == 1 ? 1 : 2];
        // A two-terminal probe can span separately translated domains.
        // Restoring the physical drop introduces one more rounding.
        double dc = p.ports == 1 ? c.power_offset(q.device_current) : 0;
        double dv = c.opt.atol + 8*std::numeric_limits<double>::epsilon() *
                      (std::abs(get(x,a)) + std::abs(get(x,b)) + std::abs(dc));
        double di = c.opt.atol*1e-3 + current_roundoff(c,d,x,p.i[k],q.current_copies);
        if (d.kind == Kind::R) {
            // A shunt under a large common mode can have a tiny but
            // resolved current. Use the same subtraction guard as i(R).
            if (d.branch < 0) di = std::min(di,dv/d.value/q.current_copies);
            dv = d.value*(di*q.current_copies);
        }
        if (d.kind == Kind::I) di = 0;
        if (d.kind == Kind::D) {
            const auto data = diode_data(d.model,c.opt.temp_c);
            di = dv*std::abs(p.i[k] + data.is/q.current_copies)/data.scale;
        }
        margin += dv*std::abs(p.i[k]) + (std::abs(p.v[k])+dv)*di;
    }
    return margin;
}

// A current defined by a voltage drop inherits any unresolved change
// in that drop. A prescribed current is independent of all solved nodes.
bool affected(const Circuit& c, const Query& q, const Vec& exempted) {
    if (q.device_current < 0) return read(exempted,q) != 0;
    const auto& d = c.devices.at(q.device_current);
    const auto [p,n,cp,cn] = d.pin;
    if (q.power) {
        if (get(exempted,p) != get(exempted,n) || get(exempted,d.branch) != 0) return true;
    }
    if (mos_drain(d))
        return std::any_of(d.pin.begin(),d.pin.end(),[&](int i) { return get(exempted,i) != 0; });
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
    if (q.power) {
        const auto& d = c.devices.at(q.device_current);
        if (c.opt.analysis == Analysis::Op &&
            (mos_drain(d) || d.kind == Kind::NPN || d.kind == Kind::PNP ||
             (d.physics && d.branch < 0 && !capacitor_device(d) && !continuous_switch(d))))
            y = dc_device_power(c,d,x,wide)/q.current_copies;
        else y = power_point(c,q,x,t,wide,capacitors).watts();
    } else if (q.device_current >= 0)
        y = device_current(c,c.devices.at(q.device_current),x,t,wide,capacitors) / q.current_copies;
    else if (wide && !q.current) y = wide->drop(q.index,q.negative);
    else y = read(x,q) + c.offset(q.index,q.negative);
    if (!std::isfinite(y)) throw Error("E_TRACE", "Nonfinite sample for " + q.name);
    return y;
}

string unit(const Query& q) {
    return q.frequency_crossing() ? "Hz" : projection_unit(q);
}

string projection_unit(const Query& q) {
    if (q.metric == Metric::Fourier) return "%";
    if (q.power && (q.crossing() || q.metric == Metric::Settled)) return "s";
    if (q.power) return q.metric == Metric::Integral ? "J" : q.metric == Metric::Deriv ? "W/s" : "W";
    switch (q.metric) {
    case Metric::Gain: return "1";
    case Metric::Resistance: return "Ohm";
    case Metric::Conductance: return "S";
    case Metric::Rise:
    case Metric::Fall:
    case Metric::Cross:
    case Metric::Settled: return "s";
    case Metric::Deriv: return q.current ? "A/s" : q.thermal ? "K/s" : "V/s";
    case Metric::Integral: return q.current ? "C" : q.thermal ? "K*s" : "V*s";
    case Metric::Decibels: return "dB";
    case Metric::UnwrappedPhase:
    case Metric::Phase: return "deg";
    default: return q.signal_unit();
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

long double Meter::Junction::mean_square(double a, double b) const {
    // E[I^2] = E[I]^2 + Var(I). The variance of exp(z) is independent
    // of the subtracted saturation current. For a small normalized span
    // w, expand sinh(w)/w - (sinh(w/2)/(w/2))^2 to retain tiny AC signals.
    const long double m = mean(a,b);
    const long double u = std::lerp(left,right,a), v = std::lerp(left,right,b);
    const long double w = std::abs(u-v)/scale;
    if (w == 0) return m*m;
    const long double high = is*std::exp(std::max(u,v)/scale)/copies;
    long double variance;
    if (w < .1L) {
        const long double x = w*w;
        variance = std::exp(-w)*x*(1.L/12+x*(1.L/180+x*(1.L/6720+x*(1.L/453600+x/47900160))));
    } else {
        const long double avg = -std::expm1(-w)/w;
        variance = -std::expm1(-2*w)/(2*w) - avg*avg;
    }
    return m*m + high*high*variance;
}

double Meter::Junction::derivative(double u, double dt) const {
    const long double z = std::lerp(left,right,u)/static_cast<long double>(scale);
    return is*std::exp(z)*(static_cast<long double>(right)-left)/scale/dt/copies;
}

Meter::~Meter() = default;

// A resistor and a grounded capacitor meeting at an otherwise untouched
// node carry opposite currents into that node. Use the storage change for
// near-cancelling pulse trains. Keep ordinary quadrature as a fallback for
// clipped windows and changes too small to resolve on a biased capacitor.
void Meter::prepare_series() {
    const auto& c = circuit;
    auto requested = [&](const Query& q) {
        return !q.power && q.area() && q.device_current >= 0 && c.devices[q.device_current].kind == Kind::R;
    };
    if (c.opt.analysis != Analysis::Tran || c.prebias ||
        std::none_of(c.queries.begin(),c.queries.end(),requested)) return;
    vector<int> degree(c.nodes);
    Vec grounded(c.nodes);
    for (const auto& d : c.devices) {
        // Only ordinary two-terminal cards. A prebias release can add
        // a current source after constructing this meter.
        if (d.physics || d.model.relay || driven_storage(d) ||
            (d.kind != Kind::R && d.kind != Kind::C && d.kind != Kind::V && d.kind != Kind::I)) return;
        int p = d.pin[0], n = d.pin[1];
        if (p >= 0) ++degree[p];
        if (n >= 0) ++degree[n];
        if (d.kind == Kind::C && (p < 0) != (n < 0)) grounded[std::max(p,n)] = d.value;
    }
    for (size_t j=0; j<c.queries.size(); ++j) {
        const auto& q = c.queries[j];
        if (!requested(q)) continue;
        const auto& r = c.devices[q.device_current];
        auto eligible = [&](int i) { return i >= 0 && degree[i] == 2 && grounded[i] > 0; };
        bool positive = eligible(r.pin[0]);
        if (positive == eligible(r.pin[1])) continue;
        int node = r.pin[positive ? 0 : 1];
        long double scale = positive ? -grounded[node] : grounded[node];
        series.push_back({j,node,scale/q.current_copies});
    }
}

// A small imbalance between large volt-second pulses can be lost to
// interpolation even with compensated quadrature. With a fixed inductance
// matrix, the area is the change of flux linkage, including mutual terms.
void Meter::prepare_flux() {
    const auto& c = circuit;
    auto voltage = [](const Query& q) {
        return q.area() && !q.current && !q.power && !q.thermal && q.index != q.negative;
    };
    if (c.opt.analysis != Analysis::Tran || std::none_of(c.queries.begin(),c.queries.end(),voltage)) return;
    std::map<std::pair<int,int>,int> winding;
    for (int i=0; i<int(c.devices.size()); ++i) {
        const auto& d = c.devices[i];
        if (d.kind != Kind::L || driven_storage(d)) continue;
        auto [it,unique] = winding.emplace(std::minmax(d.pin[0],d.pin[1]),i);
        if (!unique) it->second = -1; // no arbitrary choice between parallel windings
    }
    if (winding.empty()) return;
    // A path of piecewise-linear voltage sources prescribes the drop
    // exactly between knots, even through a floating series ammeter.
    // Its trapezoids can resolve a smaller remainder than a time-discrete
    // current trajectory, especially after many alternating pulses.
    NodeGroups prescribed(c.nodes+1);
    for (const auto& d : c.devices)
        if (d.kind == Kind::V && (d.source.wave == Wave::DC ||
            d.source.wave == Wave::PWL || d.source.wave == Wave::Pulse))
            prescribed.join(d.pin[0]+1,d.pin[1]+1);
    std::map<int,vector<FluxWindow::Term>> mutual;
    for (const auto& d : c.devices) if (d.kind == Kind::K) {
        auto [i,j] = d.windings;
        double m = mutual_inductance(c,d);
        mutual[i].push_back({c.devices[j].branch,m});
        mutual[j].push_back({c.devices[i].branch,m});
    }
    for (size_t j=0; j<c.queries.size(); ++j) {
        const auto& q = c.queries[j];
        if (!voltage(q) || c.offset(q.index,q.negative)) continue;
        auto it = winding.find(std::minmax(q.index,q.negative));
        if (it == winding.end() || it->second < 0) continue;
        const auto& d = c.devices[it->second];
        if (prescribed.find(d.pin[0]+1) == prescribed.find(d.pin[1]+1)) continue;
        auto& window = flux.emplace_back(FluxWindow{j,it->second,mutual[it->second]});
        window.terms.push_back({d.branch,d.value});
    }
}

vector<ContactDrop> contact_drops(const Circuit& c) {
    vector<ContactDrop> probes;
    // A floating zero-volt ammeter extends the same contact drop
    // to its other terminal. Keep the meter current independent.
    NodeGroups shorts(0);
    for (const auto& d : c.devices) if (d.kind == Kind::R && d.branch >= 0) {
        if (shorts.parent.empty()) {
            shorts = NodeGroups(c.nodes+1);
            for (const auto& v : c.devices)
                if (v.kind == Kind::V && v.source.wave == Wave::DC && !v.value)
                    shorts.join(v.pin[0]+1,v.pin[1]+1);
        }
        int a = shorts.find(d.pin[0]+1), b = shorts.find(d.pin[1]+1);
        for (size_t j=0; j<c.queries.size(); ++j) {
            const auto& q = c.queries[j];
            if (q.current || q.negative < 0) continue;
            int p = shorts.find(q.index+1), n = shorts.find(q.negative+1);
            bool forward = a == p && b == n;
            if (!forward && !(a == n && b == p)) continue;
            // A relay changes resistance after the meter is bound.
            probes.push_back({j, &d, forward ? 1. : -1.});
        }
    }
    return probes;
}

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
    for (auto [j,device,sign] : contact_drops(c)) {
        arrivals[j].contact = device;
        arrivals[j].sign = sign;
    }
    results.reserve(last.size());
    for (const auto& q : c.queries) {
        const size_t j = results.size();
        if (q.metric == Metric::Value && q.device_current < 0 && !arrivals[j].contact && !traced[j]) {
            auto [pos,added] = channels.try_emplace({q.index,q.negative},strobes.size());
            if (added) strobes.emplace_back();
            strobes[pos->second].queries.push_back(j);
        } else continuous.push_back(j);
        if (c.opt.analysis == Analysis::Tran && storage_area(c,q)) charge.emplace_back();
        if (c.opt.analysis == Analysis::Tran && q.device_current >= 0 &&
            capacitor_device(c.devices[q.device_current]) && !q.area() && !capacitors)
            capacitors = std::make_unique<CapacitorCurrents>(c,stats);
        if (q.power && c.opt.analysis == Analysis::Tran && !storage_area(c,q)) {
            auto& curve = powers.emplace_back();
            curve.ohmic = c.devices[q.device_current].kind == Kind::R;
            if (c.devices[q.device_current].kind == Kind::D) {
                const auto data = diode_data(c.devices[q.device_current].model,c.opt.temp_c);
                curve.saturation = data.is/q.current_copies;
                curve.scale = data.scale;
            }
        } else if (!q.power && q.device_current >= 0 && c.devices[q.device_current].kind == Kind::D) {
            const auto data = diode_data(c.devices[q.device_current].model,c.opt.temp_c);
            junctions.push_back({data.is,data.scale,q.current_copies});
        }
        Result r{unit(q)};
        if (q.crossing())
            r.status = "no_crossing_in_window";
        if (q.metric == Metric::Settled) {
            r.status = "uncertain_settling";
            settlements.emplace_back();
        }
        if (q.metric == Metric::Fourier) {
            if (spectra.empty()) for (const auto& d : c.devices)
                if (d.source.wave != Wave::DC) spectrum_drives.push_back(&d.source);
            spectra.emplace_back(q.k);
            spectrum_corner = std::min(spectrum_corner,q.from);
        }
        if (q.metric == Metric::Rms && squares.empty()) squares.resize(last.size());
        if (q.metric == Metric::PeakToPeak) {
            if (peaks.empty()) peaks.resize(last.size(),-infinity);
            r.value = infinity;
        }
        if (q.metric == Metric::Min) r.value = infinity;
        if (q.metric == Metric::Max) r.value = -infinity;
        results.push_back(std::move(r));
    }
    prepare_series();
    prepare_flux();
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
        // Only a clipped endpoint with unresolved state affects storage.
        if (storage_area(circuit,q)) {
            const auto& d = circuit.devices[q.device_current];
            auto inside = [&](double t) { return time < t && t < end; };
            if (q.from < q.to && (inside(q.from) || inside(q.to)) &&
                (flux_coil(d) ? exempted[d.branch] != 0 : get(exempted,d.pin[0]) != get(exempted,d.pin[1])))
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
        if (q.when >= 0 || q.metric == Metric::Deriv) {
            arrivals[j].unresolved = true;
            continue;
        }
        if ((q.metric == Metric::Rms || q.metric == Metric::Fourier) && q.from < end && q.to > time)
            results[j].status = "unresolved_jump";
        if (q.metric == Metric::Value && time < q.at && q.at < end)
            results[j].status = "unresolved_jump";
        if (arrivals[j].count >= q.count || q.to < time || end < q.from) continue;
        // An area needs every overlapping segment. A sampled extremum
        // only needs interpolation where its window clips a segment.
        if (q.area()) {
            if (q.from < end && q.to > time && q.from < q.to) {
                // A complete SDIRK interval needs no interpolation. Its
                // weights are valid for solved quantities, not device laws.
                auto& interval = arrivals[j];
                interval.unresolved = true;
                interval.stage_mean = infinity;
                if (!mean.empty() && q.from <= time && end <= q.to) {
                    if (q.device_current < 0)
                        interval.stage_mean = read(mean,q) + circuit.offset(q.index,q.negative);
                    else if (dc_source_power(circuit,q))
                        interval.stage_mean = dc_source_voltage(circuit,q)*mean[q.index]/q.current_copies;
                }
            }
            continue;
        }
        if (q.metric == Metric::Min || q.metric == Metric::Max || q.metric == Metric::PeakToPeak) {
            if ((q.power && q.from < end && q.to > time) ||
                (time < q.from && q.from < end) || (time < q.to && q.to < end))
                results[j].status = "unresolved_jump";
            continue;
        }
        // For a nonlinear current the voltage increment is insufficient.
        // Test the actual current at the next accepted endpoint.
        if (!q.crossing()) continue;
        if (q.device_current >= 0) {
            arrivals[j].unresolved = true;
            continue;
        }
        double delta = read(exempted,q);
        bool rise = q.metric != Metric::Fall && last[j] < q.level && last[j]+delta >= q.level;
        bool fall = q.metric != Metric::Rise && last[j] > q.level && last[j]+delta <= q.level;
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
        const auto& drop=arrivals[group.queries[group.next]].drop;
        const double y = drop ? *drop+circuit.offset(probe.index,probe.negative)
                              : read_probe(circuit,probe,x,t);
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
    // Never fit one polynomial across an independent drive's corner.
    // Share the breakpoint lookup across all requested harmonics.
    if (t > spectrum_corner) {
        spectrum_corner = infinity;
        for (auto source : spectrum_drives)
            spectrum_corner = std::min(spectrum_corner,source->next(begin));
    }
    size_t settling = 0, stored = 0, diode = 0, watts = 0, spectrum = 0;
    for (size_t j : continuous) {
        const auto& q = circuit.queries[j];
        auto& r = results[j];
        const double a = std::max(begin, q.from), b = std::min(t, q.to);
        if (storage_area(circuit,q)) {
            const auto& d = circuit.devices[q.device_current];
            if (capacitors || flux_coil(d)) last[j] = read_probe(circuit,q,x,t,nullptr,capacitors.get());
            auto& window = charge[stored++];
            long double state = flux_coil(d) ? x[d.branch] :
                                static_cast<long double>(get(x,d.pin[0])) - get(x,d.pin[1]);
            auto at = [&](double s) {
                if (s == t) return state;
                return std::lerp(window.previous,state,(s-begin)/(t-begin));
            };
            if (b > a) {
                ++r.sampling[0].segments;
                if (a == q.from) window.start = at(a);
                if (b == q.to) {
                    const long double u = window.start, v = at(b);
                    // Fixed capacitors can straddle two shifted domains.
                    // Charge uses the local change, work uses physical voltage.
                    long double mean = d.value*(q.power ?
                        (u+v)/2 + circuit.power_offset(q.device_current) : 1);
                    if (d.physics && d.physics->constitutive) {
                        long double area = q.power ? constitutive_work(d,u,v)
                                                   : constitutive_change(d,u,v,v-u);
                        r.value = area/q.current_copies/(q.metric == Metric::Avg ? q.to-q.from : 1);
                        window.previous = state;
                        continue;
                    }
                    if (voltage_cap(d)) {
                        // Factor the charge difference by v-u to retain small
                        // changes at high bias. C is differential capacitance.
                        const auto& p = d.physics->params;
                        // Electrical work integrates V dQ, not Q dV.
                        const long double second = (u*u+u*v+v*v)/3;
                        mean = q.power ? p[0]*((u+v)/2 + p[1]*second + p[2]*(u+v)*(u*u+v*v)/4)
                                       : p[0]*(1 + p[1]*(u+v)/2 + p[2]*second);
                    }
                    r.value = mean*(v-u)/q.current_copies/(q.metric == Metric::Avg ? q.to-q.from : 1);
                }
            }
            window.previous = state;
            continue;
        }
        double y;
        PowerCurve* power = nullptr;
        if (q.power && circuit.opt.analysis == Analysis::Tran) {
            power = &powers[watts++];
            PowerPoint point;
            if (auto drop=arrivals[j].drop) {
                point.v[0]=*drop+circuit.power_offset(q.device_current);
                point.i[0]=*drop/circuit.devices[q.device_current].value/q.current_copies;
            } else point=power_point(circuit,q,x,t,nullptr,capacitors.get(),mos);
            power->left = std::exchange(power->right,point);
            if (time < 0) power->left = power->right;
            y = power->right.watts();
            if (!std::isfinite(y)) throw Error("E_TRACE", "Nonfinite power sample for " + q.name);
        } else if (auto drop=arrivals[j].drop) {
            y=q.current ? *drop/circuit.devices[q.device_current].value/q.current_copies
                        : *drop+circuit.offset(q.index,q.negative);
            if (!std::isfinite(y)) throw Error("E_TRACE", "Nonfinite sample for " + q.name);
        } else if (auto contact = arrivals[j].contact) {
            y = arrivals[j].sign * contact->value * x[contact->branch] + circuit.offset(q.index,q.negative);
            if (!std::isfinite(y)) throw Error("E_TRACE", "Nonfinite sample for " + q.name);
        } else if (mos && q.device_current >= 0 && mos_drain(circuit.devices[q.device_current])) {
            y = mos->current(circuit.devices[q.device_current])[0]/q.current_copies;
            if (!std::isfinite(y)) throw Error("E_TRACE", "Nonfinite drain sample for " + q.name);
        } else y = read_probe(circuit,q,x,t,nullptr,capacitors.get());
        Junction* junction = nullptr;
        if (!q.power && q.device_current >= 0 && circuit.devices[q.device_current].kind == Kind::D) {
            junction = &junctions[diode++];
            const auto& pin = circuit.devices[q.device_current].pin;
            junction->left = std::exchange(junction->right,get(x,pin[0])-get(x,pin[1]));
        }
        auto roundoff = [&] {
            if (power) return power_guard(circuit,q,x,power->right);
            if (q.device_current >= 0)
                return current_roundoff(circuit,circuit.devices[q.device_current],x,y,q.current_copies);
            return 8 * std::numeric_limits<double>::epsilon() *
                   (std::abs(get(x,q.index)) + std::abs(get(x,q.negative)) +
                    std::abs(circuit.offset(q.index,q.negative)));
        };
        const double prev = time < 0 ? y : last[j];
        last[j] = y;
        if (q.metric == Metric::Fourier) {
            spectra[spectrum++].segment(q,r,begin,t,prev,y,spectrum_corner);
            continue;
        }
        if (q.metric == Metric::Settled) {
            settlements[settling++].segment(circuit.opt,q,r,begin,t,prev,y,roundoff(),jump,junction,power);
            continue;
        }

        auto interpolate = [&](double u) {
            if (power) return double(power->at(u));
            return junction ? junction->at(u) : std::lerp(prev,y,u);
        };
        auto at = [&](double s) {
            return s == t ? y : interpolate((s-begin)/(t-begin));
        };
        if (q.metric == Metric::Value) {
            // A point exactly at a corner keeps its accepted left limit.
            if (time < q.at && q.at <= t) {
                r.value = at(q.at);
                r.sampling[0] = {begin, t};
            }
            continue;
        }
        if (q.when >= 0 || q.metric == Metric::Deriv) {
            // The trigger precedes the observation. Capture the
            // original bracket now, even if confirmation needs a later sample.
            const bool gap = std::exchange(arrivals[j].unresolved,false);
            if (r.sampling[0].begin >= 0) continue;
            double u;
            if (q.when >= 0) {
                if (results[q.when].sampling[0].begin < 0) continue;
                u = arrivals[q.when].fraction;
            } else {
                // Arriving secant at a knot, departing secant at time zero.
                if (begin == t || q.at > t || q.at < begin) continue;
                u = (q.at - begin)/(t - begin);
            }
            r.sampling[0] = {begin,t};
            if (q.metric == Metric::Deriv) {
                if (gap || jump) r.status = "unresolved_jump";
                else if (power) r.value = power->derivative(u)/(t-begin);
                else r.value = junction ? junction->derivative(u,t-begin)
                    : (static_cast<long double>(y)-prev)/(t-begin);
            } else if ((gap && u != 0 && u != 1) || (jump && prev != y)) {
                r.status = "unresolved_jump";
            } else r.value = interpolate(u);
            continue;
        }
        if (q.crossing()) {
            auto& edge = arrivals[j];
            if (r.status == "uncertain_crossing" || (!edge.pending && edge.count >= q.count)) continue;
            const bool gap = std::exchange(edge.unresolved,false);
            if (gap && power && a <= b && edge.count < q.count) {
                // Even equal endpoint powers can conceal two arrivals.
                r.status = "uncertain_crossing";
                continue;
            }
            auto margin = [&] {
                return (power ? 0 : circuit.opt.atol * (q.current ? 1e-3 : 1)) +
                       circuit.opt.rtol * std::abs(q.level) + roundoff();
            };
            // Power can leave and re-enter a safe range in one step.
            // Keep fractions relative to the original sample bracket so
            // FIND/DERIV WHEN and the confirmation time remain meaningful.
            auto portion = [&](double lo, double hi, double left, double right) {
                // L-stable integration can alternate across a limiting
                // value. Wait for evidence beyond a small overshoot.
                if (edge.pending) {
                    double offset = edge.rising ? right - q.level : q.level - right;
                    if (offset < 0) {
                        r.status = "uncertain_crossing";
                        return;
                    }
                    if (offset <= margin()) return;
                    edge.pending = false;
                    if (edge.count == q.count) {
                        r.status = "ok";
                        r.confirmed_at = t;
                    }
                }
                if (a > b || edge.count >= q.count) return;
                // Test direction before clipping to the closed window.
                bool rise = q.metric != Metric::Fall && left < q.level && right >= q.level;
                bool fall = q.metric != Metric::Rise && left > q.level && right <= q.level;
                if (!rise && !fall) return;
                if (gap && (edge.count+1 == q.count || q.from > begin || q.to < t)) {
                    r.status = "uncertain_crossing";
                    return;
                }
                double fraction = hi;
                if (power) {
                    // A fully included earlier arrival needs only the ordinal.
                    bool count_only = edge.count+1 < q.count && a == begin && b == t;
                    if (q.level != right && !jump && !count_only)
                        fraction = power->contact(q.level,lo,hi,rise);
                } else {
                    // Check physical reachability first. A finite reverse
                    // bias can round to -Is without reaching the asymptote.
                    double u = junction ? junction->contact(q.level) :
                        (static_cast<long double>(q.level)-left)/(static_cast<long double>(right)-left);
                    if (u == infinity) return;
                    if (q.level != right) fraction = std::clamp(u,0.,1.);
                }
                const double event = std::lerp(begin,t,fraction);
                if (event < a || event > b) return;
                const double limit = margin();
                edge.rising = rise;
                edge.fraction = fraction;
                edge.pending = !jump && std::abs(right - q.level) <= limit &&
                               std::abs(left - q.level) <= 4 * limit;
                if (++edge.count == q.count) {
                    r.value = event;
                    r.sampling[0] = {begin, t};
                    if (!edge.pending) {
                        r.status = "ok";
                        r.confirmed_at = t;
                    }
                }
            };
            double split = power && !jump ? power->turn() : infinity;
            // A nominal maximum at the accepted endpoint can land just
            // beyond it after rounding, losing a grazing arrival entirely.
            // Only fold a stationary endpoint into the uncertainty check
            // when its residual slope is below the power roundoff scale.
            if (split > 1 && split < 2 && !power->ohmic && !power->saturation &&
                std::abs(power->derivative(1)) <= 16*std::numeric_limits<double>::epsilon() *
                                                 std::max(std::abs(prev),std::abs(y)))
                split = 1;
            if (split > 0 && split <= 1) {
                const double turn = split == 1 ? y : power->extremum(split);
                const double vertex = std::lerp(begin,t,split);
                // A grazing turn can move either side of the limit, losing
                // both arrivals. Keep a close call distinct from a miss.
                // Ohm and Shockley reach zero at either polarity reversal.
                if (vertex >= a && vertex <= b && !(power->ohmic || power->saturation) &&
                    std::abs(turn-q.level) <= margin()) {
                    r.status = "uncertain_crossing";
                    continue;
                }
                portion(0,split,prev,turn);
                if (split < 1 && r.status != "uncertain_crossing") portion(split,1,turn,y);
            } else portion(0,1,prev,y);
            continue;
        }
        if (a > b) continue;
        // A window ending at the corner does not extend to the right.
        if (time >= 0 && b == begin && (!jump || q.to == begin)) continue;
        const double ya = at(a), yb = at(b);
        double low = std::min(ya,yb), high = std::max(ya,yb), turn = -1;
        if (power && b > a && (q.metric == Metric::Min || q.metric == Metric::Max || q.metric == Metric::PeakToPeak)) {
            const double u = power->turn();
            if (u > (a-begin)/(t-begin) && u < (b-begin)/(t-begin)) {
                const double interior = power->extremum(u);
                low = std::min(low,interior);
                high = std::max(high,interior);
                turn = std::lerp(begin,t,u);
            }
        }
        switch (q.metric) {
        case Metric::PeakToPeak: {
            if (low < r.value) {
                r.value = low;
                r.sampling[0] = {begin,t};
            }
            if (high > peaks[j]) {
                peaks[j] = high;
                r.sampling[1] = {begin,t};
            }
            break;
        }
        case Metric::Rms: {
            if (b <= a || r.status != "ok") break;
            // Squaring the endpoints then taking a trapezoid overstates
            // the power of a single 0 -> 1 ramp by 50 percent.
            const long double mid = (static_cast<long double>(ya)+yb)/2;
            const long double delta = static_cast<long double>(yb)-ya;
            const long double mean = power ? power->mean((a-begin)/(t-begin),(b-begin)/(t-begin),true) :
                junction ? junction->mean_square((a-begin)/(t-begin),(b-begin)/(t-begin)) : mid*mid + delta*delta/12;
            squares[j] += (b-a)*mean;
            ++r.sampling[0].segments;
            break;
        }
        case Metric::Min: case Metric::Max: {
            const double value = q.metric == Metric::Min ? low : high;
            // Prefer the segment leaving a winning initial sample only
            // if the departing value also wins. After a jump at the left
            // boundary a later tie must preserve the arriving limit.
            if ((q.metric == Metric::Min ? value < r.value : value > r.value) ||
                (value == r.value && value == ya && a == q.from && b > a)) {
                r.value = value;
                r.extremum_at = value == ya ? a : value == yb ? b : turn;
                r.sampling[0] = {begin, t};
            }
            break;
        }
        case Metric::Avg: case Metric::Integral: {
            if (r.status != "ok") break;
            if (b > a) ++r.sampling[0].segments;
            // Neumaier compensation preserves small signed contributions
            // between much larger charge and discharge pulses.
            double mean = power && b > a ? power->mean((a-begin)/(t-begin),(b-begin)/(t-begin)) :
                junction && b > a ? junction->mean((a-begin)/(t-begin),(b-begin)/(t-begin)) : std::midpoint(ya,yb);
            bool gap = std::exchange(arrivals[j].unresolved,false);
            if (mos && !q.power && q.device_current >= 0 && mos_drain(circuit.devices[q.device_current]) &&
                a == begin && b == t && b > a) {
                mean = mos->mean(circuit.devices[q.device_current])/q.current_copies;
                if (gap) ++r.jump_quadratures;
            } else if (mean_currents && q.current && !q.power && b > a) {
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
            const double area = q.metric == Metric::Avg ?
                static_cast<long double>(b-a)*mean/(q.to-q.from) : (b-a)*mean;
            const double sum = r.value + area;
            compensation[j] += std::abs(r.value) >= std::abs(area)
                             ? (r.value - sum) + area : (area - sum) + r.value;
            r.value = sum;
            break;
        }
        default: throw Error("E_TRACE", "Unexpected time-domain operation for " + q.name);
        }
    }
    for (auto& w : flux) {
        const auto& q = circuit.queries[w.query];
        if (t < q.from || t > q.to) continue;
        double voltage = std::abs(read(x,q));
        if (!jump) {
            for (auto& term : w.terms) {
                double current = x[term.branch];
                if (t == q.from) term.start = current;
                if (t == q.to) term.end = current;
                w.current_scale += std::abs(static_cast<long double>(term.coefficient)*current);
            }
            if (t > q.from)
                w.voltage_area += (t-begin)*std::midpoint(voltage,w.previous_voltage);
        }
        w.previous_voltage = voltage;
    }
    if (!jump) for (auto& s : series) {
        const auto& q = circuit.queries[s.query];
        if (t == q.from) s.start = x[s.node];
        if (t == q.to) s.end = x[s.node];
    }
    time = t;
}

Results Meter::finish() const {
    if (time != circuit.opt.stop)
        throw Error("E_TRACE", "Missing final sample at the requested stop time.");
    Results out = results;
    size_t spectrum = 0;
    for (size_t j = 0; j < out.size(); ++j) {
        const auto& q = circuit.queries[j];
        if (arrivals[j].pending) out[j].status = "uncertain_crossing";
        if (q.when >= 0) {
            const auto& event = out[q.when];
            if (event.status != "ok") out[j].status = event.status;
            else if (out[j].status == "ok") out[j].confirmed_at = event.confirmed_at;
        }
        if (q.metric == Metric::Fourier) spectra[spectrum++].finish(out[j],circuit.opt.rtol);
        if (q.metric == Metric::Rms) out[j].value = std::sqrt(squares[j]/(q.to-q.from));
        if (q.metric == Metric::PeakToPeak) out[j].value = peaks[j]-out[j].value;
        out[j].value += compensation[j];
        if (!std::isfinite(out[j].value))
            throw Error("E_TRACE", "Nonfinite result for " + circuit.queries[j].name);
    }
    for (const auto& s : series) {
        if (!std::isfinite(s.start) || !std::isfinite(s.end)) continue;
        const long double delta = static_cast<long double>(s.end)-s.start;
        const double scale = std::max(std::abs(s.end),std::abs(s.start));
        if (std::abs(delta) <= 64*std::numeric_limits<double>::epsilon()*scale) continue;
        const auto& q = circuit.queries[s.query];
        double value = s.scale*delta/(q.metric == Metric::Avg ? q.to-q.from : 1);
        if (!std::isfinite(value)) continue;
        out[s.query].value = value;
        out[s.query].sampling = {{{q.from,q.from},{q.to,q.to}}};
    }
    for (const auto& w : flux) {
        auto& result = out[w.query];
        const auto& q = circuit.queries[w.query];
        // Use only actual endpoints. Keep sampled quadrature for clipped
        // windows or unresolved subtraction on top of a large DC bias.
        if (result.status != "ok" || !std::isfinite(w.terms.front().start) ||
            !std::isfinite(w.terms.front().end)) continue;
        long double delta = 0;
        for (auto& term : w.terms)
            delta += term.coefficient*(static_cast<long double>(term.end)-term.start);
        // Even a large endpoint difference can consist of thousands
        // of one-ulp increments, all rounded in the same direction.
        // Compare accumulated roundoff with both the net change and
        // the unsigned volt-seconds available for cancellation.
        long double noise = std::numeric_limits<double>::epsilon()*w.current_scale;
        if (std::abs(delta) <= 64*noise || noise >= circuit.opt.rtol*w.voltage_area) continue;
        if (q.index != circuit.devices[w.winding].pin[0]) delta = -delta;
        double value = delta/(q.metric == Metric::Avg ? q.to-q.from : 1);
        if (!std::isfinite(value)) continue;
        result.value = value;
        result.sampling = {{{q.from,q.from},{q.to,q.to}}};
        result.jump_quadratures = 0;
        result.flux_winding = w.winding;
    }
    return out;
}
} // namespace mirch
