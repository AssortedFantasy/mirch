#include "switches.hpp"
#include "dc_failure.hpp"
#include "linear.hpp"
#include "magnetics.hpp"
#include "node_groups.hpp"
#include "behavior_events.hpp"
#include "simulate.hpp"
#include "storage.hpp"
#include "junction_diode.hpp"
#include <map>
#include <set>
#include "transient_feedback.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <sstream>

namespace mirch {

namespace {
string where(double t) {
    std::ostringstream out;
    out << " at " << std::setprecision(17) << t << " s";
    return out.str();
}

// Holding every winding current removes the voltage reference of a
// two-terminal network fed only by windings. Its aggregate KCL is redundant.
// Choose a temporary origin there and recover the physical common mode
// from differentiated KCL and V = L i' after solving all other rows.
Vec winding_event(Circuit& held, Stats& stats, Vec& rates, const Vec& left) {
    NodeGroups islands(held.nodes+1);
    for (const auto& d : held.devices) {
        // Internal branch currents cancel when summing KCL, including
        // diode displacement current. A junction's private vj is a
        // difference, not a terminal to shift with the common mode.
        if (d.kind==Kind::C || d.kind==Kind::R || d.kind==Kind::V ||
            d.kind==Kind::D || junction_diode(d)) islands.join(d.pin[0]+1,d.pin[1]+1);
        else if (d.kind!=Kind::L && d.kind!=Kind::K) {
            if (d.physics) return {};
            for (int i : d.pin) if (i>=0 && i<held.nodes) islands.join(i+1,0);
        }
    }
    const int size=held.size();
    vector<int> row(held.nodes+1,-1);
    for (const auto& d : held.devices) if (d.kind==Kind::L)
        for (int i : {d.pin[0],d.pin[1]}) {
            int root=islands.find(i+1);
            if (root) row[root]=0;
        }
    for (int i=1; i<=held.nodes; ++i) if (row[i]>=0) {
        row[i]=held.size()-size;
        auto& ref=held.devices.emplace_back();
        ref.name="winding reference at "+held.names[i-1];
        ref.kind=Kind::V;
        ref.pin[0]=i-1;
        ref.branch=held.size();
        held.names.push_back(ref.name);
        rates.push_back(0);
    }
    if (held.size()==size) return {};
    Vec start=left;
    start.resize(held.size());
    Vec x=initial_with_rates(held,stats,rates,start);
    Vec rhs(held.size()-size);
    for (int i=1; i<=held.nodes; ++i) row[i]=row[islands.find(i)];
    // Keep the current slopes of the complete coupled group, including
    // any winding with both ends outside the island.
    NodeGroups group(held.devices.size());
    for (const auto& d : held.devices) if (d.kind==Kind::K && d.value)
        group.join(d.windings[0],d.windings[1]);
    vector<bool> active(held.devices.size());
    Vec scale(rhs.size());
    for (int i=0; i<int(held.devices.size()); ++i) {
        const auto& d=held.devices[i];
        if (d.kind!=Kind::L) continue;
        int a=row[d.pin[0]+1], b=row[d.pin[1]+1];
        if (a==b) continue;
        active[group.find(i)]=true;
        for (int r : {a,b}) if (r>=0) scale[r]+=std::abs(x[d.branch]);
    }
    for (int i=0; i<int(rhs.size()); ++i)
        if (!(std::abs(x[size+i]) <= 1e-3*held.opt.atol + held.opt.rtol*scale[i]))
            throw Error("E_SWITCH",held.names[size+i]+" would require an impulse. Check winding currents.");
    Entries matrix;
    vector<int> slope(held.devices.size(),-1);
    for (int i=0; i<int(held.devices.size()); ++i) {
        const auto& d=held.devices[i];
        if (d.kind!=Kind::L || !active[group.find(i)]) continue;
        int j=slope[i]=int(rhs.size());
        int p=d.pin[0], n=d.pin[1];
        rhs.push_back(get(x,n)-get(x,p));
        matrix.push_back({j,j,-d.value});
        for (auto [r,sign] : {std::pair{row[p+1],1.},std::pair{row[n+1],-1.}}) if (r>=0) {
            matrix.push_back({r,j,sign});
            matrix.push_back({j,r,sign});
        }
    }
    for (const auto& d : held.devices) if (d.kind==Kind::K && d.value) {
        int i=slope[d.windings[0]], j=slope[d.windings[1]];
        if (i<0) continue;
        double m=mutual_inductance(held,d);
        matrix.push_back({i,j,-m});
        matrix.push_back({j,i,-m});
    }
    Linear{}.solve(matrix,rhs,stats);
    for (int i=0; i<held.nodes; ++i) if (row[i+1]>=0) x[i]+=rhs[row[i+1]];
    x.resize(size);
    return x;
}
} // namespace

// Re-impose the arriving storage state, with the new conductances,
// while solving for free node voltages and all instantaneous currents.
// In particular an inductor may change voltage but cannot change flux.
Vec project_event(const Circuit& c, const Vec& left, double t, Stats& stats,
                  std::span<const BehaviorRate> prescribed) try {
    Circuit held = c;
    held.opt.given = true;
    Vec rates(c.size());
    for (size_t i=0; i<c.devices.size(); ++i) {
        const Device& old = c.devices[i];
        Device& d = held.devices[i];
        if (moving_storage(d))
            throw Error("E_SWITCH",d.name + " has time-dependent storage at an event.");
        if (d.physics && d.physics->reads_time) {
            // The instantaneous storage-constrained solve runs at local
            // t=0. Evaluate the same behavioral clock as the trajectory.
            d.physics = std::make_shared<PhysicsDeviceData>(*d.physics);
            d.physics->params.at(d.physics->model->find_param("__time_origin")) = t;
        }
        if (d.kind == Kind::V || d.kind == Kind::I) {
            d.value = old.source.at(t,old.value);
            if (d.kind == Kind::V) rates[d.branch] = old.source.right_slope(t);
            d.source = {};
        } else if (capacitor_device(d)) {
            d.ic = get(left,d.pin[0]) - get(left,d.pin[1]);
        } else if (d.kind == Kind::L || nonlinear_coil(d)) {
            d.ic = left[d.branch];
            if (nonlinear_coil(d)) {
                // The strictly increasing flux law makes i an equivalent
                // constraint. The initial solve replaces the whole KVL row.
                d.kind = Kind::L;
                d.value = flux_coil(old) ? constitutive_slope(old,d.ic) : old.physics->params[0];
                d.physics.reset();
            }
        } else if ((d.kind == Kind::NMOS || d.kind == Kind::PMOS) && d.model.level == 1) {
            d.model.cgs = d.model.cgd = 0;
            for (auto [k,cap] : {std::pair{2,old.model.cgs}, std::pair{0,old.model.cgd}}) {
                if (!cap) continue;
                auto& extra = held.devices.emplace_back();
                extra.kind = Kind::C;
                extra.name = old.name + (k ? ".cgs" : ".cgd");
                extra.value = cap;
                extra.pin = {old.pin[1],old.pin[k],-1,-1};
                extra.ic = get(left,extra.pin[0]) - get(left,extra.pin[1]);
            }
        }
    }
    // The instantaneous solve has no time axis. Impose the right
    // derivative with a current in each prescribed z = rate row.
    for (const auto& r : prescribed) {
        auto& d = held.devices.emplace_back();
        d.kind = Kind::I;
        d.pin = {-1,r.row,-1,-1};
        d.value = r.at(t,true);
    }
    try {
        return initial_with_rates(held,stats,rates,left);
    } catch (const Error& e) {
        if (e.code!="E_SINGULAR") throw;
        Vec x=winding_event(held,stats,rates,left);
        if (x.empty()) throw;
        return x;
    }
} catch (const Error& e) {
    // Both scheduled and localized transitions solve this frozen
    // circuit at a local time of zero. Restore the trajectory clock.
    if (e.dc) e.dc->projection_time = t;
    throw Error(e.code,"Transient" + where(t) + ". " + e.what(),e.dc);
}

bool has_switches(const Circuit& c) {
    return std::any_of(c.devices.begin(),c.devices.end(),[](const Device& d) {
        return d.kind == Kind::Switch;
    });
}

Switches::Switches(const Circuit& c, bool delayed) : network(c) {
    if ((!delayed && has_line(c)) || c.prebias)
        throw Error("E_SWITCH", "Use an operating point or delayed transient without prebias.");
    for (size_t i=0; i<c.devices.size(); ++i) {
        Device& d = network.devices[i];
        if (d.kind == Kind::Switch) {
            Gate g{i,d.control >= 0 ? d.control : d.pin[2],d.control >= 0 ? -1 : d.pin[3],false};
            d.kind = Kind::R;
            d.control = d.pin[2] = d.pin[3] = -1;
            set(g,d.ic != 0);
            gates.push_back(g);
        } else if (c.opt.analysis == Analysis::Tran && moving_storage(d))
            throw Error("E_SWITCH", d.name + " has time-dependent storage at a switch event.");
    }
}

void Switches::set(Gate& g, bool on) {
    g.on = on;
    auto& d = network.devices[g.index];
    d.value = on ? d.model.relay->ron : d.model.relay->roff;
}

// Simultaneous transitions use the same solved control vector. Re-solve
// before examining any induced transitions. A repeated state vector means
// that this iteration cannot find a self-consistent operating point.
bool Switches::settle(Vec& x, double t, Stats& stats, DCNodes* dc, bool given) {
    vector<vector<bool>> tried;
    Vec left;
    for (;;) {
        vector<bool> before;
        const Device* changed = nullptr;
        for (auto& g : gates) {
            const auto& d = network.devices[g.index];
            const auto& sw = *d.model.relay;
            const double v = dc && !dc->v.empty() && !sw.current ? dc->drop(g.p,g.n) : g.read(x);
            if (g.on ? v >= sw.lower : v <= sw.upper) continue;
            if (!changed) for (const auto& other : gates) before.push_back(other.on);
            changed = &d;
            set(g,!g.on);
        }
        if (!changed) return !tried.empty();
        if (tried.size() >= 128 || std::find(tried.begin(),tried.end(),before) != tried.end())
            throw Error("E_SWITCH", changed->name + where(t) +
                " failed to settle. Check feedback, hysteresis and the initial state.");
        if (!dc && !given && tried.empty()) left = x;
        tried.push_back(std::move(before));
        try {
            if (dc) {
                dc->v.clear();
                x = op_refined(network,stats,*dc);
            } else if (given) x = initial(network,stats);
            else x = project_event(network,left,t,stats);
        } catch (const Error& e) {
            string when = dc || given ? where(t) : "";
            throw Error(e.code, changed->name + " switched" + when + ". " + e.what(), e.dc);
        }
    }
}

Vec Switches::start(Stats& stats, DCNodes* dc) {
    DCNodes scratch;
    if (!dc && !network.opt.given) dc = &scratch;
    Vec x = dc ? op_refined(network,stats,*dc) : initial(network,stats);
    settle(x,0,stats,dc,!dc);
    if (network.opt.analysis == Analysis::TF) for (const auto& g : gates) {
        const auto& d = network.devices[g.index];
        const auto& sw = *d.model.relay;
        double v = dc && !dc->v.empty() && !sw.current ? dc->drop(g.p,g.n) : g.read(x);
        if (v == (g.on ? sw.lower : sw.upper))
            throw Error("E_SWITCH", d.name + " is on its switching boundary. Move the bias before .tf.");
    }
    if (dc == &scratch && !scratch.v.empty()) return transient_bias(network,stats);
    return x;
}

// A prescribed control is affine between successive source corners.
// Locate its strict threshold crossing independently of the solver grid.
// This includes floating voltage drives and either terminal orientation.
bool Switches::affine_controls() {
    prescribed.clear();
    std::map<std::pair<int,int>,Drive> sources;
    for (const auto& d : network.devices) {
        if (d.kind != Kind::V || (d.source.wave != Wave::DC &&
            d.source.wave != Wave::Pulse && d.source.wave != Wave::PWL)) continue;
        sources[{d.pin[0],d.pin[1]}] = {&d,1};
        sources[{d.pin[1],d.pin[0]}] = {&d,-1};
    }
    for (const auto& g : gates) {
        if (network.devices[g.index].model.relay->current) return false;
        auto it = sources.find({g.p,g.n});
        if (it == sources.end()) return false;
        prescribed.push_back(it->second);
    }
    return true;
}

double Switches::schedule(double t, double end) {
    departing.clear();
    double target = end;
    for (size_t i=0; i<gates.size(); ++i) {
        const auto& g = gates[i];
        auto [d,sign] = prescribed[i];
        const auto& sw = *network.devices[g.index].model.relay;
        auto distance = [&](double time) {
            double v = sign*d->source.at(time,d->value);
            return g.on ? sw.lower-v : v-sw.upper;
        };
        double a = distance(t), z = distance(end);
        if (z <= 0) continue;
        double edge = a >= 0 ? t : std::lerp(t,end,-a/(z-a));
        if (edge > target) continue;
        if (edge < target) departing.clear();
        departing.push_back(i);
        target = edge;
    }
    return target;
}

bool Switches::advance(double t, double& end) {
    // A ramp leaving a threshold at a source corner may trigger an
    // immediate transition. Combine it with any arriving transitions
    // before projecting once. A touch without crossing leaves the latch.
    bool changed = false;
    for (int pass=0; pass<2; ++pass) {
        for (size_t i : departing) {
            set(gates[i],!gates[i].on);
            changed = true;
        }
        double next = schedule(t,end);
        if (next > t) {
            end = next;
            return changed;
        }
    }
    throw Error("E_SWITCH","Cannot separate switch transitions" + where(t) + ".");
}

// A winding and dissipative junction storage can exchange energy on a
// much faster scale than the gate period. Exclude free tanks, active
// feedback and arbitrary device laws from this integration policy.
bool Switches::rectifier(bool dispatch) const {
    if (network.opt.rtol>1e-5) return false;
    if (std::none_of(prescribed.begin(), prescribed.end(), [](const Drive& d) {
            return d.device->source.wave != Wave::DC;
        })) return false;
    bool winding=false, junction=false, contacted=false;
    for (const auto& d : network.devices) {
        switch (d.kind) {
        case Kind::V: case Kind::I: case Kind::R: case Kind::C:
        case Kind::D: case Kind::K: break;
        case Kind::L: winding=true; break;
        case Kind::Physics:
            if (!junction_diode(d)) return false;
            if (junction_resistance(d,network.opt.temp_c+273.15)>0) {
                contacted=true;
                junction |= junction_storage(d);
            }
            break;
        default: return false;
        }
    }
    if (!winding) return false;
    if (junction && !network.opt.given) return true;
    // A shunt across every switch makes its voltage a continuous
    // storage coordinate even at an ideal commutation. Resolve the
    // initial energy and the rapid Ron*C decay with ordinary BDF.
    // Keep the special high-order rectifier stencil out of this path.
    if (!dispatch || !contacted) return false;
    std::set<std::pair<int,int>> capacitors;
    for (const auto& d : network.devices) {
        if (d.kind==Kind::C && d.value>0 && d.pin[0]!=d.pin[1])
            capacitors.insert(std::minmax(d.pin[0],d.pin[1]));
        if (d.kind==Kind::I && d.source.wave!=Wave::DC) return false;
    }
    return std::ranges::all_of(gates,[&](const Gate& g) {
        const auto& d=network.devices[g.index];
        return capacitors.contains(std::minmax(d.pin[0],d.pin[1]));
    });
}

Vec Switches::line_start(Circuit dc, Stats& stats) {
    // DC-only branch unknowns must never become observable in a trace.
    // Gate indices survive the replacement of each T and appended F row.
    std::swap(network,dc);
    Vec x = start(stats);
    std::swap(network,dc);
    for (auto& g : gates) set(g,g.on);
    return x;
}

bool Switches::update(Vec& x, double t, Stats& stats) {
    bool received = receive && receive(t);
    if (!received && departing.empty()) return settle(x,t,stats,nullptr,false);
    for (size_t i : departing) set(gates[i],!gates[i].on);
    departing.clear();
    x = project_event(network,x,t,stats);
    settle(x,t,stats,nullptr,false);
    return true;
}

double Switches::boundary(const Vec& x, const Vec& first, const Vec& last, bool absolute,
                          double t, double end) {
    departing.clear();
    double target = end;
    for (const auto& g : gates) {
        const auto& sw = *network.devices[g.index].model.relay;
        const double start = g.read(x);
        const double mid = absolute ? g.read(first) : start + g.read(first);
        const double finish = absolute ? g.read(last) : start + g.read(last);
        auto distance = [&](double v) { return g.on ? sw.lower-v : v-sw.upper; };
        const double a = distance(start), b = distance(mid), z = distance(finish);
        constexpr double gamma = sdirk::gamma;
        const double bulge = (b-std::lerp(a,z,gamma))/(gamma*(1-gamma));
        if (z <= 0 && b <= 0) {
            // A narrow pulse can hide between two samples on the same
            // side of a threshold. Fit the stage and endpoints with a
            // quadratic. Probe any interior maximum within one stage
            // defect of switching. Only a fresh solve can latch it.
            if (!(bulge > std::abs(z-a))) continue;
            const double u = .5*(1+(z-a)/bulge);
            const double peak = a + bulge*u*u;
            const double round = 32*std::numeric_limits<double>::epsilon() *
                                 std::max({std::abs(start),std::abs(mid),std::abs(finish)});
            const double defect = gamma*(1-gamma)*bulge;
            if (defect <= round || peak < -defect) continue;
            // If the candidate lies beyond the inner stage, approach
            // from the left. A slightly late estimate could otherwise
            // skip the entire pulse when the next step starts.
            const double probe = std::lerp(t,end,u > gamma ? .5*u : u);
            if (probe > t) target = std::min(target,probe);
            continue;
        }
        const double slope = z-a+bulge;
        if (a >= 0 && b >= 0 && slope >= 0) {
            departing.push_back(&g-gates.data());
            target = t;
            continue;
        }
        // Near grazing incidence, secants can advance by only a few
        // ulps or barely retreat from a peak. Use the increasing root
        // of a+slope*u-bulge*u², avoiding cancellation in both cases.
        double fraction = b > 0 ? gamma*(-a/(b-a)) : std::lerp(gamma,1.,-b/(z-b));
        const double disc = slope*slope + 4*bulge*a;
        if (disc > 0 && std::isfinite(disc)) {
            double root = slope >= 0 ? -2*a/(slope+std::sqrt(disc)) :
                                       (slope-std::sqrt(disc))/(2*bulge);
            if (root > 0 && root < 1) fraction = root;
        }
        // Round towards the crossed side. The actual new endpoint must
        // pass the original error, residual and strict threshold tests.
        const double estimate = std::lerp(t,end,std::clamp(fraction,0.,1.));
        target = std::min(target,std::nextafter(estimate,end));
    }
    return target;
}
} // namespace mirch
