#include "magnetics.hpp"
#include "analysis.hpp"
#include "linear.hpp"
#include "stamp.hpp"
#include "bias.hpp"
#include "dc_sweep.hpp"
#include "behavior_events.hpp"
#include "compiled_plan.hpp"
#include "storage.hpp"
#include "switches.hpp"
#include "wide_float.hpp"

#include <algorithm>
#include <cmath>
#include <deque>
#include <map>
#include <span>

namespace mirch {
Circuit dc_network(const Circuit& c) {
    // At DC both port voltages agree and the two port currents sum to
    // zero. A unity-gain E row imposes the voltage constraint while its
    // branch unknown holds the near current. Inject its negative at the
    // far port with F. A G would address a voltage, and the refined DC
    // voltage vector has no element for a branch current.
    if (!c.cascades.empty())
        throw Error("E_LINE", "Distributed cascades require AC analysis.");
    Circuit dc = c;
    for (size_t k=0; k<c.devices.size(); ++k) {
        if (c.devices[k].kind != Kind::T) continue;
        auto& e = dc.devices[k];
        e.kind = Kind::E;
        e.value = 1;
        e.branch = dc.size();
        dc.names.push_back("i(" + e.name + ")");
        Device far;
        far.kind = Kind::F;
        far.value = -1;
        far.pin = {e.pin[2],e.pin[3],-1,-1};
        far.control = e.branch;
        far.name = e.name;
        far.origin = e.origin;
        dc.devices.push_back(std::move(far));
    }
    return dc;
}

namespace {

// For each end let v be its differential voltage and i the current into
// the line. Store a = v - Zi (twice the incoming wave). This is a Norton
// injection a/Z in parallel with Z. After one flight the other end sees
// v + Zi = 2v - a. No assumption about either port's reference potential.
struct Port {
    int p, n;
    double z, delay, bias;
    double voltage(const Vec& x) const { return get(x,p) - get(x,n); }
};

struct Bias {
    Vec x;
    vector<Port> ports;
};

Bias bias(const Circuit& c, Stats& stats, Vec* near = nullptr, Switches* switches = nullptr) {
    Circuit dc = dc_network(c);
    if (dc.size() == c.size()) throw Error("E_LINE", "Expected a transmission line.");
    Bias result;
    result.x = switches ? switches->line_start(std::move(dc),stats) : op(dc, stats);
    if (near) near->assign(result.x.begin() + c.size(),result.x.end());
    int aux = c.size();
    for (const auto& d : c.devices) {
        if (d.kind != Kind::T) continue;
        double zi = d.value * result.x[aux++];
        for (int j : {0,2}) {
            Port p{d.pin[j], d.pin[j+1], d.value, d.td, 0};
            p.bias = p.voltage(result.x) + (j ? zi : -zi);
            result.ports.push_back(p);
        }
    }
    result.x.resize(c.size());
    return result;
}

[[noreturn]] void resolution() {
    throw Error("E_TIME_RESOLUTION", "Transmission line corners cannot be separated in time. "
                "Widen the edges, increase TD or shorten the run.");
}

// Two distinct launch times can round to one arrival after adding TD.
// Permit only roundoff-sized differences. A real collapsed transition is
// a time-resolution failure, including when the user's tolerance is loose.
bool same_voltage(double a, double b) {
    double scale = std::max({1.,std::abs(a),std::abs(b)});
    return std::abs(a-b) <= 128*std::numeric_limits<double>::epsilon()*scale;
}

struct Launch {
    int receiver = -1;
    Vec current;
    Vec reflected;
};

// A grounded resistor sends back a constant fraction of the incident
// wave. Reject any other port connection, including control taps. The
// returning Norton history is then known even for a full trace.
std::optional<double> reflection(const Circuit& c, const Port& load) {
    if (load.n >= 0 || load.p < 0) return {};
    const Device* resistor = nullptr;
    for (const auto& d : c.devices) {
        if (d.kind == Kind::T || std::ranges::find(d.pin,load.p) == d.pin.end()) continue;
        if (resistor || d.kind != Kind::R || std::min(d.pin[0],d.pin[1]) >= 0 || d.value <= 0)
            return {};
        resistor = &d;
    }
    if (!resistor || !std::isfinite(resistor->value + load.z)) return {};
    return (resistor->value - load.z)/(resistor->value + load.z);
}

// At a grounded ideal source behind exactly Z, 2v - a = Vdrive.
// A return can change only the near voltage and source current. If
// neither feeds a probe or equation, the receiver's Norton drive is
// known for the entire run. Keep the DC injection at the unused end
// so bias checks still cover the physical network.
Launch matched_launch(const Circuit& c, const Bias& dc, bool full) {
    if (dc.ports.size() != 2 || (!full && c.queries.empty())) return {};
    // Removing the flight-time cap could miss a short response such
    // as a narrow peak in a nonlinear function of a voltage ramp.
    // Lift it only when each source segment gives an affine solution.
    if (full || c.opt.maxstep > dc.ports.front().delay) {
        for (const auto& d : c.devices) {
            if (d.physics) {
                if (full) return {};
                const auto& law = physics_model_props(*d.physics->model);
                if (!law.is_linear || law.has_charge || d.physics->guarded) return {};
            } else if (d.kind != Kind::R && d.kind != Kind::I && d.kind != Kind::V &&
                       d.kind != Kind::E && d.kind != Kind::G && d.kind != Kind::T) return {};
        }
    }
    for (int j : {0,1}) {
        const auto& p = dc.ports[j];
        int near = p.p;
        const auto& other = dc.ports[1-j];
        if (near < 0 || p.n >= 0 || other.p == near || other.n == near) continue;
        const Device *series = nullptr, *drive = nullptr;
        int source = -1;
        for (const auto& d : c.devices) {
            if (d.kind == Kind::R && d.value == p.z && (d.pin[0] == near || d.pin[1] == near)) {
                source = d.pin[0] == near ? d.pin[1] : d.pin[0];
                series = &d;
                break;
            }
        }
        if (source < 0 || source == near) continue;
        for (const auto& d : c.devices)
            if (d.kind == Kind::V && d.pin[0] == source && d.pin[1] < 0) drive = &d;
        if (!drive || drive->branch < 0) continue;
        auto hidden = [&](int i) { return i == near || i == drive->branch; };
        auto touched = [&](const Device& d) {
            if (&d == series || d.kind == Kind::T) return false;
            if (hidden(d.control) || std::any_of(d.pin.begin(),d.pin.end(),hidden)) return true;
            if (d.physics) {
                const auto& pins = d.physics->resolved_pins;
                if (pins.empty() || std::any_of(pins.begin(),pins.end(),hidden)) return true;
            }
#ifdef MIRCH_OSDI
            if (d.osdi_binding) {
                const auto& pins = d.osdi_binding->pins;
                if (std::any_of(pins.begin(),pins.end(),hidden)) return true;
            }
#endif
            return false;
        };
        if (std::any_of(c.devices.begin(),c.devices.end(),touched)) continue;
        if (!full && std::any_of(c.queries.begin(),c.queries.end(),[&](const Query& q) {
            return q.device_current >= 0 || hidden(q.index) || hidden(q.negative);
        })) continue;
        auto input = [&](double t) { return drive->source.at(t,drive->value)/p.z; };
        Launch launch{1-j,{0,input(0)},{}};
        double rho = 0;
        if (full) {
            auto r = reflection(c,other);
            if (!r) continue;
            rho = *r;
            launch.reflected = {0,rho*input(0)};
        }
        auto& wave = launch.current;
        for (double t=0; std::isfinite(t); t=drive->source.next(t)) {
            t = std::min(t,c.opt.stop);
            double arrival = t+p.delay;
            // Leave long trains and borderline timestamps to streaming
            // history. Never merge an unresolved edge in this shortcut.
            if (wave.size() > 8192 || !std::isfinite(arrival) ||
                arrival <= t || arrival <= wave[wave.size()-2]) return {};
            double current = input(t);
            if (!std::isfinite(current)) return {};
            wave.push_back(arrival);
            wave.push_back(current);
            if (rho != 0) {
                double echo = arrival+p.delay;
                auto& back = launch.reflected;
                if (!std::isfinite(echo) || echo <= arrival || echo <= back[back.size()-2]) return {};
                back.push_back(echo);
                back.push_back(rho*current);
            }
            if (arrival >= c.opt.stop) break;
        }
        return launch;
    }
    return {};
}

// A smooth wave can be sampled at thousands of steps imposed by a
// different terminal. Replaying each point as a mandatory corner at
// every reflection multiplies that cost. The line input is PWL, so its
// worst change under linear interpolation is attained at an old knot.
// For a fixed anchor, each removed knot constrains the slope to an
// interval. Intersect all such intervals, not just the latest pair.
struct SlopeWindow {
    double lo = -infinity, hi = infinity;

    // An inherited time residual may have pushed the pending endpoint
    // into the next arrival's slot. Move it back only if the new chord
    // preserves every removed knot and all previously sampled values.
    bool retime(Vec& wave, double t, double earlier) const {
        const auto n = wave.size();
        if (n < 4 || wave[n-4] <= t || earlier <= wave[n-4]) return false;
        double slope = (wave.back()-wave[n-3]) / (earlier-wave[n-4]);
        if (!(lo < slope && slope < hi)) return false;
        wave[n-2] = earlier;
        return true;
    }

    bool extend(Vec& wave, double arrival, double value, double tolerance, double z) {
        const auto n = wave.size();
        double a = wave[n-4], b = wave[n-2], p = wave[n-3], q = wave.back();
        // A reflection sampled at two nearly identical times can
        // reverse direction by roundoff. Such a turn must fit *both*
        // the usual slope window and a permanent roundoff window.
        // A resolved extremum stays even under loose tolerances.
        if (!((p < q && q < value) || (p > q && q > value))) {
            if (p == q && q == value) return false;
            constexpr double eps = std::numeric_limits<double>::epsilon();
            if ((p == q || q == value) && std::min(b-a,arrival-b) > 4*eps*arrival)
                return false;
            double noise = 128*eps*std::max(1/z,std::abs(q));
            if (std::min(std::abs(q-p),std::abs(value-q)) > noise) return false;
            tolerance = std::min(tolerance,noise);
        }
        double radius = tolerance / (b-a);
        double slope = (q-p) / (b-a), next = (value-p) / (arrival-a);
        if (!(radius > 0 && std::isfinite(radius) && std::isfinite(slope) &&
              std::isfinite(next))) return false;
        lo = std::max(lo, slope-radius);
        hi = std::min(hi, slope+radius);
        if (!(lo < next && next < hi)) return false;
        wave[n-2] = arrival;
        wave.back() = value;
        return true;
    }
};

// For storage or nonlinear terminations use the method of steps. Each
// accepted point extends both incoming PWL histories. A rejected trial
// never touches them. The earliest known last knot is t + min(TD), so
// no step can outrun the certified history even when maxstep is infinite.
void delayed(Circuit& network, const Bias& dc, const Sample& sample, Stats& stats,
             const Sample& jump, const UnresolvedSample& unresolved, Launch matched, Switches* switches, bool generic) {
    const size_t start = network.devices.size();
    for (size_t j=0; j<dc.ports.size(); ++j) {
        const auto& p = dc.ports[j];
        Device d;
        d.kind = Kind::I;
        d.name = "line input";
        d.pin = {p.n,p.p,-1,-1};
        d.source.wave = Wave::PWL;
        if (int(j) == matched.receiver) d.source.args = std::move(matched.current);
        else if (!matched.reflected.empty()) d.source.args = std::move(matched.reflected);
        else d.source.args = {0,p.bias/p.z};
        network.devices.push_back(std::move(d));
    }
    // A discontinuous launch creates two distinct limits at one future
    // timestamp. Leave the arriving limit in the PWL until the step
    // reaching that time has committed. Only then install the new Norton
    // drives and project all free voltages with the stored charge held.
    std::map<double,std::map<size_t,double>> fronts;
    auto pending = [&](double when, size_t k) -> const double* {
        auto f = fronts.find(when);
        if (f == fronts.end()) return nullptr;
        auto r = f->second.find(k);
        return r == f->second.end() ? nullptr : &r->second;
    };
    if (switches) switches->receive = [&](double t) {
        if (fronts.empty() || fronts.begin()->first > t) return false;
        if (fronts.begin()->first < t) resolution();
        for (auto [j,right] : fronts.begin()->second) {
            auto& wave = network.devices[start+j].source.args;
            size_t i = 0;
            while (i < wave.size() && wave[i] < t) i += 2;
            if (i == wave.size() || wave[i] != t) resolution();
            wave[i+1] = right;
        }
        fronts.erase(fronts.begin());
        return true;
    };
    // At a multiway junction, one incident corner can generate a new
    // corner on every branch. Spend more of the local interpolation
    // budget there, in both directions, without an amplitude cutoff.
    // Count distinct lines, not the two ends of a loop.
    vector<int> fanout(network.nodes);
    for (size_t j=0; j<dc.ports.size(); ++j) {
        const auto& p = dc.ports[j];
        if (p.n < 0 && p.p >= 0 && (!(j%2) || dc.ports[j-1].p != p.p || dc.ports[j-1].n >= 0))
            ++fanout[p.p];
    }
    auto junction = [&](const Port& p) { return p.n < 0 && p.p >= 0 && fanout[p.p] >= 3; };
    Vec allowance(dc.ports.size(),0.1);
    bool branched = false;
    if (!switches) for (size_t j=0; j<dc.ports.size(); ++j) {
        if (junction(dc.ports[j]) || junction(dc.ports[j^1])) {
            allowance[j] = 0.4;
            branched = true;
        }
    }
    Vec voltage(dc.ports.size());
    vector<SlopeWindow> windows(dc.ports.size());
    vector<bool> source_corner(dc.ports.size());
    bool compacted = false;
    double next_source = 0;
    // Round a flight for the integrator, retaining its residual for
    // the next flight. Otherwise equal delay sums can drift apart by
    // one tick at each reflection. Store only pending history knots.
    // Switched fronts use the separate two-sided calendar above.
    vector<std::deque<detail::DoubleDouble>> flights(dc.ports.size());
    double launch = 0;
    auto accepted = [&](double t, const Vec& x) {
        double previous = launch;
        launch = t;
        detail::DoubleDouble instant(t);
        // An explicit source corner owns its timestamp. If several
        // paths land on one tick use their earliest arrival, regardless
        // of device order. Every drive is still sampled at t.
        const bool source = t >= next_source;
        bool inherited = false;
        for (auto& queue : flights) {
            while (!queue.empty() && queue.front().hi <= t) {
                auto due = queue.front();
                queue.pop_front();
                if (due.hi == t && !source && (!inherited || due.lo < instant.lo)) {
                    instant = due;
                    inherited = true;
                }
            }
        }
        if (t == 0) {
            // The Norton network can have several nonlinear operating points.
            // Starting it on a different branch would create a fictitious edge.
            for (int i=0; i<network.size(); ++i) {
                double atol = network.opt.atol * (i < network.nodes ? 1 : 1e-3);
                if (std::abs(x[i]-dc.x[i]) > atol + network.opt.rtol*std::abs(dc.x[i]))
                    throw Error("E_LINE", "Inconsistent delayed network DC bias at " + network.names[i]);
            }
        }
        if (t < network.opt.stop) {
            for (size_t j=0; j<dc.ports.size(); ++j) {
                const auto& p = dc.ports[j];
                voltage[j] = p.voltage(x);
                if (matched.receiver >= 0) continue;
                auto& history = network.devices[start+(j^1)].source.args;
                if (history[history.size()-2] >= network.opt.stop) continue;
                double input = network.devices[start+j].source.at(t,0);
                double out = 2*(voltage[j]/p.z) - input;
                if (!std::isfinite(out)) throw Error("E_LINE", "Nonfinite delayed line current.");
                const double prior = history[history.size()-2];
                auto can_share = [&](const double* right) {
                    // Keep the first value, including across incidental
                    // samples next to a corner. Preserve both source
                    // edges and compare a pending front on its right.
                    double latest = right ? *right : history.back();
                    if (same_voltage(latest*p.z,out*p.z)) return true;
                    constexpr double eps = std::numeric_limits<double>::epsilon();
                    double scale = std::max({1.,std::abs(latest*p.z),std::abs(out*p.z)});
                    return !right && !(source_corner[j] && source) &&
                        !(switches && (source_corner[j] || source)) && t-previous <= 4*eps*t &&
                        std::abs(latest-out)*p.z <= std::min(.01*network.opt.atol,4096*eps*scale);
                };
                auto due = instant+p.delay;
                if (instant.lo && due.hi != t+p.delay) {
                    // x was solved at t. A residual from an unrelated line
                    // can shift this launch one tick. Bound the voltage
                    // change on the arriving chord and leave the upcoming
                    // source corner its own slot when possible.
                    auto direct = detail::DoubleDouble::sum(t,p.delay);
                    bool reserve = due.hi > direct.hi && due.hi == next_source+p.delay;
                    if (direct.hi > prior) {
                        double shift = std::abs(due.hi-direct.hi)/(direct.hi-prior);
                        if (reserve || std::abs(out-history.back())*p.z*shift > .01*network.opt.atol)
                            due = direct;
                    } else if (reserve && direct.hi == prior && can_share(nullptr)) due = direct;
                }
                if (!(due.hi > t && std::isfinite(due.hi))) resolution();
                if (due.hi == prior) {
                    if (can_share(pending(prior,j^1))) {
                        if (source) source_corner[j] = true;
                        continue;
                    }
                    // Two samples can still be distinguishable on the
                    // accepted time grid. Restore the unshifted slot of
                    // the launch that moved. Never move an explicit edge.
                    auto first = detail::DoubleDouble::sum(previous,p.delay);
                    auto last = detail::DoubleDouble::sum(t,p.delay);
                    if (switches || first.hi >= last.hi) resolution();
                    if (last.hi > prior) due = last;
                    else {
                        if (source_corner[j] || !windows[j].retime(history,t,first.hi)) resolution();
                        flights[j].back() = first;
                    }
                }
                double arrival = due.hi;
                bool pin_last = source_corner[j];
                source_corner[j] = source;
                // Never rewrite any interval already seen by the
                // integrator, merge through a wavefront or lose a
                // user-specified source corner. The Norton PWL stores
                // the traveling wave divided by Z.
                auto& queue = flights[j];
                auto& window = windows[j];
                if (!generic && !pin_last && history.size() >= 4 &&
                    !fronts.contains(history[history.size()-2]) && !fronts.contains(history[history.size()-4]) &&
                    history[history.size()-4] > t && window.extend(history,arrival,out,
                        allowance[j]*(network.opt.atol/p.z + network.opt.rtol*std::abs(history.back())),p.z)) {
                    if (!switches) queue.back() = due;
                    compacted = true;
                    continue;
                }
                window = {};
                // Extend a constant segment, preserving the last known
                // arrival for the causality constraint.
                // A pending front pins both sides of the apparent
                // plateau until its right value replaces the left.
                if (history.size() >= 4 && out == history.back() && out == history[history.size()-3]
                    && !fronts.contains(history[history.size()-2]) && !fronts.contains(history[history.size()-4])) {
                    history[history.size()-2] = arrival;
                    if (!switches) {
                        if (queue.empty()) queue.push_back(due);
                        else queue.back() = due;
                    }
                    continue;
                }
                if (history.size() >= 2048) {
                    size_t half = (history.size()/4)*2;
                    if (history[half] <= t)
                        history.erase(history.begin(), history.begin()+half);
                }
                if (!switches) queue.push_back(due);
                history.push_back(arrival);
                history.push_back(out);
            }
        }
        if (source && matched.receiver < 0 && t < network.opt.stop) {
            next_source = infinity;
            for (size_t i=0; i<start; ++i) {
                const auto& src = network.devices[i].source;
                if (src.wave == Wave::PWL || src.wave == Wave::Pulse || src.wave == Wave::Sin)
                    next_source = std::min(next_source,src.next(t));
            }
        }
        sample(t,x);
    };
    auto departing = [&](double t, const Vec& x) {
        for (size_t j=0; j<dc.ports.size(); ++j) {
            const auto& p = dc.ports[j];
            const double when = t+p.delay;
            if (when >= network.opt.stop) continue;
            if (!switches) {
                if (!same_voltage(voltage[j],p.voltage(x)))
                    throw Error("E_LINE", "Cannot propagate an instantaneous port voltage jump.");
                continue;
            }
            // A clamped port reflects a jump even when V is unchanged.
            double input = network.devices[start+j].source.at(t,0);
            double right = 2*(p.voltage(x)/p.z) - input;
            if (!std::isfinite(right)) throw Error("E_LINE", "Nonfinite reflected wave.");
            const auto& history = network.devices[start+(j^1)].source.args;
            if (history[history.size()-2] != when) resolution();
            // Two distinct jumps separated by less than one tick
            // at the receiver would hide a real pulse.
            if (const double* earlier = pending(when,j^1)) {
                if (!same_voltage(*earlier*p.z,right*p.z)) resolution();
            } else if (right != history.back()) fronts[when].emplace(j^1,right);
        }
        if (jump) jump(t,x);
    };
    auto uncertain = [&](double end, const Vec& changes, const Vec& mean) {
        for (const auto& p : dc.ports)
            if (launch+p.delay < network.opt.stop && p.voltage(changes) != 0)
                throw Error("E_LINE", "Cannot propagate an unresolved port voltage change.");
        if (unresolved) unresolved(end,changes,mean);
    };
    auto histories = std::span(network.devices).subspan(start);
    delayed_transient(network,histories,switches,accepted,stats,departing,uncertain);
    if (switches) switches->receive = {};
    if (compacted)
        stats.dispatch += branched ?
            " Interpolated monotone waves within 40% of local voltage tolerance at line junctions and 10% elsewhere, numerical reversals within roundoff. Use --generic for full history." :
            " Interpolated monotone waves within 10% of local voltage tolerance and numerical reversals within roundoff. Use --generic for full history.";
    // Explicit SDIRK2 still solves and reports both terminals. Only
    // the reduced receiver with an unobserved return uses line-matched.
    stats.method = matched.receiver < 0 || network.opt.method == TranMethod::Sdirk2
        ? "line-sdirk2" : "line-matched";
}

struct Segment {
    double start = 0, value = 0, slope = 0;
    double at(double t) const { return std::fma(slope,t-start,value); }
};
struct Arrival {
    size_t port;
    Segment signal;
};
struct Driver {
    const Device* d;
    double next = 0, slope = 0;
};

// A matched splice cannot reflect. Computing 2*v-a from a nodal
// solution instead leaves a roundoff slope reflected at each end.
// Even a tiny false echo branches into many different arrival times.
struct Match {
    int sign = 0, port = -1, source = -1, reference = -1;
};

vector<Match> matches(const Circuit& network, const vector<Port>& ports) {
    // Each line end contributes a final Norton shunt. Find a terminal
    // where KCL involves just that shunt, its incident wave and one
    // other resistor (possibly the shunt of a different line).
    const auto first = network.devices.size()-ports.size();
    struct Node { size_t branch[2]{}; int count = 0; };
    vector<Node> nodes(network.nodes);
    for (size_t i=0; i<network.devices.size(); ++i) {
        const auto& d = network.devices[i];
        for (int k : {d.pin[0],d.pin[1]}) if (k >= 0) {
            auto& n = nodes[k];
            if (n.count < 2) n.branch[n.count] = i;
            ++n.count;
        }
    }
    vector<Match> result(ports.size());
    for (size_t j=0; j<ports.size(); ++j) {
        const auto& p = ports[j];
        if (p.p == p.n) continue;
        for (int k : {p.p,p.n}) {
            if (k < 0 || nodes[k].count != 2) continue;
            int sign = k == p.p ? 1 : -1;
            int ref = k == p.p ? p.n : p.p;
            const auto& pair = nodes[k].branch;
            auto i = pair[0] == first+j ? pair[1] : pair[0];
            const auto& d = network.devices[i];
            if (d.kind != Kind::R || d.value != p.z) continue;
            int other = d.pin[0] == k ? d.pin[1] : d.pin[0];
            // (v-a)/Z + (v-u)/Z = 0, hence outgoing 2v-a = u.
            // For a second line sharing both terminals u is its
            // incident wave, with polarity set by the pin order.
            if (i < first) result[j] = {sign,-1,other,ref};
            else if (other == ref)
                result[j] = {d.pin[0] == k ? sign : -sign,int(i-first)};
            if (result[j].sign) break;
        }
    }
    return result;
}

// Between corners a resistive multiport has a constant matrix. Solve for
// absolute voltages and their right derivatives, then schedule only changes
// of outgoing slope. Absolute values at the corners prevent a tiny residual
// slope from integrating across a long quiescent interval.
void events(const Circuit& network, const Bias& dc, const Sample& sample, Stats& stats) {
    const auto& opt = network.opt;
    vector<Driver> drivers;
    for (const auto& d : network.devices)
        if (d.kind == Kind::V || d.kind == Kind::I) drivers.push_back({&d});
    System system;
    stamp(network, Vec(network.size()), 0, system);
    Linear linear;
    System verify;
    Vec currents;
    std::map<double,vector<Arrival>> calendar;
    vector<Segment> incoming;
    for (const auto& p : dc.ports) incoming.push_back({0,p.bias,0});
    auto match = matches(network,dc.ports);
    Vec outgoing(dc.ports.size()), last_arrival(outgoing.size());
    Vec x(network.size()), rate(network.size()), previous(network.size()), between(network.size());
    stats.method = "line-pwl";
    double t = 0, last = 0;
    auto emit = [&](double time, const Vec& y) {
        if (time && ++stats.steps > opt.maxsteps)
            throw Error("E_STEPS", "Transmission line step limit reached. Check TD, maxstep and duration.");
        sample(time,y);
    };
    for (;;) {
        std::fill(x.begin(), x.end(), 0);
        std::fill(rate.begin(), rate.end(), 0);
        auto inject = [&](int index, double value, double slope) {
            if (index < 0) return;
            x[index] += value;
            rate[index] += slope;
        };
        double next = opt.stop;
        for (auto& driver : drivers) {
            const auto& d = *driver.d;
            double v = d.source.at(t,d.value);
            if (driver.next == t && t < opt.stop) {
                driver.next = d.source.next(t);
                driver.slope = driver.next == infinity ? 0 :
                    (d.source.at(driver.next,d.value)-v)/(driver.next-t);
            }
            next = std::min(next, driver.next);
            if (d.kind == Kind::V) inject(d.branch,v,driver.slope);
            else {
                inject(d.pin[0],-v,-driver.slope);
                inject(d.pin[1],v,driver.slope);
            }
        }
        if (!calendar.empty() && calendar.begin()->first == t) {
            for (const auto& a : calendar.begin()->second) incoming[a.port] = a.signal;
            calendar.erase(calendar.begin());
        }
        for (size_t j=0; j<dc.ports.size(); ++j) {
            const auto& p = dc.ports[j];
            double v = incoming[j].at(t)/p.z, slope = incoming[j].slope/p.z;
            inject(p.p,v,slope);
            inject(p.n,-v,-slope);
        }
        linear.solve(system.df,x,stats);
        // A small matrix residual can hide a lost voltage difference
        // across a near-short. Check KCL with actual terminal currents.
        stamp(network,x,t,verify,&currents);
        for (size_t j=0; j<dc.ports.size(); ++j) {
            const auto& p = dc.ports[j];
            double amps = incoming[j].at(t)/p.z;
            if (p.p >= 0) { verify.f[p.p] -= amps; currents[p.p] += std::abs(amps); }
            if (p.n >= 0) { verify.f[p.n] += amps; currents[p.n] += std::abs(amps); }
        }
        for (int i=0; i<network.nodes; ++i)
            if (!std::isfinite(currents[i]) || !(std::abs(verify.f[i]) <=
                0.5*(1e-3*opt.atol + opt.rtol*currents[i])))
                throw Error("E_RESIDUAL", "Line network current balance failed at " + network.names[i] +
                            ". Check extreme admittance ratios and small voltage drops.");
        if (opt.maxstep < t-last) {
            for (double s=last; t-s > opt.maxstep;) {
                double end = s + opt.maxstep;
                if (end >= t) break;
                if (end <= s) resolution();
                for (int i=0; i<network.size(); ++i)
                    between[i] = std::lerp(previous[i],x[i],(end-last)/(t-last));
                emit(end,between);
                s = end;
            }
        }
        emit(t,x);
        if (t == opt.stop) return;
        linear.solve(system.df,rate,stats);
        for (size_t j=0; j<dc.ports.size(); ++j) {
            const auto& p = dc.ports[j];
            auto m = match[j];
            auto wave = [&](const Vec& state, bool derivative) {
                auto incident = [&](size_t i) {
                    return derivative ? incoming[i].slope : incoming[i].at(t);
                };
                if (!m.sign) return 2*p.voltage(state)-incident(j);
                if (m.port >= 0) return m.sign*incident(m.port);
                return m.sign*(get(state,m.source)-get(state,m.reference));
            };
            double slope = wave(rate,true);
            if (slope == outgoing[j]) continue;
            outgoing[j] = slope;
            double when = t+p.delay;
            if (when > opt.stop) continue;
            if (!(when > t)) resolution();
            double value = wave(x,false);
            if (!std::isfinite(slope) || !std::isfinite(value))
                throw Error("E_LINE", "Nonfinite outgoing wave. Check parameters and gains.");
            auto& due = calendar[when];
            if (last_arrival[j] == when) {
                auto item = std::find_if(due.begin(),due.end(),
                    [j](const Arrival& a) { return a.port == (j^1); });
                if (item == due.end()) resolution();
                // An input corner and its delayed copy may differ by
                // one ulp before the next flight and coincide after it.
                // Bound the associated voltage uncertainty both by the
                // slope over that ulp and by 1% of the absolute budget.
                double ulp = std::nextafter(when,infinity)-when;
                double shift = std::abs(item->signal.slope)*ulp;
                if (!same_voltage(item->signal.value,value) &&
                    std::abs(item->signal.value-value) > std::min(0.01*opt.atol,2*shift))
                    resolution();
                item->signal = {when,value,slope};
            } else {
                due.push_back({j^1,{when,value,slope}});
                last_arrival[j] = when;
            }
        }
        if (!calendar.empty()) next = std::min(next,calendar.begin()->first);
        if (!(next > t)) resolution();
        previous.swap(x);
        last = t;
        t = next;
    }
}
} // namespace

Vec line_op(const Circuit& c, Stats& stats, Vec& near) {
    return bias(c,stats,&near).x;
}

Vec line_op(const Circuit& c, Stats& stats) {
    return bias(c,stats).x;
}

void line(const Circuit& c, const Sample& sample, Stats& stats, LineMode mode,
          const Sample& jump, const UnresolvedSample& unresolved, Switches* switches) {
    if (c.opt.given || c.prebias || c.opt.analysis != Analysis::Tran)
        throw Error("E_LINE", "Use .tran init=op for transmission line transients.");
    // The integrator and history writer must see the same private
    // circuit when predicates can latch. A raw truth test such as
    // IF(V(a),...) has no comparison surface to locate.
    bool compiled = false, clocked = false, smooth_drive = false;
    for (const auto& d : c.devices) {
        compiled |= bool(d.physics);
        // SIN must reach the SDIRK stages and their anti-aliasing limits.
        // Sampling it only at source corners (including matched_launch)
        // can replace entire oscillations by their DC bias. Moving
        // coefficients require the same live charge and flux updates.
        smooth_drive |= d.source.wave == Wave::Sin || moving_storage(d);
        if (d.physics && d.physics->behavior) {
            clocked |= d.physics->reads_time;
            auto law = d.physics->model->build.target<BehaviorLaw>();
            if (!law || law->unlatched_condition || (law->dynamic_condition && !switches))
                throw Error("E_ANALYSIS", d.name + " needs an explicit comparison for each switching predicate on a delayed network.");
            // Prescribed ddt rates use a private trajectory and cannot
            // yet consume live history or differentiate a wavefront.
            if (std::any_of(law->states.begin(),law->states.end(),
                            [](const auto& state){ return state.differentiate; }))
                throw Error("E_ANALYSIS",d.name + " uses ddt on a delayed network.");
        }
    }
    auto dc = bias(c,stats,nullptr,switches);
    if (clocked)
        stats.dispatch += " A behavioral source reads time. Set maxstep below its fastest feature.";
    const bool generic = mode == LineMode::Generic;
    bool adaptive = generic || compiled || smooth_drive || switches;
    Circuit work;
    Circuit& network = switches ? switches->network : work;
    if (!switches) {
        work = c;
        filter_devices(work, [](const Device& d) { return d.kind == Kind::T; });
    }
    for (const auto& d : network.devices) {
        if (d.source.wave == Wave::Mix || (d.source.wave == Wave::Tone && !driven_storage(d)))
            throw Error("E_LINE", d.name + " requires a DC, PWL, PULSE or SIN drive.");
        if (d.kind != Kind::R && d.kind != Kind::V && d.kind != Kind::I &&
            d.kind != Kind::G && d.kind != Kind::E) adaptive = true;
    }
    // Switch latches and live current probes use device indices. Keep
    // each T's slot for its near shunt rather than shifting those indices.
    size_t slot = 0;
    for (size_t j=0; j<dc.ports.size(); ++j) {
        const auto& p = dc.ports[j];
        Device r;
        r.name = "line shunt";
        r.kind = Kind::R;
        r.pin = {p.p,p.n,-1,-1};
        r.value = p.z;
        if (switches && j%2 == 0) {
            while (network.devices.at(slot).kind != Kind::T) ++slot;
            network.devices[slot++] = std::move(r);
        } else network.devices.push_back(std::move(r));
    }
    if (!adaptive) return events(network,dc,sample,stats);
    Launch matched;
    // A trace can expose an otherwise unobserved return at the source.
    // It still permits bounded interpolation of the incoming waves.
    if (!clocked && !smooth_drive && !switches) {
        if (mode == LineMode::Auto && compiled) matched = matched_launch(c,dc,false);
        else if (c.opt.method == TranMethod::Sdirk2) matched = matched_launch(c,dc,true);
    }
    if (!matched.reflected.empty())
        stats.dispatch = "SDIRK2 with exact launch and reflected waves at a matched source.";
    else if (matched.receiver >= 0)
        stats.dispatch = "A matched source absorbs all unobserved returns. Delay its waveform directly.";
    delayed(network,dc,sample,stats,jump,unresolved,std::move(matched),switches,generic);
}
} // namespace mirch
