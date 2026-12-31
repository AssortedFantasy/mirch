#include "ac_null.hpp"
#include "analysis.hpp"
#include "probe.hpp"
#include "mos_probe.hpp"
#include "node_groups.hpp"
#include "quotient_refine.hpp"
#include "stamp.hpp"
#include "magnetics.hpp"
#include "line_phasor.hpp"
#include "ac_ports.hpp"
#include "storage.hpp"
#include "dc.hpp"

#include <algorithm>
#include <complex>
#include <cmath>
#include <map>
#include <numbers>

namespace mirch {
namespace {

// A floating group may exchange prescribed currents. Check their exact
// binary64 sum before dropping the redundant KCL equation.
void check_current_balance(const Circuit& c, NodeGroups& groups, bool dc) {
    struct Flow { fold::Weight net; const Device* source; };
    std::map<int,Flow> flow;
    auto inject = [&](int root, double drive, const Device& d) {
        if (root < 0) return;
        auto& f = flow[root];
        f.net.add(drive);
        f.source = &d;
    };
    for (const auto& d : c.devices) if (d.kind == Kind::I) {
        double drive = dc ? d.source.at(0,d.value) : d.source.ac;
        if (!drive) continue;
        int a = groups.find(d.pin[0]+1)-1, b = groups.find(d.pin[1]+1)-1;
        if (a == b) continue;
        inject(a,-drive,d);
        inject(b,drive,d);
    }
    for (const auto& [root,f] : flow) {
        vector<uint64_t> key;
        f.net.append(key);
        if (!key.empty())
            throw Error("E_SINGULAR",string(dc ? "DC" : "AC") + " currents across the floating group at " +
                        c.names[root] + " do not balance. Check the return for " + f.source->name + ".");
    }
}

// After contracting shorts, assign potentials along a spanning forest of
// nonzero voltage sources. Every other path must agree exactly. In particular
// a tiny imbalance around an ideal winding cannot be rounded to zero.
void check_voltage_balance(const Circuit& c) {
    NodeGroups shorts(c.nodes+1);
    for (const auto& d : c.devices)
        if (d.kind == Kind::L || (d.kind == Kind::V && !d.source.at(0,d.value)))
            shorts.join(d.pin[0]+1,d.pin[1]+1);
    struct Arc { int to; double volts; const Device* via; };
    std::map<int,vector<Arc>> edges;
    for (const auto& d : c.devices) if (d.kind == Kind::V) {
        double v = d.source.at(0,d.value);
        if (!v) continue;
        int p = shorts.find(d.pin[0]+1), n = shorts.find(d.pin[1]+1);
        edges[p].push_back({n,-v,&d});
        edges[n].push_back({p,v,&d});
    }
    std::map<int,fold::Weight> potential;
    for (const auto& [start,arcs] : edges) {
        if (!potential.try_emplace(start).second) continue;
        vector<int> walk{start};
        for (size_t k=0; k<walk.size(); ++k) {
            int i = walk[k];
            for (auto [j,v,source] : edges.at(i)) {
                auto next = potential.at(i);
                next.add(v);
                if (potential.try_emplace(j,next).second) walk.push_back(j);
                else {
                    vector<uint64_t> a,b;
                    potential.at(j).append(a);
                    next.append(b);
                    if (a != b)
                        throw Error("E_CONFLICT","At DC, the voltages in an ideal loop through " +
                                    source->name + " do not sum to zero. Inductors are shorts at DC. "
                                    "Check source values, terminal order and winding resistance.");
                }
            }
        }
    }
}

// At positive frequency each R, L, C and V depends only on its terminal
// voltage difference. K couples branch currents, never the two voltages
// to ground. Independent I sources set no voltage reference either.
vector<int> ac_references(const Circuit& c) {
    if (!c.cascades.empty()) return {};
    NodeGroups groups(c.nodes+1); // ground is 0
    for (const auto& d : c.devices) {
        switch (d.kind) {
        case Kind::R: case Kind::L: case Kind::C: case Kind::V:
            groups.join(d.pin[0]+1,d.pin[1]+1);
            break;
        case Kind::K: case Kind::I: break;
        default: return {}; // no claim for other device equations
        }
    }
    vector<int> reference;
    for (int i=0; i<c.nodes; ++i) {
        int root = groups.find(i+1)-1;
        if (root < 0) continue;
        if (reference.empty()) reference.resize(c.nodes,-1);
        reference[i] = root;
    }
    if (reference.empty()) return {};
    check_current_balance(c,groups,false);
    return reference;
}

// A dangling RC terminal has exactly its neighbor's voltage. A last-bit
// error can instead give relative residual one. Branch unknowns exclude
// the usual nodal projection. This proposal still needs every balance.
bool idle_terminal(const Circuit& c, int i, Vec& v, Vec& low) {
    if (i < 0 || i >= c.nodes) return false;
    int neighbor = -1;
    for (const auto& d : c.devices) {
        if (d.kind != Kind::R && d.kind != Kind::C && d.kind != Kind::I &&
            d.kind != Kind::L && d.kind != Kind::V && d.kind != Kind::K) return false;
        int p = d.pin[0], n = d.pin[1];
        if ((p != i && n != i) || p == n) continue;
        if (d.kind != Kind::R && d.kind != Kind::C) return false;
        int other = p == i ? n : p;
        if (other < 0 || (neighbor >= 0 && other != neighbor)) return false;
        neighbor = other;
    }
    if (neighbor < 0) return false;
    for (int k=0; k<2; ++k) {
        v[2*i+k] = v[2*neighbor+k];
        if (!low.empty()) low[2*i+k] = low[2*neighbor+k];
    }
    return true;
}

// At DC each ladder segment becomes its total series resistance.
void linearize(const Circuit& c, const vector<Segment>& ports, size_t lines, Stats& stats,
               System& s, vector<AcSweep::ProbeLaw>& differential) {
    bool biased = ac_needs_bias(c);
    DCNodes wide;
    auto linearize_at = [&](const Circuit& network, const Vec& x) {
        if (wide.v.empty()) stamp(network,x,0,s);
        else {
            Vec currents;
            stamp_refined(network,x,wide,s,currents);
        }
        // A frequency-only retune keeps this bias. Device indices refer
        // to the original deck even if line stamps were filtered above.
        for (const auto& q : c.queries) if (q.device_current >= 0) {
            const auto& d = c.devices.at(q.device_current);
            if (!voltage_cap(d) && !continuous_switch(d) && !mos_drain(d)) continue;
            if (differential.empty()) differential.resize(c.devices.size());
            auto& law = differential[q.device_current];
            if (mos_drain(d)) {
                if (!law.mos)
                    law.mos = std::make_shared<MosPoint>(mos_point(c,d,x,wide.v.empty() ? nullptr : &wide));
                continue;
            }
            auto drop = [&](int p, int n) { return wide.v.empty() ? get(x,p)-get(x,n) : wide.drop(p,n); };
            double bias = drop(d.pin[0],d.pin[1]);
            if (voltage_cap(d)) law.terminal = differential_cap(d,bias);
            else {
                double control = drop(d.pin[2],d.pin[3]);
                law.terminal = vswitch_conductance(d,control);
                law.control = vswitch_control_slope(d,control,law.terminal*bias);
            }
        }
    };
    if (!lines && (!biased || ports.empty())) {
        linearize_at(c, biased ? op_refined(c,stats,wide) : Vec(c.size()));
        return;
    }
    Circuit local = c;
    local.cascades.clear();
    auto original = local.devices.size();
    Vec state(c.size());
    if (biased) {
        for (const auto& segment : ports) {
            if (!std::isfinite(segment.resistance))
                throw Error("E_AC_RANGE", "Cascade resistance exceeds the DC range");
            Device& r = local.devices.emplace_back();
            r.name = "cascade resistance";
            r.pin[0] = segment.left;
            r.pin[1] = segment.right;
            r.value = segment.resistance;
        }
        state = lines ? line_op(local, stats) : op_refined(local,stats,wide);
        local.devices.resize(original);
    }
    if (lines) filter_devices(local, [](const Device& d){ return d.kind == Kind::T; });
    linearize_at(local,state);
}

void stamp_ports(const Circuit& c, const vector<Segment>& ports, Entries& matrix, PoleCheck& pole) {
    PhasorStamp add{matrix};
    int next = c.size();
    for (const auto& p : ports) {
        // Keeping Iout as an unknown avoids subtracting nearly equal
        // voltages across very short segments at closely spaced taps.
        int i = next++;
        add(p.left, p.left, p.y);
        add(p.left, i, p.t);
        add(p.right, i, -1);
        add(i, p.right, 1);
        add(i, p.left, -p.t);
        add(i, i, p.z);
    }
    add.pole = &pole;
    for (const auto& d : c.devices) {
        if (d.kind != Kind::T) continue;
        line_phasor(d,next,next+1,flight_turns(c.opt.freq,d.td),add);
        next += 2;
    }
}

} // namespace

bool ac_needs_bias(const Circuit& c) {
    bool driven = false, passive = c.cascades.empty();
    for (const auto& d : c.devices) {
        switch (d.kind) {
        case Kind::R:
            passive &= d.value > 0 && std::isfinite(d.value);
            break;
        case Kind::L: case Kind::K: case Kind::C:
            break;
        case Kind::V: case Kind::I: {
            double value = d.source.at(0,d.value);
            if (!std::isfinite(value)) return true;
            driven |= value != 0;
            break;
        }
        case Kind::G: case Kind::E: case Kind::F: case Kind::H: case Kind::T:
            passive = false;
            break;
        default: return true;
        }
    }
    if (!driven) return false; // zero solves the homogeneous linear equations
    if (!passive) return true;

    // At DC, K transfers no current and capacitors are open. Once ideal
    // voltage differences agree, the positive resistor Laplacian on the
    // contracted graph is invertible modulo one shift per component.
    // Balanced sources therefore prove existence. Only derivatives will
    // be used, so free offsets and circulating DC currents need no values.
    NodeGroups groups(c.nodes+1);
    bool loop = false;
    for (const auto& d : c.devices)
        if (d.kind == Kind::L || d.kind == Kind::V)
            loop |= !groups.join(d.pin[0]+1,d.pin[1]+1);
    if (loop) check_voltage_balance(c);
    for (const auto& d : c.devices)
        if (d.kind == Kind::R) groups.join(d.pin[0]+1,d.pin[1]+1);
    check_current_balance(c,groups,true);
    return false;
}

Result measure_phasor(Phasor value, const Query& q) {
    Result result{projection_unit(q)};
    switch (q.metric) {
    case Metric::Real: result.value = value.real(); break;
    case Metric::Imag: result.value = value.imag(); break;
    case Metric::Mag: result.value = std::abs(value); break;
    case Metric::Decibels: {
        // Avoid subtracting large logs near unity. Scale exceptional
        // magnitudes first so subnormal phasors keep their relative norm.
        double scale = std::max(std::abs(value.real()),std::abs(value.imag()));
        if (scale == 0) result.status = "undefined_db";
        else if (std::isnormal(scale) && scale <= std::numeric_limits<double>::max()/2)
            result.value = 20*std::log10(std::abs(value));
        else result.value = 20*(std::log10(scale) + std::log10(std::abs(value/scale)));
        break;
    }
    case Metric::UnwrappedPhase: // anchored to the first point by ac_sweep
    case Metric::Phase:
        if (value == 0.0)
            result.status = "undefined_phase";
        else
            result.value = std::arg(value) * (180 / std::numbers::pi);
        break;
    default:
        throw Error("E_AC_METRIC", q.name + " requires real, imag, mag or phase");
    }
    if (!std::isfinite(result.value))
        throw Error("E_AC_RANGE", "nonfinite AC result for " + q.name);
    return result;
}

static Phasor difference(const Vec& x, int p, int n) {
    auto read = [&](int k) {
        return k < 0 ? Phasor{} : Phasor{x[2*k], x[2*k+1]};
    };
    return read(p) - read(n);
}

void retain_ac_reciprocals(const Circuit& c, System& s) {
    // A positive resistor adds a positive diagonal and negative cross
    // terms. Only rows with an opposing sign can cancel those stamps.
    vector<bool> opposed;
    for (auto [i,j,g] : s.df) {
        if (i >= c.nodes || j >= c.nodes || !(i == j ? g < 0 : g > 0)) continue;
        if (opposed.empty()) opposed.resize(c.nodes);
        opposed[i] = true;
    }
    // A controlled current can cancel a resistor on a different row
    // through a voltage follower or a series current monitor.
    bool feedback = std::any_of(c.devices.begin(), c.devices.end(),
        [](const Device& d) { return d.kind == Kind::G && d.value; });
    if (!feedback && opposed.empty()) return;
    for (const auto& d : c.devices) if (d.kind == Kind::R) {
        int a = d.pin[0], b = d.pin[1];
        if (a == b) continue;
        if (!feedback && (a < 0 || !opposed[a]) && (b < 0 || !opposed[b])) continue;
        // Compute 1/R - g without first rounding the product g*R.
        // Preserve the complete branch for KCL, including the transpose.
        // The compensated duplicate gather combines high and low only
        // after cancellation with the other devices in the same entry.
        double low = std::fma(-1/d.value, d.value, 1.0) / d.value;
        if (!low) continue;
        if (a >= 0) s.df.push_back({a,a,low});
        if (b >= 0) s.df.push_back({b,b,low});
        if (a >= 0 && b >= 0) {
            s.df.push_back({a,b,-low});
            s.df.push_back({b,a,-low});
        }
    }
}

void append_ac_matrix(const System& s, double omega, Entries& matrix, bool transpose) {
    matrix.reserve(matrix.size() + 2 * (s.df.size() + s.dq.size()));
    for (auto [r, k, g] : s.df) {
        if (transpose) std::swap(r, k);
        matrix.push_back({2*r,   2*k,   g});
        matrix.push_back({2*r+1, 2*k+1, g});
    }
    for (auto [r, k, charge] : s.dq) {
        if (transpose) std::swap(r, k);
        const double b = omega * charge;
        if (!std::isfinite(b) || (b == 0 && charge != 0))
            throw Error("E_AC_RANGE", "AC reactive stamp outside floating-point range");
        matrix.push_back({2*r,   2*k+1, -b});
        matrix.push_back({2*r+1, 2*k,    b});
    }
}

bool tree_ac(const Circuit&, const vector<Segment>&, Results&, Stats&);

Results ac(const Circuit& c, Stats& stats, bool generic) {
    return AcSweep{}.solve(c, stats, generic);
}

int AcSweep::assemble(const Circuit& c, Stats& stats, Results* fast, PoleCheck* deferred) {
    for (const auto& d : c.devices) {
        if (d.kind == Kind::Switch)
            throw Error("E_SWITCH", "Discrete switches need .op or .tran.");
        if (moving_storage(d))
            throw Error("E_AC_MODEL", d.name + " has time-varying storage. AC requires a time-invariant bias.");
    }
    const double omega = (2 * std::numbers::pi) * c.opt.freq;
    if (!(omega > 0) || !std::isfinite(omega))
        throw Error("E_AC_FREQ", "AC requires a positive finite angular frequency");
    auto ports = segments(c, omega);
    size_t lines = 0;
    bool coupled = false;
    for (const auto& d : c.devices) {
        lines += d.kind == Kind::T;
        coupled |= d.kind == Kind::K;
    }
    auto unknowns = c.names.size() + ports.size() + 2*lines;
    if (unknowns > std::numeric_limits<int>::max() / 2)
        throw Error("E_AC_SIZE", "AC system exceeds the matrix index range");

    if (fast && !lines) {
        if (!mesh && tree_ac(c, ports, *fast, stats)) return 0;
        if (ports.empty() && solve_mesh(c, omega, *fast, stats)) return 0;
    }
    if (coupled) check_winding_constraints(c);
    // Scattering adds reference impedances after assembly. Its port
    // currents need not balance inside a bare component.
    if (!factor && !deferred) reference = ac_references(c);

    // Linearize F + dQ/dt = B. With exp(+j omega t) the complex matrix
    // is dF/dx + j omega dQ/dx. Keep each unknown's real and imaginary
    // entries adjacent so a narrow-band network stays narrow.
    if (!factor) {
        linearize(c, ports, lines, stats, derivatives, differential);
        ++linearizations;
        retain_ac_reciprocals(c, derivatives);
        factor = std::make_unique<Linear>();
    }
    // The Jacobians are frequency independent. Delay and cascade stamps
    // are not. Linear checks the coordinates before reusing its pattern.
    matrix.clear();
    append_ac_matrix(derivatives, omega, matrix);
    if (!ports.empty() || lines) {
        PoleCheck pole;
        stamp_ports(c, ports, matrix, deferred ? *deferred : pole);
        if (!deferred) pole.verify(matrix,2*unknowns,stats);
    }
    stats.method = !ports.empty() ? "ac-cascade" : lines ? "ac-line" : "ac";
    return int(unknowns);
}

AcExcitation::AcExcitation(const Circuit& c, int unknowns) : x(2*unknowns) {
    // Parallel sources can cancel *across* the strong/weak split. Defer
    // that split until we have their net current as non-overlapping
    // terms. FastTwoSum passes the exact rounding error to the next
    // expansion, so even a signal below the low part can survive.
    std::map<std::pair<int,int>, Vec> currents;
    bool shift = c.cascades.empty();
    for (const auto& d : c.devices) {
        if (d.kind == Kind::V) {
            x[2*d.branch] = d.source.ac;
            if (shift) {
                double level = d.pin[0] >= 0 ? d.source.ac : -d.source.ac;
                if (!common) common = level;
                shift = (d.pin[0] < 0) != (d.pin[1] < 0) && level != 0 &&
                        std::abs(level-common) <= 0.25*std::abs(common);
            }
        } else if (shift) {
            shift = (d.kind == Kind::R || d.kind == Kind::C) && d.pin[0] >= 0 && d.pin[1] >= 0;
        }
        if (d.kind != Kind::I || !d.source.ac || d.pin[0] == d.pin[1]) continue;
        int a = d.pin[0], b = d.pin[1];
        double value = d.source.ac;
        if (a > b) {
            std::swap(a,b);
            value = -value;
        }
        auto& terms = currents[{a,b}];
        size_t n = 0;
        for (double term : terms) {
            if (std::abs(term) > std::abs(value)) std::swap(term,value);
            double next = value + term;
            if (!std::isfinite(next)) throw Error("E_AC_RANGE", "AC drive outside floating-point range");
            double low = (value-next) + term;
            if (low) terms[n++] = low;
            value = next;
        }
        terms.resize(n);
        if (value) terms.push_back(value);
    }
    // If only grounded voltage sources connect an RC mesh to ground,
    // changing the common voltage leaves all currents unchanged. Center
    // close drives before solving. Their differences are exact by Sterbenz,
    // and an equipotential mesh now has an exactly zero right-hand side.
    if (!shift) common = 0;
    if (common) for (const auto& d : c.devices) if (d.kind == Kind::V)
        x[2*d.branch] -= d.pin[0] >= 0 ? common : -common;

    Vec correction, weak_correction;
    double peak = 0;
    for (const auto& [pins,terms] : currents)
        if (!terms.empty()) peak = std::max(peak,std::abs(terms.back()));
    const double cutoff = peak * std::sqrt(std::numeric_limits<double>::epsilon());
    // Opposing independent currents can hide a much smaller excitation
    // before it reaches either the solve or its residual check.
    auto inject = [&](Vec& drive, Vec& error, int node, double value) {
        if (node < 0) return;
        double& prior = drive[2*node];
        double sum = prior + value;
        double low = std::abs(prior) >= std::abs(value) ? (prior-sum)+value : (value-sum)+prior;
        if (low) {
            if (error.empty()) error.resize(c.nodes);
            error[node] += low;
        }
        prior = sum;
    };
    for (const auto& [pins,terms] : currents) {
        for (double value : terms) {
            // Keep small differential excitations separate even when a
            // weak return spans several different pairs of terminals.
            bool small = std::abs(value) < cutoff;
            if (small && weak.empty()) weak.resize(x.size());
            auto& drive = small ? weak : x;
            auto& error = small ? weak_correction : correction;
            inject(drive,error,pins.first,-value);
            inject(drive,error,pins.second,value);
        }
    }
    // Normalize each injection, retaining the part rounded out of a large
    // local drive. It can be the entire net current of a contact group.
    for (size_t j=0; j<correction.size(); ++j) {
        double a = x[2*j], b = correction[j], sum = a + b;
        double low = std::abs(a) >= std::abs(b) ? (a-sum)+b : (b-sum)+a;
        if (low) {
            if (residual_drive.empty()) residual_drive.resize(x.size());
            residual_drive[2*j] = low;
        }
        x[2*j] = sum;
    }
    for (size_t j=0; j<weak_correction.size(); ++j) weak[2*j] += weak_correction[j];
}

Results AcSweep::solve(const Circuit& c, Stats& stats, bool generic) {
    Results results;
    if (c.opt.band.count)
        throw Error("E_ANALYSIS","Use ac_sweep for a frequency grid.");
    // A reused session can enter here directly. Reduced solvers only
    // know branch unknowns and cannot interpret a device index.
    int unknowns = assemble(c, stats, generic || has_device_current(c) ? nullptr : &results);
    if (!unknowns) return results;
    auto [x,residual_drive,weak,common] = AcExcitation(c,unknowns);
    // Reuse the same factor and check each excitation independently.
    Entries local;
    vector<int> origins;
    if (!reference.empty()) {
        // Each group has a constant-voltage null vector and a dependent
        // sum of KCL rows. Use relative coordinates without editing pins.
        // Keep the original indexing by padding each removed pair with I.
        auto origin = [&](int i) { return i < c.nodes && reference[i] == i; };
        local.reserve(matrix.size());
        for (auto e : matrix)
            if (!origin(e.row/2) && !origin(e.col/2)) local.push_back(e);
        for (int i=0; i<c.nodes; ++i) if (origin(i)) {
            origins.push_back(i);
            local.push_back({2*i,2*i,1});
            local.push_back({2*i+1,2*i+1,1});
        }
        stats.method = "ac-floating";
    }
    AcDrives drives(c,reference.empty() ? matrix : local,*factor);
    AcProjection project;
    if (c.size() > c.nodes && c.cascades.empty())
        project = [&](int i, Vec& v, Vec& low) { return idle_terminal(c,i,v,low); };
    auto solve = [&](Vec& drive) {
        for (int i : origins) drive[2*i] = drive[2*i+1] = 0;
        return drives.solve(drive,stats,false,project);
    };
    auto tail = solve(x);
    Vec residual_tail, weak_tail;
    if (!residual_drive.empty()) residual_tail = solve(residual_drive);
    if (!weak.empty()) weak_tail = solve(weak);
    if (!reference.empty())
        check_ac_returns(c,matrix,reference,{&x,&tail,&residual_drive,&residual_tail,&weak,&weak_tail});
    stats.ac_references = std::move(origins);
    AcNull null(c);
    results.reserve(c.queries.size());
    auto origin = [&](int i) { return i < 0 ? -1 : reference[i]; };
    for (const auto& q : c.queries) {
        const Device* d = q.device_current >= 0 ? &c.devices.at(q.device_current) : nullptr;
        int p = q.index, n = q.negative;
        if (d) {
            int control = d->kind == Kind::G ? 2 : 0;
            p = d->pin[control];
            n = d->pin[control+1];
        }
        if (!reference.empty() && (!q.current || d) && origin(p) != origin(n)) {
            results.push_back({unit(q),0,"undefined_reference"});
            continue;
        }
        // Subtract each voltage pair before adding weak responses and
        // low parts. A contact drop can be smaller than one voltage ulp.
        auto voltage = [&](int p, int n) {
            auto v = difference(x,p,n);
            if (!residual_drive.empty()) v += difference(residual_drive,p,n);
            if (!weak.empty()) v += difference(weak,p,n);
            if (!tail.empty()) v += difference(tail,p,n);
            if (!residual_tail.empty()) v += difference(residual_tail,p,n);
            if (!weak_tail.empty()) v += difference(weak_tail,p,n);
            if (common) v += common*((p >= 0 && p < c.nodes) - (n >= 0 && n < c.nodes));
            return v;
        };
        auto v = null.voltage(p,n,voltage(p,n));
        if (d) {
            if (d->kind == Kind::R) v /= d->value;
            else if (d->kind == Kind::G) v *= d->value;
            else if (mos_drain(*d)) {
                // The bias-dependent rows survive a frequency-only retune.
                // Include private contact voltages and both real/imaginary
                // parts of the displacement current.
                const auto& law = *differential.at(q.device_current).mos;
                auto apply = [&](const Entries& rows) {
                    std::complex<long double> sum{};
                    for (auto e : rows) if (e.row == 0 && e.col >= 0)
                        sum += static_cast<long double>(e.value) *
                               std::complex<long double>(voltage(e.col,-1));
                    return sum;
                };
                auto y = apply(law.df) + std::complex<long double>(0,2*std::numbers::pi*c.opt.freq)*apply(law.dq);
                v = Phasor(y);
            } else if (continuous_switch(*d)) {
                auto law = differential.at(q.device_current);
                v = law.terminal*v + law.control*voltage(d->pin[2],d->pin[3]);
            } else if (d->kind == Kind::C || voltage_cap(*d)) {
                double cap = d->kind == Kind::C ? d->value : differential.at(q.device_current).terminal;
                double b = (2 * std::numbers::pi) * c.opt.freq * cap;
                v = {-b*v.imag(), b*v.real()};
            } else throw Error("E_PROBE", q.probe + " has no AC current law.");
            v /= q.current_copies;
            if (!std::isfinite(v.real()) || !std::isfinite(v.imag()))
                throw Error("E_AC_RANGE", "nonfinite AC current for " + q.name);
        }
        results.push_back(measure_phasor(v, q));
    }
    return results;
}

} // namespace mirch
