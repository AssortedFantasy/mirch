#include "corner.hpp"
#include "dc_balance.hpp"
#include "magnetics.hpp"
#include "storage.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>

namespace mirch {
namespace {
struct Islands {
    vector<int> parent;
    explicit Islands(int n): parent(n+1) { std::iota(parent.begin(), parent.end(), 0); }
    int root(int i) {
        while (i != parent[i]) i = parent[i] = parent[parent[i]];
        return i;
    }
    bool join(int a, int b) {
        int p = root(a+1), n = root(b+1);
        parent[std::max(p,n)] = std::min(p,n);
        return p != n;
    }
    bool join(const Device& d) { return join(d.pin[0], d.pin[1]); }
};

// Constant gate capacitors are physically the same elements as explicit C.
template<class Callback>
void capacitors(const Circuit& c, const Callback& apply) {
    for (const auto& d : c.devices) {
        if (ramp_cap(d) && d.physics->params[0] == d.physics->params[1])
            apply(d.pin[0],d.pin[1],d.physics->params[0],nullptr);
        else if (capacitor_device(d))
            apply(d.pin[0], d.pin[1], d.value, moving_storage(d) || voltage_cap(d) ? &d : nullptr);
        if (d.kind == Kind::NMOS || d.kind == Kind::PMOS) {
            if (d.model.cgs) apply(d.pin[1], d.pin[2], d.model.cgs,nullptr);
            if (d.model.cgd) apply(d.pin[1], d.pin[0], d.model.cgd,nullptr);
        }
    }
}

// A flux law Phi(i,t) contributes dPhi/di to the derivative network.
// For Phi = L0 Is tanh(i/Is), sech² avoids subtracting two nearly
// equal terms as the core approaches saturation.
double incremental(const Device& d, const Vec& x, double t) {
    if (voltage_cap(d)) return differential_cap(d, get(x,d.pin[0])-get(x,d.pin[1]));
    if (!saturating_coil(d)) return storage(d,t);
    const auto& a = d.physics->params;
    double sech = 1/std::cosh(x[d.branch]/a[1]);
    double l = a[0]*sech*sech;
    if (!(l > 0) || !std::isfinite(1/l))
        throw Error("E_STORAGE", d.name + " has unresolved incremental inductance.");
    return l;
}

void stamp_pair(Entries& matrix, int a, int b, double g) {
    if (a == b) return;
    if (a >= 0) matrix.push_back({a,a,g});
    if (b >= 0) matrix.push_back({b,b,g});
    if (a >= 0 && b >= 0) {
        matrix.push_back({a,b,-g});
        matrix.push_back({b,a,-g});
    }
}
} // namespace

SlopeCorners::SlopeCorners(const Circuit& c, vector<int>* mapping): given(c.opt.given) {
    bool v = false, i = false, cap = false, ind = false;
    for (const auto& d : c.devices) {
        switch (d.kind) {
        case Kind::V: v |= d.source.wave != Wave::DC; break;
        case Kind::I: i |= d.source.wave != Wave::DC; break;
        case Kind::Physics:
            if (saturating_coil(d)) { ind = i = true; break; }
            if (!capacitor_device(d)) return;
            [[fallthrough]];
        case Kind::C:
            if (mapping && moving_storage(d)) return; // fixed capacitor probes only
            cap = true;
            v |= moving_storage(d);
            break;
        case Kind::L: ind = true; i |= moving_storage(d); break;
        case Kind::R: case Kind::D: case Kind::G: case Kind::K: break;
        case Kind::NMOS: case Kind::PMOS:
            if (d.model.level != 1) return;
            cap |= d.model.cgs != 0 || d.model.cgd != 0;
            break;
        default: return; // dependent voltage constraints or nonlinear charge
        }
    }
    if (ind && i && !voltage_jumps(c)) return;
    if (mapping || (cap && v)) capacitive.current_network(c,mapping);
    complete = true;
}

// Voltage differences across C and V are continuous. Multiplying the
// jump in KCL by the voltage jump leaves sum_R (delta V)^2/R = 0, so
// resistor voltages are continuous too. Thus delta i_V balances only
// C * delta v' + delta C' * v. Solve KCL on the C,V graph in *slopes*, removing one
// arbitrary common-mode slope per connected component.
void SlopeCorners::Boundary::current_network(const Circuit& c, vector<int>* mapping) {
    Islands graph(c.nodes);
    capacitors(c, [&](int a, int b, double, const Device*) { graph.join(a,b); });
    bool loop = false;
    for (auto& d : c.devices) if (d.kind == Kind::V) loop |= !graph.join(d);
    // A tree has no voltage-source current jump to project. Its capacitor
    // currents are still observable, so the meter needs the tree as well.
    if (!loop && !mapping) return;
    auto& net = *this;
    int size = 0;
    vector<int> node(c.nodes+1,-1);
    for (int i=1; i<=c.nodes; ++i) if (graph.root(i) != i) node[i] = size++;
    capacitors(c, [&](int p, int n, double value, const Device* moving) {
        if (moving) net.moving.push_back({moving,node[p+1],node[n+1]});
        else stamp_pair(net.matrix,node[p+1],node[n+1],value);
    });
    for (auto& d : c.devices) {
        if (d.kind != Kind::V) continue;
        int a = node[d.pin[0]+1], b = node[d.pin[1]+1];
        int j = size++;
        for (auto [k,sign] : {std::pair{a,1.}, std::pair{b,-1.}}) if (k >= 0) {
            net.matrix.push_back({j,k,sign});
            net.matrix.push_back({k,j,sign});
        }
        net.outputs.emplace_back(j,d.branch);
        net.input(d,j,-1);
    }
    if (net.projects() || mapping)
        for (int i=1; i<=c.nodes; ++i)
            if (node[i] >= 0) net.balance.emplace_back(node[i],i-1);
    net.rhs.resize(size);
    if (mapping) *mapping = std::move(node);
}

CapacitorCurrents::CapacitorCurrents(const Circuit& c, Stats* work)
    : slopes(c,&node), balance(DCBalance::currents(c)), stats(work) {
    if (c.prebias)
        throw Error("E_PROBE","Capacitor current needs the released clamp currents. "
                              "Use an explicit current ramp instead of prebias.");
    if (!slopes.supported())
        throw Error("E_PROBE","Instantaneous capacitor current needs a supported slope projection "
                    "with fixed or voltage-dependent capacitors. For net charge alone, use an integral without a current trace.");
}

CapacitorCurrents::~CapacitorCurrents() = default;

void CapacitorCurrents::sample(const Circuit& c, const Vec& x, double begin, double t, bool jump) {
    auto& net = slopes.capacitive;
    std::fill(net.rhs.begin(),net.rhs.end(),0);
    // The arriving bias is DC. Given-state startup instead includes the
    // source slopes at t=0+. A right-limit callback can replace the bias.
    if (net.rhs.empty() || (t == 0 && !jump && !c.opt.given)) return;
    stamp_currents(c,x,t,system,balance.get());
    // F already contains the solved voltage-source currents, so the
    // extra unknowns here are *corrections* to those branch currents.
    for (auto [row,pin] : net.balance) net.rhs[row] = -system.f[pin];
    for (auto& drive : net.inputs) {
        const auto& s = drive.d->source;
        // Use the entire source segment, keeping its slope at the arriving
        // endpoint. Short accepted steps can lose the voltage difference.
        if (s.wave == Wave::Sin) drive.slope = s.sin_slope(t);
        else if (drive.next <= begin) {
            double start = drive.next;
            drive.next = s.next(start);
            drive.slope = std::isfinite(drive.next) ?
                (s.at(drive.next,0)-s.at(start,0))/(drive.next-start) : 0;
        }
        net.rhs[drive.plus] = drive.slope;
    }
    Stats temporary;
    Stats& work = stats ? *stats : temporary;
    net.solve_slopes(t,x,work);
}

double CapacitorCurrents::current(const Device& d, const Vec& x) const {
    auto slope = [&](int pin) { return get(slopes.capacitive.rhs,node[pin+1]); };
    double capacitance = voltage_cap(d) ? incremental(d,x,0) : d.value;
    return capacitance*(slope(d.pin[0])-slope(d.pin[1]));
}

// Sum differentiated KCL over each R,C,V island. Internal currents
// cancel. An isolated L contributes a conductance 1/L. For coupled L
// keep the slope jumps as unknowns and impose delta V = L delta i'.
// A winding internal to one island can have nonzero delta i' even
// though its own voltage jump is zero. Do not invert L or drop it.
bool SlopeCorners::voltage_jumps(const Circuit& c) {
    Islands graph(c.nodes);
    for (auto& d : c.devices)
        if (d.kind == Kind::R || d.kind == Kind::V) graph.join(d);
    capacitors(c, [&](int a, int b, double, const Device*) { graph.join(a,b); });
    // A common shift preserves every terminal difference inside an
    // island. Do not assume this for a device spanning two islands.
    for (auto& d : c.devices) {
        int pins = d.kind == Kind::D ? 2 :
                   d.kind == Kind::NMOS || d.kind == Kind::PMOS || d.kind == Kind::G ? 4 : 0;
        for (int i = 1; i < pins; ++i)
            if (graph.root(d.pin[i]+1) != graph.root(d.pin[0]+1)) return false;
    }
    auto& net = inductive;
    vector<int> node(c.nodes+1,-1);
    for (int i=1; i<=c.nodes; ++i) {
        int p = graph.root(i);
        if (p == 0) continue;
        if (i == p) {
            node[p] = int(net.rhs.size());
            net.rhs.push_back(0);
        }
        node[i] = node[p];
        net.outputs.emplace_back(node[i],i-1);
    }
    // Only groups spanning an island boundary enter this solve.
    // In particular, perfectly coupled coils entirely inside an island
    // must not introduce an unrelated singular slope equation.
    vector<int> slope;
    if (std::any_of(c.devices.begin(),c.devices.end(),
                    [](const Device& d){return d.kind == Kind::K && d.value;})) {
        Islands groups(int(c.devices.size()));
        for (const auto& d : c.devices) if (d.kind == Kind::K && d.value)
            groups.join(d.windings[0],d.windings[1]);
        vector<bool> spans(c.devices.size()+1);
        for (size_t i=0; i<c.devices.size(); ++i) {
            const auto& d = c.devices[i];
            if (d.kind == Kind::L && node[d.pin[0]+1] != node[d.pin[1]+1])
                spans[groups.root(int(i)+1)] = true;
        }
        slope.resize(c.size(),-1);
        for (const auto& d : c.devices) if (d.kind == Kind::K && d.value) {
            if (!spans[groups.root(d.windings[0]+1)]) continue;
            for (int i : d.windings) {
                const auto& winding = c.devices[i];
                if (slope[winding.branch] >= 0) continue;
                int j = slope[winding.branch] = int(net.rhs.size());
                net.rhs.push_back(0);
                net.matrix.push_back({j,j,-winding.value});
                net.balance.emplace_back(j,winding.branch);
                int a = node[winding.pin[0]+1], b = node[winding.pin[1]+1];
                if (a == b) continue;
                for (auto [k,sign] : {std::pair{a,1.}, std::pair{b,-1.}}) if (k >= 0) {
                    net.matrix.push_back({j,k,sign});
                    net.matrix.push_back({k,j,sign});
                }
            }
            int i = slope[c.devices[d.windings[0]].branch], j = slope[c.devices[d.windings[1]].branch];
            double m = mutual_inductance(c,d);
            net.matrix.push_back({i,j,-m});
            net.matrix.push_back({j,i,-m});
        }
    }
    for (auto& d : c.devices) {
        int a = node[d.pin[0]+1], b = node[d.pin[1]+1];
        if (a == b) continue;
        if (d.kind == Kind::L || saturating_coil(d)) {
            if (!slope.empty() && slope[d.branch] >= 0) continue;
            if (driven_storage(d) || saturating_coil(d)) net.moving.push_back({&d,a,b});
            else {
                stamp_pair(net.matrix,a,b,1/d.value);
                net.coils.push_back({&d,a,b});
            }
        }
        if (d.kind == Kind::I) net.input(d,b,a);
    }
    return true;
}

bool SlopeCorners::Boundary::update(double t, bool given, Vec& x, Stats& stats) {
    if (inputs.empty() && moving.empty()) return false;
    std::fill(rhs.begin(),rhs.end(),0);
    bool moved = false;
    for (auto& input : inputs) {
        if (input.next != t) continue;
        const auto& s = input.d->source;
        input.next = s.next(t);
        // SIN has no interior corners. Only its startup can cause a jump.
        double slope = s.wave == Wave::Sin ? s.sin_slope(t) : std::isfinite(input.next) ?
            (s.at(input.next,0)-s.at(t,0))/(input.next-t) : 0;
        double change = slope-input.slope;
        input.slope = slope;
        // Given-state initialization already accounts for the rising slope.
        if ((given && t == 0) || change == 0) continue;
        moved = true;
        if (input.plus >= 0) rhs[input.plus] += change;
        if (input.minus >= 0) rhs[input.minus] -= change;
    }
    for (auto& [d,a,b,next,rate] : moving) {
        if (saturating_coil(*d) || voltage_cap(*d)) continue;
        // Smooth motion contributes a jump only from the DC state to t=0+.
        if (driven_storage(*d)) {
            if (next != t) continue;
            next = d->source.wave == Wave::Tone ? infinity : d->source.next(t);
        }
        const double old = rate;
        rate = storage_rate(*d,t);
        if ((given && t == 0) || rate == old) continue;
        moved = true;
        double change = (rate-old) * (d->kind == Kind::L ? x[d->branch]/storage(*d,t) :
                                       get(x,d->pin[1])-get(x,d->pin[0]));
        if (a >= 0) rhs[a] += change;
        if (b >= 0) rhs[b] -= change;
    }
    return moved && solve(t,x,stats);
}

void SlopeCorners::Boundary::solve_slopes(double t, const Vec& x, Stats& stats) {
    if (factored) linear.resolve(rhs,stats);
    else {
        // A failed stamp or factorization may be followed by a shorter
        // trial. Always restore the static problem, retaining capacity.
        struct Restore {
            Entries& matrix;
            size_t size;
            ~Restore() { matrix.resize(size); }
        } restore{matrix,matrix.size()};
        for (const auto& [d,a,b,next,rate] : moving) {
            double value = incremental(*d,x,t);
            stamp_pair(matrix,a,b,capacitor_device(*d) ? value : 1/value);
        }
        linear.solve(matrix,rhs,stats);
        factored = moving.empty();
    }
}

bool SlopeCorners::Boundary::solve(double t, Vec& x, Stats& stats) {
    solve_slopes(t,x,stats);
    bool changed = false;
    for (auto [from,to] : outputs) if (rhs[from] != 0) {
        x[to] += rhs[from];
        changed = true;
    }
    return changed;
}

// An SDIRK stage current is a weighted difference of charges, not the
// instantaneous derivative. Even a quadratic Q(t) gives O(h) error in i_V.
// Recover only algebraic coordinates, holding every capacitor voltage and
// inductor current fixed. The linear systems are the same as at corners.
void SlopeCorners::Boundary::project(double t, Vec& x, const Vec& f, Stats& stats) {
    if (!projects()) return;
    std::fill(rhs.begin(),rhs.end(),0);
    auto add = [&](int p, int n, double value) {
        if (p >= 0) rhs[p] += value;
        if (n >= 0) rhs[n] -= value;
    };
    // For capacitive loops the old branch current is in f. For coupled
    // windings this imposes delta V - L i' = -V in the projection.
    for (auto [row,node] : balance) rhs[row] = -f[node];
    for (const auto& drive : inputs) {
        const auto& s = drive.d->source;
        add(drive.plus,drive.minus,s.wave == Wave::Sin ? s.sin_slope(t) : drive.slope);
    }
    // Across an inductive cutset, sum i' = (v-L'i)/L with the source
    // derivatives, and solve for the missing common-mode voltage shifts.
    for (auto [d,a,b] : coils) add(a,b,-f[d->branch]/d->value);
    for (const auto& [d,a,b,next,rate] : moving) {
        double s = (d->source.wave == Wave::Tone || d->source.wave == Wave::Sin) ? storage_rate(*d,t) : rate;
        if (!capacitor_device(*d))
            add(a,b,(s*x[d->branch]-f[d->branch])/incremental(*d,x,t));
        else
            add(a,b,-s*(get(x,d->pin[0])-get(x,d->pin[1])));
    }
    solve(t,x,stats);
}

void SlopeCorners::project(double t, Vec& x, const Vec& f, Stats& stats) {
    capacitive.project(t,x,f,stats);
    inductive.project(t,x,f,stats);
}

// When the projection is unavailable, a capacitor with one free terminal
// still has its current fixed by ordinary KCL there. A path through
// R,C,V also rules out an inductor spanning an ideal current cutset.
void check_open_motion(const Circuit& c) {
    vector<int> constraints(c.nodes);
    Islands shunts(c.nodes);
    for (const auto& d : c.devices) {
        if (d.kind == Kind::R || d.kind == Kind::V || capacitor_device(d)) shunts.join(d);
        if (d.kind == Kind::R || d.kind == Kind::I || d.kind == Kind::L ||
            d.kind == Kind::G || d.kind == Kind::D) continue;
        for (int i : d.pin) if (i >= 0) ++constraints[i];
    }
    for (const auto& d : c.devices) if (moving_storage(d) || saturating_coil(d)) {
        int a = d.pin[0], b = d.pin[1];
        if (a == b) continue;
        if (d.kind == Kind::L || saturating_coil(d)) {
            if (shunts.root(a+1) == shunts.root(b+1)) continue;
        } else if ((a >= 0 && constraints[a] == 1) || (b >= 0 && constraints[b] == 1)) continue;
        throw Error("E_STORAGE", d.name +
            " may require an algebraic current or voltage projection unsupported with these device laws.");
    }
}

bool SlopeCorners::update(double t, Vec& x, Stats& stats) {
    bool i = capacitive.update(t,given,x,stats);
    bool v = inductive.update(t,given,x,stats);
    return i || v;
}
} // namespace mirch
