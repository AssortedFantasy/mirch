#include "scattering.hpp"
#include "port_reference.hpp"
#include "line_phasor.hpp"
#include "port_balance.hpp"
#include "physics_models.hpp"

#include <algorithm>
#include <cmath>
#include <set>

namespace mirch {
namespace {

// Use the outgoing voltage wave b as an independent unknown. With a
// incident, Vp - Vn = a + b and I into the circuit = (a - b)/Z. This
// avoids both converting an open-circuit impedance matrix (it might
// not exist) and subtracting the full incident wave after the solve.
void terminate(Entries& matrix, int k, WavePort port) {
    const auto [p,n,z] = port;
    auto add = [&](int i, int j, double x) {
        if (i < 0 || j < 0) return;
        matrix.push_back({2*i,2*j,x});
        matrix.push_back({2*i+1,2*j+1,x});
    };
    add(p,k,1/z);
    add(n,k,-1/z);
    add(k,p,1);
    add(k,n,-1);
    add(k,k,-1);
}

void validate(const Circuit& c, const vector<WavePort>& ports) {
    if (c.opt.analysis != Analysis::AC)
        throw Error("E_PORT", "Use an AC deck to set the bias and frequency.");
    for (const auto& d : c.devices)
        if ((d.kind == Kind::V || d.kind == Kind::I) && d.source.ac != 0)
            throw Error("E_PORT_DRIVE", "Remove the AC drive from " + d.name +
                        ". Keep its DC bias. Ports supply the small-signal excitation.");
    if (ports.empty()) throw Error("E_PORT", "Specify at least one --port POS,NEG,Z.");
    std::set<std::pair<int,int>> seen;
    for (const auto& [p,n,z] : ports) {
        if (is_thermal_node(c,p) || is_thermal_node(c,n) || p == n || std::min(p,n) < -1 || std::max(p,n) >= c.nodes)
            throw Error("E_PORT", "Each port needs two distinct electrical nodes.");
        if (!seen.emplace(std::minmax(p,n)).second)
            throw Error("E_PORT", "Two ports use the same terminal pair.");
        if (!(z > 0 && std::isfinite(z) && std::isfinite(1/z)))
            throw Error("E_PORT", "A port reference must be a positive finite resistance.");
    }
}

vector<Phasor> point(const Circuit& c, const vector<WavePort>& ports, AcSweep& sweep, Stats& stats) {
    // Apply terminations only after linearizing the original, unloaded DC
    // operating point. Reuse the same device derivatives for the whole sweep.
    PoleCheck pole;
    const int base = sweep.assemble(c,stats,nullptr,&pole);
    if (ports.size() > size_t(std::numeric_limits<int>::max()/2 - base))
        throw Error("E_AC_SIZE", "Too many port variables for the AC matrix.");
    const int count = int(ports.size());
    for (int i=0; i<count; ++i) terminate(sweep.matrix,base+i,ports[i]);
    // An open line may be singular at a cardinal angle, even though the
    // terminated measurement is perfectly well posed there.
    pole.verify(sweep.matrix,2*(base+count),stats);
    AcDrives drives(c, sweep.matrix, *sweep.factor);
    vector<Phasor> s(size_t(count)*count);
    Vec x(2*(base+count));
    for (int j=0; j<count; ++j) {
        auto [p,n,z] = ports[j];
        std::fill(x.begin(), x.end(), 0);
        if (p >= 0) x[2*p] = 1/z;
        if (n >= 0) x[2*n] = -1/z;
        x[2*(base+j)] = 1;
        auto tail = drives.solve(x,stats,true,[&](int bad, Vec& high, Vec& low) {
            return balance_null(c,ports,j,bad,high,low);
        });
        for (int i=0; i<count; ++i) {
            // One volt incident. Normalize each voltage wave by sqrt(Z)
            // before taking the ratio, even with unequal references.
            long double scale = std::sqrt(static_cast<long double>(z)) / std::sqrt(static_cast<long double>(ports[i].ohms));
            auto value = [&](int k) {
                long double v = x[k];
                if (!tail.empty()) v += tail[k];
                double y = double(v * scale);
                if (!std::isfinite(y) || (y == 0 && v != 0))
                    throw Error("E_PORT_RANGE","Power wave outside floating-point range.");
                return y;
            };
            int k = 2*(base+i);
            s[size_t(i)*count+j] = {value(k),value(k+1)};
        }
    }
    // Each pair of transmissions is computed from two different RHSs.
    // In an RC network the normalized complex values must be reciprocal.
    // A tiny absolute difference can be the whole signal at a weak tap.
    if (std::all_of(c.devices.begin(),c.devices.end(),[](const Device& d){
            return d.kind == Kind::R || d.kind == Kind::C;
        })) {
        for (int i=0; i<count; ++i) for (int j=0; j<i; ++j) {
            auto a = s[size_t(i)*count+j], b = s[size_t(j)*count+i];
            // Near a null, allow for roundoff in the extended-precision
            // residual at one volt incident. Apply that test in BOTH
            // directions, as voltage ratios can differ by many decades.
            auto [lo,hi] = std::minmax(ports[i].ohms,ports[j].ohms);
            const auto floor = 8 * std::numeric_limits<long double>::epsilon() *
                               std::sqrt(static_cast<long double>(lo)/hi);
            if (std::abs(a-b) > floor + 1e-8*std::max(std::abs(a),std::abs(b)))
                throw Error("E_RESIDUAL","Cannot resolve reciprocal transmission between ports " +
                            std::to_string(j+1) + " and " + std::to_string(i+1) +
                            ". Check impedance ratios or a possible transmission null.");
        }
    }
    return s;
}
} // namespace

bool rc_waves(const Circuit&, const vector<WavePort>&, const Vec&, vector<vector<Phasor>>&, Stats&);

vector<vector<Phasor>> scattering(Circuit& c, const vector<WavePort>& ports, const Vec& hz, Stats& stats,
                                  bool generic) {
    validate(c,ports);
    if (hz.empty()) throw Error("E_AC_FREQ", "Specify at least one AC frequency.");
    vector<vector<Phasor>> points;
    if (!generic && rc_waves(c,ports,hz,points,stats)) return points;
    points.clear();
    Circuit local;
    vector<WavePort> shifted;
    bool rebase = local_references(c,ports,local,shifted);
    Circuit& circuit = rebase ? local : c;
    struct Restore {
        double& value;
        double original;
        ~Restore() { value = original; }
    } restore{circuit.opt.freq,circuit.opt.freq};
    AcSweep sweep;
    for (double f : hz) {
        circuit.opt.freq = f;
        try {
            points.push_back(point(circuit,rebase ? shifted : ports,sweep,stats));
        } catch (const Error& e) {
            throw Error(e.code,"AC point " + std::to_string(points.size()+1) + " · " + e.what(),e.dc);
        }
    }
    stats.method = rebase ? "ac-waves-local" : "ac-waves";
    return points;
}

} // namespace mirch
