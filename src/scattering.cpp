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

// Use a voltage-scaled branch current u = Z I at each network port.
// V-u = sqrt(Z) S inv(sqrt(Z)) (V+u) avoids inverting I+S or I-S at
// ideal opens, shorts and throughs. Both sides retain the large terms
// when the reflected wave V-u vanishes under a matched termination.
void connect(PhasorStamp add, int start, const WaveNetwork& network, double hz, auto node) {
    const auto& z = network.data.ohms;
    const int count = int(z.size());
    auto s = network.data.at(hz,network.delays);
    for (int i=0; i<count; ++i) {
        auto [p,n] = network.pins[i];
        int u = start+i;
        add(node(p),u,1/z[i]);
        add(node(n),u,-1/z[i]);
        add(u,node(p),1);
        add(u,node(n),-1);
        add(u,u,-1);
        for (int j=0; j<count; ++j) {
            auto sij = s[size_t(i)*count+j];
            if (sij == 0.) continue;
            long double ratio = std::sqrt((long double)z[i]) / std::sqrt((long double)z[j]);
            auto scale = [&](double x) {
                double y = double(x*ratio);
                if (!std::isfinite(y) || (y == 0 && x != 0))
                    throw Error("E_PORT_RANGE","Network wave outside floating-point range.");
                return y;
            };
            Phasor t{scale(sij.real()),scale(sij.imag())};
            auto [a,b] = network.pins[j];
            add(u,node(a),-t);
            add(u,node(b),t);
            add(u,start+j,-t);
        }
    }
}

int validate(const Circuit& c, const vector<WavePort>& ports, const vector<WaveNetwork>& networks) {
    if (c.opt.analysis != Analysis::AC)
        throw Error("E_PORT", "Use an AC deck to set the bias and frequency.");
    for (const auto& d : c.devices)
        if ((d.kind == Kind::V || d.kind == Kind::I) && d.source.ac != 0)
            throw Error("E_PORT_DRIVE", "Remove the AC drive from " + d.name +
                        ". Keep its DC bias. Ports supply the small-signal excitation.");
    if (ports.empty()) throw Error("E_PORT", "Specify at least one --port POS,NEG,Z.");
    int nodes = c.nodes;
    for (const auto& net : networks) {
        if (net.pins.size() != net.data.ohms.size() || net.pins.empty())
            throw Error("E_PORT", "Supply one terminal pair per Touchstone port.");
        for (auto [p,n] : net.pins) {
            if (is_thermal_node(c,p) || is_thermal_node(c,n) || p == n || std::min(p,n) < -1)
                throw Error("E_PORT", "Each network port needs two distinct electrical nodes.");
            if (std::max(p,n) >= std::numeric_limits<int>::max()/2)
                throw Error("E_AC_SIZE", "Too many AC nodes.");
            nodes = std::max(nodes,std::max(p,n)+1);
        }
    }
    std::set<std::pair<int,int>> seen;
    for (const auto& [p,n,z] : ports) {
        if (is_thermal_node(c,p) || is_thermal_node(c,n) || p == n || std::min(p,n) < -1 || std::max(p,n) >= nodes)
            throw Error("E_PORT", "Each port needs two distinct electrical nodes.");
        if (!seen.emplace(std::minmax(p,n)).second)
            throw Error("E_PORT", "Two ports use the same terminal pair.");
        if (!(z > 0 && std::isfinite(z) && std::isfinite(1/z)))
            throw Error("E_PORT", "A port reference must be a positive finite resistance.");
    }
    return nodes-c.nodes;
}

// A file measured at its own references needs no electrical solve. Require
// a one-to-one mapping to independent grounded pairs. A shared node in
// a differential loop, a termination edit or another network needs MNA.
bool direct(const vector<WavePort>& ports, const WaveNetwork& net, const Vec& hz,
            vector<vector<Phasor>>& points) {
    size_t n = ports.size();
    if (net.pins.size() != n) return false;
    vector<size_t> order;
    Vec sign;
    for (auto [p,m,z] : ports) {
        if (std::min(p,m) != -1) return false;
        auto it = std::find_if(net.pins.begin(),net.pins.end(),[&](auto pair){
            return pair == std::pair{p,m} || pair == std::pair{m,p};
        });
        if (it == net.pins.end()) return false;
        size_t k = it-net.pins.begin();
        if (net.data.ohms[k] != z) return false;
        order.push_back(k);
        sign.push_back(p == it->first ? 1 : -1);
    }
    for (double f : hz) {
        auto s = net.data.at(f,net.delays);
        auto& result = points.emplace_back(n*n);
        for (size_t i=0; i<n; ++i)
            for (size_t j=0; j<n; ++j)
                result[i*n+j] = sign[i]*sign[j]*s[order[i]*n+order[j]];
    }
    return true;
}

vector<Phasor> point(const Circuit& c, const vector<WavePort>& ports, AcSweep& sweep, Stats& stats,
                     const vector<WaveNetwork>& networks, int junctions) {
    // Apply terminations only after linearizing the original, unloaded DC
    // operating point. Reuse the same device derivatives for the whole sweep.
    PoleCheck pole;
    int original = 0;
    if (c.size() || networks.empty()) {
        original = sweep.assemble(c,stats,nullptr,&pole);
    } else {
        // Pure S interconnections may also have a sampled DC point.
        if (!(c.opt.freq >= 0 && std::isfinite(c.opt.freq)))
            throw Error("E_AC_FREQ","Expected a nonnegative finite frequency.");
        sweep.matrix.clear();
        if (!sweep.factor) sweep.factor = std::make_unique<Linear>();
    }
    size_t extra = size_t(junctions) + ports.size();
    for (const auto& net : networks) extra += net.pins.size();
    if (extra > size_t(std::numeric_limits<int>::max()/2 - original))
        throw Error("E_AC_SIZE", "Too many port variables for the AC matrix.");
    // New nodes follow the original branches, lines and ladder variables.
    auto node = [&](int k) { return k < c.nodes ? k : original+(k-c.nodes); };
    int base = original+junctions;
    for (const auto& net : networks) {
        connect({sweep.matrix},base,net,c.opt.freq,node);
        base += int(net.pins.size());
    }
    const int count = int(ports.size());
    for (int i=0; i<count; ++i) {
        auto [p,n,z] = ports[i];
        terminate(sweep.matrix,base+i,{node(p),node(n),z});
    }
    // An open line may be singular at a cardinal angle, even though the
    // terminated measurement is perfectly well posed there.
    pole.verify(sweep.matrix,2*(base+count),stats);
    AcDrives drives(c, sweep.matrix, *sweep.factor);
    vector<Phasor> s(size_t(count)*count);
    Vec x(2*(base+count));
    for (int j=0; j<count; ++j) {
        auto [p,n,z] = ports[j];
        std::fill(x.begin(), x.end(), 0);
        if (p >= 0) x[2*node(p)] = 1/z;
        if (n >= 0) x[2*node(n)] = -1/z;
        x[2*(base+j)] = 1;
        auto tail = drives.solve(x,stats,true,[&](int bad, Vec& high, Vec& low) {
            return networks.empty() && balance_null(c,ports,j,bad,high,low);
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
    if (networks.empty() && std::all_of(c.devices.begin(),c.devices.end(),[](const Device& d){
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
                                  bool generic, const vector<WaveNetwork>& networks) {
    int junctions = validate(c,ports,networks);
    if (hz.empty()) throw Error("E_AC_FREQ", "Specify at least one AC frequency.");
    vector<vector<Phasor>> points;
    if (!generic && !c.size() && networks.size() == 1 && direct(ports,networks.front(),hz,points)) {
        stats.method = "touchstone-direct";
        return points;
    }
    if (networks.empty() && !generic && rc_waves(c,ports,hz,points,stats)) return points;
    points.clear();
    Circuit local;
    vector<WavePort> shifted;
    bool rebase = networks.empty() && local_references(c,ports,local,shifted);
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
            points.push_back(point(circuit,rebase ? shifted : ports,sweep,stats,networks,junctions));
        } catch (const Error& e) {
            throw Error(e.code,"AC point " + std::to_string(points.size()+1) + " · " + e.what(),e.dc);
        }
    }
    stats.method = !networks.empty() ? "ac-waves-network" : rebase ? "ac-waves-local" : "ac-waves";
    return points;
}

} // namespace mirch
