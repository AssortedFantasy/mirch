#pragma once

#include "analysis.hpp"
#include "stamp.hpp"
#include "physics_models.hpp"
#include "behavior_states.hpp"
#include "panels.hpp"
#include "../bias.hpp"
#include "../device_plan.hpp"
#include "../junction_diode.hpp"
#include "../node_groups.hpp"
#include <algorithm>
#include <complex>
#include <cmath>
#include <optional>
#include <sstream>

namespace mirch::rf {
// Accumulate only distinct device terminal pairs. A Fourier coefficient
// of a device slope contributes to every pair of harmonics separated by
// that difference. Evaluate the slope once, then reuse it in the convolution.
struct Stream {
    int row, col;
    Spectrum f, q;
    void project(const Strips& strips, int phase) {
        strips.project(f,phase);
        strips.project(q,phase);
    }
    void transform(const Strips& strips, const Panels& panels) {
        auto analyze = [&](Spectrum& v) {
            if (panels.rule.empty()) strips.columns(v,true);
            else if (std::any_of(v.begin(),v.end(),[](Complex y) { return y != 0.; }))
                panels.project(v,strips);
        };
        analyze(f);
        analyze(q);
    }
    Complex value(int index, double omega) const {
        return q.empty() ? f[index] : f[index] + Complex(0,omega)*q[index];
    }
};

// The Fourier equations need every nonlinear unknown, including private
// states and branch currents. Port selection starts with node rows only
// and appends branch rows after the node block.
inline vector<int> terminals(const Circuit& active, bool branches = true) {
    vector<int> pins;
    auto include = [&](int i) { if (i >= 0) pins.push_back(i); };
    for (const auto& d : active.devices) {
        for (int i : d.pin) include(i);
        if (d.physics) for (int i : d.physics->extra_pins) include(i);
        for (int i = 0; i < d.physics_count; ++i) include(d.physics_start+i);
        if (branches) include(d.branch);
#ifdef MIRCH_BSIM4
        for (int i = 0; i < d.bsim_count; ++i) include(d.bsim_start+i);
#endif
#ifdef MIRCH_OSDI
        if (d.osdi_binding) {
            for (int p : d.osdi_binding->pins) include(p);
            if (branches) for (int p : d.osdi_binding->flows) include(p);
        }
        for (int i = 0; i < d.osdi_count; ++i) include(d.osdi_start+i);
#endif
    }
    std::sort(pins.begin(),pins.end());
    pins.erase(std::unique(pins.begin(),pins.end()),pins.end());
    return pins;
}

// Store sub-ulp corrections through Newton and through each linear row.
// Without the second component a well-resolved 1 uA load can disappear
// when only a 1 aV drop separates its terminal and the supply.
inline void subtract_matrix(const Entries& matrix, const Vec& x, const Vec& low,
                            Vec& residual, Vec& roundoff) {
    for (auto [r,k,a] : matrix) {
        double term = -a*x[k];
        double sum = residual[r]+term;
        roundoff[r] += add_error(residual[r],term,sum)
                       + (std::fma(-a,x[k],-term) - a*low[k]);
        residual[r] = sum;
    }
}

struct Balance {
    static constexpr int max_coefficients = 2048;
    const Circuit& nonlinear;
    const Basis& b;
    const Vec& drive;
    Stats& stats;
    Entries admittance;
    PoleCheck pole;
    vector<int> pins, reduced;
    BehavioralStates states;
    vector<bool> external;
    enum class Gate { None, Fixed, FreeReturn, Loaded };
    vector<Gate> gates;
    // A series gate resistance may carry much more current than the
    // tunnel path. Sum external and private gate rows to cancel it.
    // Only a terminal shared exclusively by gates permits this sum.
    vector<vector<int>> gate_contacts;
    bool gate_current = false, prescribed_gates = false;
    const vector<Surface> surfaces;
    enum class Terminal { None, Diode, Junction, Bipolar, Channel, Gate };
    struct CurrentCheck {
        Terminal kind = Terminal::None;
        int branch = -1;
    };
    vector<CurrentCheck> free_terminal;
    bool bipolar_current = false, switched = false;

    Balance(const Circuit& active, const Basis& basis, const Vec& rhs, Stats& counters,
            const Circuit& original, const vector<int>& port = {})
        : nonlinear(active), b(basis), drive(rhs), stats(counters),
          pins(terminals(active)), reduced(b.n,-1), surfaces(mos_surfaces(active)) {
        for (int i = 0; i < int(pins.size()); ++i) reduced[pins[i]] = i;
        if (b.size() > max_coefficients || pins.size() > 128)
            throw Error("E_HB_SIZE", "Reduce nonlinear harmonics or circuit size for dense mode coupling.");
        states.prepare(active,b);
        gates.assign(b.n,Gate::None);
        free_terminal.resize(b.n);
        bipolar_current = std::any_of(active.devices.begin(),active.devices.end(),
            [](const Device& d) { return d.kind == Kind::NPN || d.kind == Kind::PNP; });
        switched = active.opt.harmonics2 && !surfaces.empty() &&
            std::all_of(active.devices.begin(),active.devices.end(),[](const Device& d) {
                return (d.kind == Kind::NMOS || d.kind == Kind::PMOS) &&
                       d.model.level == 1 && d.model.gamma == 0;
            });
        // At omitted frequencies an ideal voltage drive can absorb any
        // current without moving its terminal. Trace it before reduction.
        auto fixed_nodes = [&] {
            NodeGroups fixed(original.nodes+1);
            for (const auto& d : original.devices)
                if (d.kind == Kind::V) fixed.join(d.pin[0]+1,d.pin[1]+1);
            return fixed;
        };
        if (bipolar_current || active.opt.harmonics2) {
            auto fixed = fixed_nodes();
            auto index = [&](int i) { return port.empty() ? i : port[i]; };
            for (const auto& d : original.devices) {
                Terminal kind;
                if (d.kind == Kind::NPN || d.kind == Kind::PNP) kind = Terminal::Bipolar;
                else if (switched && (d.kind == Kind::NMOS || d.kind == Kind::PMOS))
                    kind = Terminal::Channel;
                else if (active.opt.harmonics2 && (d.kind == Kind::D || junction_diode(d))) {
                    // A voltage constraint across the diode fixes its junction
                    // unless the contact can drop voltage at omitted modes.
                    bool held = fixed.find(d.pin[0]+1) == fixed.find(d.pin[1]+1);
                    if (junction_diode(d)) {
                        if (!held || junction_resistance(d,active.opt.temp_c+273.15) > 0)
                            free_terminal[index(d.physics_start)] = {Terminal::Junction,index(d.branch)};
                        continue;
                    }
                    if (held) continue;
                    kind = Terminal::Diode;
                } else continue;
                for (int pin : d.pin) if (fixed.find(pin+1)) {
                    auto& row = free_terminal[index(pin)];
                    // A shared node uses one net current. Keep the
                    // transistor label if a shunt diode is present.
                    row.kind = std::max(row.kind,kind);
                }
            }
        }
#ifdef MIRCH_BSIM4
        gate_current = std::any_of(active.devices.begin(),active.devices.end(),
            [](const Device& d) { return d.bsim && d.bsim_gate_current; });
        if (gate_current) {
            // Only paths of ideal independent voltage sources to ground
            // fix a voltage at omitted harmonics. A stiff gate drive
            // alone cannot absorb the other end of a tunneling current.
            // Trace the original network before mapping to reduced ports.
            auto fixed = fixed_nodes();
            for (const auto& d : original.devices) if (d.bsim && d.bsim_gate_current) {
                auto terminals = bsim_intrinsic_pins(d);
                int gate = terminals[1];
                if (gate < 0) continue;
                int row = port.empty() ? gate : port[gate];
                Gate path = Gate::Fixed;
                for (int i : terminals) if (fixed.find(i+1) != 0) path = Gate::FreeReturn;
                if (fixed.find(gate+1) != 0) path = Gate::Loaded;
                gates[row] = std::max(gates[row],path);
            }
            prescribed_gates = std::find(gates.begin(),gates.end(),Gate::Loaded) == gates.end();
            if (active.opt.harmonics2) {
                vector<bool> shared(b.n);
                vector<std::pair<int,int>> contacts;
                for (const auto& d : active.devices) {
                    auto mark = [&](int i) { if (i >= 0) shared[i] = true; };
                    for (int j = 0; j < 4; ++j)
                        if (j != 1 || !d.bsim || !d.bsim_gate_current) mark(d.pin[j]);
                    if (d.physics) for (int i : d.physics->extra_pins) mark(i);
#ifdef MIRCH_OSDI
                    if (d.osdi_binding) for (int i : d.osdi_binding->pins) mark(i);
#endif
                    if (d.bsim && d.bsim_gate_current) bsim_intrinsic_pins(d,&contacts);
                }
                vector<vector<int>> groups(b.n);
                for (auto [pin,inner] : contacts)
                    if (!shared[pin] && gates[pin] == Gate::None) groups[pin].push_back(inner);
                for (int i : pins) if (!groups[i].empty()) {
                    groups[i].push_back(i);
                    gate_contacts.push_back(std::move(groups[i]));
                }
            }
        }
#endif
    }

    // At a junction connected only to nonlinear devices the terminal
    // sum is the residual itself. Dividing by it cannot show convergence.
    // Mark rows with a separate linear current or independent drive.
    void identify_external_rows() {
        external.assign(b.n,false);
        auto mark = [&](int r) {
            // DC has one slot per unknown. Each subsequent mode has two.
            int i = r < b.n ? r : ((r-b.n)/2)%b.n;
            external[i] = true;
        };
        for (auto [r,k,a] : admittance) if (a != 0) mark(r);
        for (int r = 0; r < b.size(); ++r) if (drive[r] != 0) mark(r);
    }

    void add_slope(const Stream& d, const Strips& g, Entries& jac) const {
        for (int h = 0; h < b.count(); ++h) {
            const auto& out = b.modes[h];
            int r = b.real(h,d.row);
            for (int m = 0; m < b.count(); ++m) {
                const auto& in = b.modes[m];
                int k = b.real(m,d.col);
                Complex a = d.value(g.mode(out.k-in.k,out.l-in.l),out.omega);
                Complex v = m ? d.value(g.mode(out.k+in.k,out.l+in.l),out.omega) : 0.;
                // Positive and negative input modes move as a conjugate pair.
                // d/dRe = A+B, d/dIm = j(A-B). DC has no imaginary column.
                jac.push_back({r,k,(a+v).real()});
                if (m) jac.push_back({r,k+1,(v-a).imag()});
                if (h) jac.push_back({r+1,k,(a+v).imag()});
                if (h && m) jac.push_back({r+1,k+1,(a-v).real()});
            }
        }
    }

    struct Residual {
        Vec value, scale;
    };

    double norm(const Vec& residual, const Vec& scale) const {
        double worst = 0;
        for (int h = 0; h < b.count(); ++h) {
            for (int i = 0; i < b.n; ++i) {
                double error = std::abs(b.get(residual,h,i)) / scale[i];
                if (!std::isfinite(error)) throw Error("E_HB_RANGE", "Nonfinite harmonic residual.");
                worst = std::max(worst,error);
            }
        }
        return worst;
    }

    struct TerminalPower {
        int row = -1;
        double rms = 0, fraction = 1;
        bool contacts = false;
        Terminal kind = Terminal::Gate;

        string describe(const Circuit& c, bool stalled = false) const {
            std::ostringstream out;
            out << (stalled ? "At the stalled iterate, the" : "The")
                << " retained modes including DC at " << c.names[row] << " capture "
                << 100*fraction << "% of the sampled mean-square "
                << (kind == Terminal::Gate ? "gate current (" :
                    kind == Terminal::Bipolar ? "current at a BJT terminal (" :
                    kind == Terminal::Channel ? "current at a MOS terminal (" :
                    kind == Terminal::Junction ? "diode junction current (" :
                    "current at a diode terminal (")
                << rms << " A RMS, "
                << (kind == Terminal::Junction ? "junction conduction" :
                    contacts ? "combined conduction across the gate contacts" :
                    "combined conduction at this node") << ").";
            return out.str();
        }
    };

    struct HalfGrids {
        Vec a, z;
        bool hidden_a = false, hidden_z = false;
        TerminalPower unresolved;
        vector<TerminalPower> severe;

        void observe(TerminalPower power) {
            if (power.kind == Terminal::Gate && power.fraction < .1) severe.push_back(power);
            if (power.fraction < unresolved.fraction) unresolved = power;
        }
    };

    struct Extrema { double lo = infinity, hi = -infinity; };

    // A two-axis FFT can miss an entire region, even with conduction
    // everywhere. Check both signs of each switching surface separately.
    // Bilinear interpolation errs by at most sum(max|v''| * step^2/8).
    void coverage(const Grid& grid, const Vec& x, const vector<Extrema>& range,
                  HalfGrids& test) const {
        auto coeff = [&](int i, int h) { return i < 0 ? Complex{} : b.get(x,h,i); };
        auto check = [&](int p, int n, double threshold, Extrema limits) {
            auto [lo,hi] = limits;
            if (lo < 0 && hi > 0) return;
            double bias = (coeff(p,0)-coeff(n,0)).real()-threshold;
            double swing = 0, a = 0, z = 0;
            for (int h = 1; h < b.count(); ++h) {
                const auto& m = b.modes[h];
                double amplitude = 2*std::abs(coeff(p,h)-coeff(n,h));
                swing += amplitude;
                a += amplitude*m.k*m.k;
                z += amplitude*m.l*m.l;
            }
            if (grid.transpose) std::swap(a,z);
            a *= (turn/grid.a.n)*(turn/grid.a.n)/8;
            z *= (turn/grid.b.n)*(turn/grid.b.n)/8;
            double limit = hi <= 0 ? std::min(bias+swing,hi+a+z)
                                   : std::min(swing-bias,a+z-lo);
            if (limit <= 32*std::numeric_limits<double>::epsilon()*(std::abs(bias)+swing))
                return;
            if (a >= z) test.hidden_a = true;
            else test.hidden_z = true;
        };
        for (size_t i = 0; i < range.size(); ++i) {
            auto [p,n,threshold] = surfaces[i];
            check(p,n,threshold,range[i]);
        }
    }

    // BSIM4 gate tunneling can give a narrow pulse with a steep knee.
    // A uniform grid can move that pulse between samples as the Newton
    // bias changes. Check the secant defect of both I and dI/dphase.
    // A clipped exponential has a slope jump even when the value is
    // almost linear on the panel. Localize that knee before increasing
    // the entire grid. This heuristic only chooses quadrature nodes.
    Vec current_cuts(const Grid& g, const Vec& x) const {
        Vec cuts;
        if (g.b.n != 1 || !gate_current) return cuts;
        System s;
        // With a loaded gate the gate waveform itself changes with
        // the omitted current. Keep its conservative value-only mesh.
        const bool prescribed = prescribed_gates;
        Vec state(b.n), rate(b.n);
        auto sample = [&](double phase) {
            Complex z = std::polar(1.,phase);
            for (int i : pins) {
                Complex v{}, dv{};
                for (int h = b.count()-1; h > 0; --h) {
                    Complex u = b.get(x,h,i);
                    v = (v+u)*z;
                    if (prescribed) dv = (dv+double(h)*u)*z;
                }
                state[i] = x[i] + 2*v.real();
                rate[i] = -2*dv.imag();
            }
            ++stats.hb_samples;
            stamp(nonlinear,state,0,s);
            if (!prescribed) return s.f;
            Vec y = s.f;
            y.resize(2*b.n);
            for (auto [i,j,g] : s.df) y[b.n+i] += g*rate[j];
            return y;
        };
        auto refine = [&](auto&& self, double a, double z, const Vec& f, const Vec& h) -> void {
            if (z-a < 1e-12) return;
            double mid = (a+z)*.5;
            Vec m = sample(mid);
            for (int i : pins) {
                // Ignore sub-pA bends when choosing the mesh.
                double peak = std::max({5e-11,std::abs(f[i]),std::abs(h[i]),std::abs(m[i])});
                double bend = std::abs(m[i]-.5*(f[i]+h[i]));
                if (prescribed) {
                    double left = f[b.n+i], right = h[b.n+i], center = m[b.n+i];
                    double slope = std::max({1e-12/(z-a),std::abs(left),std::abs(right),std::abs(center)});
                    if (bend < .125*peak && std::abs(center-.5*(left+right)) < .2*slope) continue;
                } else if (bend < .02*peak) continue;
                if (cuts.size() >= (1<<16)) throw Error("E_HB_SIZE", "Too many HB current panels.");
                cuts.push_back(mid);
                self(self,a,mid,f,m);
                self(self,mid,z,m,h);
                break;
            }
        };
        int n = round_grid(std::max({16,4*nonlinear.opt.harmonics+1,nonlinear.opt.samples}));
        Vec f = sample(0);
        for (int k = 0; k < n; ++k) {
            double a = turn*k/n, z = turn*(k+1)/n;
            Vec h = sample(z);
            auto before = cuts.size();
            refine(refine,a,z,f,h);
            if (cuts.size() != before) {
                cuts.push_back(a);
                cuts.push_back(z);
            }
            f.swap(h);
        }
        return cuts;
    }

    void evaluate(const Grid& g, const Vec& x, const Vec& low, Residual& out,
                    Entries* jac = nullptr,
                    HalfGrids* half = nullptr, TerminalPower* stalled = nullptr) const {
        const Panels panels(nonlinear.opt,b,g,x,surfaces,current_cuts(g,x),prescribed_gates);
        const int n = panels.rule.empty() ? g.size() : int(panels.rule.size());
        const int p = int(pins.size());
        const int order = g.transpose ? nonlinear.opt.harmonics2 : nonlinear.opt.harmonics;
        // One extra panel per cut and at most 2*order roots per surface.
        int width = n/g.b.n;
        if (g.panels) {
            int refinement = g.a.n/round_grid(std::max(16,4*order+1));
            width = int(std::min(1LL<<20,12LL*(4*order+1+2LL*order*int(surfaces.size()))*refinement));
        }
        const Strips strips(g,width,order,jac,half && !g.panels);
        const int storage = strips.size();
        if (n > (1<<20) || 3LL*storage*p > 8000000)
            throw Error("E_HB_SIZE", "HB sample grid too large. Reduce samples or harmonic orders.");
        auto& [residual,scale] = out;
        residual = drive;
        Vec roundoff(b.size());
        subtract_matrix(admittance,x,low,residual,roundoff);
        subtract_matrix(states.matrix,x,low,residual,roundoff);
        for (int i = 0; i < b.size(); ++i) residual[i] += roundoff[i];
        if (half && g.b.n > 1) half->a = half->z = residual;
        vector<Spectrum> nodes(p, Spectrum(storage));
        vector<bool> repeats(p,true);
        vector<Stream> rows, derivatives;
        vector<int> offset(p*p, -1);
        for (int d = 0; d < p; ++d) {
            auto& y = nodes[d];
            for (int h = 0; h < b.count(); ++h) {
                auto m = b.modes[h];
                Complex v = b.get(x,h,pins[d]);
                if (v == 0.) continue;
                if (m.l != 0) repeats[d] = false;
                y[strips.mode(m.k,m.l)] = v;
                if (h) y[strips.mode(-m.k,-m.l)] = std::conj(v);
            }
            if (!panels.rule.empty()) panels.synthesize(y,strips);
            else strips.columns(y,false);
            if (!states.rate[pins[d]]) rows.push_back({pins[d],-1,Spectrum(storage),Spectrum(storage)});
        }

        System s;
        Vec state(b.n), currents, cancelled(b.n);
        auto accumulate = [&](const Entries& entries, int sample, bool reactive) {
            for (auto [r,k,y] : entries) {
                if (states.rate[r] || (reactive && states.integral[r])) continue;
                if (reduced[r] < 0 || reduced[k] < 0)
                    throw Error("E_HB_DEVICE", "Unknown nonlinear terminal in harmonic Jacobian.");
                int& pos = offset[reduced[r]*p+reduced[k]];
                if (pos < 0) {
                    pos = int(derivatives.size());
                    if ((3LL*p+2LL*(pos+1))*storage > 8000000 ||
                        4LL*b.count()*b.count()*(pos+1) > 4000000)
                        throw Error("E_HB_SIZE", "HB derivative storage exceeded. Reduce harmonic orders.");
                    derivatives.push_back({r,k,Spectrum(storage),{}});
                }
                auto& target = reactive ? derivatives[pos].q : derivatives[pos].f;
                if (target.empty()) target.resize(storage);
                target[sample] += y;
            }
        };
        vector<Extrema> range(half && g.b.n > 1 ? surfaces.size() : 0);
        Vec energies(b.n), terminal_energy(half ? gate_contacts.size() : 0);
        int samples = 0;
        for (int l = 0; l < g.b.n; ++l) {
            std::optional<Panels> arc;
            if (g.panels) {
                auto get = [&](int i, int k) {
                    return i < 0 ? Complex{} : nodes[reduced[i]][strips.index(k,l)];
                };
                arc.emplace(order,g.a.n,surfaces,get);
                samples += int(arc->rule.size());
                if (samples > (1<<20) || int(arc->rule.size()) > strips.width)
                    throw Error("E_HB_SIZE","HB switching panels exceed the phase budget.");
                for (auto& y : nodes) arc->synthesize(y,strips,l);
            } else if (panels.rule.empty()) {
                // A pure first-axis drive has the same row at every phase.
                for (int d = 0; d < p; ++d)
                    if (!l || !repeats[d]) strips.synthesize(nodes[d],l);
            }
            int count = arc ? int(arc->rule.size()) : strips.width;
            for (int t = 0; t < count; ++t) {
                for (int d = 0; d < p; ++d) state[pins[d]] = nodes[d][t].real();
                for (size_t j = 0; j < range.size(); ++j) {
                    auto [p,n,threshold] = surfaces[j];
                    double value = get(state,p)-get(state,n)-threshold;
                    range[j].lo = std::min(range[j].lo,value);
                    range[j].hi = std::max(range[j].hi,value);
                }
                ++stats.hb_samples;
                stamp(nonlinear,state,0,s,&currents);
                double weight = arc ? arc->rule[t].weight/g.b.n :
                                panels.rule.empty() ? 1./n : panels.rule[t].weight;
                for (auto& row : rows) {
                    int i = row.row;
                    row.f[t] = s.f[i];
                    if (!states.integral[i]) row.q[t] = s.q[i];
                    if ((half || stalled) &&
                        (gates[i] != Gate::None || free_terminal[i].kind != Terminal::None)) {
                        // The junction model stamps F(vj) = Iconduction - i.
                        // The branch unknown i is band-limited by construction.
                        // Add it back here and in the retained spectrum.
                        double f = s.f[i];
                        if (int k = free_terminal[i].branch; k >= 0) f += state[k];
                        energies[i] += weight*(f*f);
                    }
                    if (i < nonlinear.nodes)
                        cancelled[i] += weight*std::max(0.,currents[i]-std::abs(s.f[i]));
                }
                for (size_t j = 0; j < terminal_energy.size(); ++j) {
                    double sum = 0;
                    for (int pin : gate_contacts[j]) sum += s.f[pin];
                    terminal_energy[j] += weight*sum*sum;
                }
                if (jac) {
                    accumulate(s.df,t,false);
                    accumulate(s.dq,t,true);
                }
            }
            if (arc) {
                auto project = [&](Stream& d, bool slopes) {
                    arc->project(d.f,strips,l,slopes);
                    arc->project(d.q,strips,l,slopes);
                };
                for (auto& row : rows) project(row,false);
                for (auto& d : derivatives) project(d,true);
            } else if (panels.rule.empty()) {
                for (auto& row : rows) row.project(strips,l);
                for (auto& d : derivatives) d.project(strips,l);
            }
        }
        // Keep the 1 V / 1 mA references for voltage constraints and
        // ordinary KCL. Base a terminal's current scale on its own spectrum,
        // so a large current elsewhere cannot hide a weak signal.
        scale.assign(b.n,1.);
        std::fill_n(scale.begin(),nonlinear.nodes,.001);
        for (auto& row : rows) {
            double peak = 0;
            // Compare time and spectral mean square (Parseval). A tiny
            // residual on retained modes can coexist with a large omitted
            // current through a finite drive or return impedance.
            double energy = energies[row.row];
            Gate gate = gates[row.row];
            auto [kind,branch] = free_terminal[row.row];
            bool terminal = kind != Terminal::None;
            bool report = (half && (terminal || gate == Gate::Loaded || gate == Gate::FreeReturn)) ||
                          (stalled && (terminal || gate != Gate::None));
            row.transform(strips,panels);
            if (report && energy > 1e-24) {
                double kept = 0;
                for (int h = 0; h < b.count(); ++h) {
                    auto m = b.modes[h];
                    auto f = row.f[strips.mode(m.k,m.l)];
                    if (branch >= 0) f += b.get(x,h,branch);
                    kept += (h ? 2 : 1)*std::norm(f);
                }
                // Flag a free terminal if the RMS of the omitted
                // conduction exceeds -3 dB relative to the retained current.
                double threshold = terminal ? 1.5 : 2.;
                if (energy > (terminal && stalled ? 1. : threshold)*kept) {
                    TerminalPower power{row.row,std::sqrt(energy),kept/energy};
                    if (terminal) power.kind = kind;
                    if (half) half->observe(power);
                    if (stalled && power.fraction < stalled->fraction) *stalled = power;
                }
            }
            for (int h = 0; h < b.count(); ++h) {
                auto m = b.modes[h];
                auto v = row.value(strips.mode(m.k,m.l),m.omega);
                peak = std::max({peak,std::abs(v),std::abs(b.get(drive,h,row.row))});
                b.add(residual,h,row.row,-v);
                if (half && g.b.n > 1) {
                    // Downsampling by two folds exactly one Nyquist image
                    // onto each retained mode. Panel rows have no such
                    // image. In that case half->z uses the full fine
                    // residual, conservatively refining the outer FFT.
                    int k = g.transpose ? m.l : m.k;
                    int l = g.transpose ? m.k : m.l;
                    auto a = row.value(strips.index(k,l+g.b.n/2),m.omega);
                    auto z = g.panels ? Complex{} : row.value(strips.index(k+g.a.n/2,l),m.omega);
                    b.add(half->a,h,row.row,-(v+a));
                    b.add(half->z,h,row.row,-(v+z));
                }
            }
            // At either extreme bound the tolerated fraction of that
            // spectrum between 1e-4 and 0.1 times rtol (before refinement).
            if (!std::isfinite(peak) || !std::isfinite(cancelled[row.row]))
                throw Error("E_HB_RANGE", "Nonfinite harmonic current.");
            // The integrand sets the units of this private equation.
            // A gain inside idt can make its input millions of V/s.
            if (states.integral[row.row]) scale[row.row] = std::max(.001,peak);
            else if (external[row.row] && peak > 0) {
                // At a balanced terminal the entire net spectrum can be
                // roundoff in opposing currents. Allow a few ulps of their
                // local mean absolute sum, never of another node's drive.
                double eps = std::numeric_limits<double>::epsilon();
                double floor = 64*eps/std::max(64*eps,1e-4*nonlinear.opt.rtol);
                scale[row.row] = std::max(std::clamp(.001,peak,1e3*peak),floor*cancelled[row.row]);
            }
        }
        if (jac) {
            *jac = admittance;
            jac->insert(jac->end(),states.matrix.begin(),states.matrix.end());
            for (auto& d : derivatives) {
                d.transform(strips,panels);
                add_slope(d,strips,*jac);
            }
        }
        if (!terminal_energy.empty()) {
            // Linearity lets us reuse the transformed KCL rows. No
            // extra transforms, samples or device evaluations are needed.
            vector<int> index(b.n,-1);
            for (int j = 0; j < int(rows.size()); ++j) index[rows[j].row] = j;
            for (size_t j = 0; j < terminal_energy.size(); ++j) {
                double energy = terminal_energy[j];
                if (energy <= 1e-24) continue;
                const auto& group = gate_contacts[j];
                double kept = 0;
                for (auto m : b.modes) {
                    Complex sum{};
                    int bin = strips.mode(m.k,m.l);
                    for (int pin : group) sum += rows[index[pin]].f[bin];
                    kept += (m.k || m.l ? 2 : 1)*std::norm(sum);
                }
                if (energy > 2*kept)
                    half->observe({group.back(),std::sqrt(energy),kept/energy,true});
            }
        }
        if (half && g.b.n > 1) coverage(g,x,range,*half);
    }

    double correction(const Vec& x, const Vec& delta) const {
        double worst = 0;
        for (int i = 0; i < b.n; ++i) {
            double peak = 0, step = 0;
            for (int h = 0; h < b.count(); ++h) {
                if (i >= nonlinear.nodes || states.rate[i]) peak = std::max(peak,std::abs(b.get(x,h,i)));
                double change = std::abs(b.get(delta,h,i));
                if (!std::isfinite(change)) throw Error("E_HB_RANGE", "Nonfinite harmonic correction.");
                step = std::max(step,change);
            }
            // Compare a private rate in its own units. An ulp of a
            // MHz rate can already exceed the absolute voltage target.
            double unit = std::max(i < nonlinear.nodes ? 1. : .001,peak);
            worst = std::max(worst,step/unit);
        }
        return worst;
    }

    // Try the previous grid's conversion Jacobian as a chord iteration.
    // On the initial grid we can instead start with the linearized
    // response to the full drive. Turning on a device may create a large
    // KCL error before the source currents catch up on the next step.
    enum class Start { Predict, Damp, Refine };
    void newton(const Grid& grid, Vec& x, Vec& low, double tol, Entries& jac,
                Linear& solve, Residual current, Start& start) const {
        Vec candidate(b.size()), candidate_low(b.size());
        Residual trial;
        bool fresh = jac.empty();
        if (fresh) evaluate(grid,x,low,current,&jac);
        auto stalled = [&](const std::string& message) {
            // A near-pole voltage can be so large that Newton cannot
            // resolve the state correction. Allow the damped retry
            // before diagnosing the pole on the last loaded Jacobian.
            if (start != Start::Predict) pole.verify(jac,b.size(),stats,true);
            // A stiff gate current can also leave a narrow pulse on an
            // ideal drive. Report what the last iterate represents without
            // classifying a failed Newton solve as an order error.
            if ((gate_current || bipolar_current) && start != Start::Predict) {
                TerminalPower power;
                evaluate(grid,x,low,trial,nullptr,nullptr,&power);
                if (power.row >= 0) {
                    string advice = power.kind != Terminal::Gate
                        ? " Increase harmonics or compare a settled .tran with .four."
                        : " Check the gate-current model and compare a settled .tran with .four.";
                    throw Error("E_HB_NEWTON", message + " " + power.describe(nonlinear,true) + advice);
                }
            }
            throw Error("E_HB_NEWTON", message);
        };
        double error = norm(current.value,current.scale);
        // An overdriven exponential junction can take many full Newton
        // updates to return to the range of quadratic convergence.
        int limit = 80;
        for (int iter = 0; iter < limit; ++iter) {
            // A picoampere can drive a high-impedance node to volts. Check
            // the state correction even when the KCL residual is tiny.
            ++stats.newton;
            try {
                solve.solve(jac,current.value,stats);
            } catch (const Error& e) {
                if (e.code == "E_SINGULAR" && (!iter || start != Start::Predict) &&
                    states.singular_mean(jac,b.size(),stats))
                    throw Error("E_ANALYSIS", "HB cannot resolve the DC balance of idt(). "
                                "Each input must have zero mean and feedback must determine "
                                "the integration constant. Use .tran to impose an initial value.");
                throw;
            }
            double change = correction(x,current.value);
            if ((iter || !fresh || error == 0) && error <= tol && change <= tol) return;
            bool progress = false;
            double previous = error;
            auto accept = [&](double alpha, double next) {
                if (start == Start::Predict && !iter) {
                    // Avoid iterating on a predictor whose roundoff alone
                    // could dwarf the original imbalance.
                    return next*std::numeric_limits<double>::epsilon() <= std::max(error,1.);
                }
                // Freeze both units and Jacobian during backtracking.
                // With steep charge slopes a small voltage change can
                // create a large high-frequency displacement current.
                // On the damped restart compare J^-1 r in state units.
                // Acceptance of the solution still checks both norms.
                double contraction = 1-.001*alpha;
                if (start != Start::Damp || !fresh || !iter)
                    return norm(trial.value,current.scale) < contraction*error;
                Vec step = trial.value;
                solve.resolve(step,stats);
                return correction(x,step) < contraction*change;
            };
            for (double alpha = 1; alpha >= 1./4096; alpha *= .5) {
                for (int i = 0; i < b.size(); ++i) {
                    double step = low[i] + alpha*current.value[i];
                    candidate[i] = x[i] + step;
                    candidate_low[i] = add_error(x[i],step,candidate[i]);
                }
                try {
                    evaluate(grid,candidate,candidate_low,trial);
                    double next = norm(trial.value,trial.scale);
                    if (accept(alpha,next)) {
                        x.swap(candidate);
                        low.swap(candidate_low);
                        error = next;
                        std::swap(current,trial);
                        progress = true;
                        break;
                    }
                } catch (const Error& e) {
                    // A tentative diode bias can overflow on a full step.
                    if (e.code != "E_DEVICE" && e.code != "E_HB_RANGE") throw;
                }
                if (start == Start::Predict && !iter) {
                    // Still at the DC point. Begin the retry here, using
                    // the combined budget and the same first correction.
                    start = Start::Damp;
                    limit *= 2;
                }
                ++stats.rejected;
                if (!fresh) break;
            }
            if (!progress && fresh)
                stalled("Harmonic balance stalled at iteration " +
                        std::to_string(iter+1) + ". Check bias, drive and retained harmonics.");
            // Preserve quadratic Newton convergence for large steps. Once
            // close, reuse the previous factorization while it contracts.
            fresh = !progress || (error > tol && (change > 1e-3 || error > .05*previous));
            if (fresh) {
                evaluate(grid,x,low,current,&jac);
                error = norm(current.value,current.scale);
            }
        }
        stalled("Harmonic balance exhausted " + std::to_string(limit) + " Newton iterations.");
    }
};

inline Vec bias(const Circuit& c, Stats& stats) {
    Circuit dc = c;
    bool lines = false;
    for (auto& d : dc.devices) {
        lines |= d.kind == Kind::T;
        if (d.source.wave == Wave::Tone) d.value = d.source.args[0];
        if (d.source.wave == Wave::Mix) d.value = 0;
        d.source = {};
    }
    if (!lines) return op(dc,stats);
    Vec near;
    Vec state = line_op(dc,stats,near);
    for (double i : near) {
        state.push_back(i);
        state.push_back(-i);
    }
    return state;
}

inline Vec steady(Balance& equations, Vec x, Vec& low) {
    equations.identify_external_rows();
    const auto& c = equations.nonlinear;
    x.resize(equations.b.size());
    low.assign(x.size(),0);
    auto init = [&](int h) {
        return h ? round_grid(std::max({16,c.opt.samples,4*h+1})) : 1;
    };
    int a = init(c.opt.harmonics), z = init(c.opt.harmonics2);
    const double tol = 1e-4*c.opt.rtol;
    Balance::Residual trial;
    Entries jac;
    Linear solve;
    bool panels = false, transpose = false;
    vector<int> omissions;
    for (int iteration = 0; iteration < 12; ++iteration) {
        Grid grid{Axis(a),Axis(z),panels,transpose};
        Vec seed;
        auto start = iteration ? Balance::Start::Refine : Balance::Start::Predict;
        if (!iteration) seed = x;
        try {
            equations.newton(grid,x,low,tol,jac,solve,std::move(trial),start);
        } catch (const Error& e) {
            // The linearized drive can overbias a junction. Retry from
            // the DC point with damping from the very first correction.
            if (start != Balance::Start::Predict || x == seed ||
                (e.code != "E_HB_NEWTON" && e.code != "E_SINGULAR" && e.code != "E_NONFINITE" &&
                 e.code != "E_BACKWARD" && e.code != "E_HB_RANGE")) throw;
            ++equations.stats.rejected;
            x = std::move(seed);
            low.assign(x.size(),0);
            jac.clear();
            start = Balance::Start::Damp;
            equations.newton(grid,x,low,tol,jac,solve,{},start);
        }
        // Test retained harmonics on an independent refinement. This checks
        // aliasing in nonlinear samples, not omitted Fourier coefficients.
        Grid fine{Axis(2*a),Axis(z > 1 ? 2*z : 1),panels,transpose};
        Balance::HalfGrids half;
        equations.evaluate(fine,x,low,trial,nullptr,&half);
        auto unresolved = [&](const Vec& residual, double limit) {
            if (equations.norm(residual,trial.scale) > limit) return true;
            // A small alias in amperes can still move a high-impedance
            // node. Estimate this change with the last accepted factors.
            Vec correction = residual;
            solve.resolve(correction,equations.stats);
            return equations.correction(x,correction) > limit;
        };
        if (!half.hidden_a && !half.hidden_z && !unresolved(trial.value,8*tol)) {
            // The passive part can have poles suppressed by the load.
            // Test the converged Jacobian, including nonlinear loading,
            // instead of rejecting it at an intermediate Newton bias.
            if (!equations.pole.weak.empty()) {
                equations.evaluate(grid,x,low,trial,&jac);
                equations.pole.verify(jac,equations.b.size(),equations.stats);
            }
            if (half.unresolved.row >= 0)
                throw Error("E_HB_ORDER", half.unresolved.describe(c) +
                            (equations.gates[half.unresolved.row] == Balance::Gate::FreeReturn
                                ? " The gate voltage is fixed but a return terminal can move." : "") +
                            " Check a settled .tran with .four or increase harmonics.");
            equations.stats.method = "hb-newton";
            return x;
        }
        // A single coarse grid can miss a pulse or pick up a spurious
        // one. Require the same terminal to lose over 90% of its power
        // on three consecutive independent probes of Newton solutions.
        // The quadrature itself is still unresolved, so no estimate of
        // the final spectrum is implied.
        if (z > 1 && !half.severe.empty()) {
            vector<int> next(equations.b.n);
            for (auto gate : half.severe) {
                next[gate.row] = omissions.empty() ? 1 : omissions[gate.row]+1;
                if (next[gate.row] >= 3)
                    throw Error("E_HB_ORDER",
                        "On three successive finer two-tone grids the retained modes miss "
                        "over 90% of the sampled gate-current power. Quadrature is still unresolved. " +
                        gate.describe(c) + " Check a settled .tran with .four or increase harmonics.");
            }
            omissions.swap(next);
        } else omissions.clear();
        if (z == 1) a *= 2;
        else {
            // A hard LO switch may require hundreds of phases but the RF
            // side can remain smooth. Refine only offending axes if possible.
            bool need_a = half.hidden_a || unresolved(half.a,4*tol);
            bool need_z = half.hidden_z || unresolved(half.z,4*tol);
            // If both axes keep refining, integrate the harder one
            // between MOS region crossings at each outer FFT phase.
            // Restart Newton at the current solution with a fresh Jacobian.
            if (!panels && !c.opt.samples && equations.switched &&
                a >= 64 && z >= 64 && need_a && need_z) {
                transpose = equations.norm(half.a,trial.scale) < equations.norm(half.z,trial.scale);
                panels = true;
                if (transpose) std::swap(a,z);
                a = init(transpose ? c.opt.harmonics2 : c.opt.harmonics);
                jac.clear();
            } else if (need_a != need_z) {
                if (need_a) { a *= 2; trial.value.swap(half.a); }
                else { z *= 2; trial.value.swap(half.z); }
            } else {
                a *= 2;
                z *= 2;
            }
        }
    }
    throw Error("E_HB_ALIAS", "Unresolved nonlinear phase grid or hidden MOS region crossing. "
                "Increase samples and verify the chosen harmonic orders.");
}
} // namespace mirch::rf
