#include "bipolar_base.hpp"
#include "shooting_noise.hpp"
#include "shooting_krylov.hpp"

#include "device_plan.hpp"
#ifdef MIRCH_BSIM4
#include "../models/bsim4/bsim4.h"
#endif
#include "junction_diode.hpp"
#include "linear.hpp"
#include "noise_devices.hpp"
#include "rf/fourier.hpp"
#include "storage.hpp"
#include "vswitch.hpp"
#include "transient_feedback.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numbers>

namespace mirch {
namespace {
using Complex = std::complex<double>;

struct Group {
    const Device& d;
    size_t first;
    size_t count;
    bool compact;
};

// Positive-sign nonuniform Fourier sums for wide noise folding. Spread
// only the phase factor exp(j 2π k t/T) to a regular grid by transposing
// its local Lagrange interpolant. The circuit state, gain and quadrature
// weight stay at the original SDIRK stages. With N >= 16 K the absolute
// interpolation remainder per unit tone is at most
// (π/8)^16 * (0.5 * 1.5 * ... * 7.5)^2 / 16! < 1e-12.
// The carrier is common to every band. Compact processes instead need
// separate weights for each input frequency and use the direct sum.
class WideBands {
    static constexpr int width = 16;
    rf::Axis axis;
    vector<rf::Spectrum> bins;
    std::array<double,width> weights;
    int start;
    Complex carrier;
public:
    explicit WideBands(int k) : axis(rf::round_grid(16*k)) {}

    void append() {
        if ((bins.size()+1)*axis.n>commutation_limit)
            throw Error("E_PSS","Noise grid too large. Select fewer bands or one device.");
        bins.emplace_back(axis.n);
    }
    void position(double fraction, double turns) {
        carrier = std::polar(1.,rf::turn*turns);
        double pos = fraction*axis.n;
        start = int(pos)-(width/2-1);
        double x = pos-start;
        // Products to the left and right avoid division by x-i at
        // exactly coincident nodes, including the period boundary.
        weights[0] = 1;
        for (int i=1; i<width; ++i) weights[i] = weights[i-1]*(x-(i-1))/i;
        double right = 1;
        for (int i=width-1; i>=0; --i) {
            weights[i] *= right;
            right *= (i-x)/(width-i);
        }
    }
    void add(size_t i, Complex gain) {
        gain *= carrier;
        for (int j=0; j<width; ++j)
            bins[i][(start+j)&(axis.n-1)] += gain*weights[j];
    }
    void finish(vector<PeriodicNoise>& output, int k) {
        for (size_t i=0; i<bins.size(); ++i) {
            axis.apply(bins[i].data(),false);
            for (int j=-k; j<=k; ++j)
                output[i].amplitudes[j+k] = bins[i][j&(axis.n-1)];
        }
    }
};

// Integrate each independent process with its signed 1 Hz amplitude.
// Its spectral weight is constant over a cycle at a fixed *input* band.
// Apply that weight once after summing the complex stage contributions.
class PeriodicSources {
    const Circuit& c;
    const Shooting& p;
    Orbit& o;
    vector<Group> groups;
    vector<Complex> tones;
    std::optional<WideBands> wide;

    template<class Emit>
    void sources(const Device& d, const Vec& x, Emit emit) const {
        if (d.kind==Kind::R) {
            double kelvin = d.model.basic().passive.celsius(c.opt.temp_c)+273.15;
            emit(d.name,"thermal",d.pin[0],d.pin[1],4*1.380649e-23*kelvin/d.value,NoiseModulation{1,0});
            if (!d.model.basic().noise.kf) return;
        }
        string law;
        auto generators = device_noise(d,x,nullptr,c.opt.temp_c,p.frequency,law,JunctionShot::Auto);
        for (const auto& g : generators) {
            if (!g.modulation || g.branches.size()!=1 || g.branches[0].weight_hz || g.branches[0].weight!=1.)
                throw Error("E_PSS","Unsupported periodic correlation for " + g.name);
            auto& branch = g.branches[0];
            emit(g.name,law,branch.positive,branch.negative,g.psd(1),*g.modulation);
        }
    }

    // A compact model gives a spectral factor at this bias. Retain the
    // process identity around the cycle, and sum all paths of a shared
    // generator before squaring. Frequency outside makes the compact
    // model evaluate its entire source table only once per band.
    template<class At>
    void compact(const Group& group, const Vec& x, At at) {
        string law;
        auto list = device_noise(group.d,x,nullptr,c.opt.temp_c,p.frequency,law,JunctionShot::Auto);
        if (list.size()!=group.count)
            throw Error("E_PSS","Compact noise source count changed for " + group.d.name);
        Vec peak(list.size());
        for (int k=-p.sidebands; k<=p.sidebands; ++k) {
            double f = p.frequency+k/o.period;
            double hz = std::abs(f);
            for (size_t i=0; i<list.size(); ++i) {
                const auto& g = list[i];
                auto& source = o.contributors[group.first+i];
                if (g.name!=source.name)
                    throw Error("E_PSS","Compact noise source changed for " + group.d.name);
                double density = g.psd(hz);
                if (!(density>=0 && std::isfinite(density)))
                    throw Error("E_PSS","Invalid frozen compact spectrum for " + g.name);
                Complex gain{};
                for (const auto& path : g.branches) {
                    auto w = path.weight_hz ? path.weight_hz(hz) : path.weight;
                    gain += (at(path.negative)-at(path.positive))*(f<0 ? std::conj(w) : w);
                }
                gain *= g.frozen_orientation*std::sqrt(density);
                peak[i] = std::max(peak[i],std::abs(gain));
                source.amplitudes[k+p.sidebands] += gain*tones[k+p.sidebands];
            }
        }
        for (size_t i=0; i<list.size(); ++i) o.contributors[group.first+i].coherent_bound += peak[i];
    }

public:
    PeriodicSources(const Circuit& c, const Shooting& p, Orbit& o)
        : c(c), p(p), o(o), tones(2*p.sidebands+1) {
        if (p.sidebands>32) wide.emplace(p.sidebands);
        for (int j=0; j<int(c.devices.size()); ++j) {
            if (p.source>=0 && j!=p.source) continue;
            const auto& d = c.devices[j];
            if ((d.kind==Kind::NMOS || d.kind==Kind::PMOS) &&
                (d.model.level==54 || cmg_level(d.model.level))) {
                if (!p.frozen_compact)
                    throw Error("E_PSS",d.name + " needs --frozen-compact-noise to assume a "
                                "common process identity across frozen bias spectra.");
#ifdef MIRCH_BSIM4
                if (d.bsim && mirch_bsim4_needs_noise_contacts(d.bsim.get()))
                    throw Error("E_PSS",d.name + " needs extra BSIM4 noise contacts absent from this orbit.");
#endif
                for (int k=-p.sidebands; k<=p.sidebands; ++k)
                    if (std::abs(p.frequency+k/o.period)<=16*std::numeric_limits<double>::epsilon()*p.frequency)
                        throw Error("E_PSS",d.name + " compact spectra need nonzero input frequencies.");
                size_t first = o.contributors.size();
                string law;
                for (const auto& g : device_noise(d,o.start,nullptr,c.opt.temp_c,p.frequency,law,JunctionShot::Auto))
                    o.contributors.push_back({g.name,law,vector<Complex>(tones.size()),0,0,0,true});
                if (first==o.contributors.size())
                    throw Error("E_PSS",d.name + " has no independent compact noise generators.");
                groups.push_back({d,first,o.contributors.size()-first,true});
                continue;
            }
            switch (d.kind) {
            case Kind::V: case Kind::I: case Kind::K: case Kind::L: case Kind::C:
            case Kind::G: case Kind::E: case Kind::F: case Kind::H:
                continue;
            case Kind::R: if (d.model.noiseless) continue; break;
            case Kind::D: case Kind::NPN: case Kind::PNP: break;
            case Kind::NMOS: case Kind::PMOS:
                if (d.model.level==1) break;
                [[fallthrough]];
            default:
                if (junction_diode(d) || continuous_switch(d) || spreading_contact(d) ||
                    (d.physics && d.physics->model==&jfet_model())) break;
                if (voltage_cap(d) || (d.physics && d.physics->behavior)) continue;
                throw Error("E_PSS", d.name + " has no supported periodic noise law.");
            }
            size_t first = o.contributors.size();
            sources(d,o.start,[&](const string& name,const string& law,int,int,double,NoiseModulation mod) {
                if (wide) wide->append();
                o.contributors.push_back({name,law,vector<Complex>(tones.size()),0,mod.exponent});
            });
            groups.push_back({d,first,o.contributors.size()-first,false});
        }
        if (o.contributors.empty()) throw Error("E_PSS","No supported periodic noise source selected.");
    }

    void add(double t, const Vec& x, const Vec& adjoint) {
        // Oscillator projection uses the Fourier coefficients of the
        // periodic phase sensitivity itself. The offset carrier cancels
        // between the incident noise and the observed phase rate.
        double turns = (p.phase<0 || p.crossing_noise) ? p.frequency*t : 0;
        if (wide) wide->position(t/o.period,turns);
        else for (int k=-p.sidebands; k<=p.sidebands; ++k)
            tones[k+p.sidebands] = std::polar(1.,2*std::numbers::pi*(turns+k*(t/o.period)));
        auto at = [&](int j) {
            return j<0 ? Complex{} : Complex(adjoint[j],adjoint[c.size()+j]);
        };
        for (const auto& g : groups) {
            if (g.compact) {
                compact(g,x,at);
                continue;
            }
            size_t count = 0;
            sources(g.d,x,[&](const string& name,const string&,int a,int b,double psd, NoiseModulation mod) {
                if (count>=g.count || o.contributors[g.first+count].name!=name ||
                    !(psd>=0 && std::isfinite(psd)))
                    throw Error("E_PSS","Invalid periodic noise process for " + name);
                size_t index = g.first+count++;
                auto& source = o.contributors[index];
                if (source.exponent!=mod.exponent)
                    throw Error("E_PSS","Periodic noise exponent changed for " + name);
                auto& gains = source.amplitudes;
                Complex gain = (at(b)-at(a))*(mod.polarity*std::sqrt(psd));
                if (mod.exponent) source.coherent_bound += std::abs(gain);
                if (wide) wide->add(index,gain);
                else for (size_t j=0; j<gains.size(); ++j) gains[j] += gain*tones[j];
            });
            if (count!=g.count) throw Error("E_PSS","Periodic noise source count changed.");
        }
    }
    void finish() {
        if (wide) wide->finish(o.contributors,p.sidebands);
    }
};

Vec reverse(const Circuit& c, const Shooting& p, Orbit& o, Vec terminal,
            bool observe, PeriodicSources* sources = nullptr) {
    DevicePlan plan(c);
    System sys;
    Linear factor;
    int n = c.size();
    Entries df, dq;
    auto transpose = [](const Entries& input, Entries& output) {
        output.clear();
        for (auto [i,j,v] : input) output.push_back({j,i,v});
    };
    auto solve = [&](Vec& y, const Vec& x, double t, double w, double alpha) {
        if (observe && w) {
            Complex probe = std::polar(w,-2*std::numbers::pi*p.frequency*t);
            y[p.probe] += probe.real();
            y[p.probe+n] += probe.imag();
        }
        transpose(sys.df,df);
        transpose(sys.dq,dq);
        Vec imag(y.begin()+n,y.end());
        y.resize(n);
        factor.solve(df,dq,alpha,y,o.stats);
        factor.resolve(imag,o.stats);
        y.insert(y.end(),imag.begin(),imag.end());
        if (sources) sources->add(t,x,y);
    };
    auto charge = [&](const Vec& v, double multiplier) {
        Vec out(2*n);
        for (auto [i,j,a] : sys.dq) {
            out[j] += multiplier*a*v[i];
            out[n+j] += multiplier*a*v[n+i];
        }
        return out;
    };
    // Reverse the two SDIRK equations. The same pair of transpose solves
    // serves every device and every signed band at this output frequency.
    plan.evaluate(o.steps.back().end,o.period,sys);
    for (size_t j=o.steps.size(); j-->0;) {
        const auto& step = o.steps[j];
        double left = j ? o.steps[j-1].time : 0;
        double h = step.time-left, first = left+sdirk::gamma*h;
        double alpha = 1/(sdirk::gamma*h);
        // The impulse for sampled voltage enters only the accepted
        // endpoint. Apply it in both the boundary and source sweeps.
        solve(terminal,step.end,step.time,
              p.sample_at ? double(step.time==p.strobe()) : sdirk::gamma*h/o.period,alpha);
        plan.evaluate(step.first,first,sys);
        auto mid = charge(terminal,sdirk::ratio*alpha);
        solve(mid,step.first,first,p.sample_at ? 0. : (1-sdirk::gamma)*h/o.period,alpha);
        if (!j && sources) break;
        for (int i=0; i<2*n; ++i) mid[i] += (1-sdirk::ratio)*terminal[i];
        plan.evaluate(j ? o.steps[j-1].end : o.start,left,sys);
        terminal = charge(mid,alpha);
    }
    return terminal;
}
} // namespace

void fold_periodic_noise(const Circuit& c, const Shooting& p, Orbit& o, Vec terminal) {
    PeriodicSources sources(c,p,o);
    if (o.matrix_free) {
        // a is the probe's Fourier derivative with respect to x(0).
        // A homogeneous reverse sweep applies the bilinear transpose M^T.
        int n = c.size();
        Vec a = reverse(c,p,o,Vec(2*n),true);
        const Complex z = std::polar(1.,2*std::numbers::pi*p.frequency*o.period);
        auto apply = [&](const Vec& x) {
            Vec y = reverse(c,p,o,x,false);
            for (int i=0; i<n; ++i) {
                auto value = z*Complex(x[i],x[n+i]);
                y[i] = value.real()-y[i];
                y[n+i] = value.imag()-y[n+i];
            }
            return y;
        };
        Vec scale(2*n,1);
        for (int i=c.nodes; i<n; ++i) scale[i] = scale[i+n] = 1000;
        terminal = shooting_detail::gmres(std::move(a),scale,apply,o.krylov_products,o.krylov_residual);
    }
    reverse(c,p,o,std::move(terminal),p.phase<0,&sources);
    sources.finish();
    // The terminal projection gives cycles per cycle. Divide by T for
    // cycles/s, multiply by 2π for rad/s and integrate at the offset.
    Complex scale = (p.phase<0 || p.crossing_noise) ? Complex(1) : Complex(0,-1/(o.period*p.frequency));
    for (auto& source : o.contributors) {
        double peak = source.compact ? 1. : 0.;
        for (int k=-p.sidebands; k<=p.sidebands; ++k) {
            auto& gain = source.amplitudes[k+p.sidebands];
            if (source.exponent) {
                // Positive and negative bands sample the same real process.
                // A rounded harmonic must not masquerade as a finite offset.
                double hz = std::abs(p.frequency+k/o.period);
                if (hz<=16*std::numeric_limits<double>::epsilon()*p.frequency)
                    throw Error("E_PSS",source.name + " folds DC into the probe. "
                                "A 1/f spectrum needs nonzero offset. Move the probe off the drive harmonic.");
                double weight = std::pow(hz,-.5*source.exponent);
                if (!(weight>0 && std::isfinite(weight)))
                    throw Error("E_PSS",source.name + " spectral weight outside floating-point range.");
                peak = std::max(peak,weight);
                gain *= weight;
            }
            gain *= scale;
            source.psd += std::norm(gain);
        }
        source.coherent_bound *= peak*std::abs(scale);
        o.output_psd += source.psd;
    }
    // Preserve the single resistor's established transimpedance fields.
    if (p.phase<0 && p.source>=0 && c.devices[p.source].kind==Kind::R) {
        const auto& d = c.devices[p.source];
        double kelvin = d.model.basic().passive.celsius(c.opt.temp_c)+273.15;
        for (auto amplitude : o.contributors.front().amplitudes)
            o.gains.push_back(amplitude/std::sqrt(4*1.380649e-23*kelvin/d.value));
    }
    if (!std::isfinite(o.output_psd)) throw Error("E_PSS","Unresolved periodic noise.");
}

bool noise_refinement(const Orbit& o, const vector<PeriodicNoise>& previous) {
    // A sensitivity screen, not an error bound. At -60 dB amplitude
    // relative to fully coherent addition even a tiny projection error
    // near a drive harmonic can dominate the weighted total.
    for (size_t i=0; i<o.contributors.size(); ++i) {
        const auto& s = o.contributors[i];
        if (!s.exponent && !s.compact) continue;
        if (previous.empty()) {
            if (std::sqrt(s.psd)<1e-3*s.coherent_bound) return true;
            continue;
        }
        if (i>=previous.size() || previous[i].name!=s.name)
            throw Error("E_PSS","Periodic noise process changed on refinement.");
        double delta = 0;
        for (size_t j=0; j<s.amplitudes.size(); ++j)
            delta += std::norm(s.amplitudes[j]-previous[i].amplitudes[j]);
        if (delta>1e-6*s.psd) {
            if (o.noise_refinements>=4)
                throw Error("E_PSS",s.name + " noise sidebands unresolved on four finer grids. "
                            "Refine tran.maxstep or move the probe away from the drive harmonic.");
            return true;
        }
    }
    return false;
}
} // namespace mirch
