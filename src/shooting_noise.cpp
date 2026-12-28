#include "shooting_noise.hpp"
#include "shooting_krylov.hpp"

#include "device_plan.hpp"
#include "linear.hpp"
#include "noise_devices.hpp"
#include "storage.hpp"
#include "transient_feedback.hpp"

#include <cmath>
#include <numbers>

namespace mirch {
namespace {
using Complex = std::complex<double>;

struct Group {
    const Device& d;
    size_t first;
    size_t count;
};

// Each process multiplies an independent unit white excitation by the
// instantaneous square root of its one-sided PSD. This construction does
// not apply to colored or multi-branch correlated sources.
class WhiteSources {
    const Circuit& c;
    const Shooting& p;
    Orbit& o;
    vector<Group> groups;
    vector<Complex> tones;

    template<class Emit>
    void sources(const Device& d, const Vec& x, Emit emit) const {
        if (d.kind==Kind::R) {
            double kelvin = d.model.basic().passive.celsius(c.opt.temp_c)+273.15;
            emit(d.name,"thermal",d.pin[0],d.pin[1],4*1.380649e-23*kelvin/d.value);
            return;
        }
        string law;
        auto generators = device_noise(d,x,nullptr,c.opt.temp_c,p.frequency,law,JunctionShot::Auto);
        for (const auto& g : generators) {
            if (g.branches.size()!=1 || g.branches[0].weight_hz || g.branches[0].weight!=1.)
                throw Error("E_PSS","Unsupported periodic correlation for " + g.name);
            auto& branch = g.branches[0];
            emit(g.name,law,branch.positive,branch.negative,g.psd(p.frequency));
        }
    }

public:
    WhiteSources(const Circuit& c, const Shooting& p, Orbit& o)
        : c(c), p(p), o(o), tones(2*p.sidebands+1) {
        for (int j=0; j<int(c.devices.size()); ++j) {
            if (p.source>=0 && j!=p.source) continue;
            const auto& d = c.devices[j];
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
                if (voltage_cap(d) || (d.physics && d.physics->behavior)) continue;
                throw Error("E_PSS", d.name + " has no supported periodic white noise law.");
            }
            if (d.model.basic().noise.kf)
                throw Error("E_PSS",d.name + " has flicker noise. Periodic folding requires white sources.");
            size_t first = o.contributors.size();
            sources(d,o.start,[&](const string& name,const string& law,int,int,double) {
                o.contributors.push_back({name,law,vector<Complex>(tones.size()),0});
            });
            groups.push_back({d,first,o.contributors.size()-first});
        }
        if (o.contributors.empty()) throw Error("E_PSS","No supported periodic white noise source selected.");
    }

    void add(double t, const Vec& x, const Vec& adjoint) {
        for (int k=-p.sidebands; k<=p.sidebands; ++k)
            tones[k+p.sidebands] = std::polar(1.,2*std::numbers::pi*(p.frequency*t+k*(t/o.period)));
        auto at = [&](int j) {
            return j<0 ? Complex{} : Complex(adjoint[j],adjoint[c.size()+j]);
        };
        for (const auto& g : groups) {
            size_t count = 0;
            sources(g.d,x,[&](const string& name,const string&,int a,int b,double psd) {
                if (count>=g.count || o.contributors[g.first+count].name!=name ||
                    !(psd>=0 && std::isfinite(psd)))
                    throw Error("E_PSS","Invalid periodic noise process for " + name);
                auto& gains = o.contributors[g.first+count++].amplitudes;
                Complex gain = (at(b)-at(a))*std::sqrt(psd);
                for (size_t j=0; j<gains.size(); ++j) gains[j] += gain*tones[j];
            });
            if (count!=g.count) throw Error("E_PSS","Periodic noise source count changed.");
        }
    }
};

Vec reverse(const Circuit& c, const Shooting& p, Orbit& o, Vec terminal,
            bool observe, WhiteSources* sources = nullptr) {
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
        if (observe) {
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
        solve(terminal,step.end,step.time,sdirk::gamma*h/o.period,alpha);
        plan.evaluate(step.first,first,sys);
        auto mid = charge(terminal,sdirk::ratio*alpha);
        solve(mid,step.first,first,(1-sdirk::gamma)*h/o.period,alpha);
        if (!j && sources) break;
        for (int i=0; i<2*n; ++i) mid[i] += (1-sdirk::ratio)*terminal[i];
        plan.evaluate(j ? o.steps[j-1].end : o.start,left,sys);
        terminal = charge(mid,alpha);
    }
    return terminal;
}
} // namespace

void fold_white_noise(const Circuit& c, const Shooting& p, Orbit& o, Vec terminal) {
    WhiteSources sources(c,p,o);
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
    reverse(c,p,o,std::move(terminal),true,&sources);
    for (auto& source : o.contributors) {
        for (auto gain : source.amplitudes) source.psd += std::norm(gain);
        o.output_psd += source.psd;
    }
    // Preserve the single resistor's established transimpedance fields.
    if (p.source>=0 && c.devices[p.source].kind==Kind::R) {
        const auto& d = c.devices[p.source];
        double kelvin = d.model.basic().passive.celsius(c.opt.temp_c)+273.15;
        for (auto amplitude : o.contributors.front().amplitudes)
            o.gains.push_back(amplitude/std::sqrt(4*1.380649e-23*kelvin/d.value));
    }
    if (!std::isfinite(o.output_psd)) throw Error("E_PSS","Unresolved periodic noise.");
}
} // namespace mirch
