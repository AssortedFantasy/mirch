#include "noise.hpp"
#include "analysis.hpp"
#include "stamp.hpp"
#include "noise_gain.hpp"
#include "noise_contour.hpp"
#include "ac_ports.hpp"
#include "deck_source.hpp"

#include <algorithm>
#include <complex>
#include <cmath>
#include <numbers>
#include <unordered_set>
#include <unordered_map>
#include <set>

namespace mirch {
string NoiseRequest::key(const string& name) const {
    return case_sensitive_names ? name : input::lower(name);
}

namespace {
using Complex = std::complex<long double>;

double represent(long double x, const string& label) {
    double y = double(x);
    if (!std::isfinite(y) || (y == 0 && x != 0))
        throw Error("E_NOISE_RANGE", label + " outside floating-point range");
    return y;
}

Complex read_ac(const Vec& u, int k) {
    return k < 0 ? Complex{} : Complex{u[2*k], u[2*k+1]};
}

struct Thermal {
    int p, n;
    long double psd;
};

struct Sources {
    const Device* input = nullptr;
    vector<Thermal> thermal;
    vector<CurrentNoise> extra;
    vector<const Device*> modeled;
    bool biased = false;

    Sources(const Circuit& c, const NoiseRequest& req, NoiseReport& report) {
        if (c.opt.analysis != Analysis::AC)
            throw Error("E_NOISE", "Noise requires an AC deck and AC probes");
        if (!c.cascades.empty() || c.has_parallel)
            throw Error("E_NOISE_UNSUPPORTED", "List each noisy device explicitly. "
                        "Compact cascades and synchronized replicas cannot expose independent sources.");
        if (c.names.size() > size_t(std::numeric_limits<int>::max()/2))
            throw Error("E_NOISE_RANGE", "Noise matrix exceeds index range");
        report.resistor_kelvin = req.resistor_kelvin.value_or(c.opt.temp_c + 273.15);
        if (!(report.resistor_kelvin > 0 && std::isfinite(report.resistor_kelvin)))
            throw Error("E_NOISE", "Resistor temperature must be positive and finite in kelvin");
        std::unordered_set<string> mute;
        for (const auto& name : req.mute_resistors)
            if (!mute.insert(req.key(name)).second)
                throw Error("E_NOISE", "Duplicate muted resistor " + name);
        auto ref = req.key(req.input);
        for (const Device& d : c.devices) {
            switch (d.kind) {
            case Kind::V: case Kind::I:
                if (req.key(d.name) == ref) input = &d;
                else if (d.source.ac != 0)
                    throw Error("E_NOISE_INPUT", "Unexpected AC drive " + d.name +
                                ". Use one signal input " + req.input);
                biased |= d.source.at(0,d.value) != 0;
                break;
            case Kind::C: case Kind::L: case Kind::G: case Kind::E:
                break; // ideal storage and noiseless controlled sources
            case Kind::R:
                if (!mute.empty() && mute.erase(req.key(d.name))) break;
                if (!(d.value > 0 && std::isfinite(d.value)))
                    throw Error("E_NOISE", d.name + " needs positive finite resistance");
                thermal.push_back({d.pin[0], d.pin[1], 4*1.380649e-23L*report.resistor_kelvin/d.value});
                report.sources.push_back(d.name);
                break;
            case Kind::D: case Kind::NMOS: case Kind::PMOS: case Kind::NPN: case Kind::PNP:
                if (!req.model)
                    throw Error("E_NOISE_MODEL", d.origin + " " + d.name + " has no noise law");
                modeled.push_back(&d);
                biased = true;
                break;
            default:
                throw Error("E_NOISE_UNSUPPORTED", d.origin + " " + d.name +
                            " is unsupported in small-signal noise analysis");
            }
        }
        if (!mute.empty()) throw Error("E_NOISE", "Unknown resistor to mute " + *mute.begin());
        if (!input) throw Error("E_NOISE_INPUT", "Expected independent input V or I named " + req.input);
        report.input = input->name;
        report.input_unit = input->kind == Kind::I ? "A" : "V";
    }

    void attach(const Circuit& c, const NoiseRequest& req, const Vec& bias, NoiseReport& report) {
        extra = req.injections;
        for (auto dev : modeled) {
            auto generators = req.model(*dev,bias);
            if (generators.empty()) throw Error("E_NOISE_MODEL", dev->name + " has no noise law");
            for (auto& source : generators) extra.push_back(std::move(source));
        }
        if (extra.empty()) return;
        std::unordered_set<string> names;
        for (const auto& name : report.sources) names.insert(req.key(name));
        for (const auto& s : extra) {
            if (!s.psd || s.name.empty() || !names.insert(req.key(s.name)).second || s.branches.empty())
                throw Error("E_NOISE_SOURCE", "Incomplete or duplicate noise source " + s.name);
            for (const auto& b : s.branches)
                if (b.positive < -1 || b.positive >= c.nodes || b.negative < -1 ||
                    b.negative >= c.nodes || b.positive == b.negative ||
                    !std::isfinite(std::abs(b.weight)))
                    throw Error("E_NOISE_SOURCE", s.name + " has an invalid current path");
            report.sources.push_back(s.name);
        }
    }

    Complex signal(const Vec& z) const {
        if (input->kind == Kind::V) return read_ac(z,input->branch);
        return read_ac(z,input->pin[1]) - read_ac(z,input->pin[0]);
    }

    static bool uncertain(Complex h, long double scale) {
        // A balanced bridge can have vanishing differential gain while
        // carrying large currents. Avoid dividing by the roundoff residue.
        return h != Complex{} && std::abs(h) <= 128*std::numeric_limits<double>::epsilon()*scale;
    }

    NoisePoint project(const Vec& z, const Vec& densities, bool detail, long double scale,
                       vector<Complex>* amplitudes) const {
        auto current = [&](int p,int n) { return read_ac(z,n) - read_ac(z,p); };
        Complex h = signal(z);
        NoisePoint point;
        point.gain = {represent(h.real(),"Real gain"), represent(h.imag(),"Imaginary gain")};
        long double total = 0;
        if (amplitudes) amplitudes->clear();
        auto add = [&](long double psd, Complex transfer) {
            if (amplitudes) amplitudes->push_back(std::sqrt(psd)*transfer);
            auto s = psd * std::norm(transfer);
            if (detail) point.source_psd.push_back(represent(s,"Source PSD"));
            total += s;
        };
        for (const auto& r : thermal) add(r.psd, current(r.p,r.n));
        for (size_t k=0;k<extra.size();++k) {
            Complex transfer{};
            for (const auto& path : extra[k].branches)
                transfer += Complex(path.weight)*current(path.positive,path.negative);
            add(densities[k], transfer);
        }
        point.output_psd = represent(total,"Output PSD");
        point.uncertain_gain = uncertain(h,scale);
        if (h != Complex{} && !point.uncertain_gain)
            point.input_psd = represent(total/std::norm(h),"Input PSD");
        return point;
    }
};

// Share each probe's complex transfer to each independent process between
// requested pairs. Retain one frequency only. Coherent current paths within
// a process have already been combined, including any complex weights.
struct CrossSpectra {
    vector<vector<Complex>> amplitudes;
    vector<bool> needed;
    CrossSpectra(const NoiseRequest& request, NoiseReport& report) {
        if (request.cross.empty()) return;
        amplitudes.resize(report.traces.size());
        needed.resize(report.traces.size());
        std::unordered_map<string,size_t> names;
        for (size_t i=0;i<report.traces.size();++i)
            if (!names.emplace(request.key(report.traces[i].name),i).second)
                throw Error("E_NOISE_PROBE", "Ambiguous cross-spectrum observation");
        auto index = [&](const string& name) {
            auto it = names.find(request.key(name));
            if (it==names.end())
                throw Error("E_NOISE_PROBE", "Expected a selected observation for --cross: "+name);
            needed[it->second]=true;
            return it->second;
        };
        std::set<std::pair<size_t,size_t>> seen;
        for (const auto& [x,y]:request.cross) {
            size_t i=index(x), j=index(y);
            if (!seen.emplace(i,j).second)
                throw Error("E_NOISE_PROBE","Duplicate cross-spectrum pair "+x+", "+y);
            report.cross.push_back({i,j,{},{}});
        }
    }

    vector<Complex>* retain(size_t i) {
        return !needed.empty() && needed[i] ? &amplitudes[i] : nullptr;
    }

    // Unlike auto spectra, the contributions may have either sign.
    struct Sum {
        long double high=0, low=0;
        void add(long double value) {
            long double next=high+value;
            low+=std::abs(high)>=std::abs(value) ? (high-next)+value : (value-next)+high;
            high=next;
        }
        long double value() const { return high+low; }
    };

    void append(NoiseReport& report, bool flat) {
        for (auto& pair:report.cross) {
            const auto& x = amplitudes[pair.first];
            const auto& y = amplitudes[pair.second];
            Sum real, imag;
            long double difference=0;
            bool same=report.traces[pair.first].unit==report.traces[pair.second].unit;
            for (size_t i=0;i<x.size();++i) {
                auto contribution=x[i]*std::conj(y[i]);
                real.add(contribution.real());
                imag.add(contribution.imag());
                // Two large rounded powers can sum to the rounded cross
                // term even when the independent noise floor is material.
                if (same) difference+=std::norm(x[i]-y[i]);
            }
            auto n=flat ? report.hz.size() : 1;
            pair.psd.insert(pair.psd.end(),n,
                            {represent(real.value(),"Cross real"),represent(imag.value(),"Cross imaginary")});
            if (same) pair.difference_psd.insert(pair.difference_psd.end(),n,
                                                represent(difference,"Difference PSD"));
        }
    }
};

// Recheck A^T z = probe using differences before multiplication. The solver's
// matrix residual alone can hide missing currents behind near-short stamps.
long double verify(const Circuit& c, double omega, const Query& q, const Vec& z,
                   const Device& drive) {
    struct Node { Complex sum{}; long double scale=0; bool linear=true; };
    vector<Node> rows(c.nodes);
    auto add = [&](int k, Complex v) {
        if (k < 0 || k >= c.nodes) return;
        rows[k].sum += v;
        rows[k].scale += std::abs(v);
    };
    auto pair = [&](int p,int n,Complex v) { add(p,v); add(n,-v); };
    if (!q.current) pair(q.index,q.negative,-1);
    for (const auto& d : c.devices) {
        auto [p,n,cp,cn] = d.pin;
        Complex v = read_ac(z,p) - read_ac(z,n);
        switch (d.kind) {
        case Kind::R: pair(p,n,v/static_cast<long double>(d.value)); break;
        case Kind::C: pair(p,n,v*Complex{0,omega*d.value}); break;
        case Kind::G: pair(cp,cn,v*static_cast<long double>(d.value)); break;
        case Kind::E:
            pair(cp,cn,-read_ac(z,d.branch)*static_cast<long double>(d.value));
            [[fallthrough]];
        case Kind::L: case Kind::V: pair(p,n,read_ac(z,d.branch)); break;
        case Kind::I: break;
        default:
            // Model derivatives are checked in the original matrix residual.
            for (int k : d.pin) if (k >= 0) rows[k].linear = false;
        }
    }
    for (int k=0;k<c.nodes;++k)
        if (rows[k].linear && !(std::abs(rows[k].sum) <= 1e-15L + 1e-8L*rows[k].scale))
            throw Error("E_RESIDUAL", "Noise adjoint current balance unresolved at " + c.names[k]);
    auto [a,b,cp,cn] = drive.pin;
    if (drive.kind == Kind::I) return std::abs(read_ac(z,a))+std::abs(read_ac(z,b));
    return std::max(a<0 ? 0.L : rows[a].scale,b<0 ? 0.L : rows[b].scale);
}

// Bound the deviation of a passive RC transfer from the chord joining
// its two sampled gains. A second divided difference of the resolvent
// contains C A(w)^-1 C. Its C-weighted norm is bounded by 1/w, by taking
// imaginary parts in x* A(w) x. The bound assumes exact solves.
long double charge_norm(const Circuit& c,const Vec& v) {
    long double total=0;
    for (const auto& d:c.devices) if (d.kind==Kind::C)
        total+=d.value*std::norm(read_ac(v,d.pin[0])-read_ac(v,d.pin[1]));
    return std::sqrt(total);
}

struct GainInterval {
    long double primal=0, dual=0, omega=0;
    Complex gain{};
    bool suspect=false;

    void add(Complex h,long double frequency,long double x,long double z) {
        if (omega) {
            Complex chord=h-gain;
            long double t=chord==Complex{} ? 0 : std::clamp(
                -std::real(gain*std::conj(chord))/std::norm(chord),0.L,1.L);
            long double width=std::sqrt(frequency)-std::sqrt(omega);
            long double error=width*width*std::min(x*dual,z*primal);
            if (!(std::abs(gain+t*chord)>error)) suspect=true;
        }
        primal=x;
        dual=z;
        gain=h;
        omega=frequency;
    }
};

void refer(NoiseTrace& trace, Complex gain, bool uncertain) {
    trace.reference_gain = represent(std::abs(gain),"Reference gain");
    if (uncertain) trace.reference_status = "uncertain_gain";
    else if (!trace.reference_gain) trace.reference_status = "zero_gain";
    else if (!trace.output_rms) trace.reference_status = trace.output_integration;
    else {
        trace.reference_status = "ok";
        trace.reference_input_rms = represent(*trace.output_rms/std::abs(gain),"Reference input RMS");
    }
}

void integrate(NoiseTrace& trace, const Vec& hz) {
    if (hz.size() < 2) return;
    long double out = 0, in = 0;
    bool defined = true;
    for (size_t i=1;i<hz.size();++i) {
        const auto& a = trace.points[i-1];
        const auto& b = trace.points[i];
        long double half = (static_cast<long double>(hz[i])-hz[i-1])/2;
        out += half*(static_cast<long double>(a.output_psd)+b.output_psd);
        if (a.input_psd && b.input_psd)
            in += half*(static_cast<long double>(*a.input_psd)+*b.input_psd);
        else defined = false;
    }
    trace.output_integration = "trapezoidal_psd_hz";
    trace.input_integration = defined ? "trapezoidal_psd_hz" : "undefined_gain";
    trace.output_rms = represent(std::sqrt(out),"Output RMS");
    if (defined) trace.input_rms = represent(std::sqrt(in),"Input RMS");
}
} // namespace

NoiseReport noise_sweep(const Circuit& c, const NoiseRequest& req, Stats& stats) {
    NoiseReport report;
    Sources sources(c,req,report);
    report.hz = req.hz.empty() ? Vec{c.opt.freq} : req.hz;
    double last = 0;
    for (double f : report.hz) {
        if (!(f > last) || !std::isfinite(2*std::numbers::pi*f))
            throw Error("E_NOISE_FREQ", "Use positive strictly increasing finite frequencies in Hz");
        last = f;
    }
    if (req.reference_hz) {
        if (!(report.hz.size() > 1 && *req.reference_hz >= report.hz.front() &&
              *req.reference_hz <= report.hz.back()))
            throw Error("E_NOISE_FREQ","--reference requires a frequency inside the requested band.");
        report.reference_hz = req.reference_hz;
    }
    const auto& probes = req.observations.empty() ? c.queries : req.observations;
    if (probes.empty()) throw Error("E_NOISE_PROBE", "Specify at least one noise observation");
    for (const auto& q : probes) {
        if (q.device_current >= 0)
            throw Error("E_NOISE_PROBE", q.name + " needs a device noise current. "
                        "Use a series 0 V source and probe its branch.");
        bool valid = q.current ? q.index >= c.nodes && q.index < c.size() && q.negative == -1
                              : q.index >= -1 && q.index < c.nodes &&
                                q.negative >= -1 && q.negative < c.nodes;
        if (!valid) throw Error("E_NOISE_PROBE", "Invalid noise observation " + q.name);
        NoiseTrace& t = report.traces.emplace_back();
        t.name = q.name;
        t.unit = q.current ? "A" : "V";
        t.points.reserve(report.hz.size());
    }
    CrossSpectra cross(req,report);
    Vec bias = sources.biased ? op(c,stats) : Vec(c.size());
    sources.attach(c,req,bias,report);
    System system;
    stamp(c,bias,0,system);
    retain_ac_reciprocals(c,system);
    stats.method = "noise-adjoint";
    Linear solve;
    NoiseGain guard;
    Entries matrix;
    Vec density(sources.extra.size());
    // With no charge or flux derivatives the adjoints are identical across
    // frequency. Constant resistor spectra then need only one projection.
    bool rc=!req.sampled_only && report.hz.size()>1 && !system.dq.empty() &&
        std::all_of(c.devices.begin(),c.devices.end(),[](const Device& d) {
            return d.kind==Kind::R || d.kind==Kind::C || d.kind==Kind::I || d.kind==Kind::V;
        });
    vector<GainInterval> intervals(probes.size());
    const bool flat = system.dq.empty() && sources.extra.empty();
    auto solve_at = [&](double f, bool reference) {
        const double omega = 2*std::numbers::pi*f;
        matrix.clear();
        append_ac_matrix(system,omega,matrix,true);
        Vec x=guard.solve(c,system,*sources.input,omega,matrix,solve,stats);
        long double norm=rc && !reference ? charge_norm(c,x) : 0;
        for (size_t k=0;k<probes.size();++k) {
            const auto& q = probes[k];
            Vec z(2*c.size());
            if (q.index >= 0) z[2*q.index] += 1;
            if (q.negative >= 0) z[2*q.negative] -= 1;
            solve.solve(matrix,z,stats);
            auto scale = std::max(verify(c,omega,q,z,*sources.input),guard.scale(matrix,q,x,z));
            auto& trace=report.traces[k];
            if (reference) {
                auto gain=sources.signal(z);
                refer(trace,gain,Sources::uncertain(gain,scale));
                continue;
            }
            auto& points=trace.points;
            points.push_back(sources.project(z,density,req.contributors,scale,cross.retain(k)));
            if (rc) intervals[k].add(Complex(points.back().gain),omega,norm,charge_norm(c,z));
        }
    };
    for (double f : report.hz) {
        for (size_t k=0;k<density.size();++k) {
            const auto& gen = sources.extra[k];
            density[k] = gen.psd(f);
            if (!(density[k] >= 0 && std::isfinite(density[k])))
                throw Error("E_NOISE_SOURCE", gen.name + " requires finite nonnegative PSD");
        }
        solve_at(f,false);
        cross.append(report,flat);
        if (flat) {
            for (auto& trace : report.traces) trace.points.resize(report.hz.size(),trace.points.front());
            break;
        }
    }
    for (auto& trace : report.traces) integrate(trace,report.hz);
    if (!req.sampled_only && report.hz.size()>1 && req.mute_resistors.empty() && sources.extra.empty())
        noise_contour(c,system,*sources.input,probes,report,stats);
    // Keep off-grid references out of the quadrature, cross spectra and
    // source laws. Their only role is to evaluate the signal gain.
    if (report.reference_hz) {
        double f=*report.reference_hz;
        auto it=std::lower_bound(report.hz.begin(),report.hz.end(),f);
        if (*it==f || system.dq.empty()) {
            for (auto& trace:report.traces) {
                const auto& point=trace.points[it-report.hz.begin()];
                refer(trace,Complex(point.gain),point.uncertain_gain);
            }
        } else solve_at(f,true);
    }
    // An input-referred spectrum divides by signal gain. A deep zero can
    // hide between otherwise finite samples. A large phase jump is a warning,
    // never proof that the transfer has a zero or that other intervals are safe.
    if (!req.sampled_only) {
        for (size_t k=0;k<report.traces.size();++k) {
            auto& trace=report.traces[k];
            if (trace.input_integration!="trapezoidal_psd_hz") continue;
            if (trace.reference_status=="zero_gain" || trace.reference_status=="uncertain_gain")
                intervals[k].suspect=true;
            for (size_t j=1;j<trace.points.size();++j) {
                Complex a=trace.points[j-1].gain, b=trace.points[j].gain;
                if (intervals[k].suspect || (!rc && (a*std::conj(b)).real()<0)) {
                    trace.input_rms.reset();
                    trace.input_integration="possible_gain_null";
                    break;
                }
            }
        }
    }
    report.stability=equilibrium_stability(c);
    return report;
}
} // namespace mirch
