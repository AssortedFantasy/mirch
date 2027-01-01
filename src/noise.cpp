#include "bipolar_base.hpp"
#include "noise.hpp"
#include "noise_devices.hpp"
#include "junction_diode.hpp"
#include "compact_noise.hpp"
#include "dc.hpp"
#include "mos_probe.hpp"
#include "probe.hpp"
#include "analysis.hpp"
#include "stamp.hpp"
#include "noise_gain.hpp"
#include "wide_float.hpp"
#include "physics_models.hpp"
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

// Near a bridge null the rounded adjoint can lose the whole signal.
// Correct z^T b by x^T (c - A^T z) using the already computed unit
// response x. The remaining error is bilinear in the two solve errors.
// Retain the original cancellation guard for input-referred noise.
Complex refine_gain(Complex gain, const Entries& transpose, const Vec& rhs,
                    const Vec& x, const Vec& z) {
    vector<detail::Expansion> residual(rhs.size());
    for (size_t i=0; i<rhs.size(); ++i) if (rhs[i]) residual[i].add(rhs[i]);
    for (auto [r,j,g] : transpose)
        if (g && z[j] && !residual[r].product(-g,z[j])) return gain;
    detail::Expansion real, imag;
    real.add(gain.real());
    imag.add(gain.imag());
    for (size_t j=0; j<x.size(); j+=2)
        if (!real.add_scaled(residual[j],x[j]) || !real.add_scaled(residual[j+1],-x[j+1]) ||
            !imag.add_scaled(residual[j],x[j+1]) || !imag.add_scaled(residual[j+1],x[j])) return gain;
    return {real.value(),imag.value()};
}

// Linear part of the observation y = c^T x + d. The direct generator
// current d is added during projection, before squaring the amplitude.
struct Observation {
    Query ends; // endpoints for the open-lead proof in reciprocal networks
    Entries df, dq;

    Observation(const Query& q, const Circuit& c, const Vec& bias, const DCNodes* wide)
        : ends(q) {
        if (q.device_current < 0) {
            df = {{0,q.index,1},{0,q.negative,-1}};
            return;
        }
        const auto& d = c.devices[q.device_current];
        auto [a,b,cp,cn] = d.pin;
        if (mos_drain(d)) {
            auto point = mos_point(c,d,bias,wide);
            df = std::move(point.df);
            dq = std::move(point.dq);
            return;
        }
        ends.index = a;
        ends.negative = b;
        if (d.kind == Kind::R)
            df = {{0,a,1/d.value},{0,b,-1/d.value}};
        else if (d.kind == Kind::G)
            df = {{0,cp,d.value},{0,cn,-d.value}};
        else if (d.kind == Kind::C || voltage_cap(d)) {
            double drop = wide ? wide->drop(a,b) : get(bias,a)-get(bias,b);
            double cap = d.kind == Kind::C ? d.value : differential_cap(d,drop);
            dq = {{0,a,cap},{0,b,-cap}};
        } else throw Error("E_NOISE_PROBE", q.name+" has no device noise current law");
    }

    Vec rhs(int size, double omega) const {
        Vec v(2*size);
        for (auto [i,j,g] : df) if (i==0 && j>=0) v[2*j] += g;
        for (auto [i,j,c] : dq) if (i==0 && j>=0) v[2*j+1] += omega*c;
        return v;
    }
};

struct Thermal {
    const Device* device;
    long double psd;
};

// Signal and source noise must drive the same port. A tap on the
// private node of a Thevenin pair breaks this equivalence, even when
// it is only sensed by a controlled source or measurement.
void check_port(const Circuit& c, const Device& input, const Device& r,
                const vector<Query>& probes) {
    int p=input.pin[0], n=input.pin[1], a=r.pin[0], b=r.pin[1];
    bool parallel=(p==a && n==b) || (p==b && n==a);
    if (input.kind==Kind::I) {
        for (const auto& q : probes)
            if (q.device_current >= 0 && size_t(q.device_current) < c.devices.size() &&
                &c.devices[q.device_current] == &r)
                throw Error("E_NOISE_SOURCE", q.name+" directly observes the parallel source noise");
        if (!parallel || p==n)
            throw Error("E_NOISE_SOURCE",r.name+" must be in parallel with "+input.name);
        return;
    }
    int node=(p==a || p==b) ? p : n;
    if (node<0 || (node!=a && node!=b) || a==b || p==n || parallel)
        throw Error("E_NOISE_SOURCE",r.name+" must be in series with "+input.name);
    auto taps=[&](const auto& pins) { return std::find(pins.begin(),pins.end(),node)!=pins.end(); };
    for (const auto& d:c.devices) {
        if (&d==&input || &d==&r) continue;
        if (taps(d.pin) ||
#ifdef MIRCH_OSDI
            (d.osdi_binding && taps(d.osdi_binding->pins)) ||
#endif
            (d.physics && taps(d.physics->resolved_pins)))
            throw Error("E_NOISE_SOURCE",d.name+" taps the series junction of "+r.name+" and "+input.name);
    }
    for (const auto& q:probes)
        if (!q.current && (q.index==node || q.negative==node))
            throw Error("E_NOISE_SOURCE",q.name+" observes the series junction of "+r.name+" and "+input.name);
}

struct Sources {
    const Device* input = nullptr;
    vector<Thermal> thermal;
    vector<CurrentNoise> extra;
    vector<const Device*> modeled;
    // Extra coordinates exist only while evaluating generator paths. Each
    // aliases the DC potential of one observed device's first terminal.
    // A compact spectrum may retain a reference to the aliased device.
    int first_alias = 0;
    vector<Device> aliases;
    vector<const Device*> terminals;
    size_t source_index = std::numeric_limits<size_t>::max();
    long double source_input_psd = 0;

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
        const Device* source=nullptr;
        auto source_key=req.key(req.source_resistor);
        auto ref = req.key(req.input);
        for (const Device& d : c.devices) {
            switch (d.kind) {
            case Kind::V: case Kind::I:
                if (req.key(d.name) == ref) input = &d;
                else if (d.source.ac != 0)
                    throw Error("E_NOISE_INPUT", "Unexpected AC drive " + d.name +
                                ". Use one signal input " + req.input);
                break;
            case Kind::C: case Kind::L: case Kind::G: case Kind::E:
            case Kind::F: case Kind::H: case Kind::K:
                break; // ideal storage and noiseless controlled sources
            case Kind::Physics:
                if (!spreading_contact(d)) {
                    modeled.push_back(&d);
                    break;
                }
                [[fallthrough]];
            case Kind::R: {
                if (!mute.empty() && mute.erase(req.key(d.name))) break;
                if (d.model.noiseless) break;
                if (!(d.value > 0 && std::isfinite(d.value)))
                    throw Error("E_NOISE", d.name + " needs positive finite resistance");
                if (d.kind==Kind::R && !source_key.empty() && req.key(d.name)==source_key) {
                    source=&d;
                    source_index=thermal.size();
                }
                if (d.model.basic().noise.kf) modeled.push_back(&d);
                double kelvin = req.resistor_kelvin.value_or(d.model.basic().passive.celsius(c.opt.temp_c)+273.15);
                if (kelvin != report.resistor_kelvin) report.local_kelvin.emplace_back(d.name, kelvin);
                // A spreading contact's conductance is known only at bias.
                thermal.push_back({&d, 4*1.380649e-23L*kelvin/(d.kind==Kind::R ? d.value : 1.)});
                report.sources.push_back(d.name);
                break;
            }
            case Kind::D: case Kind::NMOS: case Kind::PMOS: case Kind::NPN: case Kind::PNP:
            case Kind::OSDI:
                modeled.push_back(&d);
                break;
            default:
                throw Error("E_NOISE_UNSUPPORTED", d.origin + " " + d.name +
                            " is unsupported in small-signal noise analysis");
            }
        }
        // A common local temperature still permits equilibrium integration.
        if (!thermal.empty() && report.local_kelvin.size() == thermal.size() &&
            std::all_of(report.local_kelvin.begin(), report.local_kelvin.end(),
                        [&](const auto& item) { return item.second == report.local_kelvin.front().second; })) {
            report.resistor_kelvin = report.local_kelvin.front().second;
            report.local_kelvin.clear();
        }
        if (!mute.empty()) throw Error("E_NOISE", "Unknown resistor to mute " + *mute.begin());
        if (!input) throw Error("E_NOISE_INPUT", "Expected independent input V or I named " + req.input);
        report.input = input->name;
        report.input_unit = input->kind == Kind::I ? "A" : "V";
        if (!source_key.empty()) {
            if (!source)
                throw Error("E_NOISE_SOURCE","Expected an unmuted source resistor named "+req.source_resistor);
            check_port(c,*input,*source,req.observations.empty() ? c.queries : req.observations);
            report.source_resistor=source->name;
            report.source_resistance_ohm=source->value;
            source_input_psd=4*1.380649e-23L*NoiseReport::noise_reference_kelvin*
                (input->kind==Kind::V ? source->value : 1.L/source->value);
        }
    }

    void attach(const Circuit& c, const NoiseRequest& req, const Vec& bias, const DCNodes* wide,
                NoiseReport& report) {
        extra = req.injections;
        report.device_kelvin = c.opt.temp_c + 273.15;
        std::set<string> laws;
        for (auto& t : thermal) if (spreading_contact(*t.device)) {
            t.psd *= spreading_conductance(*t.device,bias,wide);
            laws.insert("bjt_base_thermal");
        }
        std::unordered_set<const Device*> observed;
        for (const auto& q : req.observations.empty() ? c.queries : req.observations)
            if (q.device_current >= 0) observed.insert(&c.devices[q.device_current]);
        first_alias = c.size();
        aliases.reserve(observed.size());
        Vec extended;
        DCNodes precise;
        for (auto dev : modeled) {
            if (layout_diode(*dev)) {
                double local = junction_temperature(*dev,report.device_kelvin);
                if (local != report.device_kelvin) report.local_device_kelvin.emplace_back(dev->name,local);
            }
            // Separate the terminal before projection, even for tied pins
            // or a grounded drain. Only generator evaluation sees this
            // alias. The bias and the noise matrix retain their original size.
            bool split = observed.contains(dev) && (mos_drain(*dev) || dev->kind == Kind::R);
            if (split) {
                if (aliases.empty()) {
                    extended = bias;
                    if (wide) {
                        precise = *wide;
                        // Wide DC stores node voltages only. Skip the MNA
                        // branch block to use the same terminal indices.
                        precise.v.resize(extended.size());
                    }
                }
                if (extended.size() >= size_t(std::numeric_limits<int>::max()))
                    throw Error("E_NOISE_RANGE", "Too many observed terminals");
                int pin = dev->pin[0];
                terminals.push_back(dev);
                auto& local = aliases.emplace_back(*dev);
                local.pin[0] = int(extended.size());
                extended.push_back(get(bias,pin));
                if (wide) precise.v.push_back(wide->wide_drop(pin,-1));
                dev = &local;
            }
            string law = "custom";
            auto generators = req.model ? req.model(*dev,bias)
                : device_noise(*dev,split ? extended : bias,split && wide ? &precise : wide,
                               c.opt.temp_c,report.hz.front(),law,req.junction_shot);
            if (req.model && generators.empty())
                throw Error("E_NOISE_MODEL", dev->name + " has no noise law");
            laws.insert(law);
            for (auto& source : generators) extra.push_back(std::move(source));
        }
        report.laws.assign(laws.begin(),laws.end());
        if (extra.empty()) return;
        std::unordered_set<string> names;
        for (const auto& name : report.sources) names.insert(req.key(name));
        size_t index = 0;
        for (const auto& s : extra) {
            // Built-in devices may also excite an internal KVL equation
            // (e.g. 4kTR in series with a junction). Caller-supplied
            // noise paths remain strictly node-to-node currents.
            const int rows = req.model || index < req.injections.size() ? c.nodes : first_alias+int(aliases.size());
            ++index;
            if (!s.psd || s.name.empty() || !names.insert(req.key(s.name)).second || s.branches.empty())
                throw Error("E_NOISE_SOURCE", "Incomplete or duplicate noise source " + s.name);
            for (const auto& b : s.branches)
                if (b.positive < -1 || b.positive >= rows || b.negative < -1 ||
                    b.negative >= rows || b.positive == b.negative ||
                    (!b.weight_hz && !std::isfinite(std::abs(b.weight))))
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

    void evaluate(double hz, Vec& densities) {
        for (size_t k=0;k<extra.size();++k) {
            auto& gen = extra[k];
            densities[k] = gen.psd(hz);
            if (!(densities[k] >= 0 && std::isfinite(densities[k])))
                throw Error("E_NOISE_SOURCE", gen.name + " requires finite nonnegative PSD");
            for (auto& path : gen.branches) if (path.weight_hz) {
                path.weight = path.weight_hz(hz);
                if (!std::isfinite(std::abs(path.weight)))
                    throw Error("E_NOISE_SOURCE", gen.name + " requires finite branch weights");
            }
        }
    }

    NoisePoint project(const Vec& z, const Vec& densities, bool detail, Complex h, long double scale,
                       vector<Complex>* amplitudes, const Device* observed) const {
        // A current generator p -> n contributes z[n] - z[p]. At its
        // own measured terminal it also contributes +1 at p or -1 at n.
        auto current = [&](int p,int n) {
            long double direct = 0;
            if (p >= first_alias) {
                const auto* dev = terminals[p-first_alias];
                p = dev->pin[0];
                if (dev == observed) ++direct;
            }
            if (n >= first_alias) {
                const auto* dev = terminals[n-first_alias];
                n = dev->pin[0];
                if (dev == observed) --direct;
            }
            return (read_ac(z,n) - read_ac(z,p)) + direct;
        };
        NoisePoint point;
        point.gain = {represent(h.real(),"Real gain"), represent(h.imag(),"Imaginary gain")};
        long double added = 0, source = 0;
        if (amplitudes) amplitudes->clear();
        auto add = [&](long double psd, Complex transfer, bool is_source=false) {
            if (amplitudes) amplitudes->push_back(std::sqrt(psd)*transfer);
            auto s = psd * std::norm(transfer);
            if (detail) point.source_psd.push_back(represent(s,"Source PSD"));
            if (is_source) source=s;
            else added+=s;
        };
        for (size_t i=0;i<thermal.size();++i) {
            const auto& r=thermal[i];
            const auto& pin = r.device->pin;
            add(r.psd,current(pin[0],pin[1]) + (r.device==observed ? 1.L : 0.L),i==source_index);
        }
        for (size_t k=0;k<extra.size();++k) {
            Complex transfer{};
            for (const auto& path : extra[k].branches)
                transfer += Complex(path.weight)*current(path.positive,path.negative);
            add(densities[k], transfer);
        }
        long double total=source+added;
        point.output_psd = represent(total,"Output PSD");
        point.uncertain_gain = uncertain(h,scale);
        if (h != Complex{} && !point.uncertain_gain)
            point.input_psd = represent(total/std::norm(h),"Input PSD");
        // Normalize the added noise to the source at 290 K, even if the
        // actual bath is hotter or colder. Subtracting the source from
        // the rounded total would erase a small but real excess.
        if (source_input_psd && point.input_psd) {
            auto excess=added/(source_input_psd*std::norm(h));
            point.figure=NoiseFigure{represent(1+excess,"Noise factor"),
                represent(10*std::log1p(excess)/std::numbers::ln10_v<long double>,"Noise figure")};
        }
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
long double verify(const Circuit& c, double omega, const Vec& rhs, const Vec& z,
                   const Device& drive) {
    struct Node { Complex sum{}; long double scale=0; bool linear=true; };
    vector<Node> rows(c.nodes);
    auto add = [&](int k, Complex v) {
        if (k < 0 || k >= c.nodes) return;
        rows[k].sum += v;
        rows[k].scale += std::abs(v);
    };
    auto pair = [&](int p,int n,Complex v) { add(p,v); add(n,-v); };
    for (int i=0;i<c.nodes;++i) add(i,-read_ac(rhs,i));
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
        case Kind::L: case Kind::V: case Kind::H: pair(p,n,read_ac(z,d.branch)); break;
        case Kind::I: case Kind::K: case Kind::F: break;
        default:
            // Model derivatives are checked in the original matrix residual.
            auto nonlinear = [&](int k) {
                if (k >= 0 && k < c.nodes) rows[k].linear = false;
            };
            for (int k : d.pin) nonlinear(k);
            // A behavioral source need not draw any current at its
            // controls. Its transposed derivative still drives those
            // rows, including pins absent from the output card.
            if (d.physics) for (int k : d.physics->resolved_pins) nonlinear(k);
            for (int i=0;i<d.physics_count;++i) nonlinear(d.physics_start+i);
#ifdef MIRCH_BSIM4
            for (int i=0;i<d.bsim_count;++i) nonlinear(d.bsim_start+i);
#endif
#ifdef MIRCH_OSDI
            if (d.osdi_binding) for (int k : d.osdi_binding->pins) nonlinear(k);
            for (int i=0;i<d.osdi_count;++i) nonlinear(d.osdi_start+i);
#endif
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
#ifdef MIRCH_BSIM4
    // Some BSIM4 cards add source/drain contacts only for a noise job.
    // Rebind before DC so every source and transfer uses the same nodes.
    if (auto bound = rebind_bsim_noise(c,req))
        return noise_sweep(bound->first,bound->second,stats);
#endif
    NoiseReport report;
    Sources sources(c,req,report);
    if (!req.hz.empty()) report.hz = req.hz;
    else if (c.opt.band.count) report.hz = c.opt.band.frequencies();
    else report.hz = {c.opt.freq};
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
        if (q.device_current >= 0 && req.model)
            throw Error("E_NOISE_PROBE", q.name+" needs terminal paths from a built-in noise law");
        bool valid = q.device_current >= 0 ? q.current && q.index == -1 && q.negative == -1 &&
                            q.current_copies == 1 && size_t(q.device_current) < c.devices.size()
                     : q.current ? q.index >= c.nodes && q.index < c.size() && q.negative == -1
                              : q.index >= -1 && q.index < c.nodes &&
                                q.negative >= -1 && q.negative < c.nodes;
        if (!valid) throw Error("E_NOISE_PROBE", "Invalid noise observation " + q.name);
        NoiseTrace& t = report.traces.emplace_back();
        t.name = q.name;
        t.unit = q.current ? "A" : "V";
        t.points.reserve(report.hz.size());
    }
    CrossSpectra cross(req,report);
    DCNodes wide;
    bool biased = !sources.modeled.empty() || ac_needs_bias(c);
    Vec bias = biased ? op_refined(c,stats,wide) : Vec(c.size());
    const auto* precise = wide.v.empty() ? nullptr : &wide;
    sources.attach(c,req,bias,precise,report);
    vector<Observation> observations;
    for (const auto& q : probes) observations.emplace_back(q,c,bias,precise);
    System system;
    if (wide.v.empty()) stamp(c,bias,0,system);
    else {
        Vec currents;
        stamp_refined(c,bias,wide,system,currents);
    }
    retain_ac_reciprocals(c,system);
    stats.method = "noise-adjoint";
    Linear solve;
    NoiseGain guard;
    OpenLeads leads(c);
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
            auto rhs = observations[k].rhs(c.size(),omega);
            Vec z=rhs;
            solve.solve(matrix,z,stats);
            leads.restore(observations[k].ends,z);
            auto scale = std::max(verify(c,omega,rhs,z,*sources.input),guard.scale(rhs,x,z));
            auto& trace=report.traces[k];
            auto gain=sources.signal(z);
            if (gain == Complex{} || Sources::uncertain(gain,scale)) {
                gain=refine_gain(gain,matrix,rhs,x,z);
                // An improved estimate alone cannot justify dividing
                // the output spectrum by this gain squared.
                scale=infinity;
            }
            if (reference) {
                refer(trace,gain,Sources::uncertain(gain,scale));
                continue;
            }
            auto& points=trace.points;
            const Device* observed = q.device_current >= 0 ? &c.devices[q.device_current] : nullptr;
            points.push_back(sources.project(z,density,req.contributors,gain,scale,cross.retain(k),observed));
            if (rc) {
                // The RC chord bound assumes a constant observation row.
                // Remove the positive factor omega from a capacitor current.
                long double factor = observed && observed->kind == Kind::C ? omega : 1.;
                intervals[k].add(Complex(points.back().gain)/factor,omega,norm,charge_norm(c,z)/factor);
            }
        }
    };
    for (double f : report.hz) {
        sources.evaluate(f,density);
        solve_at(f,false);
        cross.append(report,flat);
        if (flat) {
            for (auto& trace : report.traces) trace.points.resize(report.hz.size(),trace.points.front());
            break;
        }
    }
    for (auto& trace : report.traces) integrate(trace,report.hz);
    if (!req.sampled_only && report.hz.size()>1 && req.mute_resistors.empty() &&
        report.local_kelvin.empty() && sources.extra.empty())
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
    report.stability=equilibrium_stability(c,&system);
    return report;
}
} // namespace mirch
