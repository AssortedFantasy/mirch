#include "junction_diode.hpp"
#include "passive_input.hpp"
#include "mi_experiment.hpp"
#include "mi_net_hint.hpp"
#include "mi_derived.hpp"
#include "probe.hpp"
#include "power.hpp"
#include "rf/tone.hpp"
#include "temperature.hpp"

#include <algorithm>
#include <cmath>
#include <set>
#include <string_view>

namespace mirch::mi {
namespace {
using ExprKind = Expr::Kind;
using std::string_view;

[[noreturn]] void fail(const SourceSpan& at, const char* code, const string& message) {
    throw Error(code, at.location() + " " + message);
}

// A closed signature for each operation. Even unused or misspelled keywords
// must fail before the request reaches a solver.
void check(const Expr& call, size_t positional, std::initializer_list<string_view> keys = {}) {
    size_t n = 0;
    std::set<string> seen;
    for (const auto& arg : call.args) {
        if (arg.key.empty()) {
            if (!seen.empty() || ++n > positional)
                fail(arg.source, "E_ARGUMENT", "Unexpected positional argument to " + call.text);
        } else {
            if (std::find(keys.begin(), keys.end(), arg.key) == keys.end())
                fail(arg.source, "E_ARGUMENT", "Unknown " + call.text + " argument " + arg.key);
            if (!seen.insert(arg.key).second)
                fail(arg.source, "E_DUPLICATE", "Repeated " + call.text + " argument " + arg.key);
        }
    }
    if (n != positional)
        fail(call.source, "E_ARGUMENT", call.text + " expects " + std::to_string(positional) +
             " positional argument(s)");
}

const Expr* field(const Expr& call, string_view key) {
    for (const auto& arg : call.args) if (arg.key == key) return &arg.expr;
    return nullptr;
}

const Expr& required(const Expr& call, const string& key) {
    if (auto value = field(call, key)) return *value;
    fail(call.source, "E_ARGUMENT", call.text + " requires " + key + "=");
}

struct Binder {
    const Design& design;
    string trajectory;
    Options opt;
    std::map<string, SourceSpan> initial;
    std::map<int, double> state;
    Prebias prebias;
    vector<Prebias::Clamp> nodeset;
    mutable ExperimentLinks links;
    std::map<string,size_t> events;

    explicit Binder(const Design& d) : design(d) {}

    Quantity expression(const Expr& e, const string& role, ExperimentUse use,
                        const string& target) const {
        Partials partials;
        auto result = evaluate(e, [&](const Name& name){ return design.lookup(name); }, &partials);
        // For an explicit edit follow its whole binding direction. For
        // ordinary physical partials, field edits do not flow back up
        // into parameters that supplied the device values.
        std::map<string,long double> terms;
        for (const auto& [name, slope] : partials) {
            if (!design.edit.name.empty()) {
                auto d = design.direction.find(name);
                if (d != design.direction.end()) terms[design.edit.name] += d->second*slope;
                continue;
            }
            auto dot = name.rfind('.');
            if (dot != string::npos && design.devices.contains(name.substr(0,dot)))
                terms[name] += slope;
        }
        for (const auto& [name, slope] : terms)
            links.push_back({name,target,role,use,slope});
        return result;
    }

    double number(const Expr& e, Dimension dim, const string& role,
                  ExperimentUse use = ExperimentUse::Control, const string& target = {}) const {
        const auto quantity = expression(e,role,use,target);
        double x = require(quantity, dim, e.source.location() + " " + role);
        if (!std::isfinite(x)) fail(e.source, "E_RANGE", role + " must be finite");
        return x;
    }

    double positive(const Expr& e, Dimension dim, const string& role,
                    ExperimentUse use = ExperimentUse::Control, const string& target = {}) const {
        double x = number(e, dim, role, use, target);
        if (x <= 0) fail(e.source, "E_RANGE", role + " must be positive");
        return x;
    }

    int count(const Expr& e, const string& role) const {
        double x = positive(e, scalar_dim, role);
        if (x > std::numeric_limits<int>::max() || std::trunc(x) != x)
            fail(e.source, "E_RANGE", role + " must be a positive integer up to 2147483647");
        return static_cast<int>(x);
    }

    void harmonic_balance(const Expr& call) {
        check(call, 0, {"freq", "harmonics", "freq2", "harmonics2", "samples", "rtol", "temperature"});
        opt.analysis = Analysis::HB;
        opt.freq = positive(required(call, "freq"), frequency_dim, "freq");
        opt.harmonics = count(required(call, "harmonics"), "harmonics");
        if (field(call, "freq2") || field(call, "harmonics2")) {
            opt.freq2 = positive(required(call, "freq2"), frequency_dim, "freq2");
            if (opt.freq2 == opt.freq)
                fail(call.source, "E_RANGE", "hb requires distinct frequencies");
            opt.harmonics2 = count(required(call, "harmonics2"), "harmonics2");
        }
        if (auto e = field(call, "samples")) opt.samples = count(*e, "samples");
        if (auto e = field(call, "rtol")) opt.rtol = positive(*e, scalar_dim, "rtol");
        const int h = std::max(opt.harmonics, opt.harmonics2);
        if (h > 2047 || opt.samples > 4096 || (opt.samples && opt.samples < 2*h+1))
            fail(call.source, "E_RANGE", "hb requires 2*max(harmonics,harmonics2)+1 <= samples <= 4096");
    }

    void check_drive(const Device& d) const {
        const auto& source = d.source;
        const auto& args = source.args;
        const auto& at = design.occurrences.at(d.name).source;
        if (opt.analysis != Analysis::HB) {
            if (source.wave == Wave::Tone || source.wave == Wave::Mix)
                fail(at, "E_ANALYSIS", d.name + " tone and mix require hb()");
            return;
        }
        if (design.parameters.contains(d.name + ".ac"))
            fail(at, "E_ANALYSIS", d.name + " ac= is incompatible with hb()");
        if (source.wave == Wave::Tone) {
            if (!rf::tone_order(args[2],opt.freq,opt.harmonics) &&
                !rf::tone_order(args[2],opt.freq2,opt.harmonics2))
                fail(at, "E_RANGE", d.name + " tone frequency must be a retained harmonic of freq or freq2");
        } else if (source.wave == Wave::Mix) {
            if (!opt.freq2 || !((args[1] == opt.freq && args[3] == opt.freq2) ||
                               (args[3] == opt.freq && args[1] == opt.freq2)))
                fail(at, "E_RANGE", d.name + " mix frequencies must match hb freq and freq2");
        } else if (source.wave != Wave::DC) {
            fail(at, "E_ANALYSIS", d.name + " hb sources require a constant, tone(...) or mix(...)");
        }
    }

    void analysis(const Param& named) {
        const auto& call = named.expr;
        if (!trajectory.empty())
            fail(named.source, "E_ANALYSIS", "One trajectory per experiment. Already bound " + trajectory);
        trajectory = named.name;
        if (call.text == "op") {
            check(call, 0, {"temperature", "start"});
            if (auto e = field(call, "start")) prepare_nodeset(*e);
            opt.analysis = Analysis::Op;
        } else if (call.text == "ac") {
            check(call, 0, {"freq", "band", "temperature", "start"});
            if (auto e = field(call, "start")) prepare_nodeset(*e);
            opt.analysis = Analysis::AC;
            if (auto band = field(call, "band")) {
                if (field(call,"freq") || band->kind != ExprKind::Call ||
                    (band->text != "dec" && band->text != "oct" && band->text != "lin"))
                    fail(band->source, "E_ARGUMENT", "Choose ac(freq=...) or ac(band=dec(N, low, high)), oct or lin");
                check(*band,3);
                auto n = count(band->args[0].expr,"AC spacing");
                auto lo = positive(band->args[1].expr,frequency_dim,"AC start");
                auto hi = positive(band->args[2].expr,frequency_dim,"AC stop");
                try { opt.band = AcBand::make(band->text,n,lo,hi); }
                catch (const Error& e) { throw Error(e.code,band->source.location()+" "+e.what()); }
                opt.freq = lo;
            } else {
                opt.freq = positive(required(call, "freq"), frequency_dim, "freq",
                                    ExperimentUse::Frequency, trajectory);
            }
        } else if (call.text == "hb") {
            harmonic_balance(call);
        } else if (call.text == "tran") {
            check(call, 0, {"stop", "start", "maxstep", "maxsteps", "rtol", "atol", "temperature", "method"});
            opt.analysis = Analysis::Tran;
            opt.stop = positive(required(call, "stop"), time_dim, "stop");
            prepare(required(call, "start"));
            if (auto e = field(call, "method")) {
                if (e->kind != ExprKind::Name || !parse_method(e->text, opt.method))
                    fail(e->source, "E_OPTION", "Choose method=auto, sdirk2, bdf or trap");
            }
            if (auto e = field(call, "maxstep")) opt.maxstep = positive(*e, time_dim, "maxstep");
            if (auto e = field(call, "maxsteps")) opt.maxsteps = count(*e, "maxsteps");
            if (auto e = field(call, "rtol")) opt.rtol = positive(*e, scalar_dim, "rtol");
            if (auto e = field(call, "atol")) opt.atol = positive(*e, voltage_dim, "atol");
        } else {
            fail(call.source, "E_ANALYSIS", "Choose op(), ac(freq=...), hb(freq=..., harmonics=...) "
                 "or tran(stop=..., start=...)");
        }
        if (auto e = field(call, "temperature")) {
            const string label = e->source.location() + " temperature";
            const auto q = expression(*e,"temperature",ExperimentUse::Control,trajectory);
            require(q, temperature_dim, label);
            // Convert before rounding so 300.15 K and native .temp 27
            // select the very same device setup, including cache keys.
            opt.temp_c = static_cast<double>(q.wide - 273.15L);
            validate_temperature(design.circuit, opt, label);
        }
        for (const auto& d : design.circuit.devices) {
            if (d.kind == Kind::D) validate_diode(d, opt.temp_c);
            if (junction_diode(d)) validate_junction(d,d.physics->params,opt.temp_c+273.15);
            if (d.kind == Kind::V || d.kind == Kind::I) check_drive(d);
            if (d.kind == Kind::T && (opt.given || prebias))
                fail(call.source, "E_ANALYSIS", d.name + " requires start=dc for a transmission line transient");
        }
    }

    void prepare_nodeset(const Expr& start) {
        if (start.kind != ExprKind::Call || start.text != "nodeset" || start.args.empty())
            fail(start.source, "E_IC", "Use start=nodeset(node=voltage, ...)");
        std::set<int> seen;
        for (const auto& arg : start.args) {
            if (arg.key.empty()) fail(arg.source, "E_IC", "Use nodeset(node=voltage, ...)");
            int i = node({ExprKind::Name, arg.key, arg.source, {}});
            if (i < 0) fail(arg.source, "E_IC", "Cannot seed ground with nodeset()");
            if (!seen.insert(i).second)
                fail(arg.source, "E_DUPLICATE", "Repeated nodeset for " + arg.key);
            double volts = number(arg.expr, voltage_dim, "nodeset voltage");
            nodeset.push_back({i, volts, arg.source.location()});
        }
    }

    void prepare_prebias(const Expr& start) {
        // Voltage targets are physical node names, including terminal aliases.
        // Binding them as operands avoids reserving a net named current_ramp.
        std::set<int> clamped;
        for (const auto& arg : start.args) {
            const auto& e = arg.expr;
            if (arg.key == "current_ramp") {
                if (prebias.current_ramp)
                    fail(arg.source, "E_DUPLICATE", "Repeated current_ramp in prebias()");
                prebias.current_ramp = positive(e, time_dim, arg.key);
                if (prebias.current_ramp >= opt.stop)
                    fail(e.source, "E_RANGE", "current_ramp must end before the transient stop");
                continue;
            }
            if (!arg.key.empty() || e.kind != ExprKind::Call || e.text != "clamp" || prebias.current_ramp)
                fail(arg.source, "E_IC", "Use prebias(clamp(node, voltage), current_ramp=duration)");
            check(e, 2);
            const auto& target = e.args[0].expr;
            int i = node(target);
            if (i < 0) fail(target.source, "E_IC", "Cannot prebias ground");
            if (!clamped.insert(i).second)
                fail(target.source, "E_DUPLICATE", "Repeated clamp for " + target.text);
            double volts = number(e.args[1].expr, voltage_dim, "clamp voltage");
            prebias.clamps.push_back({i, volts, target.source.location()});
        }
        if (!prebias || !prebias.current_ramp)
            fail(start.source, "E_IC", "Use prebias(clamp(node, voltage), current_ramp=duration)");
    }

    // Initial constraints belong to a particular run, never to a reusable
    // cell. No silently discharged storage in a partially specified start.
    void prepare(const Expr& start) {
        if (start.kind == ExprKind::Name && start.text == "dc") return;
        if (start.kind == ExprKind::Call && start.text == "nodeset") return prepare_nodeset(start);
        if (start.kind == ExprKind::Call && start.text == "prebias") return prepare_prebias(start);
        opt.given = true;
        if (start.kind == ExprKind::Name && start.text == "discharged") return;
        if (start.kind != ExprKind::Call || start.text != "state")
            fail(start.source, "E_IC", "Choose start=dc, start=nodeset(...), start=discharged, start=state(...) or start=prebias(...)");

        bool discharged = false;
        for (const auto& arg : start.args) {
            if (arg.key == "rest") {
                if (discharged) fail(arg.source, "E_DUPLICATE", "Repeated rest= in state()");
                if (arg.expr.kind != ExprKind::Name || arg.expr.text != "discharged")
                    fail(arg.source, "E_IC", "Use rest=discharged for zero voltage and current in remaining storage");
                discharged = true;
                continue;
            }
            auto dot = arg.key.rfind('.');
            string path = arg.key.substr(0, dot);
            auto found = design.devices.find(path);
            if (dot == string::npos || found == design.devices.end())
                fail(arg.source, "E_IC", "Unknown storage path " + arg.key + ". Use capacitor.v or inductor.i");
            const int index = found->second;
            const auto kind = design.circuit.devices.at(index).kind;
            if (kind != Kind::C && kind != Kind::L)
                fail(arg.source, "E_IC", path + " is neither a capacitor nor an inductor");
            const string suffix = kind == Kind::C ? ".v" : ".i";
            if (arg.key.substr(dot) != suffix)
                fail(arg.source, "E_IC", "Use " + path + suffix + " to set this initial state");
            if (state.contains(index)) fail(arg.source, "E_DUPLICATE", "Repeated initial state for " + path);
            state[index] = number(arg.expr, kind == Kind::C ? voltage_dim : current_dim, arg.key, ExperimentUse::State, path);
            initial[path] = arg.source;
        }
        if (state.empty())
            fail(start.source, "E_IC", "Set at least one capacitor.v or inductor.i, or choose start=discharged");
        if (discharged) return;
        for (const auto& [path, i] : design.devices) {
            auto kind = design.circuit.devices.at(i).kind;
            if ((kind == Kind::C || kind == Kind::L) && !state.contains(i))
                fail(start.source, "E_IC", "Missing initial state for " + path +
                     (kind == Kind::C ? ".v" : ".i") + ". Supply a value or specify rest=discharged");
        }
    }

    int node(const Expr& e) const {
        if (e.kind == ExprKind::Literal && e.text == "0") return -1;
        if (e.kind == ExprKind::Name) {
            auto it = design.nodes.find(e.text);
            if (it != design.nodes.end()) return it->second;
            auto hint = net_hint(design.nodes, e.text);
            if (!hint.empty()) fail(e.source, "E_PROBE", "Unknown net or terminal " + e.text + hint);
        }
        fail(e.source, "E_PROBE", "Unknown net or terminal " + e.text + ". Use a declared net, pin or 0");
    }

    void probe(Query& q, const Expr& e) const {
        if (e.kind == ExprKind::Call && e.text == trajectory + ".p") {
            check(e, 1);
            const auto& target = e.args[0].expr;
            auto device = design.devices.find(target.text);
            if (target.kind != ExprKind::Name || device == design.devices.end() ||
                !bind_power(q,design.circuit,device->second,opt.analysis))
                fail(target.source, "E_PROBE", "No electrical terminal power for " + target.text);
            q.probe = "p(" + target.text + ")";
            return;
        }
        if (e.kind != ExprKind::Call || (e.text != trajectory + ".v" && e.text != trajectory + ".i"))
            fail(e.source, "E_PROBE", "Expected " + trajectory + ".v(node[, reference]) or " +
                 trajectory + ".i(branch.p)");
        q.current = e.text == trajectory + ".i";
        const bool differential = !q.current && e.args.size() == 2;
        check(e, differential ? 2 : 1);
        const auto& target = e.args[0].expr;
        if (!q.current) {
            q.index = node(target);
            q.probe = "v(" + target.text;
            if (differential) {
                q.negative = node(e.args[1].expr);
                q.probe += "," + e.args[1].expr.text;
            }
            q.probe += ")";
            return;
        }
        string path = target.text;
        if (target.kind != ExprKind::Name)
            fail(target.source, "E_PROBE", "A current probe requires a branch name");
        // The implicit first terminal is the drain on a MOS card.
        auto it = design.devices.find(path);
        if (it == design.devices.end() && (path.ends_with(".p") || path.ends_with(".d"))) {
            bool drain = path.ends_with(".d");
            path.resize(path.size() - 2);
            it = design.devices.find(path);
            if (it != design.devices.end() && mos_drain(design.circuit.devices[it->second]) != drain)
                fail(target.source, "E_PROBE", "Wrong first terminal for " + target.text);
        }
        if (it == design.devices.end() || !bind_current(q,design.circuit,it->second,opt.analysis))
            fail(target.source, "E_PROBE", "No positive terminal current for " + target.text +
                 ". Use a solved branch, R, fixed C or G in ac, op or tran, I, F or an ordinary "
                 "diode in op or tran, or a MOS drain in op, ac or tran. For example, " +
                 trajectory + ".i(drive.p)");
        q.probe = "i(" + path + ")";
    }

    void window(Query& q, const Expr& e) const {
        if (auto start = field(e, "from")) q.from = number(*start, time_dim, "from", ExperimentUse::From, q.name);
        if (auto stop = field(e, "to")) q.to = number(*stop, time_dim, "to", ExperimentUse::To, q.name);
        if (q.from < 0 || q.from > q.to || q.to > opt.stop)
            fail(e.source, "E_WINDOW", "Expected 0s <= from <= to <= " + trajectory + ".stop");
    }

    void crossings(Query& q, const Expr& e) const {
        if (e.kind != ExprKind::Call || e.text != "crossings")
            fail(e.source, "E_MEASURE", "Select an event from crossings(signal, rising=... or falling=...)");
        check(e, 1, {"rising", "falling", "either", "from", "to"});
        probe(q, e.args[0].expr);
        auto up = field(e, "rising"), down = field(e, "falling"), either = field(e, "either");
        if (bool(up) + bool(down) + bool(either) != 1)
            fail(e.source, "E_MEASURE", "Choose one rising=, falling= or either= threshold");
        q.metric = up ? Metric::Rise : down ? Metric::Fall : Metric::Cross;
        q.level = number(up ? *up : down ? *down : *either, q.power ? power_dim : q.current ? current_dim : voltage_dim,
                         "crossing threshold", ExperimentUse::Threshold, q.name);
        window(q, e);
    }

    Query observation(const Param& named) const {
        Query q;
        q.name = named.name;
        q.to = opt.stop;
        const auto& e = named.expr;
        if (opt.analysis == Analysis::Op) {
            probe(q, e);
        } else if (opt.analysis == Analysis::AC || opt.analysis == Analysis::HB) {
            bool bode = opt.analysis == Analysis::AC && (e.text == "db" || e.text == "unwrapped");
            if (e.kind != ExprKind::Call || (!bode &&
                e.text != "mag" && e.text != "real" && e.text != "imag" && e.text != "phase"))
                fail(e.source, "E_MEASURE", opt.analysis == Analysis::AC ?
                     "Select mag, real, imag, phase, db or unwrapped of an AC phasor" :
                     "Select mag, real, imag or phase of a phasor");
            if (opt.analysis == Analysis::HB) {
                check(e, 1, {"k", "l"});
                auto index = [&](const string& key, int limit) {
                    auto arg = field(e, key);
                    if (!arg) return 0;
                    double x = number(*arg, scalar_dim, key);
                    if (std::abs(x) > limit || x != std::trunc(x))
                        fail(arg->source, "E_RANGE", key + " must be an integer within the requested harmonics");
                    return static_cast<int>(x);
                };
                q.k = index("k", opt.harmonics);
                q.l = index("l", opt.harmonics2);
            } else check(e, 1);
            probe(q, e.args[0].expr);
            q.metric = e.text == "mag" ? Metric::Mag : e.text == "real" ? Metric::Real :
                       e.text == "imag" ? Metric::Imag : e.text == "db" ? Metric::Decibels :
                       e.text == "unwrapped" ? Metric::UnwrappedPhase : Metric::Phase;
        } else if (e.kind == ExprKind::Member && e.text == "first" && e.args.size() == 1) {
            crossings(q, e.args[0].expr);
        } else if (e.kind == ExprKind::Call && e.text == "nth") {
            check(e, 2);
            crossings(q, e.args[0].expr);
            q.count = count(e.args[1].expr, "crossing ordinal");
        } else if (e.kind == ExprKind::Call && e.text == "settled") {
            check(e, 1, {"lower", "upper", "from", "to"});
            probe(q, e.args[0].expr);
            q.metric = Metric::Settled;
            auto dim = q.power ? power_dim : q.current ? current_dim : voltage_dim;
            if (auto lo = field(e, "lower"))
                q.lower = number(*lo, dim, "lower", ExperimentUse::Threshold, q.name);
            if (auto hi = field(e, "upper"))
                q.upper = number(*hi, dim, "upper", ExperimentUse::Threshold, q.name);
            if (q.lower == -infinity && q.upper == infinity)
                fail(e.source, "E_MEASURE", "settled needs lower=, upper= or both");
            if (q.lower >= q.upper)
                fail(e.source, "E_MEASURE", "settled requires lower < upper");
            window(q,e);
            if (q.from == q.to)
                fail(e.source, "E_WINDOW", "settled requires a window of positive duration");
        } else if (e.kind == ExprKind::Call && (e.text == "at" || e.text == "deriv")) {
            if (auto when = field(e, "when")) {
                check(e, 1, {"when"});
                probe(q, e.args[0].expr);
                auto event = events.find(when->text);
                if (when->kind != ExprKind::Name || event == events.end())
                    fail(when->source, "E_MEASURE", "when= needs a previously named crossing");
                q.when = event->second;
                q.metric = e.text == "at" ? Metric::Find : Metric::Deriv;
                return q;
            }
            check(e, 2);
            probe(q, e.args[0].expr);
            if (e.text == "deriv") q.metric = Metric::Deriv;
            q.at = number(e.args[1].expr, time_dim, "sample time", ExperimentUse::Sample, q.name);
            if (q.at < 0 || q.at > opt.stop)
                fail(e.args[1].source, "E_WINDOW", "Sample outside [0s, " + trajectory + ".stop]");
        } else if (e.kind == ExprKind::Call &&
                   (e.text == "min" || e.text == "max" || e.text == "integral" ||
                    e.text == "avg" || e.text == "rms" || e.text == "pp")) {
            check(e, 1, {"from", "to"});
            probe(q, e.args[0].expr);
            q.metric = e.text == "min" ? Metric::Min : e.text == "max" ? Metric::Max :
                       e.text == "avg" ? Metric::Avg : e.text == "rms" ? Metric::Rms :
                       e.text == "pp" ? Metric::PeakToPeak : Metric::Integral;
            window(q, e);
            if ((q.metric == Metric::Avg || q.metric == Metric::Rms) && q.from == q.to)
                fail(e.source, "E_WINDOW", "avg and rms need a positive duration");
        } else {
            fail(e.source, "E_MEASURE", "Select at, deriv, min, max, avg, rms, pp, integral, settled, crossings(...).first or nth(crossings(...), n)");
        }
        return q;
    }
};

} // namespace

// Collapse the checked direction to the ordinary R or C stamp. Direction
// retains the original geometry derivatives, even on a second binding.
static void passive_direction(Design& design, const Device& d, double ambient) {
    if (design.edit.name.empty()) return;
    const auto& p = d.model.basic().passive;
    bool active = false;
    long double slope = 0;
    auto add = [&](const char* key, long double k) {
        auto name = d.name+"."+key;
        if (auto it = design.direction.find(name); it!=design.direction.end()) {
            active = true;
            slope += it->second*k;
            design.edit.fields.erase(name);
        }
    };
    long double factor = (long double)d.value/p.nominal;
    add("value",factor);
    if (d.l && d.w && d.model.basic().geometry.active()) {
        add("l",factor*input::passive_slope(d,true));
        add("w",factor*input::passive_slope(d,false));
    }
    add("m",(d.kind==Kind::R ? -d.value : d.value)/p.mult);
    add("scale",d.value/p.scale);
    double dt = p.celsius(ambient)-p.tnom;
    long double scale = p.nominal*p.multiplier(d.kind);
    long double temperature = p.exponential ? d.value*std::log1p(.01L)*p.tce :
                                              scale*(p.tc1+2*p.tc2*dt);
    add(p.fixed_temp ? "temp" : "dtemp",temperature);
    add("tnom",-temperature);
    add("tc",scale*dt);
    add("tc1",scale*dt);
    add("tc2",scale*dt*dt);
    add("tce",d.value*std::log1p(.01L)*dt);
    if (active) design.edit.fields[d.name+".value"] = slope;
}

void bind_experiment(const Program& program, Design& design) {
    Binder b(design);
    if (program.top.analyses.empty())
        throw Error("E_ANALYSIS", "Bind a trajectory, e.g. step = tran(stop=5us, start=dc)");
    for (const auto& entry : program.top.analyses) b.analysis(entry);
    std::set<string> names{b.trajectory};
    vector<Query> queries;
    for (const auto& named : program.top.queries) {
        if (!names.insert(named.name).second)
            fail(named.source, "E_DUPLICATE", "Repeated result or trajectory name " + named.name);
        if (derived_observation(named.expr)) continue;
        queries.push_back(b.observation(named));
        auto& q = queries.back();
        if (q.crossing()) b.events.emplace(q.name,queries.size()-1);
        if (q.when >= 0) {
            q.from = queries.at(q.when).from;
            q.to = queries.at(q.when).to;
        }
    }
    auto derived = bind_derived(program, design, queries, b.opt.analysis);
    // Commit only once every binding has passed. Rebinding never inherits
    // the last trajectory's stored charge.
    Vec stamps;
    stamps.reserve(design.passives.size());
    for (auto i : design.passives)
        stamps.push_back(input::passive_at(design.circuit.devices[i],b.opt.temp_c));
    if (!design.bipolar.empty())
        input::bipolar_temperature(design.circuit, design.bipolar, b.opt.temp_c);
    for (size_t j=0; j<stamps.size(); ++j) {
        auto& d = design.circuit.devices[design.passives[j]];
        d.value = stamps[j];
        passive_direction(design,d,b.opt.temp_c);
    }
    for (auto& d : design.circuit.devices)
        if (d.kind == Kind::C || d.kind == Kind::L) d.ic = 0;
    for (const auto& [index, value] : b.state) design.circuit.devices[index].ic = value;
    design.initial = std::move(b.initial);
    design.links = std::move(b.links);
    design.circuit.derived = std::move(derived);
    design.circuit.opt = b.opt;
    design.circuit.prebias = std::move(b.prebias);
    design.circuit.nodeset = std::move(b.nodeset);
    design.circuit.queries = std::move(queries);
}

} // namespace mirch::mi
