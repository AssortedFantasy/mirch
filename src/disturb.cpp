#include "error.hpp"
#include "cli_help.hpp"
#include "disturb.hpp"
#include "analysis.hpp"
#include "meter.hpp"
#include "disturb_domain.hpp"
#include "disturb_flow.hpp"
#include "disturb_tail.hpp"
#include "cli_input.hpp"
#include "cli.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>

namespace mirch {
namespace {
using Clock = std::chrono::steady_clock;
struct Probe {
    string name;
    int index;
    double initial = 0, previous = 0, direction = 0, threshold = 0, extremum = 0;
    double time = infinity, back = infinity, peak = 0, peak_time = 0;
    double possible = infinity, certain = infinity, earliest = 0, latest = 0;
    double possible_back = infinity, certain_back = infinity;
    void update(double v, double level, double t0, double t, double bound) {
        if (!std::isfinite(v)) throw Error("E_SAMPLE", "Nonfinite voltage at " + name);
        if (direction == 0) { // Only the first sample sets the reference, even on a jump at zero.
            if (v == level) throw Error("E_THRESHOLD", name + " starts exactly on threshold.");
            threshold = level;
            initial = previous = extremum = v;
            direction = v < level ? 1 : -1;
            return;
        }
        double excursion = direction * (v - initial);
        if (!std::isfinite(excursion)) throw Error("E_SAMPLE", "Nonfinite excursion at " + name);
        if (bound > 0) {
            // A bounded displacement must not change the ordering of two
            // events or select a remote, almost identical peak.
            if (excursion > peak + 2*bound) earliest = t;
            if (excursion >= peak - 2*bound) latest = t;
            double y = direction*(v-level), prev = direction*(previous-level);
            auto first = [&](double& event, double target) {
                if (event == infinity && y >= target)
                    event = prev < target ? std::lerp(t0,t,(target-prev)/(y-prev)) : t0;
            };
            first(possible, -bound);
            first(certain, bound);
            if (certain < infinity && y < bound) {
                if (possible_back == infinity)
                    possible_back = std::lerp(t0,t,(bound-prev)/(y-prev));
                if (certain_back == infinity && y < -bound)
                    certain_back = std::lerp(t0,t,(-bound-prev)/(y-prev));
            }
        }
        if (excursion > peak) {
            extremum = v;
            peak_time = t;
            peak = excursion;
        }
        const double y = direction * (v - level);
        if ((time == infinity && y >= 0) || (time != infinity && back == infinity && y < 0)) {
            long double fraction = (static_cast<long double>(level) - previous) /
                                   (static_cast<long double>(v) - previous);
            double hit = std::lerp(t0,t,double(fraction));
            if (time == infinity) time = hit;
            else back = hit;
        }
        previous = v;
    }
};

vector<Probe> watches(const BoundCase& data, const string& file) {
    std::ifstream in(std::filesystem::path(file), std::ios::binary);
    if (!in) throw Error("E_WATCH", "Cannot open watch list " + file);
    const auto& c = data.circuit();
    vector<bool> seen(c.nodes);
    vector<Probe> list;
    string name;
    while (in >> name) {
        int node;
        try { node = data.node(name); }
        catch (const Error& e) { throw Error("E_WATCH",e.what()); }
        if (node < 0 || seen[node])
            throw Error("E_WATCH", "Ground or duplicate physical watch node " + name);
        if (c.names[node].starts_with("@")) {
            for (const auto& d : c.devices)
                if (d.physics_start == node)
                    throw Error("E_WATCH", name + " is a private device state. Watch a voltage instead.");
        }
        seen[node] = true;
        list.push_back({c.names[node],node});
    }
    if (in.bad() || list.empty()) throw Error("E_WATCH", "Invalid or empty watch list " + file);
    return list;
}

struct Observation {
    Probe winner;
    Results results;
    double margin = infinity;
    int passes = 0, bounded = 0, radius = 0, discount = 0;
    double bound = 0;
    bool separated = true, paths = false;
};

Observation scan(const Circuit& c, vector<Probe> group, double threshold, Stats& stats,
                 bool fast, double bound, double dt) {
    Meter meter(c,&stats);
    double previous = 0;
    auto watch = [&](double t, const Vec& x) {
        for (auto& probe : group) probe.update(x[probe.index],threshold,previous,t,bound);
        previous = t;
    };
    auto sample = [&](double t, const Vec& x) {
        meter.sample(t,x);
        watch(t,x);
    };
    if (!c.size()) {
        sample(0,{});
        sample(c.opt.stop,{});
    } else if (!fast || !disturb_flow(c,sample,threshold,stats)) {
        transient(c,sample,stats,[&](double t, const Vec& x) {
            meter.jump(t,x);
            watch(t,x);
        },[&](double t, const Vec& changes, const Vec& mean) {
            meter.unresolved(t,changes,mean);
            // A finite chord across an unresolved jump can change the
            // first crossing, return time or winning peak on every grid.
            for (const auto& p : group)
                if (changes[p.index] != 0)
                    throw Error("E_UNRESOLVED","Cannot resolve a voltage jump at watch " + p.name);
        });
    }
    Observation obs;
    obs.results = meter.finish();
    for (const auto& p : group) {
        if (obs.winner.name.empty() || p.time < obs.winner.time ||
            (p.time == infinity && obs.winner.time == infinity && p.peak > obs.winner.peak))
            obs.winner = p;
        double distance = std::abs(threshold - p.initial);
        obs.margin = std::min(obs.margin, std::abs(distance - p.peak));
    }
    if (bound > 0) {
        auto& w = obs.winner;
        obs.separated = w.peak > 2*bound && w.latest-w.earliest <= dt;
        if (w.time != infinity)
            obs.separated &= std::isfinite(w.certain) && w.certain - w.possible <= dt;
        if (w.possible_back != infinity)
            obs.separated &= w.certain_back - w.possible_back <= dt;
        for (const auto& p : group) {
            if (p.index == w.index) continue;
            if (w.time == infinity) obs.separated &= w.peak - p.peak > 2*bound;
            else obs.separated &= p.possible > w.certain;
        }
    }
    return obs;
}

bool agrees(const Probe& a, const Probe& b, double dt, double dv) {
    auto nearby = [&](double x, double y) { return x == y || std::abs(x-y) <= dt; };
    return a.name == b.name && nearby(a.time,b.time) && nearby(a.back,b.back) &&
           nearby(a.peak_time,b.peak_time) && std::abs(a.peak - b.peak) <= dv;
}

Observation detect(Circuit& c, vector<Probe>& probes, double threshold, Stats& stats,
                   const Projection& projection, bool fast, double bound = 0) {
    Probe first = probes.front();
    // A removed constant can still win a zero-excursion tie. Keep
    // its actual level even on the path with no retained solves.
    if (std::isfinite(projection.fixed[first.index]))
        first.update(projection.fixed[first.index],threshold,0,0,0);
    std::erase_if(probes,[&](const Probe& p) {
        if (projection.fixed[p.index] == threshold)
            throw Error("E_THRESHOLD", p.name + " starts exactly on threshold.");
        return std::isfinite(projection.fixed[p.index]);
    });
    for (auto& p : probes) p.index = projection.index[p.index];
    const bool all_fixed = probes.empty();
    if (all_fixed && bound > 0)
        throw Error("E_TAIL","No retained watch can resolve the worst peak.");
    if (all_fixed && c.queries.empty() &&
        std::all_of(c.devices.begin(),c.devices.end(),[](const Device& d) {
            return d.kind == Kind::V && (d.pin[0] < 0) != (d.pin[1] < 0);
        })) {
        Observation answer;
        answer.winner = first;
        return answer;
    }
    if (fast) c.opt.rtol = std::min(c.opt.rtol, 1e-4);
    // Compare two accepted-point grids. A near-tangent event, a different
    // winner, or a peak moving with the grid warrants more work. Agreement
    // is a numerical check. Only removed nodes carry a structural guarantee.
    const double span = std::min(c.opt.maxstep, c.opt.stop / 128);
    const double dt = 0.2 * span;
    const double dv = std::max(8 * c.opt.atol, std::min(c.opt.rtol, 1e-4) *
                               std::max(1., std::abs(threshold)));
    Observation previous;
    for (int pass = 1; pass <= 5; ++pass) {
        auto now = scan(c,probes,threshold,stats,fast,bound,dt);
        now.passes = pass;
        if (all_fixed) {
            now.winner = first;
            return now;
        }
        double guard = 4 * (c.opt.atol + c.opt.rtol * std::abs(threshold));
        if (now.margin > guard + bound && pass > 1 && agrees(now.winner, previous.winner, dt, dv)) {
            if (!now.separated) throw Error("E_TAIL","Overlapping event or peak bounds.");
            // A tie at zero includes fixed watches, in the user's order.
            if (now.winner.peak == 0 && first.direction) now.winner = first;
            return now;
        }
        previous = std::move(now);
        c.opt.rtol *= .25;
        c.opt.atol *= .25;
        c.opt.maxstep = std::min(span, c.opt.maxstep) * .5;
    }
    throw Error("E_UNRESOLVED", "Excursion or first crossing at " + previous.winner.name +
                " unresolved after five grids. Tighten tolerances and inspect near ties.");
}


// Report every attempt, but never feed a previous attempt's step count
// or local node indices to the next solver.
void add_work(Stats& total, const Stats& attempt) {
    total.steps += attempt.steps;
    total.rejected += attempt.rejected;
    total.newton += attempt.newton;
    total.solves += attempt.solves;
    total.factors += attempt.factors;
    total.underflow_rows += attempt.underflow_rows;
    total.worst_backward_error = std::max(total.worst_backward_error,attempt.worst_backward_error);
}

bool write(const Observation& obs, const Circuit& c, int full_size, int count, int active,
           const Stats& s, double elapsed) {
    auto& p = obs.winner;
    bool complete = true;
    std::ostringstream out;
    out << std::setprecision(17)
        << R"({"case":"default","solve":"ok","disturb":{"status":)"
        << (p.time == infinity ? "\"clear\"" : "\"crossing\"")
        << ",\"node\":" << json(p.name) << ",\"peak\":" << p.peak
        << ",\"peak_time\":" << p.peak_time
        << ",\"threshold_v\":" << p.threshold << ",\"initial_v\":" << p.initial
        << ",\"extremum_v\":" << p.extremum;
    if (p.time != infinity) out << ",\"time\":" << p.time;
    if (p.back != infinity) out << ",\"return_time\":" << p.back;
    out << ",\"checked_nodes\":" << count << ",\"solved_nodes\":" << c.nodes
        << ",\"fixed_watches\":" << count-active-obs.bounded << ",\"passes\":" << obs.passes;
    if (obs.bound > 0) {
        out << ",\"bounded_watches\":" << obs.bounded
            << ",\"spatial_bound_volts\":" << obs.bound
            << ",\"coupling_hops\":" << obs.radius
            << ",\"time_weight_exponent\":" << obs.discount
            << ",\"spatial_method\":" << json(obs.paths ? "paths" : "radius");
    }
    out
        << "},\"stats\":{\"method\":" << json(s.method.empty() ? "constant" : s.method)
        << ",\"original_unknowns\":" << full_size
        << ",\"unknowns\":" << c.size() << ",\"steps\":" << s.steps
        << ",\"rejected\":" << s.rejected << ",\"newton\":" << s.newton
        << ",\"solves\":" << s.solves << ",\"factors\":" << s.factors
        << ",\"underflow_rows\":" << s.underflow_rows
        << ",\"worst_backward_error\":" << s.worst_backward_error
        << ",\"seconds\":" << elapsed;
    inspect_prebias(c,out,&s);
    out << "},\"results\":{";
    for (size_t i = 0; i < obs.results.size(); ++i) {
        auto& r = obs.results[i];
        if (i) out << ',';
        out << json(c.queries[i].name) << ":{\"unit\":" << json(r.unit)
            << ",\"status\":" << json(r.status);
        if (r.status != "ok") complete = false;
        else if (std::isfinite(r.value)) out << ",\"value\":" << r.value;
        else throw Error("E_RESULTS", "Nonfinite measurement.");
        out << '}';
    }
    out << "},\"status\":\"" << (complete ? "ok" : "incomplete") << "\"}\n";
    std::cout << out.str();
    return complete;
}
} // namespace

int disturb_cli(int argc, char** argv) {
    constexpr auto usage = "Usage: mirch disturb LEVEL --watch FILE [--generic|--no-cut] DECK [NAME=VALUE ...]";
    if (argc == 2 && help::option(argv[1])) {
        std::cout << usage << R"(

Watch transient voltages against one absolute threshold LEVEL in volts.
FILE contains unique non-ground node names separated by whitespace.
For a 1 V node with 110 mV of allowed droop, use LEVEL 0.89. The reported
peak is the largest excursion toward LEVEL from initial_v. extremum_v is
the voltage at that peak.

  mirch disturb .9 --watch examples/disturb/sharing.watch examples/disturb/sharing.cir
)";
        return 0;
    }
    const auto start = Clock::now();
    bool solving = false;
    try {
        if (argc < 5)
            throw Error("E_OPTION", usage);
        CliInput input;
        int first = input.first_operand(argc,argv);
        string file;
        bool generic = false, uncut = false;
        for (int i = first+1; i < argc; ++i) {
            if (std::string_view(argv[i]) == "--json" || input.option(argc,argv,i)) continue;
            string arg = argv[i];
            if (arg == "--watch" && file.empty() && i+1 < argc) file = argv[++i];
            else if (arg == "--generic") generic = true;
            else if (arg == "--no-cut") uncut = true;
            else if (arg.starts_with("--")) throw Error("E_OPTION","Unexpected option " + arg);
            else input.argument(arg);
        }
        if (file.empty() || input.path.empty()) throw Error("E_OPTION","Supply both a watch list and a deck.");
        input.load_modules();
        BoundCase data(input);
        data.require_primitive("disturb");
        double threshold = data.quantity(argv[first],mi::voltage_dim,"disturb level");
        auto& c = data.circuit();
        // Localization renumbers the unknowns and can remove a hinted node.
        // Preserve the original DC branch and any physical release currents.
        if (c.prebias || !c.nodeset.empty()) generic = true;
        if (c.opt.analysis != Analysis::Tran || !c.cascades.empty())
            throw Error("E_OPTION","Use --disturb with a transient device deck.");
        auto probes = watches(data,file);
        int full_size = c.size(), count = static_cast<int>(probes.size());
        data.prepare_models();
        solving = true;
        auto projection = localize(c,generic);
        Stats stats, discarded;
        auto retry = [&] {
            add_work(discarded,stats);
            stats = {};
        };
        Tail tail;
        if (!generic && !uncut && cut_tail(c,projection,threshold,tail)) {
            try {
                int bounded = 0;
                for (const auto& p : probes) bounded += tail.approximate[p.index];
                auto retained = probes;
                auto answer = detect(tail.core,retained,threshold,stats,tail.map,true,tail.bound);
                answer.bounded = bounded;
                answer.bound = tail.bound;
                answer.radius = tail.radius;
                answer.discount = tail.discount;
                answer.paths = tail.paths;
                return write(answer,tail.core,full_size,count,static_cast<int>(retained.size()),stats,
                    std::chrono::duration<double>(Clock::now()-start).count()) ? 0 : 1;
            } catch (const Error&) {
                // A failed cut is only a failed optimization. Solve the
                // uncut network and charge all discarded work to this run.
                retry();
            }
        }
        Observation observation;
        auto original = probes;
        auto opt = c.opt;
        try {
            observation = detect(c,probes,threshold,stats,projection,!generic);
        } catch (const Error& e) {
            if (e.code != "E_FLOW" && (e.code != "E_UNRESOLVED" || stats.method != "disturb-bs32"))
                throw;
            retry();
            c.opt = opt;
            probes = std::move(original);
            observation = detect(c,probes,threshold,stats,projection,false);
        }
        add_work(stats,discarded);
        return write(observation,c,full_size,count,static_cast<int>(probes.size()),stats,
                     std::chrono::duration<double>(Clock::now()-start).count()) ? 0 : 1;
    } catch (const Error& e) {
        cli_error(e,true,solving);
        return 1;
    } catch (const std::exception& e) {
        cli_error(Error("E_INTERNAL",e.what()),true,solving);
        return 1;
    }
}
} // namespace mirch
