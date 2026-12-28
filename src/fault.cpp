#include "cli_help.hpp"
#include "fault.hpp"
#include "fault_net.hpp"
#include "cli_input.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>

namespace mirch {
namespace {
using namespace faults;
struct Edit {
    bool factor = false;
    double value = 0;  // zero marks open
    Edit(const string& arg, const BoundCase& data) {
        if (arg == "open") return;
        if (arg.starts_with("factor=")) {
            factor = true;
            value = data.quantity(arg.substr(7),mi::scalar_dim,"factor");
        } else if (arg.starts_with("ohms=")) {
            value = data.quantity(arg.substr(5),mi::resistance_dim,"ohms");
        } else throw Error("E_FAULT_EDIT", "use open, factor=K or ohms=R");
        if (value <= 0) throw Error("E_FAULT_EDIT", "expected a positive factor or resistance in ohms");
    }
    double apply(double r) const {
        double result = factor ? r*value : value;
        if (value != 0 && (!(result > 0) || !std::isfinite(result) || !std::isfinite(1/result)))
            throw Error("E_FAULT_RANGE", "edited resistance or conductance outside binary64 range");
        return result;
    }
};

enum class Method { Bound, Scan, Exhaustive };

struct Candidate {
    int id;
    double replacement;
    Band product, extra; // positive additive resistance in the denominator
    Real upper;
    Band delta, voltage;
    bool direct = false;
};

struct Search {
    Graph g;
    Stats stats;
    vector<Candidate> candidates;
    vector<string> floating, possible;
    Real lower = 0, upper = 0, skipped = 0;
    int leverage = 0, direct = 0, checked = 0, winner = -1;
    Band nominal;
    explicit Search(const Circuit& c) : g(c) {}

    void refactor(Candidate& item) {
        ++direct;
        Solver edited(g,stats,item.id,item.replacement);
        auto x = edited.solve();
        auto z = edited.solve(&g.probe);
        item.voltage = edited.voltage(x,z);
        item.delta = item.voltage - nominal;
        item.direct = true;
        finite(item.delta.mag());
    }

    // With D = R' - R, the exact signed change is
    //     dx * dz / (R - r + R^2/D).
    // For an open the last term vanishes. Rearrange D < 0 so all
    // denominator terms are nonnegative and cancellation is avoided.
    Candidate prepare(int id, double replacement, const Solution& x, const Solution& z) const {
        const Edge& e = g.edges[id];
        Real r = e.r;
        Candidate v{id, replacement, {}, {}, 0, {}, {}};
        if (e.p == e.n || replacement == r || g.probe.p == g.probe.n) return v;
        bool increase = !replacement || replacement > r;
        if (replacement) {
            Band diff = increase ? Band(replacement)-r : Band(r)-replacement;
            Band num = Band(r)*(increase ? r : Real(replacement));
            v.extra = {down(num.lo/diff.hi), up(num.hi/diff.lo)};
        }
        Band dx = (e.drop(x.x)+e.offset).widen(up(r*x.error));
        Band dz = e.drop(z.x).widen(up(r*z.error));
        v.product = dx*dz;
        Real denominator = v.extra.lo;
        if (increase) {
            // A bypass of resistance P implies R-r >= R^2/(R+P).
            Real gap = down(down(r*r)/up(r+e.alternate));
            denominator = down(denominator+std::max(Real(0),gap));
        } else {
            // For a unit port voltage, every branch current leaving a
            // terminal is bounded by its conductance (maximum principle).
            Real gmax = std::min(g.conductance[e.p],g.conductance[e.n]);
            denominator = down(denominator + down(1/gmax));
        }
        v.upper = denominator > 0 ? up(v.product.mag()/denominator) : infinity;
        return v;
    }

    void evaluate(Solver& base, Candidate& item) {
        const auto& e = g.edges[item.id];
        if (item.upper == 0) {
            item.voltage = nominal;
            return;
        }
        Band effective(e.r);
        if (std::isfinite(e.alternate)) {
            ++leverage;
            effective = base.resistance_range(e);
            if (!std::isfinite(effective.hi)) return refactor(item);
            effective.hi = std::min(Real(e.r), effective.hi);
            if (effective.lo > effective.hi) return refactor(item);
        }
        bool increase = !item.replacement || item.replacement > e.r;
        Band gap = increase ? Band(e.r)-effective : effective;
        gap.lo = std::max(gap.lo,Real(0));
        Band denom = gap + item.extra;
        if (denom.lo <= 0 || denom.hi-denom.lo > 1e-6L*denom.lo)
            return refactor(item);
        Band inv{down(1/denom.hi), up(1/denom.lo)};
        item.delta = (increase ? item.product : Band(0)-item.product) * inv;
        item.voltage = nominal + item.delta;
        finite(item.delta.mag());
    }

    void run(const BoundCase& data, const Edit& edit, const string& prefix, Method method) {
        g.bypasses();
        Solver base(g, stats);
        auto x = base.solve();
        auto z = base.solve(&g.probe);
        nominal = base.voltage(x,z);
        finite(nominal.mag());
        vector<int> used(g.edges.size(),-1);
        for (int j = 0; j < int(g.edges.size()); ++j) {
            const auto& e = g.edges[j];
            if (!prefix.empty() && !data.key(e.d.name).starts_with(prefix)) continue;
            double replacement = edit.apply(e.r);
            if (!replacement && !std::isfinite(e.alternate)) {
                floating.push_back(e.d.name);
                continue;
            }
            if (method == Method::Bound && (!replacement || replacement > e.r))
                g.tighten(j,used);
            candidates.push_back(prepare(j,replacement,x,z));
        }
        if (candidates.empty() && floating.empty())
            throw Error("E_FAULT_SELECTION", "no resistor matches the selected name prefix");
        if (method == Method::Bound)
            std::stable_sort(candidates.begin(), candidates.end(), [](const auto& a,const auto& b) {
                return a.upper > b.upper;
            });
        for (auto& item : candidates) {
            if (method == Method::Bound && item.upper < lower) {
                skipped = item.upper;
                break;
            }
            if (method == Method::Exhaustive) refactor(item);
            else evaluate(base,item);
            if (item.delta.floor() > item.upper)
                throw Error("E_FAULT_BOUND", g.edges[item.id].d.name+" violates its screening bound");
            if (winner < 0 || item.delta.floor() > lower) {
                winner = checked;
                lower = item.delta.floor();
            }
            ++checked;
        }
        if (winner < 0) return;
        // No winning nomination depends only on a rank-one formula.
        auto& best = candidates[winner];
        if (!best.direct) {
            Band predicted = best.delta;
            refactor(best);
            best.delta = {std::max(predicted.lo,best.delta.lo), std::min(predicted.hi,best.delta.hi)};
            if (best.delta.lo > best.delta.hi)
                throw Error("E_FAULT_VERIFY", g.edges[best.id].d.name+" disagrees with a full edited solve");
            lower = best.delta.floor();
            Band shifted = nominal + best.delta;
            best.voltage = {std::max(shifted.lo,best.voltage.lo), std::min(shifted.hi,best.voltage.hi)};
            if (best.voltage.lo > best.voltage.hi)
                throw Error("E_FAULT_VERIFY", "winner voltage disagrees with the rank-one prediction");
        }
        for (int i = 0; i < checked; ++i) {
            const auto& item = candidates[i];
            upper = std::max(upper,item.delta.mag());
            if (item.delta.mag() >= lower) possible.push_back(g.edges[item.id].d.name);
        }
    }
};

string list(const vector<string>& names) {
    string out = "[";
    for (const auto& s : names) {
        if (out.size() > 1) out += ',';
        out += quote(s);
    }
    return out+"]";
}

bool report(const Circuit& c, const Search& s, const string& edit, Method method, double elapsed) {
    const Candidate* w = s.winner < 0 ? nullptr : &s.candidates[s.winner];
    string decision = !w ? "no_connected_edit" :
                      s.possible.size() > 1 ? "ambiguous_winner" : "ok";
    auto uncertain = [](Band value) {
        return value.hi-value.lo > 2e-8L*std::max(Real(1),value.mag());
    };
    if (decision == "ok" && (uncertain(w->voltage) || uncertain(w->delta) || uncertain(s.nominal)))
        decision = "uncertain_voltage";
    bool ok = decision == "ok" && s.floating.empty();
    std::ostringstream out;
    out << std::setprecision(std::numeric_limits<Real>::max_digits10)
        << R"({"case":"default","solve":"ok","status":)" << quote(ok ? "ok":"incomplete")
        << R"(,"results":{)" << quote(c.queries[0].name)
        << R"(:{"unit":"V","status":)" << quote(decision);
    if (decision == "ok") out << R"(,"value":)" << w->voltage.mid();
    out << R"(}},"fault":{"edit":)" << quote(edit) << R"(,"nominal_V":)" << s.nominal.mid()
        << (c.has_parallel ? R"(,"scope":"synchronized_aggregates")" : "")
        << R"(,"nominal_range_V":)" << interval(s.nominal)
        << R"(,"candidates":)" << s.candidates.size()+s.floating.size()
        << R"(,"disconnected":)" << list(s.floating) << R"(,"contenders":)" << list(s.possible);
    if (w) {
        out << R"(,"witness":)" << quote(s.g.edges[w->id].d.name)
            << R"(,"edited_V":)" << w->voltage.mid() << R"(,"delta_V":)" << w->delta.mid()
            << R"(,"edited_range_V":)" << interval(w->voltage)
            << R"(,"delta_range_V":)" << interval(w->delta)
            << R"(,"worst_abs_V":)" << interval({s.lower,s.upper});
    }
    const char* name = method == Method::Bound ? "fault_bound" :
                       method == Method::Scan ? "fault_scan" : "fault_exhaustive";
    out << R"(},"stats":{"method":)" << quote(name)
        << R"(,"unknowns":)" << s.g.adj.size()-1 << R"(,"checked":)" << s.checked
        << R"(,"pruned":)" << s.candidates.size()-s.checked << R"(,"max_pruned_V":)" << outward(s.skipped,infinity)
        << R"(,"leverage_solves":)" << s.leverage << R"(,"direct_edits":)" << s.direct
        << R"(,"factors":)" << s.stats.factors << R"(,"solves":)" << s.stats.solves
        << R"(,"worst_backward_error":)" << s.stats.worst_backward_error
        << R"(,"seconds":)" << elapsed << "}}\n";
    std::cout << out.str();
    return ok;
}
} // namespace

int fault_cli(int argc, char** argv) {
    bool solving = false;
    auto failure = [&](const string& code, const string& message) {
        std::cerr << code << ' ' << message << '\n';
        std::cout << R"({"case":"default","solve":)" << quote(solving?"failed":"not_run")
                  << R"(,"status":)" << quote(solving?"failed":"invalid")
                  << R"(,"error":{"code":)" << quote(code) << R"(,"message":)" << quote(message) << "}}\n";
        return 1;
    };
    constexpr auto usage = "mirch --fault open|factor=K|ohms=R|bridge=VMIN "
        "[--fault-prefix PREFIX|--to-ground|--wire R[,R...] (--to-ground|--to-node NODE|--wire R[,R...])] "
        "[--scan|--exhaustive|--fresh] [--mi|--legacy] [--experiment NAME] "
        "[--ask MEASUREMENT] [--observe NAME] DECK [NAME=VALUE ...]";
    if (argc == 2 && help::option(argv[1])) { std::cout << usage << '\n'; return 0; }
    try {
        faults::check_arithmetic();
        auto start = Clock::now();
        if (argc < 3) throw Error("E_FAULT_OPTION", usage);
        CliInput input;
        int first = input.first_operand(argc,argv);
        string command = argv[first];
        bool inverse = command.starts_with("bridge="), ground = false, fresh = false;
        std::optional<string> observation;
        Method method = Method::Bound;
        string prefix, to;
        vector<string> wires;
        for (int k = first+1; k < argc; ++k) {
            if (std::string_view(argv[k]) == "--json" || input.option(argc,argv,k)) continue;
            string arg = argv[k];
            if (arg == "--observe" && !observation && k+1 < argc) observation = argv[++k];
            else if (arg == "--fault-prefix" && !inverse && prefix.empty() && k+1 < argc) {
                prefix = argv[++k];
                if (prefix.empty()) throw Error("E_FAULT_OPTION", usage);
            }
            else if (arg == "--to-ground" && inverse && to.empty()) {
                ground = true;
                to = "0";
            }
            else if (arg == "--to-node" && inverse && to.empty() && k+1 < argc) {
                to = argv[++k];
                if (to.empty()) throw Error("E_FAULT_OPTION", usage);
            }
            else if (arg == "--wire" && inverse && wires.size()<2 && k+1 < argc) wires.emplace_back(argv[++k]);
            else if (arg == "--fresh" && inverse && !fresh) fresh = true;
            else if (arg == "--exhaustive" && !inverse && method == Method::Bound) method = Method::Exhaustive;
            else if (arg == "--scan" && method == Method::Bound) method = Method::Scan;
            else if (arg.starts_with("--")) throw Error("E_FAULT_OPTION", usage);
            else input.argument(arg);
        }
        if (input.path.empty() || (wires.empty() ? !ground && !to.empty() : wires.size()+!to.empty() != 2)) throw Error("E_FAULT_OPTION", usage);
        input.load_modules();
        BoundCase data(input);
        data.select_one("fault",observation);
        data.prepare_models();
        const Circuit& c = data.circuit();
        if (inverse) {
            double limit = data.quantity(command.substr(7),mi::voltage_dim,"bridge");
            solving = true;
            if (!wires.empty())
                return faults::wire(data,limit,wires,to,method == Method::Scan,start) && std::cout.flush() ? 0 : 1;
            return faults::bridge(c,limit,ground,method == Method::Scan,fresh,start) && std::cout.flush() ? 0 : 1;
        }
        Edit edit(command,data);
        Search search(c);
        solving = true;
        search.run(data,edit,data.key(prefix),method);
        double elapsed = std::chrono::duration<double>(Clock::now()-start).count();
        return report(c, search, argv[first], method, elapsed) && std::cout.flush() ? 0 : 1;
    } catch (const Error& e) {
        return failure(e.code,e.what());
    } catch (const std::exception& e) {
        return failure("E_INTERNAL",e.what());
    }
}
} // namespace mirch
