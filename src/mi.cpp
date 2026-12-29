#include "mi.hpp"
#include "error.hpp"
#include "mi_experiment.hpp"

#include <algorithm>
#include <map>

namespace mirch::mi {

Design load(const string& path, const Overrides& set, const string& experiment,
            const vector<string>& asks, const string& wrt) {
    auto program = read_program(path, experiment, {}, {}, set);
    return bind_program(program, set, asks, wrt);
}

Design bind_program(Program& program, const Overrides& set, const vector<string>& asks, const string& wrt) {
    // A session can reuse the parsed circuit without cloning its instance
    // tree. Save just the selected arguments if a control actually changes.
    struct Restore {
        Block& top;
        size_t queries;
        std::optional<vector<Arg>> controls;
        ~Restore() {
            top.queries.resize(queries);
            if (controls) top.analyses.front().expr.args = std::move(*controls);
        }
    } restore{program.top, program.top.queries.size(), {}};

    append_asks(program, asks);
    auto& analyses = program.top.analyses;
    auto analysis = analyses.size() == 1 ? &analyses.front() : nullptr;

    // Route edits addressed to the trajectory through its ordinary argument
    // checks. The analysis kind is a stable spelling for callers comparing decks
    // without knowing the author's trajectory name.
    Overrides physical;
    std::map<string,string> controls;
    for (size_t i = 0; i < set.size(); ++i) {
        const auto& [target, literal] = set[i];
        if (target.ends_with(".section") &&
            std::find(program.section_edits.begin(),program.section_edits.end(),set[i]) !=
                program.section_edits.end()) continue;
        auto dot = target.rfind('.');
        auto field = dot == string::npos ? string() : target.substr(dot+1);
        auto owner = target.substr(0, dot);
        const bool harmonic = field == "freq" || field == "freq2" || field == "harmonics" ||
                              field == "harmonics2" || field == "samples" || field == "rtol";
        const bool timing = field == "rtol" || field == "atol" || field == "maxstep" ||
                            field == "maxsteps" || field == "method";
        if (!analysis || (owner != analysis->name && owner != analysis->expr.text) ||
            !(field == "temperature" || (timing && analysis->expr.text == "tran") ||
              (harmonic && analysis->expr.text == "hb") ||
              (field == "freq" && analysis->expr.text == "ac"))) {
            physical.push_back(set[i]);
            continue;
        }
        SourceSpan at{"<override>", i+1, 1};
        if (!controls.emplace(field, target).second)
            throw Error("E_OVERRIDE", at.location() + " repeated analysis override " + field);
        auto& args = analysis->expr.args;
        if (!restore.controls) restore.controls = args;
        auto slot = std::find_if(args.begin(), args.end(), [&](auto& a){ return a.key == field; });
        auto kind = field == "method" ? Expr::Kind::Name : Expr::Kind::Literal;
        Arg edit{field, {kind, literal, at, {}}, at};
        if (slot == args.end()) args.push_back(std::move(edit));
        else *slot = std::move(edit);
    }
    const bool wrt_freq = analysis && analysis->expr.text == "ac" && !wrt.empty() &&
        (wrt == analysis->name + ".freq" || wrt == "ac.freq");
    auto design = elaborate(program, physical, wrt_freq ? string() : wrt);
    for (const auto& edit : program.section_edits)
        if (design.parameters.contains(edit.first))
            throw Error("E_OVERRIDE", "Ambiguous model section and quantity " + edit.first);
    for (const auto& [field, target] : controls) {
        if (design.parameters.contains(target))
            throw Error("E_OVERRIDE", "Ambiguous " + target + ". Use " +
                        analysis->name + "." + field + " for the solver or rename the physical '" +
                        target.substr(0, target.rfind('.')) + "' instance");
    }
    if (wrt_freq && design.parameters.contains(wrt))
        throw Error("E_SENSITIVITY", "Ambiguous " + wrt + ". Use " +
                    analysis->name + ".freq for the AC frequency or rename the physical '" +
                    wrt.substr(0, wrt.rfind('.')) + "' instance");
    bind_experiment(program, design);
    if (wrt_freq) {
        design.edit.name = wrt;
        design.edit.unit = "Hz";
        design.edit.nominal = design.circuit.opt.freq;
        design.links.push_back({wrt, analysis->name, "freq", ExperimentUse::Frequency, 1.0L});
    }
    return design;
}

} // namespace mirch::mi
