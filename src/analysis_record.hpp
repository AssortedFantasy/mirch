#pragma once

#include "cli_input.hpp"
#include "record.hpp"

namespace mirch {

// Reuse the stream schema for standalone analyses. Command parsers supply
// only the arguments they actually consumed as analysis options, so deck
// edits, experiment selectors and trusted paths have a single spelling.
struct AnalysisRecord {
    string& module; // also filled on first use of the installed CMG module
    vector<string> analysis;
    RunRecord captured;
    bool full = false, inputs = false;
    string prefix;

    AnalysisRecord(string& module, string command) : module(module), analysis{std::move(command)} {}

    bool option(std::string_view arg) {
        if (arg == "--record") full = true;
        else if (arg == "--record-inputs") inputs = true;
        else return false;
        if (full && inputs) throw Error("E_OPTION","Choose --record or --record-inputs.");
        return true;
    }

    bool requested() const { return full || inputs; }

    void prepare(CliInput& input) {
        if (requested()) captured.observe(input);
#ifdef MIRCH_OSDI
        if (full) {
            input.configure_threads();
            module = load_recorded_modules(input.modules);
            return;
        }
#endif
        input.load_modules();
    }

    void bind(const CliInput& input, const BoundCase& bound, bool generic = false) {
        if (!requested()) return;
        Request request;
        if (generic) request.strategy = Strategy::Generic;
        string record = full ? captured.encode(input,bound,request,module,{},analysis)
                             : R"({"schema":"mirch.inputs.v1","inputs":)" + captured.inputs() + "}";
        prefix = R"("record":)" + record + ",";
    }
};

} // namespace mirch
