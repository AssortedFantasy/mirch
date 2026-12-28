#pragma once

#include "error.hpp"
#include "frontend.hpp"
#include "stamp.hpp"

namespace mirch {

// Restrict module selection to the command line. Stream rows, overrides and
// decks are data, even if a value happens to spell "--osdi". Load only after
// the command's own parser has consumed all options and their operands.
struct CliInput : InputSpec {
    vector<string> modules;

    bool option(int argc, char** argv, int& i) {
        std::string_view arg = argv[i];
        if (arg == "--experiment" && !experiment.empty())
            throw Error("E_OPTION","Choose one --experiment per command.");
        if ((arg == "--ask" || arg == "--experiment") &&
            (i+1 == argc || !*argv[i+1] || std::string_view(argv[i+1]).starts_with("--")))
            throw Error("E_OPTION","Expected a value after " + string(arg) + ".");
        if (arg != "--osdi") return InputSpec::option(argc,argv,i);
#ifdef MIRCH_OSDI
        if (i+1 == argc || !*argv[i+1] || std::string_view(argv[i+1]).starts_with("--"))
            throw Error("E_OPTION","Expected a trusted file path after --osdi. Use ./ for a name starting with --.");
        modules.emplace_back(argv[++i]);
        return true;
#else
        throw Error("E_OPTION","--osdi needs model support. Run 'python3 tools/models.py' in the checkout. See docs/models.md.");
#endif
    }

    // Some JSON tools take a required threshold or edit before the deck.
    int first_operand(int argc, char** argv) {
        for (int i=1; i<argc; ++i) {
            if (std::string_view(argv[i]) == "--json" || option(argc,argv,i)) continue;
            if (!std::string_view(argv[i]).starts_with("--")) return i;
            throw Error("E_OPTION","Expected the command argument before " + string(argv[i]));
        }
        throw Error("E_OPTION","Missing command argument.");
    }

    void load_modules() const {
#ifdef MIRCH_OSDI
        for (const auto& path : modules) load_osdi(path);
#endif
    }
};

} // namespace mirch
