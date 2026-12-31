#pragma once

#include "compact_threads.hpp"
#include "error.hpp"
#include "frontend.hpp"
#include "model_setup.hpp"
#include "stamp.hpp"

#include <charconv>
#include <cstdlib>

namespace mirch {

// Restrict module selection to the command line. Stream rows, overrides and
// decks are data, even if a value happens to spell "--osdi". Load only after
// the command's own parser has consumed all options and their operands.
struct CliInput : InputSpec {
    vector<string> modules;
    unsigned threads = 0;

    static unsigned positive_count(const char* source, std::string_view value) {
        unsigned n;
        auto end = value.data()+value.size();
        auto [p,ec] = std::from_chars(value.data(),end,n);
        if (ec != std::errc{} || p != end || n == 0)
            throw Error("E_OPTION",string(source) + " expects a positive integer.");
        return n;
    }

    void configure_threads() const {
        const char* value = threads ? nullptr : std::getenv("MIRCH_THREADS");
        compact_threads = value ? positive_count("MIRCH_THREADS",value) : threads;
    }

    bool option(int argc, char** argv, int& i) {
        std::string_view arg = argv[i];
        if (arg == "--threads") {
            if (threads) throw Error("E_OPTION","Choose one --threads limit per command.");
            threads = positive_count("--threads",i+1 < argc ? argv[++i] : "");
            return true;
        }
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
        throw Error("E_OPTION", "--osdi requires a build with OSDI enabled. " + model_setup("OSDI"));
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
        configure_threads();
#ifdef MIRCH_OSDI
        for (const auto& path : modules) load_osdi(path);
#endif
    }
};

} // namespace mirch
