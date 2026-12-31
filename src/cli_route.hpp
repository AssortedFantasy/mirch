#pragma once

#include "cli_help.hpp"
#include <algorithm>
#include <string_view>

namespace mirch {

// Only cross known leading options, and always cross *all* their operands.
// A file, measurement, experiment or trusted path can itself be called "run".
inline int after_shared_options(int argc, char** argv, int start) {
    for (int i=start; i<argc; ++i) {
        std::string_view arg = argv[i];
        if (arg=="--legacy" || arg=="--mi" || arg=="--json" || arg=="--text" ||
            arg=="--record" || arg=="--record-inputs" || arg=="--explain" ||
            arg=="--generic" || arg=="--profile" || arg=="--newton-log" || arg=="--feed" || arg=="--logic" ||
            arg=="--memory" || arg=="--extract" || arg=="--stage-charge" || arg=="--fold" ||
            arg=="--delvto" || arg=="--compact-geometry" || arg=="--no-compact-geometry" ||
            arg=="--experiment-only" || arg=="--reuse") continue;
        if (arg=="--threads" || arg=="--osdi" || arg=="--seed" || arg=="--sampling" || arg=="--ask" || arg=="--experiment" ||
            arg=="--trace" || arg=="--trace-points" || arg=="--trace-probe" || arg=="--race" || arg=="--wrt") {
            ++i;
            continue;
        }
        if (arg=="--trace-window") { i+=2; continue; }
        if (arg=="--ac") { i+=4; continue; }
        return i;
    }
    return argc;
}

// The first positional token can be a command or a deck. Let the dispatcher
// decide. Never hunt for a command after a path or an explicit "--".
inline void route_command(int& argc, char** argv) {
    int i = after_shared_options(argc,argv,1);
    if (i == argc) return;
    std::string_view arg = argv[i];
    const bool stream = arg=="--stream" || arg=="--batch";
    if (!stream && arg.starts_with('-') && !help::option(arg) && arg!="--version" && arg!="--quantity" &&
        arg!="--noise" && arg!="--fault" && arg!="--tolerance" && arg!="--disturb" && arg!="--skew")
        return;

    // A help-only request has no binding. Reach the same topic without
    // opening a file, executing a solver or loading any requested modules.
    int next = after_shared_options(argc,argv,i+1);
    if (next+1 == argc && (help::option(arg) || help::option(argv[next]))) {
        argv[1] = argv[i];
        argv[2] = argv[next];
        argc = 3;
        argv[argc] = nullptr;
    } else if (!stream && i>1 && !help::option(arg)) {
        // Preserve all options, operands and their order for validation.
        std::rotate(argv+1,argv+i,argv+i+1);
    }
}

} // namespace mirch
