#pragma once

#include <string>
#include <string_view>

namespace mirch {

// Model cards and --osdi should give the same instructions. Only the
// setup command downloads inputs, never the simulator itself.
inline std::string model_setup(std::string_view family) {
    std::string command;
    std::string tip;
#if defined(_WIN32)
    if (family == "OSDI")
        return "The Windows build includes BSIM4. Use a Linux build for OSDI modules.";
#elif defined(__linux__) && defined(__x86_64__)
    command = "python3 tools/models.py --fetch";
#elif defined(__APPLE__) && defined(__aarch64__)
    if (family == "BSIM4") {
        tip = "Install Homebrew GCC 15 and GNU make. ";
        command = "python3 tools/models.py bsim4 --fetch";
    }
#elif defined(__linux__)
    if (family == "BSIM4") command = "python3 tools/models.py bsim4 --fetch";
#ifdef __aarch64__
    else {
        tip = "Use a verified ARM64 CMG module named bsimcmg.osdi. ";
        command = "python3 tools/models.py --fetch --osdi bsimcmg.osdi";
    }
#endif
#endif
    if (command.empty()) return "See docs/models.md for supported hosts and build inputs.";
    tip += "Run '" + command + "' in the checkout to download build inputs and enable models in out/mirch. ";
    if (family == "OSDI") tip += "For other devices pass --osdi TRUSTED_MODULE to out/mirch. ";
    return tip + "See docs/models.md for setup and offline inputs.";
}

} // namespace mirch
