#pragma once

#include "noise.hpp"
#include <initializer_list>

namespace mirch {
struct DCNodes;
#ifdef MIRCH_BSIM4
std::optional<std::pair<Circuit,NoiseRequest>>
rebind_bsim_noise(const Circuit&, const NoiseRequest&, std::initializer_list<int*> probes = {});
vector<CurrentNoise> bsim_noise(const Device&, const Vec&, const DCNodes*, double);
string bsim_noise_law(const Device&);
#endif
#ifdef MIRCH_OSDI
vector<CurrentNoise> osdi_noise(const Device&, const Vec&, const DCNodes*);
string osdi_noise_law(const Device&);
#endif

#if defined(MIRCH_BSIM4) || defined(MIRCH_OSDI)
inline vector<CurrentNoise> compact_noise(const Device& d, const Vec& bias,
                                         const DCNodes* wide, [[maybe_unused]] double first_hz) {
#ifdef MIRCH_BSIM4
    if (d.bsim) return bsim_noise(d, bias, wide, first_hz);
#endif
#ifdef MIRCH_OSDI
    if (d.osdi || d.osdi_binding) return osdi_noise(d, bias, wide);
#endif
    throw Error("E_NOISE_MODEL", d.name + " missing compact model");
}

inline string compact_noise_law(const Device& d) {
#ifdef MIRCH_BSIM4
    if (d.bsim) return bsim_noise_law(d);
#endif
#ifdef MIRCH_OSDI
    if (d.osdi || d.osdi_binding) return osdi_noise_law(d);
#endif
    throw Error("E_NOISE_MODEL", d.name + " missing compact model");
}
#endif
} // namespace mirch
