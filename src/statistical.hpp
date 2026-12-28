#pragma once

#include "deck_source.hpp"

#include <cstdint>
#include <numbers>
#include <optional>

namespace mirch::input::statistics {

using Word = std::uint64_t;
using Seed = std::optional<Word>;

// Each expression owns a counter. Entering another named definition (or
// returning its cached value) never advances the caller's counter. Keep the
// binding local to this thread and unwind even on failed or nested loads.
struct Site {
    View path, name;
    char kind;
    Word calls = 0;
    Site* previous;
    inline static thread_local Site* active = nullptr;

    Site(View path, View name, char kind = 'p')
        : path(path), name(name), kind(kind), previous(active) { active = this; }
    Site(const Site&) = delete;
    ~Site() { active = previous; }
};

inline thread_local Seed seed;
inline thread_local Word domain = 14695981039346656037ull;

struct Binding {
    Seed previous = seed;
    Word parent = domain;
    Site* site = Site::active;
    explicit Binding(Seed sample) {
        seed = sample;
        domain = 14695981039346656037ull;
        Site::active = nullptr;
    }
    Binding(const Binding&) = delete;
    ~Binding() {
        seed = previous;
        domain = parent;
        Site::active = site;
    }
};

// FNV-1a with field separators. Native identifiers are case insensitive,
// whereas checked import paths and checked instance names are case sensitive.
inline Word append(Word h, View text, bool fold = true) {
    constexpr Word prime = 1099511628211ull;
    for (unsigned char c : text) {
        if (fold && c >= 'A' && c <= 'Z') c += 'a' - 'A';
        h = (h ^ c) * prime;
    }
    return h * prime;
}

struct Namespace {
    Word parent = domain;
    explicit Namespace(View prefix) { domain = append(parent, prefix, false); }
    Namespace(const Namespace&) = delete;
    ~Namespace() { domain = parent; }
};

// SplitMix64 finalizer. Mix the sample index and site separately, then
// index two independent lanes per active call. No traversal-order RNG.
inline Word mix(Word x) {
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ull;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebull;
    return x ^ (x >> 31);
}

inline double sample(const string& name, const vector<double>& args) {
    auto* site = Site::active;
    if (!seed)
        fail("stochastic distribution function '" + name + "' requires --seed N", "E_STOCHASTIC");
    if (!site)
        fail("put '" + name + "' in a named parameter, model or device", "E_STOCHASTIC");
    const bool gaussian = name == "agauss" || name == "gauss";
    if (!gaussian && name != "aunif" && name != "unif" && name != "limit")
        fail("unsupported stochastic distribution function '" + name + "'", "E_STOCHASTIC");
    if (args[1] < 0 || (gaussian && !(args[2] > 0)))
        fail("'" + name + "' needs nonnegative variation and a positive Gaussian sigma count", "E_PARAM");
    const Word h = append(append(domain, site->path), site->name);
    const Word key = mix(*seed ^ mix(h ^ site->kind));
    const Word counter = 2 * site->calls++;
    auto uniform = [&](Word lane) {
        // Midpoints of 2^52 bins keep both endpoints out, including log(0).
        Word bits = mix(key + 0x9e3779b97f4a7c15ull * (counter + lane + 1));
        return (static_cast<double>(bits >> 12) + 0.5) * 0x1p-52;
    };
    if (name == "limit") return args[0] + (uniform(0) < 0.5 ? -args[1] : args[1]);
    const double width = name[0] == 'a' ? args[1] : args[0] * args[1];
    if (!gaussian) return args[0] + width * (2 * uniform(0) - 1);
    const double z = std::sqrt(-2 * std::log(uniform(0))) *
                     std::cos(2 * std::numbers::pi * uniform(1));
    return args[0] + (width / args[2]) * z;
}

} // namespace mirch::input::statistics
