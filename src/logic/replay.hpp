#pragma once

#include "query.hpp"
#include "result.hpp"
#include "logic/step.hpp"
#include "logic/wave.hpp"

#include <bit>
#include <cstdint>
#include <unordered_map>

namespace mirch::directed {

// Scoped to one transient. Identical passive matrices, terminal-indexed
// channels, initial states, drive curves and observation policies give the
// same numerical problem. Hash collisions still require full key equality.
struct Key {
    vector<std::uint64_t> data;
    void put(double v) { data.push_back(std::bit_cast<std::uint64_t>(v)); }

    void add(const Block& b, const Pins& x) {
        put(b.n);
        put(b.pins);
        put(b.diagonal);
        for (int i = 0; i < b.n; ++i) {
            put(x[i]);
            for (int j = 0; j < b.n; ++j) put(b.inv[i][j]);
        }
        put(b.channels.size());
        for (auto& m : b.channels) {
            put(m.d); put(m.g); put(m.s);
            put(m.gain); put(m.sign); put(m.threshold); put(m.lambda);
            put(m.body); put(m.gamma); put(m.phi);
        }
    }

    void add(const Waveform& w) {
        data.reserve(data.size()+w.size()*6);
        for (auto& s : w) {
            put(s.t); put(s.end); put(s.y); put(s.z); put(s.a); put(s.b);
        }
    }

    void add(const Query& q) {
        put(int(q.metric));
        put(q.at); put(q.from); put(q.to);
        put(q.level); put(q.count);
    }

    bool operator==(const Key&) const = default;
    struct Hash {
        size_t operator()(const Key& k) const {
            size_t h = k.data.size();
            for (auto v : k.data) {
                h ^= v;
                h *= 0x9e3779b97f4a7c15ULL;
                h ^= h >> 32;
            }
            return h;
        }
    };
};

struct Saved {
    vector<int> signals, retained;
    Results voltages;
    Vec charges, errors;
};

struct Replay {
    std::unordered_map<Key,Saved,Key::Hash> solved;
    std::unordered_map<Key,int,Key::Hash> drives;

    // Intern primary inputs and compact outputs. Longer output curves are
    // shared only when their producing subproblem was itself reused.
    int intern(int id, const Waveform& w) {
        if (w.size() > 64) return id;
        Key k;
        k.add(w);
        return drives.try_emplace(std::move(k),id).first->second;
    }
};
} // namespace mirch::directed
