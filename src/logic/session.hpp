#pragma once

#include "logic/charge.hpp"
#include "logic/replay.hpp"

namespace mirch::directed {

// Source current observations use the same quadrature as the cold solve.
// Preserve the distinction between balanced DC, an enclosed quiet interval,
// and ordinary Radau stages, even if a previous request had no current probes.
struct CurrentTape {
    enum Mode : unsigned char { Active, Rest, Enclosed };
    struct Sample { double a, b, c; };
    vector<Mode> modes;
    vector<Sample> samples;
    size_t allowance = 0, bytes_per_step = 0;
    bool dropped = false;

    void push(const Step& step, const vector<int>& rails, Mode mode) {
        if (dropped) return;
        // Reserve room for the voltage arcs before extending the tape.
        // A large active group must still run if it cannot be cached.
        size_t need = (modes.size()+1)*bytes_per_step;
        need += 2*(samples.size()+rails.size())*sizeof(Sample);
        if (need > allowance) {
            vector<Mode>().swap(modes);
            vector<Sample>().swap(samples);
            dropped = true;
            return;
        }
        modes.push_back(mode);
        if (mode == Enclosed) return;
        for (int i : rails) samples.push_back({step.start_f[i],step.first_f[i],step.last_f[i]});
    }

    void replay(const Waveform& w, const vector<int>& rails, CurrentWindows& current) const {
        if (current.probes.empty()) return;
        Step step;
        size_t j = 0;
        for (size_t k = 0; k < modes.size(); ++k) {
            if (modes[k] == Enclosed) continue;
            for (int i : rails) {
                auto f = samples[j++];
                step.start_f[i] = f.a;
                step.first_f[i] = f.b;
                step.last_f[i] = f.c;
            }
            current.accumulate(step,w[k].t,w[k].end,modes[k] == Rest);
        }
    }
};

struct Record {
    Key key;
    vector<Waveform> raw, compact;
    vector<std::uint64_t> identity;
    CurrentTape tape;
    size_t bytes = 0;
};

// A slot identifies a candidate only. Its complete local equations and
// input identities must agree before accepting a hit. A changed parent
// receives new identities, invalidating all actual downstream consumers.
struct History {
    struct Input { Key key; std::uint64_t id = 0; };
    vector<Input> sources;
    vector<Record> records;
    size_t used = 0;
    std::uint64_t next = 0;
    std::unordered_map<Key,std::uint64_t,Key::Hash> compact;
    size_t compact_bytes = 0;
    std::unordered_multimap<size_t,int> prior;

    static constexpr size_t budget = 128*1024*1024;

    bool prepare(size_t nodes, size_t groups) {
        // Account for the candidate index as well as the slots.
        size_t base = nodes*sizeof(Input)+groups*(sizeof(Record)+64);
        if (base > budget/4) return false;
        if (sources.size() != nodes || records.size() != groups) {
            *this = {};
            sources.resize(nodes);
            records.resize(groups);
            used = base;
        }
        prior.clear();
        for (size_t i = 0; i < records.size(); ++i)
            if (!records[i].key.data.empty()) prior.emplace(Key::Hash{}(records[i].key),int(i));
        return true;
    }

    // A newly demanded twin may be visited before the producer that
    // solved its identical local equations in a previous request. The
    // index only proposes candidates. A replaced slot has to match the
    // entire requested key again, including all actual incoming curves.
    Record* lookup(int slot, const Key& key) {
        if (records[slot].key == key) return &records[slot];
        auto [first,end] = prior.equal_range(Key::Hash{}(key));
        for (; first != end; ++first)
            if (records[first->second].key == key) return &records[first->second];
        return nullptr;
    }

    std::uint64_t input(int index, const Waveform& w) {
        auto& slot = sources[index];
        if (w.size() > budget/sizeof(Span)) return ++next;
        Key key;
        key.add(w);
        if (slot.key == key) return slot.id;
        used -= slot.key.data.capacity()*sizeof(std::uint64_t);
        slot = {};
        size_t bytes = key.data.capacity()*sizeof(std::uint64_t);
        if (bytes+used > budget) return ++next;
        used += bytes;
        slot.key = std::move(key);
        return slot.id = ++next;
    }

    // Enabling a previously unobserved branch can change which producer
    // first supplies an identical quiet waveform. Its physical identity
    // must not depend on the local order of evaluation.
    std::uint64_t canonical(const Waveform& w, std::uint64_t id) {
        if (w.size() > 64) return id;
        Key key;
        key.add(w);
        auto found = compact.find(key);
        if (found != compact.end()) return found->second;
        size_t bytes = key.data.capacity()*sizeof(std::uint64_t)+128;
        if (compact_bytes+bytes < budget/32 && used+bytes < budget) {
            compact.emplace(std::move(key),id);
            compact_bytes += bytes;
            used += bytes;
        }
        return id;
    }

    Record& replace(int index, Key key, int nodes) {
        auto& slot = records[index];
        used -= slot.bytes;
        slot = {};
        slot.key = std::move(key);
        slot.tape.allowance = budget-used;
        slot.tape.bytes_per_step = 2*(sizeof(Span)*nodes+sizeof(CurrentTape::Mode));
        return slot;
    }

    void finish(Record& slot) {
        size_t bytes = (slot.key.data.capacity()+slot.identity.capacity())*sizeof(std::uint64_t);
        bytes += (slot.raw.capacity()+slot.compact.capacity())*sizeof(Waveform);
        for (auto& w : slot.raw) bytes += sizeof(Span)*w.capacity();
        for (auto& w : slot.compact) bytes += sizeof(Span)*w.capacity();
        bytes += slot.tape.modes.capacity()*sizeof(CurrentTape::Mode);
        bytes += slot.tape.samples.capacity()*sizeof(CurrentTape::Sample);
        if (used+bytes > budget) slot = {};
        else used += slot.bytes = bytes;
    }
};

template<class T> void count_group(T& stats, bool reused) {
    if constexpr (requires { stats.logic_reused; stats.logic_computed; }) {
        if (reused) ++stats.logic_reused;
        else ++stats.logic_computed;
    }
}
} // namespace mirch::directed
