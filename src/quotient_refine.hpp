#pragma once

#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <limits>
#include <map>
#include <vector>

namespace mirch::fold {

// A floating sum could make a tiny new branch invisible. Encode the
// exact sum of signed binary64 weights, in units of 2^-1074. Each term
// occupies at most three base-2^32 limbs. At most INT_MAX/2 devices can
// contribute with one sign, so a signed 64-bit accumulator suffices.
class Weight {
    static_assert(std::numeric_limits<double>::is_iec559 && std::numeric_limits<double>::digits == 53);
    static constexpr uint64_t hidden = uint64_t{1} << 52;
    std::array<int64_t,66> limb{}; // highest binary64 bit is at offset 2097
    int first = 66, last = -1;
public:
    void add(double value) {
        uint64_t raw = std::bit_cast<uint64_t>(value);
        int exponent = int(raw >> 52) & 2047;
        uint64_t m = (raw & (hidden - 1)) | (exponent ? hidden : 0);
        int offset = std::max(0,exponent-1);
        int i = offset/32, shift = offset%32;
        int64_t sign = value < 0 ? -1 : 1;
        uint64_t low = m << shift;
        limb[i] += sign * uint32_t(low);
        limb[i+1] += sign * int64_t(low >> 32);
        if (shift) limb[i+2] += sign * int64_t(m >> (64-shift));
        first = std::min(first,i);
        last = std::max(last,i+2);
    }

    void append(std::vector<uint64_t>& key) const {
        // Canonical signed digits in [-2^31, 2^31). Omit zero limbs.
        int64_t carry = 0;
        for (int i = first; i <= last || carry; ++i) {
            int64_t sum = carry + (i <= last ? limb[i] : 0);
            int32_t digit = int32_t(sum);
            if (digit) key.push_back(uint64_t(i) << 32 | uint32_t(digit));
            carry = (sum - digit) >> 32;
        }
    }
};

// For each label, refine until vertices in a block have the same outgoing
// weight to each OTHER block. Arcs inside a block may be wildly
// different. They carry zero current at equal voltage. Work with a signed
// Laplacian per label so the contributions of an internal arc cancel and
// the sum over any split block is the sum over its children.
class Partition {
    struct Term { int label, vertex; double weight; };
    using List = std::vector<int>;
    std::vector<std::vector<Term>> column;
    std::vector<List> members;
    List block, position, todo;
    std::vector<bool> pending;

    void enqueue(int id) {
        todo.push_back(id);
        pending[id] = true;
    }

    void separate(const List& part) {
        int old = block[part.front()];
        if (members[old].size() == part.size()) return;
        int next = int(members.size());
        members.push_back(part);
        pending.push_back(false);
        auto& keep = members[old];
        for (int i = 0; i < int(part.size()); ++i) {
            int v = part[i];
            keep[position[v]] = keep.back();
            position[keep.back()] = position[v];
            keep.pop_back();
            position[v] = i;
            block[v] = next;
        }
        // If the parent has already been processed, knowing the counts
        // for the smaller child suffices to recover both. Each vertex
        // participates in at most 1+log2(n) processed splitters.
        if (pending[old] || part.size() <= keep.size()) enqueue(next);
        else enqueue(old);
    }

public:
    // Start with one candidate block. Each port retains a distinct voltage.
    explicit Partition(const std::vector<bool>& port)
        : column(port.size()), members(1), block(port.size()), position(port.size()), pending(1) {
        for (int v = 0; v < int(port.size()); ++v) {
            if (port[v]) {
                block[v] = int(members.size());
                members.push_back({v});
                pending.push_back(false);
                enqueue(block[v]);
            } else {
                position[v] = int(members[0].size());
                members[0].push_back(v);
            }
        }
        // The candidate block is redundant because every row sums to zero.
    }

    void arc(int p, int q, int label, double weight = 1) {
        if (p == q || block[p]) return;
        column[q].push_back({label, p, weight});
        column[p].push_back({label, p, -weight});
    }

    void refine(List& representative) {
        std::vector<Term> terms;
        std::vector<uint64_t> key;
        while (!todo.empty()) {
            int id = todo.back();
            todo.pop_back();
            pending[id] = false;
            // Capture the whole splitter before allowing it to split itself.
            terms.clear();
            for (int v : members[id])
                terms.insert(terms.end(), column[v].begin(), column[v].end());
            std::sort(terms.begin(), terms.end(), [](Term a, Term b) {
                return a.label != b.label ? a.label < b.label : a.vertex < b.vertex;
            });
            auto it = terms.begin();
            while (it != terms.end()) {
                int label = it->label;
                std::map<std::vector<uint64_t>, List> splits;
                do {
                    int v = it->vertex;
                    Weight weight;
                    do weight.add(it++->weight);
                    while (it != terms.end() && it->vertex == v && it->label == label);
                    if (members[block[v]].size() == 1) continue;
                    key.clear();
                    weight.append(key);
                    if (!key.empty()) {
                        key.push_back(block[v]);
                        splits[key].push_back(v);
                    }
                } while (it != terms.end() && it->label == label);
                // Untouched vertices and exact cancellations have weight zero.
                for (const auto& pair : splits) separate(pair.second);
            }
        }
        for (const auto& part : members) if (part.size() > 1) {
            int first = *std::min_element(part.begin(), part.end());
            for (int v : part) representative[v] = first;
        }
    }
};

} // namespace mirch::fold
