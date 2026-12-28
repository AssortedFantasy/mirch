#pragma once

#include "device.hpp"
#include "deck_source.hpp"
#include <cmath>

namespace mirch::input {

// Immutable after binding. A selected model can outlive its library, so
// keep only the geometry rules here, never pointers into the parser.
struct BinFamily {
    string name;
    bool ngspice47 = false;
    const char* rule() const { return ngspice47 ? "ngspice47" : "native"; }
    struct Bin {
        string name;
        size_t index;
        std::weak_ptr<const vector<std::pair<string,double>>> parameters;
        double wmin = -1, wmax = -1, lmin = -1, lmax = -1;

        bool contains(double w, double l) const {
            return wmin <= w && w <= wmax && lmin <= l && l <= lmax;
        }

        // Match the comparison in ngspice 47 inpgmod.c on SI values.
        // Subtract first. Moving the tolerance onto a bound can round a
        // nearly 1 nm distance onto the wrong side of the strict cut.
        bool accepts_ngspice47(double w, double l) const {
            auto inside = [](double x, double lo, double hi) {
                return (lo <= x && x <= hi) || std::abs(x - lo) < 1e-9 || std::abs(x - hi) < 1e-9;
            };
            return inside(w, wmin, wmax) && inside(l, lmin, lmax);
        }

        bool overlaps(const Bin& other) const {
            return wmin < other.wmax && other.wmin < wmax &&
                   lmin < other.lmax && other.lmin < lmax;
        }
    };
    vector<Bin> bins;

    const Bin& select(double w, double l) const {
        if (ngspice47) {
            // The reference prepends cards as it reads them. At a shared
            // edge, a later declaration can win on either side of the cut.
            for (auto it = bins.rbegin(); it != bins.rend(); ++it)
                if (it->accepts_ngspice47(w, l)) return *it;
            fail("no geometry bin for " + name + " under ngspice47. Check total w and l", "E_BIN");
        }
        const Bin* best = nullptr;
        int score = 3;
        bool tied = false;
        vector<const Bin*> matches;
        for (const auto& bin : bins) {
            if (!bin.contains(w, l)) continue;
            for (const Bin* other : matches)
                if (bin.overlaps(*other))
                    fail("overlapping geometry bins " + bin.name + " and " +
                         other->name + ". Specify the intended card", "E_BIN");
            matches.push_back(&bin);

            // At touching boundaries prefer the card starting at the cut.
            // An unshared final upper edge is still part of its last bin.
            int upper = (w == bin.wmax) + (l == bin.lmax);
            if (upper < score) {
                score = upper;
                best = &bin;
                tied = false;
            } else if (upper == score) tied = true;
        }
        if (!best) fail("no geometry bin for " + name + ". Check total w and l", "E_BIN");
        if (tied) fail("ambiguous bin corner for " + name + ". Specify the intended card", "E_BIN");
        return *best;
    }
};

// Each automatic selection carries the family. Referencing an exact
// numbered card keeps its original semantics and parameter ownership.
class GeometryBins {
    using Card = std::pair<Kind, Model>;
    // A numbered exact card can be used independently even if the cards
    // with the same prefix do not form a valid family. Remember the first
    // family error once and report it only on automatic selection.
    struct Family {
        std::shared_ptr<BinFamily> rules = std::make_shared<BinFamily>();
        vector<Card> cards;
        string issue;
    };
    std::unordered_map<CardKey, Family, CardKeyHash> families;

public:
    // key is (scope, declared name) with the declared name lowercased.
    void add(const CardKey& key, const Card& card, const Line& line) {
        const string& declared = key.name;
        auto dot = declared.rfind('.');
        if (dot == string::npos || !dot || dot + 1 == declared.size() ||
            declared.find_first_not_of("0123456789", dot+1) != string::npos) return;
        const auto name = declared.substr(0, dot);
        auto& family = families[CardKey{key.scope, name}];
        if (!family.issue.empty()) return;
        auto& rules = *family.rules;
        if (family.cards.empty()) rules.name = key.scope + name;
        auto& bin = rules.bins.emplace_back(card.second.name, family.cards.size(), card.second.bsim_params);
        family.cards.push_back(card);
        family.cards.back().second.bsim_family = family.rules;
        if (card.second.level != 54 || card.first != family.cards.front().first) {
            family.issue = line.origin() + " geometry family " + key.scope + name +
                           " requires BSIM4 cards of one polarity" + line.file->parent;
            return;
        }
        for (const auto& [name, x] : *card.second.bsim_params) {
            if (name == "wmin") bin.wmin = x;
            else if (name == "wmax") bin.wmax = x;
            else if (name == "lmin") bin.lmin = x;
            else if (name == "lmax") bin.lmax = x;
        }
        if (bin.wmin < 0 || bin.wmax <= bin.wmin || bin.lmin < 0 || bin.lmax <= bin.lmin)
            family.issue = line.origin() + " " + card.second.name +
                           " requires increasing wmin/wmax and lmin/lmax" + line.file->parent;
    }

    bool contains(const CardKey& key) const { return families.contains(key); }

    void validate(const CardKey& key) const {
        const auto& issue = families.at(key).issue;
        if (!issue.empty()) fail(issue, "E_BIN");
    }

    void configure(const CardKey& key, const string& rule) {
        if (rule != "ngspice47")
            fail("unsupported .bins rule " + rule + ". Expected ngspice47", "E_BIN");
        if (!contains(key)) fail("unknown geometry family " + key.scope + key.name, "E_BIN");
        validate(key);
        auto& family = families.at(key);
        if (family.rules->ngspice47) fail("duplicate .bins for " + key.scope + key.name, "E_DUPLICATE");
        family.rules->ngspice47 = true;
    }

    const Card& select(const CardKey& key, double w, double l) const {
        validate(key);
        const auto& family = families.at(key);
        return family.cards[family.rules->select(w,l).index];
    }
};

} // namespace mirch::input
