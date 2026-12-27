#pragma once

#include "device.hpp"
#include "deck_source.hpp"
#include <cmath>

namespace mirch::input {

// The parser owns the cards in a stable unordered_map for one binding.
// Store the ranges separately so choosing a geometry never scans other
// families or walks hundreds of BSIM coefficients for each instance.
class GeometryBins {
    using Card = std::pair<Kind, Model>;
    struct Bin {
        const Card* card;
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
    // A numbered exact card can be used independently even if the cards
    // with the same prefix do not form a valid family. Remember the first
    // family error once and report it only on automatic selection.
    struct Family {
        vector<Bin> entries;
        string issue;
        bool ngspice47 = false;
    };
    Map<Family> families;

public:
    void add(const string& key, const Card& card, const Line& line) {
        auto dot = key.rfind('.');
        if (dot == string::npos || !dot || dot + 1 == key.size() ||
            key.find_first_not_of("0123456789", dot+1) != string::npos) return;
        const auto name = key.substr(0, dot);
        auto& family = families[name];
        if (!family.issue.empty()) return;
        auto& bin = family.entries.emplace_back(&card);
        if (card.second.level != 54 || card.first != family.entries.front().card->first) {
            family.issue = line.origin() + " geometry family " + name +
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

    bool contains(const string& name) const { return families.contains(name); }

    void validate(const string& name) const {
        const auto& issue = families.at(name).issue;
        if (!issue.empty()) fail(issue, "E_BIN");
    }

    void configure(const string& name, const string& rule) {
        if (rule != "ngspice47")
            fail("unsupported .bins rule " + rule + ". Expected ngspice47", "E_BIN");
        if (!contains(name)) fail("unknown geometry family " + name, "E_BIN");
        validate(name);
        auto& family = families.at(name);
        if (family.ngspice47) fail("duplicate .bins for " + name, "E_DUPLICATE");
        family.ngspice47 = true;
    }

    const Card& select(const string& name, double w, double l) const {
        validate(name);
        const auto& family = families.at(name);
        const auto& bins = family.entries;
        if (family.ngspice47) {
            // The reference prepends cards as it reads them. At a shared
            // edge, a later declaration can win on either side of the cut.
            for (auto it = bins.rbegin(); it != bins.rend(); ++it)
                if (it->accepts_ngspice47(w, l)) return *it->card;
            fail("no geometry bin for " + name + " under ngspice47. Check total w and l", "E_BIN");
        }
        const Bin* best = nullptr;
        int score = 3;
        bool tied = false;
        vector<const Bin*> matches;
        for (const auto& bin : bins) {
            const auto& model = bin.card->second;
            if (!bin.contains(w, l)) continue;
            for (const Bin* other : matches)
                if (bin.overlaps(*other))
                    fail("overlapping geometry bins " + model.name + " and " +
                         other->card->second.name + ". Specify the intended card", "E_BIN");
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
        return *best->card;
    }
};

} // namespace mirch::input
