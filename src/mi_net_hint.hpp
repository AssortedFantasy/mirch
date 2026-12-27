#pragma once

#include "mi_ast.hpp"

#include <algorithm>
#include <cctype>
#include <string_view>

namespace mirch::mi {

// Only compare names in the requested scope. A typo in a lane number
// or an array index must not send a designer to a different physical bit.
inline string net_hint(const std::map<string,int>& nets, const string& path,
                       const std::map<string,SourceSpan>* declarations = nullptr) {
    auto split = path.rfind('.') + 1;
    string prefix = path.substr(0, split);
    auto key = std::string_view(path).substr(split);
    auto letter = [](char c) { return c == '_' || ('A' <= c && c <= 'Z') || ('a' <= c && c <= 'z'); };
    auto typo = [&](std::string_view a, std::string_view b) {
        if (a.size() < b.size()) std::swap(a,b);
        if (a.size() > b.size()+1 || b.size() < 2) return false;
        while (!b.empty() && a.front() == b.front()) { a.remove_prefix(1); b.remove_prefix(1); }
        if (a.empty() || !letter(a.front())) return false;
        if (a.size() != b.size()) return a.substr(1) == b;
        if (!letter(b.front())) return false;
        return a.substr(1) == b.substr(1) ||
               (a.size() >= 2 && a[0] == b[1] && a[1] == b[0] && a.substr(2) == b.substr(2));
    };
    bool exact_case_fold = false;
    size_t count = 0;
    string found;
    for (auto it = nets.lower_bound(prefix); it != nets.end() && it->first.starts_with(prefix); ++it) {
        auto local = std::string_view(it->first).substr(split);
        if (local.find('.') != string::npos) continue;
        const auto equal = [](unsigned char a, unsigned char b) { return std::tolower(a) == std::tolower(b); };
        if (std::equal(key.begin(), key.end(), local.begin(), local.end(), equal)) {
            if (!exact_case_fold) { exact_case_fold = true; count = 0; found.clear(); }
        } else if (exact_case_fold || !typo(key, local)) continue;
        if (++count > 3) continue;
        if (!found.empty()) found += ", ";
        found += it->first;
        if (declarations) found += " at " + declarations->at(it->first).location();
    }
    if (found.empty()) return {};
    return (exact_case_fold ? ". Names are case-sensitive. Found " : ". Nearby names ") +
           found + (count > 3 ? ", ..." : "");
}

} // namespace mirch::mi
