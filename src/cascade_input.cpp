#include "cascade_input.hpp"

#include <functional>
#include <cmath>
#include <map>

namespace mirch::input {
namespace {
using Index = std::int64_t;

Index index(double x) {
    if (!(x >= 1 && x < 0x1p53 && x == std::floor(x)))
        fail("expected an integer in [1, 9007199254740991]", "E_CASCADE_INDEX");
    return static_cast<Index>(x);
}

struct Connections {
    std::map<Index, int> taps;
    std::map<Index, Cascade::Edit> edits;
};
} // namespace

void parse_cascades(const vector<Line>& raw, Circuit& c, Map<double>& overrides,
                    const std::function<double(View)>& value,
                    const std::function<int(View)>& node) {
    if (raw.empty()) return;
    if (c.opt.analysis != Analysis::AC)
        fail(raw.front().origin() + " .cascade requires .ac", "E_CASCADE");

    Map<size_t> names;
    auto replace = [&](const string& key, double x) {
        auto found = overrides.extract(key);
        return found.empty() ? x : found.mapped();
    };
    for (const auto& line : raw) {
        Cursor cursor{line.text};
        if (lower(cursor.word()) != ".cascade") continue;
        line.parse([&](Cursor& in) {
            in.word();
            auto& chain = c.cascades.emplace_back();
            chain.origin = line.origin();
            chain.name = in.name();
            const auto key = lower(chain.name);
            if (key.find_first_of(".[]") != string::npos)
                fail("cascade names cannot contain a dot or brackets", "E_CASCADE");
            if (!names.emplace(key, c.cascades.size()-1).second)
                fail("duplicate cascade " + chain.name, "E_DUPLICATE");
            chain.left = node(in.name());
            chain.right = node(in.name());
            Fields fields(in);
            chain.sections = index(replace(key + ".sections", value(fields.take("sections", true))));
            chain.r = positive(replace(key + ".r", value(fields.take("r", true))), "r");
            chain.c = positive(replace(key + ".c", value(fields.take("c", true))), "c");
            fields.finish();
        });
    }
    for (const auto& d : c.devices) {
        const string key = lower(d.name);
        if (names.contains(key.substr(0, key.find('['))))
            fail(d.origin + " device conflicts with cascade " + d.name, "E_DUPLICATE");
    }

    vector<Connections> ports(c.cascades.size());
    for (const auto& line : raw) {
        Cursor cursor{line.text};
        if (lower(cursor.word()) == ".cascade") continue;
        line.parse([&](Cursor& in) {
            auto command = lower(in.word());
            auto name = lower(in.name());
            auto it = names.find(name);
            if (it == names.end()) fail("unknown cascade " + name, "E_CASCADE");
            auto& chain = c.cascades[it->second];
            auto& port = ports[it->second];
            auto i = index(value(in.field_value()));
            if (command == ".tap") {
                if (i >= chain.sections) fail("tap must be internal", "E_CASCADE_INDEX");
                if (!port.taps.emplace(i, node(in.name())).second)
                    fail("duplicate tap index", "E_DUPLICATE");
            } else if (command == ".edit") {
                if (i > chain.sections) fail("edit past final section", "E_CASCADE_INDEX");
                Fields fields(in);
                auto r = fields.take("r"), cap = fields.take("c");
                fields.finish();
                if (r.empty() && cap.empty()) fail("supply r or c for .edit", "E_CASCADE");
                Cascade::Edit edit{i, r.empty() ? chain.r : positive(value(r), "r"),
                                      cap.empty() ? chain.c : positive(value(cap), "c")};
                if (!port.edits.emplace(i, edit).second)
                    fail("duplicate edit index", "E_DUPLICATE");
            } else fail("unknown cascade statement " + command, "E_CASCADE");
        });
    }

    // Indexed CLI overrides can introduce new edits or replace one property
    // of an existing edit. Require a canonical index to avoid aliasing keys.
    for (auto it = overrides.begin(); it != overrides.end();) {
        const auto& [key, x] = *it;
        auto open = key.find('[');
        auto name = names.find(key.substr(0, open));
        if (open == string::npos || name == names.end()) { ++it; continue; }
        const auto& chain = c.cascades[name->second];
        auto& port = ports[name->second];
        auto start = key.data() + open + 1, end = key.data() + key.size();
        Index i;
        auto [p, ec] = std::from_chars(start, end, i);
        if (ec != std::errc() || *start == '0' || i < 1 || i > chain.sections ||
            (View(p, end) != "].r" && View(p, end) != "].c"))
            fail("invalid indexed override " + key, "E_OVERRIDE");
        auto entry = port.edits.try_emplace(i, Cascade::Edit{i, chain.r, chain.c}).first;
        (key.back() == 'r' ? entry->second.r : entry->second.c) = positive(x, key);
        it = overrides.erase(it);
    }
    for (size_t k = 0; k < ports.size(); ++k) {
        auto& chain = c.cascades[k];
        for (auto [i, pin] : ports[k].taps) chain.taps.push_back({i, pin});
        for (auto& item : ports[k].edits) chain.edits.push_back(item.second);
    }
}

} // namespace mirch::input
