#pragma once

#include "deck_source.hpp"
#include "query.hpp"

#include <algorithm>
#include <array>
#include <optional>

namespace mirch::input {

// Translate positional cards into the same fields that the named form
// consumes. Keep the original token views for ordinary parameter binding.
template<class Read>
Fields transient_fields(Cursor& in, Options& o, Read value) try {
    if (in.empty()) fail("missing transient limits");
    auto look = in;
    look.field_value();
    if (look.eat('=')) return Fields(in);

    std::array<View,4> args{};
    size_t n = 0;
    bool uic = false;
    while (!in.empty()) {
        auto token = in.argument();
        if (lower(token) == "uic") {
            if (!in.empty()) fail("UIC must appear last");
            uic = true;
            break;
        }
        if (n == args.size()) fail("too many .tran arguments");
        args[n++] = token;
    }
    if (n < 2) fail("expected both TSTEP and TSTOP");
    o.tstep = positive(value(args[0]), "TSTEP");
    if (n >= 3) o.tstart = value(args[2]);
    Fields fields(in);
    fields.items.emplace_back("to", args[1]);
    if (n == 4) fields.items.emplace_back("maxstep", args[3]);
    if (uic) fields.items.emplace_back("init", "given");
    return fields;
} catch (const Error& e) {
    if (e.code != "E_SYNTAX") throw;
    fail(string(e.what()) + ". Use .tran TSTEP TSTOP [TSTART [TMAX]] [UIC] "
         "or .tran to=seconds [maxstep=seconds] [init=given]");
}

struct NativeOptions {
    std::optional<double> temp, tnom, reltol, vntol, abstol;
    View method;
    const Line* ambient = nullptr;

    template<class Read>
    void read(const vector<Line>& lines, Read value, bool has_temp, bool transient) {
        for (const auto& line : lines) line.parse([&](Cursor& in) {
            in.word();
            if (in.empty()) fail("supply .options NAME=VALUE", "E_OPTION");
            do {
                auto name = lower(in.name());
                if (name == "gmin")
                    fail("gmin would change device leakage. Specify a physical leakage path "
                         "with a resistor between the intended terminals", "E_OPTION");
                if (name != "temp" && name != "tnom") {
                    if (name != "method" && name != "reltol" && name != "vntol" && name != "abstol")
                        fail("unsupported .options " + name +
                             ". Choose temp, tnom, method, reltol, vntol or abstol", "E_OPTION");
                    if (!transient) fail(".options " + name + " requires .tran", "E_OPTION");
                }
                if (!in.eat('=') || in.empty()) fail("supply .options " + name + "=VALUE", "E_OPTION");
                auto token = in.field_value();
                auto duplicate = [&] { fail("duplicate setting for " + name, "E_DUPLICATE"); };
                if (name == "method") {
                    if (!method.empty()) duplicate();
                    method = lower(token) == "gear" ? View{"bdf"} : token;
                } else {
                    auto& setting = name == "temp" ? temp : name == "tnom" ? tnom :
                                    name == "reltol" ? reltol : name == "vntol" ? vntol : abstol;
                    if (setting || (name == "temp" && has_temp)) duplicate();
                    double x = value(token);
                    if (name == "temp" || name == "tnom") {
                        if (x <= -273.15) fail(name + " must exceed absolute zero", "E_RANGE");
                        if (name == "temp") ambient = &line;
                    } else positive(x, name);
                    setting = x;
                }
                if (in.eat(',') && in.empty()) fail("trailing comma");
            } while (!in.empty());
        });
    }

    void apply(Fields& fields, Options& o) const {
        for (auto& item : fields.items) {
            auto& key = item.first;
            if ((key == "method" && !method.empty()) || (key == "rtol" && reltol) ||
                (key == "atol" && (vntol || abstol)))
                fail("set " + key + " on either .tran or .options", "E_DUPLICATE");
        }
        if (!method.empty()) fields.items.emplace_back("method", method);
        if (reltol) o.rtol = *reltol;
        // The integrators share a voltage scale and derive the current
        // scale as 1e-3 times it. Meet both requests conservatively.
        if (vntol || abstol) {
            o.atol = std::min(vntol.value_or(infinity), 1e3*abstol.value_or(infinity));
            if (!std::isfinite(o.atol) || !(1e-3*o.atol > 0))
                fail("unrepresentable voltage/current tolerance pair", "E_RANGE");
        }
    }
};

} // namespace mirch::input
