#pragma once

#include "dc_grid.hpp"
#include "parameter_arithmetic.hpp"
#include "prepared.hpp"

namespace mirch::input {

// A declaration only. Never choose an initial point or run a design loop
// while parsing a deck. Callers bind the ordinary overrides explicitly.
struct StepPlan {
    vector<StepAxis> axes;
    vector<Line> origins;
    size_t cases = 1;

    void add(Cursor& in, Line line, bool legacy) {
        if (axes.size() >= 8) fail(".step supports up to eight axes", "E_RANGE");
        auto kind = lower(in.word());
        if (kind == "lin") kind = lower(in.word());
        if (kind != "param" && kind != "temp")
            fail("expected .step param NAME or .step temp followed by LIST values or START STOP STEP",
                 "E_DIRECTIVE");
        string name = kind == "temp" ? "temp" : lower(in.word());
        if (!is_identifier(name)) fail(".step requires a parameter identifier", "E_PARAM");
        for (const auto& axis : axes)
            if (axis.name == name) fail("duplicate .step axis " + name, "E_DUPLICATE");

        vector<double> values;
        auto first = in.word();
        if (lower(first) == "list") {
            if (in.empty()) fail("empty .step list", "E_RANGE");
            while (!in.empty()) {
                if (values.size() >= 100000 / cases)
                    fail(".step supports at most 100000 cases across all axes", "E_RANGE");
                values.push_back(literal(in.word(), legacy));
            }
        } else {
            DCAxis grid;
            grid.start = literal(first, legacy);
            grid.stop = literal(in.word(), legacy);
            grid.step = literal(in.word(), legacy);
            in.finish();
            finish_dc_axis(grid, ".step");
            if (size_t(grid.count) > 100000 / cases)
                fail(".step supports at most 100000 cases across all axes", "E_RANGE");
            for (int i=0; i<grid.count; ++i) values.push_back(grid.at(i));
        }
        cases *= values.size();
        axes.push_back({name, kind == "temp", std::move(values)});
        origins.push_back(line);
    }
};

} // namespace mirch::input
