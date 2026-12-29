#pragma once

#include "parameter_arithmetic.hpp"
#include "prepared.hpp"

#include <algorithm>
#include <cstdint>

namespace mirch::input {

// A declaration only. Never choose an initial point or run a design loop
// while parsing a deck. Callers bind the ordinary overrides explicitly.
struct StepPlan {
    vector<StepAxis> axes;
    vector<Line> origins;
    size_t cases = 1;

    // A linear step can select a circuit before any numerical solve.
    // FMA on already-rounded literals puts -.3 + 3 * .1 above zero and
    // .1 + 2 * .1 above .3. Add in base ten, rounding only the completed
    // coordinate as if it had been written on a LIST line.
    struct Decimal {
        string digits;
        std::int64_t exponent = 0;
        bool negative = false;

        double parse(View token, bool legacy) {
            string text;
            double value = literal(token, legacy, &text);
            if (!value) {
                digits = "0";
                return value;
            }
            negative = value < 0;
            auto e = text.find_first_of("eE");
            if (e != string::npos) {
                const char* start = text.data()+e+1;
                if (*start == '+') ++start;
                auto end = text.data()+text.size();
                auto [ptr, ec] = std::from_chars(start, end, exponent);
                if (ec != std::errc() || ptr != end) fail("invalid .step exponent", "E_NUMBER");
                text.resize(e);
            }
            auto dot = text.find('.');
            if (dot != string::npos) {
                exponent -= std::int64_t(text.size()-dot-1);
                text.erase(dot, 1);
            }
            digits = text.substr(text.find_first_not_of("-0"));
            while (digits.back() == '0') {
                digits.pop_back();
                ++exponent;
            }
            // Keep arithmetic work bounded even for a 100,000-point
            // sweep. Binary64 halfway cases need at most 768 digits.
            if (digits.size() > 1024)
                fail("linear .step literals support up to 1024 significant digits", "E_RANGE");
            return value;
        }

        bool operator<(const Decimal& other) const {
            if (negative != other.negative) return negative;
            return negative ? digits > other.digits : digits < other.digits;
        }

        // Operands have the same width and exponent. The larger magnitude
        // sets the sign on subtraction, including when crossing zero.
        void advance(const Decimal& step) {
            bool subtract = negative != step.negative;
            bool reverse = subtract && digits < step.digits;
            if (reverse) negative = step.negative;
            int carry = 0;
            for (size_t i=digits.size(); i--;) {
                int x = digits[i]-'0', y = step.digits[i]-'0';
                int sum = carry + (subtract ? (reverse ? y-x : x-y) : x+y);
                carry = (sum >= 10) - (sum < 0);
                digits[i] = char('0' + sum - 10*carry);
            }
            if (negative && digits.find_first_not_of('0') == string::npos) negative = false;
        }
    };

    void linear(vector<double>& out, View first, Cursor& in, bool legacy) const {
        Decimal point, stop, step;
        out.push_back(point.parse(first, legacy));
        double last = stop.parse(in.word(), legacy);
        double increment = step.parse(in.word(), legacy);
        in.finish();
        if (!increment || (last != out.front() && (last > out.front()) != (increment > 0)))
            fail(".step requires a nonzero step toward the stop value", "E_RANGE");

        auto exponent = std::min({point.exponent, stop.exponent, step.exponent});
        size_t width = 0;
        for (auto d : {&point, &stop, &step}) {
            d->digits.append(d->exponent-exponent, '0');
            width = std::max(width, d->digits.size());
        }
        // One spare digit for the step that passes the stop.
        for (auto d : {&point, &stop, &step})
            d->digits.insert(0, width+1-d->digits.size(), '0');
        string suffix = "e" + std::to_string(exponent);
        while (out.back() != last) {
            if (out.size() >= 100000 / cases)
                fail(".step supports at most 100000 cases across all axes", "E_RANGE");
            point.advance(step);
            double next = last;
            if (step.negative ? stop < point : point < stop) {
                next = literal(point.digits+suffix, false);
                if (point.negative) next = -next;
            }
            if (next == out.back()) fail(".step points must be distinct. Increase the step.", "E_RANGE");
            out.push_back(next);
        }
    }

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
            linear(values, first, in, legacy);
        }
        cases *= values.size();
        axes.push_back({name, kind == "temp", std::move(values)});
        origins.push_back(line);
    }
};

} // namespace mirch::input
