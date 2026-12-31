#pragma once
#include "error.hpp"
#include "types.hpp"

#include <charconv>
#include <cmath>
#include <deque>
#include <string_view>
#include <unordered_map>

namespace mirch::input {
using View = std::string_view;
template<class T> using Map = std::unordered_map<string, T>;

[[noreturn]] inline void fail(const string& msg, const string& code = "E_SYNTAX") {
    throw Error(code, msg);
}

inline string lower(View s) {
    string value(s);
    for (char& c : value)
        if ('A' <= c && c <= 'Z') c += 'a' - 'A';
    return value;
}

// Cards are keyed by (scope, declared name) pairs, never by a
// concatenated string: (Xtop., xleaf.junction) and
// (Xtop.Xleaf., junction) are different cards even though they
// concatenate alike. Model.name keeps the joined display form.
struct CardKey {
    string scope; // lowercased instance path, "" at the top level
    string name;  // lowercased declared name
    bool operator==(const CardKey&) const = default;
};
struct CardKeyHash {
    size_t operator()(const CardKey& key) const noexcept {
        auto hash = std::hash<string>{};
        return hash(key.scope) ^ (hash(key.name) << 1);
    }
};

struct Cursor {
    View text;
    bool in_cell = false;

    bool empty() {
        while (!text.empty() && (text.front() == ' ' || text.front() == '\r' || text.front() == '\t'))
            text.remove_prefix(1);
        return text.empty();
    }

    bool eat(char c) {
        if (empty() || text.front() != c) return false;
        text.remove_prefix(1);
        return true;
    }

    void require(char c) {
        if (!eat(c)) fail(string("expected '") + c + "'");
    }

    View word() {
        empty();
        // A function call can contain whitespace, parentheses and commas.
        if (text.starts_with('{')) {
            size_t end = text.find('}');
            if (end == View::npos || (end+1 < text.size() &&
                View(" \r\t,)").find(text[end+1]) == View::npos))
                fail("expected a complete {name} or {expression} token", in_cell ? "E_SUBCKT" : "E_PARAM");
            auto item = text.substr(0, end+1);
            text.remove_prefix(item.size());
            return item;
        }
        size_t n = 0;
        for (char c : text) {
            if (c == ' ' || c == '\r' || c == '\t' || c == '=' || c == '(' || c == ')' || c == ',')
                break;
            ++n;
        }
        auto item = text.substr(0, n);
        if (text.empty()) fail("expected a name or value before the end of the line");
        if (item.empty()) fail("expected a name or value near '" + string(text) + "'");
        text.remove_prefix(item.size());
        return item;
    }

    View name() {
        View id = word();
        for (unsigned char c : id)
            if (c < 33 || c > 126 || c == '{' || c == '}' || c == '"' || c == '\'')
                fail("invalid identifier '" + string(id) + "'");
        return id;
    }

    void finish() {
        if (!empty()) fail("unexpected '" + string(text) + "'");
    }

    // Delimited expressions must not turn a suffix into an extra value.
    View argument() {
        View token = field_value();
        if (!text.empty() && View(" \t\r,)").find(text.front()) == View::npos)
            fail("missing separator after argument '" + string(token) + "'");
        return token;
    }

    // text starts at an opening parenthesis. Return the length of that
    // one group, even if another call or operator immediately follows.
    static size_t group_length(View text) {
        size_t depth = 1;
        for (size_t i = 1; i < text.size(); ++i) {
            if (text[i] == '(') ++depth;
            else if (text[i] == ')' && --depth == 0) return i + 1;
        }
        fail("unterminated parenthesized field value '" + string(text) + "'", "E_PARAM");
    }

    string source_keyword() const {
        Cursor probe = *this;
        if (probe.empty() || probe.text.front() == '(') return {};
        auto key = lower(probe.word());
        // SIN is also a scalar function. An adjacent operator after
        // its call makes sin(x)+y unambiguously a scalar expression.
        if (key == "sin" && probe.text.starts_with('(')) {
            auto suffix = probe.text.substr(group_length(probe.text));
            if (!suffix.empty() && View("+-*/%^!<>=&|?").find(suffix.front()) != View::npos)
                return {};
        }
        return key;
    }

    // EXP is also scalar arithmetic, and .func can define AM or SFFM.
    // Prefer a valid scalar call. Only diagnose an unsupported waveform
    // when a failed source value resembles a multi-argument drive.
    auto dc_value(auto read) {
        Cursor probe = *this;
        View value = field_value();
        try {
            return read(value);
        } catch (const Error& e) {
            auto name = value.substr(0, value.find('('));
            auto key = lower(name);
            if (key != "exp" && key != "am" && key != "sffm") throw;
            probe.word();
            if (!probe.eat('(') || probe.empty() || probe.text.starts_with(')')) throw;
            probe.field_value();
            if (probe.empty() || probe.text.starts_with(')')) throw;
            // exp(x + y) can fail during evaluation. Keep that diagnosis.
            // A signed second waveform field instead fails scalar syntax.
            if (e.code != "E_SYNTAX" && View("+-*/%^!<>=&|?").find(probe.text.front()) != View::npos)
                throw;
            fail("unsupported SPICE waveform " + string(name) +
                 ". Use PULSE, PWL or SIN for a transient drive.", "E_WAVEFORM");
        }
    }

    // Whitespace and commas separate values only at depth zero. Keep
    // scanning after a balanced call: max(1,2)+1 is one PWL argument.
    // Leave an assignment '=' for structural probes of key=value, but
    // preserve comparisons inside expressions. word() still separates
    // source keywords such as pulse from their argument lists.
    View field_value() {
        if (empty()) fail("expected a field value");
        View start = text;
        if (text.front() == '\'') {
            auto end = text.find('\'', 1);
            if (end == View::npos)
                fail("unterminated quoted field value '" + string(start) + "'", "E_PARAM");
            text.remove_prefix(end + 1);
            return start.substr(0, end + 1);
        }
        if (text.front() == '{') return word();
        size_t n = 0;
        for (; n < text.size(); ++n) {
            char c = text[n];
            if (c == '(') n += group_length(text.substr(n)) - 1;
            else if (c == ')' || c == ',' || c == ' ' || c == '\r' || c == '\t') break;
            else if (c == '=') {
                if (n && View("!<>").find(text[n - 1]) != View::npos) continue;
                if (!text.substr(n).starts_with("==")) break;
                ++n;
            }
        }
        if (!n) fail("expected a name or value near '" + string(text) + "'");
        text.remove_prefix(n);
        return start.substr(0, n);
    }
};

// Logical lines refer to the original bytes unless a continuation is
// present. Keep the byte offsets in a selected library section intact.
inline View physical_line(View& tail) {
    auto head = tail.substr(0, tail.find('\n'));
    tail.remove_prefix(head.size() + (head.size() < tail.size()));
    if (head.ends_with('\r')) head.remove_suffix(1);
    return head;
}

// In legacy SPICE a whitespace-delimited dollar starts a comment on
// this physical line. Preserve quoted filenames and names such as n$1.
inline View legacy_code(View line) {
    if (line.find('$') == View::npos || line.find('\0') != View::npos) return line;
    char quote = 0;
    for (size_t i = 0; i < line.size(); ++i) {
        char c = line[i];
        if (quote) {
            if (c == quote) quote = 0;
        } else if (c == '"' || c == '\'') {
            quote = c;
        } else if (c == '$' && (i == 0 || line[i-1] == ' ' || line[i-1] == '\t')) {
            return line.substr(0, i);
        }
    }
    return line;
}

// Blank and comment lines don't break a continuation. Never look past the
// current file or selected section, even when the next file starts with '+'.
inline bool continuation(View& tail, int& number, bool legacy) {
    while (!tail.empty()) {
        Cursor next{tail};
        if (!next.empty() && next.text.front() != '\n' && next.text.front() != '*' &&
            !(legacy && next.text.front() == '$'))
            return next.text.front() == '+';
        physical_line(tail);
        ++number;
    }
    return false;
}

// N p ... n card [key=value ...]. Count positional terms before
// substitution so model names cannot be mistaken for parameter values.
inline int descriptor_pins(Cursor look) {
    int positional = 0;
    while (!look.empty()) {
        look.name();
        if (look.eat('=')) break;
        ++positional;
    }
    if (positional < 2) fail("N requires terminals followed by a model name");
    return positional - 1;
}

// Consume each key exactly once so an unknown parameter, misspelling
// or analysis mismatch can never be silently ignored.
struct Fields {
    vector<std::pair<string, View>> items;

    explicit Fields(Cursor& in, bool parens = false) {
        // Most devices take a handful of fields. Index long model cards
        // after the first few names to avoid quadratic duplicate checks.
        // Slots store index+1, so reallocation cannot dangle a name.
        constexpr size_t small = 16;
        vector<size_t> slots;
        auto index = [&](const string& key, size_t position) {
            size_t mask = slots.size() - 1;
            size_t j = std::hash<string>{}(key) & mask;
            while (slots[j]) {
                if (items[slots[j]-1].first == key) fail("duplicate field " + key, "E_DUPLICATE");
                j = (j + 1) & mask;
            }
            slots[j] = position + 1;
        };
        while (!in.empty() && !(parens && in.text.front() == ')')) {
            auto key = lower(in.name());
            if (!in.eat('=')) fail("expected '=' after field '" + key + "'");
            if (items.size() < small) {
                for (const auto& old : items)
                    if (old.first == key) fail("duplicate field " + key, "E_DUPLICATE");
            } else {
                if (2 * items.size() >= slots.size()) {
                    slots.assign(slots.empty() ? 128 : 2 * slots.size(), 0);
                    for (size_t i = 0; i < items.size(); ++i) index(items[i].first, i);
                }
                index(key, items.size());
            }
            items.emplace_back(std::move(key), in.field_value());
            if (in.eat(',') && (in.empty() || in.text.front() == ')')) fail("trailing comma");
        }
        if (parens) in.require(')');
        in.finish();
    }

    View take(View key, bool required = false) {
        for (auto& item : items) {
            if (item.first == key) return std::exchange(item.second, {});
        }
        if (required) fail("missing field " + string(key));
        return {};
    }

    void finish() const {
        for (const auto& [key, val] : items)
            if (!val.empty()) fail("unsupported field " + key, "E_FIELD");
    }
};

inline int scale_exponent(View value, View suffix, bool legacy) {
    if (!legacy && suffix == "F") {
        const string x(value.substr(0, value.size() - 1));
        fail("ambiguous F in " + string(value) + ". Write " + x +
             " for base units (farads on a capacitor) or " + x +
             "f for femto (10^-15)", "E_SCALE");
    }
    if (!legacy && suffix == "M")
        fail("ambiguous M in " + string(value) + ". Use m for milli or Meg for mega", "E_SCALE");
    static constexpr std::pair<View, int> scales[] = {
        {"f", -15}, {"p", -12}, {"n", -9}, {"u", -6}, {"m", -3},
        {"k", 3}, {"meg", 6}, {"g", 9}, {"t", 12}
    };
    auto scale = lower(suffix);
    for (auto [s, exponent] : scales) if (s == scale) return exponent;
    string message = "invalid scale '" + string(suffix) + "' in " + string(value);
    if (scale.size() == 2 && scale[0] == scale[1] && View("fpnumkgt").find(scale[0]) != View::npos) {
        message += " at character " + std::to_string(value.size());
        // Dropping one character must never suggest an ambiguous native
        // spelling. Keep both possible magnitudes visible.
        if (!legacy && suffix.front() == 'M')
            message += ". Use m for milli or Meg for mega";
        else if (!legacy && suffix.front() == 'F')
            message += ". Omit the suffix for base units or use f for femto";
        else
            message += ". Did you mean " + string(value.substr(0, value.size() - 1)) + "?";
    }
    // Offer a spelling only for a real decimal plus a known SI unit.
    // A checked mega prefix needs Meg in SPICE, never M (legacy milli).
    for (View unit : {"V","A","s","Hz","Ohm","F","H","W","J","K","C","S"}) {
        if (!suffix.ends_with(unit)) continue;
        auto prefix = suffix.substr(0,suffix.size()-unit.size());
        if (!prefix.empty() && (prefix.size()!=1 || View("fpnumkMGT").find(prefix)==View::npos))
            continue;
        auto number = value.substr(0,value.size()-suffix.size());
        double x;
        auto end = number.data()+number.size();
        auto [pos,ec] = std::from_chars(number.data()+number.starts_with('+'),end,x);
        if (ec == std::errc() && pos == end && std::isfinite(x)) {
            if (prefix == "M")
                message += ". Use " + string(number) + "Meg for mega or " + string(number) + "m for milli.";
            else if (!message.ends_with('?'))
                message += ". Write " + string(number) + string(prefix) + " in .cir if you mean " + string(value) + ".";
            message += " Use .mi for checked units.";
        }
        break;
    }
    fail(message, "E_SCALE");
}

inline double literal(View value, bool legacy, string* decimal = nullptr) {
    View token = value;
    auto invalid = [&] {
        fail("expected a finite numeric literal, got '" + string(value) + "'", "E_NUMBER");
    };
    if (token.starts_with('+')) {
        token.remove_prefix(1);
        if (token.starts_with('-')) invalid();
    }
    if (token.empty()) invalid();
    size_t n = token.size();
    while (n && (('a' <= token[n-1] && token[n-1] <= 'z')
              || ('A' <= token[n-1] && token[n-1] <= 'Z'))) --n;
    if (!n) invalid();
    string shifted;
    if (n < token.size()) {
        // Apply the scale in decimal before the one rounding to double.
        // A product like 1000 * 1e-9 rounds above 1e-6 and would exclude
        // an at=1000n sample from a closed window ending at 1u.
        int shift = scale_exponent(value, token.substr(n), legacy);
        View number = token.substr(0, n);
        auto e = number.find_first_of("eE");
        int exponent = 0;
        if (e != View::npos) {
            View digits = number.substr(e + 1);
            if (digits.starts_with('+')) {
                digits.remove_prefix(1);
                if (digits.starts_with('-')) invalid();
            }
            auto end = digits.data() + digits.size();
            auto [pos, ec] = std::from_chars(digits.data(), end, exponent);
            if (ec != std::errc() || pos != end) invalid();
        }
        shifted = number.substr(0, e);
        shifted += "e";
        shifted += std::to_string(static_cast<long long>(exponent) + shift);
        token = shifted;
    }
    double x;
    auto end = token.data() + token.size();
    auto [pos, ec] = std::from_chars(token.data(), end, x);
    if (ec != std::errc() || pos != end || !std::isfinite(x)) invalid();
    if (decimal) *decimal = token;
    return x;
}

inline double positive(double x, View field) {
    if (!(x > 0)) fail(string(field) + " must be positive", "E_RANGE");
    return x;
}

inline int count(double x, View field) {
    if (x < 1 || x > std::numeric_limits<int>::max() || x != std::floor(x))
        fail(string(field) + " must be a positive integer", "E_RANGE");
    return static_cast<int>(x);
}

struct File {
    string path, contents, parent;
    bool native_root = false;
};
struct Line {
    const File* file;
    int line;
    View text;
    View scope{}; // Dot-terminated instance path, empty at the top level

    string origin() const {
        auto location = file->path + ":" + std::to_string(line);
        if (!scope.empty()) location += " in " + string(scope.substr(0, scope.size() - 1));
        return location;
    }

    template<class F> void parse(F f) const {
        Cursor in{text};
        try {
            f(in);
            in.finish();
        } catch (const Error& e) {
            string message = origin() + " " + e.what() + file->parent;
            // Line one really is a device in native decks. Never change the
            // dialect on failure, or recommend skipping a numbered device.
            if (line == 1 && file->native_root && scope.empty() && !text.starts_with('.') &&
                text.substr(0,text.find_first_of(" \t")).find_first_of("0123456789") == View::npos &&
                text.find_first_of("=(){}") == View::npos && text.find(" 0 ") == View::npos &&
                !text.ends_with(" 0") &&
                (e.code == "E_SYNTAX" || e.code == "E_NUMBER" || e.code == "E_DEVICE" ||
                 e.code == "E_SUBCKT" || e.code == "E_MODEL"))
                message += ". If line 1 is a SPICE title, prefix it with * or use --legacy to skip it.";
            throw Error(e.code, message);
        }
    }
};

} // namespace mirch::input
