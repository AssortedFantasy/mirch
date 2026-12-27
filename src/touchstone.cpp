#include "touchstone.hpp"
#include "error.hpp"

#include <charconv>
#include <cmath>

namespace mirch {
string touchstone(const Vec& ohms, const Vec& hz, const vector<vector<Phasor>>& samples) {
    const size_t n = ohms.size();
    if (!n || n > std::numeric_limits<size_t>::max() / n)
        throw Error("E_TOUCHSTONE", "Expected a nonempty representable port matrix");
    if (hz.empty() || hz.size() != samples.size())
        throw Error("E_TOUCHSTONE", "Supply one S matrix per frequency and at least one frequency");
    for (double z : ohms)
        if (!(z > 0 && std::isfinite(z)))
            throw Error("E_TOUCHSTONE", "Reference resistances must be positive and finite");

    string out = "[Version] 2.0\n# Hz S RI R ";
    // Preserve distinct adjacent frequencies. Use a decimal point even
    // when the caller's locale uses a comma.
    auto number = [&](double x) {
        char buf[32];
        auto [end,ec] = std::to_chars(buf,buf+sizeof buf,x);
        if (ec != std::errc{}) throw Error("E_TOUCHSTONE", "Could not format a numeric field");
        out.append(buf,end);
    };
    number(ohms.front());
    out += "\n[Number of Ports] " + std::to_string(n) + '\n';
    if (n == 2) out += "[Two-Port Data Order] 21_12\n";
    out += "[Number of Frequencies] " + std::to_string(hz.size()) + "\n[Reference]";
    for (double z : ohms) {
        out += ' ';
        number(z);
    }
    out += "\n[Matrix Format] Full\n[Network Data]\n";
    for (size_t i = 0; i < hz.size(); ++i) {
        if (!std::isfinite(hz[i]) || hz[i] < 0 || (i && hz[i] <= hz[i-1]))
            throw Error("E_TOUCHSTONE", "Use finite, nonnegative frequencies in strictly increasing order");
        if (samples[i].size() != n*n)
            throw Error("E_TOUCHSTONE", "Expected a full square S matrix at point " + std::to_string(i+1));
        number(hz[i]);
        // Two ports use the traditional S11 S21 S12 S22 convention.
        // Larger matrices start a new line for each receiver.
        for (size_t row = 0; row < n; ++row) {
            if (n > 2 && row) out += '\n';
            for (size_t col = 0; col < n; ++col) {
                auto v = samples[i][n == 2 ? col*n + row : row*n + col];
                if (!std::isfinite(v.real()) || !std::isfinite(v.imag()))
                    throw Error("E_TOUCHSTONE", "Nonfinite S parameter at point " + std::to_string(i+1));
                out += ' ';
                number(v.real());
                out += ' ';
                number(v.imag());
            }
        }
        out += '\n';
    }
    out += "[End]\n";
    return out;
}
} // namespace mirch
