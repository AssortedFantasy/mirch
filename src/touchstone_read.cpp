#include "touchstone.hpp"
#include "error.hpp"
#include "line_phasor.hpp"

#include <algorithm>
#include <charconv>
#include <cmath>
#include <iomanip>
#include <sstream>
#include <string_view>

namespace mirch {
namespace {
using Text = std::string_view;

[[noreturn]] void invalid(const string& reason) {
    throw Error("E_TOUCHSTONE", reason);
}

string show(double x) {
    std::ostringstream out;
    out << std::setprecision(17) << x;
    return out.str();
}

// Strictly positive pivots of limit² I - S* S test every coherent
// incident vector, including unequal references and nonreciprocal data.
// The small slack admits lossless data rounded to binary64. Neither the
// test nor a failure changes a single input coefficient.
bool below_gain_limit(const vector<Phasor>& s, size_t n, double tolerance) {
    using Z = std::complex<long double>;
    const long double limit = 1.L + tolerance;
    vector<Z> l(n*n);
    for (size_t i=0; i<n; ++i) {
        for (size_t j=0; j<=i; ++j) {
            Z a = i == j ? limit*limit : 0;
            for (size_t k=0; k<n; ++k) a -= std::conj(Z(s[k*n+i]))*Z(s[k*n+j]);
            for (size_t k=0; k<j; ++k) a -= l[i*n+k]*std::conj(l[j*n+k]);
            if (i != j) {
                l[i*n+j] = a/l[j*n+j].real();
            } else if (a.real() > 0) {
                l[i*n+i] = std::sqrt(a.real());
            } else return false;
        }
    }
    return true;
}

void lowercase(string& s) {
    for (char& c : s) if ('A' <= c && c <= 'Z') c += 'a'-'A';
}

Text trim(Text s) {
    constexpr auto blank = " \t\r";
    size_t begin = s.find_first_not_of(blank);
    if (begin == Text::npos) return {};
    return s.substr(begin,s.find_last_not_of(blank)-begin+1);
}

Text pop(Text& line) {
    Text word = line.substr(0,line.find_first_of(" \t\r"));
    line = trim(line.substr(word.size()));
    return word;
}

template<class T = double>
T number(Text token) {
    T x{};
    if (token.starts_with('+')) {
        token.remove_prefix(1);
        if (token.empty() || token.starts_with('-')) invalid("Expected a number.");
    }
    if (token.empty()) invalid("Missing number.");
    auto [end,ec] = std::from_chars(token.data(),token.data()+token.size(),x);
    if (ec != std::errc{} || end != token.data()+token.size() || !std::isfinite(x))
        invalid("Expected a finite number, got " + string(token) + ".");
    return x;
}

double ohms(Text value) {
    double z = number(value);
    if (!(z > 0 && std::isfinite(1/z))) invalid("Expected a positive, finite reference resistance.");
    return z;
}

size_t ports(size_t n) {
    if (!n || n > size_t(std::numeric_limits<int>::max()/2) ||
        n > vector<Phasor>{}.max_size()/n) invalid("Invalid port count.");
    return n;
}

size_t extension(const string& path) {
    auto dot = path.rfind('.');
    auto suffix = dot == string::npos ? string{} : path.substr(dot);
    lowercase(suffix);
    if (suffix.size() < 4 || !suffix.starts_with(".s") || !suffix.ends_with('p'))
        invalid("Use a .sNp extension for Touchstone 1.x, for example .s2p.");
    return ports(number<size_t>(Text(suffix).substr(2,suffix.size()-3)));
}

// Touchstone 1.x and 2.x, single-ended S only. Parse records incrementally
// so a count in a malformed header never causes an n² allocation.
struct Reader {
    Touchstone data;
    size_t n = 0, count = 0;
    bool version = false, option = false, network = false, end = false;
    bool reference = false, order = false, matrix = false;
    bool swap_two = true, reading_reference = false;
    enum class Layout { Full, Lower, Upper } layout = Layout::Full;
    enum class Format { MA, RI, DB } format = Format::MA;
    int unit_power = 9;
    double z = 50;
    Vec fields;

    void options(Text line) {
        bool unit = false, kind = false, fmt = false, resistance = false;
        while (!line.empty()) {
            Text word = pop(line);
            if (word == "hz" || word == "khz" || word == "mhz" || word == "ghz") {
                if (unit) invalid("Duplicate frequency unit.");
                unit = true;
                unit_power = word == "hz" ? 0 : word == "khz" ? 3 : word == "mhz" ? 6 : 9;
            } else if (word == "s" && !kind) {
                kind = true;
            } else if (!fmt && (word == "ma" || word == "ri" || word == "db")) {
                fmt = true;
                format = word == "ma" ? Format::MA : word == "ri" ? Format::RI : Format::DB;
            } else if (!resistance && word == "r") {
                resistance = true;
                z = ohms(pop(line));
                // Touchstone 1.1 puts independent references last on this line.
                if (!version && !line.empty() && line.find_first_of("0123456789.+-") == 0) {
                    data.ohms.push_back(z);
                    while (!line.empty()) data.ohms.push_back(ohms(pop(line)));
                    if (data.ohms.size() != n) invalid("Supply one reference per port.");
                }
            } else invalid("Unknown or repeated option " + string(word) + ". Use S with RI, MA or DB.");
        }
    }

    void references(Text line) {
        while (!line.empty()) {
            if (data.ohms.size() == n) invalid("Too many [Reference] values.");
            data.ohms.push_back(ohms(pop(line)));
        }
        reading_reference = data.ohms.size() != n;
    }

    void keyword(Text line) {
        auto close = line.find(']');
        if (close == Text::npos) invalid("Missing ] in keyword.");
        Text key = line.substr(0,close+1);
        Text arg = trim(line.substr(close+1));
        if (key == "[version]" && !version && !option) {
            if (arg != "2.0" && arg != "2.1") invalid("Expected Touchstone 2.0 or 2.1.");
            version = true;
        } else if (key == "[end]" && network && version && arg.empty()) {
            end = true;
        } else if (!version || !option || network) {
            invalid("Unexpected or unsupported keyword " + string(key) + ".");
        } else if (key == "[number of ports]" && !n) {
            n = ports(number<size_t>(arg));
        } else if (!n) {
            invalid("Expected [Number of Ports].");
        } else if (key == "[number of frequencies]" && !count) {
            count = number<size_t>(arg);
            if (!count) invalid("Expected at least one frequency.");
        } else if (key == "[two-port data order]" && n == 2 && !order) {
            if (arg != "21_12" && arg != "12_21") invalid("Expected 21_12 or 12_21.");
            order = true;
            swap_two = arg == "21_12";
        } else if (key == "[matrix format]" && !matrix) {
            matrix = true;
            if (arg == "lower") layout = Layout::Lower;
            else if (arg == "upper") layout = Layout::Upper;
            else if (arg != "full") invalid("Expected Full, Lower or Upper.");
        } else if (key == "[reference]" && !reference) {
            reference = true;
            references(arg);
        } else if (key == "[network data]" && arg.empty()) {
            if (n == 2 && !order) invalid("Missing [Two-Port Data Order].");
            if (!count) invalid("Missing [Number of Frequencies].");
            network = true;
        } else invalid("Unsupported, out-of-order or repeated keyword " + string(key) + ".");
    }

    Phasor decode(double a, double b) const {
        if (format == Format::RI) return {a,b};
        if (format == Format::DB) {
            a = std::pow(10.,a/20);
            if (!a || !std::isfinite(a)) invalid("dB magnitude outside floating-point range.");
        }
        if (a < 0) invalid("Expected a nonnegative magnitude.");
        // Preserve exact multiples of 90 degrees, including a perfect short.
        int quarter;
        double delta = std::remquo(b,90.,&quarter);
        return a * quarter_phasor(quarter,delta * (std::numbers::pi/180));
    }

    double frequency(Text token) const {
        // Apply the SI exponent before rounding. Parsing through long
        // double first can collapse adjacent binary64 frequencies.
        if (!unit_power) return number(token);
        auto e = token.find('e');
        long power = e == Text::npos ? 0 : number<int>(token.substr(e+1));
        return number(string(token.substr(0,e)) + "e" + std::to_string(power+unit_power));
    }

    void record(Text line) {
        size_t width = layout == Layout::Full ? 2*n*n : n*(n+1);
        while (!line.empty()) {
            if (data.hz.size() == data.samples.size()) {
                double f = frequency(pop(line));
                if (f < 0 || (!data.hz.empty() && f <= data.hz.back()))
                    invalid("Expected nonnegative, strictly increasing frequencies. Noise data is unsupported.");
                data.hz.push_back(f);
            }
            while (!line.empty() && fields.size() < width)
                fields.push_back(number(pop(line)));
            // Version 2 counts fields regardless of line breaks. Version 1
            // starts each frequency on a new line, with no split pairs.
            // Also accept wrapped 1.x two-ports. Each continuation has
            // an even field count, so a five-field noise row cannot fit.
            if (!version) {
                if (!line.empty())
                    invalid("Extra fields in Touchstone 1.x record. Start each frequency on a new line.");
                if (fields.size()%2 || (n <= 2 && fields.empty()))
                    invalid("Expected complete S parameter pairs on each Touchstone 1.x data line.");
            }
            if (fields.size() == width) finish_matrix();
        }
    }

    void finish_matrix() {
        auto& s = data.samples.emplace_back(n*n);
        size_t k = 0;
        for (size_t i=0; i<n; ++i) {
            for (size_t j=0; j<n; ++j) {
                if ((layout == Layout::Lower && j > i) || (layout == Layout::Upper && j < i)) continue;
                s[i*n+j] = decode(fields[k],fields[k+1]);
                if (layout != Layout::Full) s[j*n+i] = s[i*n+j];
                k += 2;
            }
        }
        if (layout == Layout::Full && n == 2 && swap_two) std::swap(s[1],s[2]);
        if (!below_gain_limit(s,n,Touchstone::gain_tolerance)) {
            ++data.samples_over_default;
            auto tol = data.allowed_excess;
            if (tol && (*tol == Touchstone::gain_tolerance || !below_gain_limit(s,n,*tol)))
                throw Error("E_TOUCHSTONE_PASSIVITY", "At " + show(data.hz.back()) +
                            " Hz, S fails the coherent power check (wave gain limit 1 + " +
                            (*tol == Touchstone::gain_tolerance ? "1e-12" : show(*tol)) +
                            "). Check references and precision. For measured ripple use "
                            "--passivity-tol EPS, or --network-active for an active device.");
        }
        fields.clear();
    }

    void read(Text line, const string& path) {
        if (line.empty()) return;
        if (end) invalid("Unexpected data after [End].");
        if (reading_reference) references(line);
        else if (line.front() == '[') keyword(line);
        else if (line.front() == '#' && !option) {
            option = true;
            if (!version) {
                n = extension(path);
                network = true;
            }
            options(trim(line.substr(1)));
        } else if (!option) invalid("Missing # option line.");
        else if (!network) invalid("Expected [Network Data].");
        else record(line);
    }

    Touchstone finish() {
        if (data.hz.size() != data.samples.size()) invalid("Truncated S matrix.");
        if (!option || !network || data.samples.empty()) invalid("Missing network data.");
        if (version && !end) invalid("Missing [End].");
        if (version && count != data.hz.size()) invalid("Frequency count disagrees with [Number of Frequencies].");
        if (data.ohms.empty()) data.ohms.assign(n,z);
        return std::move(data);
    }
};
} // namespace

Touchstone read_touchstone(std::istream& in, const string& path, std::optional<double> allowed_excess) {
    Reader reader;
    if (allowed_excess && !(*allowed_excess >= Touchstone::gain_tolerance && std::isfinite(*allowed_excess)))
        throw Error("E_OPTION","Expected a finite wave gain tolerance of at least 1e-12.");
    reader.data.allowed_excess = allowed_excess;
    size_t row = 0;
    try {
        for (string line; std::getline(in,line);) {
            lowercase(line);
            Text rest(line);
            for (;;) {
                ++row;
                auto cr = rest.find('\r');
                auto item = rest.substr(0,cr);
                reader.read(trim(item.substr(0,item.find('!'))),path);
                if (cr == Text::npos || cr+1 == rest.size()) break;
                rest.remove_prefix(cr+1);
            }
        }
        if (!in.eof() || in.bad()) invalid("Could not read Touchstone file.");
        return reader.finish();
    } catch (const Error& e) {
        throw Error(e.code,path + ":" + std::to_string(row) + ": " + e.what());
    }
}

vector<Phasor> Touchstone::at(double frequency, const Vec& delays) const {
    if (hz.empty()) invalid("Missing network data.");
    if (!delays.empty() && (delays.size() != ohms.size() ||
        std::any_of(delays.begin(),delays.end(),[](double t){return !(t >= 0 && std::isfinite(t));})))
        invalid("Expected one finite, nonnegative delay per port.");
    auto next = std::lower_bound(hz.begin(),hz.end(),frequency);
    if (next != hz.end() && frequency == *next) return samples[next-hz.begin()];
    if (next == hz.end() || next == hz.begin() || !std::isfinite(frequency))
        throw Error("E_TOUCHSTONE_RANGE", show(frequency) + " Hz is outside [" +
                    show(hz.front()) + ", " + show(hz.back()) + "] Hz. No extrapolation.");
    size_t i = next-hz.begin();
    // A convex combination of contractions remains a contraction. Never
    // interpolate magnitude and wrapped phase independently.
    double t = (frequency-hz[i-1])/(hz[i]-hz[i-1]);
    auto s = samples[i-1];
    auto checked = [](Phasor z) {
        if (!std::isfinite(z.real()) || !std::isfinite(z.imag()))
            throw Error("E_TOUCHSTONE_RANGE","Interpolated wave outside floating-point range.");
        return z;
    };
    if (delays.empty()) {
        for (size_t j=0; j<s.size(); ++j) s[j] = checked((1-t)*s[j] + t*samples[i][j]);
        return s;
    }

    // D S D is also a contraction for diagonal unitary D. Form D for
    // each endpoint relative to the target plane. Reducing both phases
    // before subtraction retains small detuning even at large f * delay.
    auto phase = [&](double f) {
        vector<Phasor> d;
        for (double delay : delays) {
            auto turns = flight_turns(f,delay)-flight_turns(frequency,delay);
            int quarter = int(std::round(4*turns));
            double rem = 2*std::numbers::pi_v<long double>*(turns-.25L*quarter);
            d.push_back(quarter_phasor(quarter,rem));
        }
        return d;
    };
    auto left = phase(hz[i-1]), right = phase(hz[i]);
    size_t n = delays.size();
    for (size_t r=0; r<n; ++r)
        for (size_t c=0; c<n; ++c) {
            size_t j = r*n+c;
            s[j] = checked((1-t)*s[j]*(left[r]*left[c]) + t*samples[i][j]*(right[r]*right[c]));
        }
    return s;
}
} // namespace mirch
