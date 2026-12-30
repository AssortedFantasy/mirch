#include "error.hpp"
#include "touchstone.hpp"

#include <cassert>
#include <cmath>
#include <locale>
#include <sstream>

using namespace mirch;

struct Comma : std::numpunct<char> {
    char do_decimal_point() const override { return ','; }
    char do_thousands_sep() const override { return '.'; }
    string do_grouping() const override { return "\3"; }
};

static void reject(const Vec& z, const Vec& f, const vector<vector<Phasor>>& s) {
    try {
        touchstone(z, f, s);
        assert(false);
    } catch (const Error& e) {
        assert(e.code == "E_TOUCHSTONE");
    }
}

static Touchstone read(const string& text, const string& path = "fixture.s2p") {
    std::istringstream input(text);
    return read_touchstone(input,path);
}

static void import_checks() {
    // Rounding the first decimal to long double and then to double can
    // move it to the next bin. Keep samples distinct in either unit.
    double f = 3320989198.220927;
    Vec hz{f,std::nextafter(f,infinity)};
    assert(read(touchstone({50},hz,{{0},{.5}})).hz == hz);
    assert(read("# GHz S RI\r! line\r3.320989198220927 0 0\r","x.s1p").hz[0] == f);
    auto packed = read("[Version] 2.1\n# MHz S RI\n[Number of Ports] 1\n"
                       "[Number of Frequencies] 2\n[Network Data]\n"
                       "1e-2 0 0 2e+1 .5\n0\n[End]");
    assert(packed.hz == Vec({1e4,2e7}) && packed.samples[1][0] == .5);

    // Explicit phase order in degrees. 1.1 independently normalizes ports.
    auto v1 = read("! before\n# R 50 75 ! GHz S MA by default\r\n"
                   "0  0 0  .25 -180  .5 90  0 0\n"
                   "2  0 0  .25 +180  .5 -90 0 0\n","FIXTURE.S2P");
    assert(v1.ohms == Vec({50,75}));
    assert(v1.hz == Vec({0,2e9}));
    assert(v1.samples[0] == vector<Phasor>({0,{0,.5},-.25,0}));
    assert(v1.at(1e9) == vector<Phasor>({0,0,-.25,0}));
    assert(v1.at(2e9) == v1.samples[1]);

    // Wrapping can vary by frequency, but preserves the 1.x pair order.
    auto wrapped = read("# R 50 75\n0 0 0 .25 -180 ! forward\n .5 90 0 0\n"
                        "2 0 0\n .25 +180\n ! reverse\n .5 -90 0 0\n");
    assert(wrapped.hz == v1.hz && wrapped.samples == v1.samples);

    auto v2 = read("[Version] 2.1\n# MHz s dB R 25\n[Number of Ports] 2\n"
                   "[Two-Port Data Order] 12_21\n[Number of Frequencies] 1\n"
                   "[Reference] 80\n 60\n[Network Data]\n"
                   "2.0e-3\n-20 0 -20 90\n-40 -90 -20 180\n[End]\n","t.ts");
    assert(v2.ohms == Vec({80,60}));
    assert(v2.hz == Vec({2000}));
    const vector<Phasor> target{.1,{0,.1},{0,-.01},-.1};
    for (int i=0; i<4; ++i) assert(std::abs(v2.samples[0][i]-target[i])<1e-16);

    // Triangular matrices are symmetric under transpose, not conjugation.
    auto upper = read("[Version] 2.0\n# kHz S RI\n[Number of Ports] 3\n"
                      "[Number of Frequencies] 1\n[Matrix Format] Upper\n"
                      "[Network Data]\n+1 .1 0 0 .2 .3 0\n .4 0 0 -.1\n .1 0\n[End]");
    assert(upper.hz == Vec({1000}));
    assert(upper.samples[0] == vector<Phasor>({.1,{0,.2},.3,{0,.2},.4,{0,-.1},.3,{0,-.1},.1}));
    auto lower = read("[Version] 2.0\n# kHz S RI\n[Number of Ports] 3\n"
                      "[Number of Frequencies] 1\n[Matrix Format] Lower\n"
                      "[Network Data]\n+1 .1 0 0 .2 .4 0 .3 0 0 -.1 .1 0\n[End]");
    assert(upper.samples == lower.samples);
    assert(read(touchstone(upper.ohms,upper.hz,upper.samples)).samples == upper.samples);

    auto bad = [](const string& text, const string& code = "E_TOUCHSTONE") {
        try {
            read(text);
            assert(false);
        } catch (const Error& e) {
            assert(e.code == code && string(e.what()).starts_with("fixture.s2p:"));
        }
    };
    bad("# Hz S RI\n1 0 0 .1\n0 .5 0 0 0\n"); // split pair
    bad("# Hz S RI\n1 0 0 .1 0\n .5 0\n");     // truncated continuation
    bad("# Hz S RI\n1 0 0 .1 0\n2 0 0 .1 0 0 0 0 0\n"); // next frequency
    bad("# Hz S RI\n2 0 0 .1 0 0 0 0 0\n1 .1 .2 30 .1\n"); // noise
    bad("# Hz S RI\n1 0 0 .1 0 0 0 0 0\n2 .1 .2 30 .1\n3 .2 .2 30 .1\n");
    // Each column returns only 72% power. Coherent drives return 144%.
    bad("# Hz S RI\n1 .6 0 0 .6 .6 0 0 .6\n", "E_TOUCHSTONE_PASSIVITY");
    bad("# Hz S RI\n0 0 0 1.02 0 1.02 0 0 0\n", "E_TOUCHSTONE_PASSIVITY");
    // Equal modulus, with a relative sign providing isolation, is passive.
    read("# Hz S RI\n1 .6 0 0 .6 .6 0 0 -.6\n");
    for (string row : {"# Hz S RI R 0", "# Hz S Y", "# Hz S RI MA", "# Hz S RI R -1",
                       "# Hz S RI\n1 0 0 .1 0 0 0 0 0 0", "# Hz S RI\n1 0 0 .1 0 0 0",
                       "# Hz S RI\n1 0 0 .1 0 0 0 nan 0", "#\n1 0 0 -.1 0 0 0 0 0",
                       "# Hz S RI\n1 0 0 .1 0 0 0 0 0\n1 0 0 .1 0 0 0 0 0",
                       "# Hz S RI\n2 0 0 .1 0 0 0 0 0\n1 0 0 .1 0 0 0 0 0"})
        bad(row);
    const string head = "[Version] 2.0\n# Hz S RI\n[Number of Ports] 2\n[Number of Frequencies] 1\n";
    const string order = "[Two-Port Data Order] 21_12\n";
    const string body = "[Network Data]\n1 0 0 .5 0 0 0 0 0\n";
    bad(head + body + "[End]");
    bad(head + order + body);
    bad(head + order + "[Mixed-Mode Order] S1 S2\n" + body + "[End]");
    bad(head + order + "[Reference] 50\n" + body + "[End]");
    bad(head + order + body + "[End]\n99");
    bad(head + order + body + "2 0 0 0 0 0 0 0 0\n[End]");
    for (double f : {-1., 2.1e9, infinity}) {
        try {
            v1.at(f);
            assert(false);
        } catch (const Error& e) {
            assert(e.code == "E_TOUCHSTONE_RANGE");
        }
    }
}

int main() {
    import_checks();
    // Gain from 1 to 2, small leakage in reverse. Reciprocal fixtures
    // cannot catch a swap of the off-diagonal pairs.
    const vector<Phasor> amp{{.25,-.5}, {.125,0}, {0,-2}, {-.25,.125}};
    auto original = std::locale::global(std::locale(std::locale::classic(), new Comma));
    auto file = touchstone({50,75}, {1000}, {amp});
    std::locale::global(original);
    assert(file == "[Version] 2.0\n# Hz S RI R 50\n[Number of Ports] 2\n"
                   "[Two-Port Data Order] 21_12\n[Number of Frequencies] 1\n"
                   "[Reference] 50 75\n[Matrix Format] Full\n[Network Data]\n"
                   "1000 0.25 -0.5 0 -2 0.125 0 -0.25 0.125\n[End]\n");

    auto three = touchstone({20,40,80}, {1,2}, {{1,2,3,4,5,6,7,8,9}, {9,8,7,6,5,4,3,2,1}});
    assert(three.find("[Two-Port") == string::npos);
    assert(three.ends_with("[Number of Frequencies] 2\n[Reference] 20 40 80\n"
                           "[Matrix Format] Full\n[Network Data]\n"
                           "1 1 0 2 0 3 0\n 4 0 5 0 6 0\n 7 0 8 0 9 0\n"
                           "2 9 0 8 0 7 0\n 6 0 5 0 4 0\n 3 0 2 0 1 0\n[End]\n"));

    // Rounding adjacent points together would invalidate the file.
    double a = std::nextafter(1., 2.), b = std::nextafter(a, 2.);
    auto one = touchstone({31.5}, {a,b}, {{{a,-b}}, {{b,-a}}});
    assert(one.starts_with("[Version] 2.0\n# Hz S RI R 31.5\n[Number of Ports] 1\n[Number of Frequencies] 2\n"));
    const string start = "[Network Data]\n";
    assert(one.find(start) != string::npos);
    std::istringstream values(one.substr(one.find(start) + start.size()));
    for (double expected : {a,a,-b,b,b,-a}) {
        double value;
        assert(values >> value && value == expected);
    }

    double nan = std::numeric_limits<double>::quiet_NaN();
    reject({}, {1}, {{}});
    reject({50}, {}, {});
    reject({50}, {1}, {});
    reject({50,75}, {1,2}, {amp,{0,0,0}});
    reject({50}, {1,1}, {{0},{0}});
    reject({50}, {2,1}, {{0},{0}});
    for (double bad : {-1., nan, infinity}) {
        reject({bad}, {1}, {{0}});
        reject({50}, {bad}, {{0}});
    }
    reject({0}, {1}, {{0}});
    reject({50}, {1}, {{{infinity,0}}});
    reject({50}, {1,2}, {{0}, {{0,nan}}});
}
