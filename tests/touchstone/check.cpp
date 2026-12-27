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

int main() {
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
