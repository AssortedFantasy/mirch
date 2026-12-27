// Reduce one ngspice binary trace in a streaming pass, without a Python loop
// over all accepted points. The script separately verifies the watched names.
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
struct Node {
    std::string name;
    double start, prev, sign;
    double peak = 0, at = 0, first = -1, back = -1;
    void observe(double v, double t, double left) {
        if (!std::isfinite(v)) throw std::runtime_error("nonfinite voltage");
        if (left < 0) {
            start = prev = v;
            sign = v < .9 ? 1 : -1;
        }
        double excursion = sign*(v-start);
        if (excursion > peak) {
            peak = excursion;
            at = t;
        }
        if (first < 0 && sign*(v-.9) >= 0)
            first = left + (t-left)*(.9-prev)/(v-prev);
        if (first >= 0 && back < 0 && sign*(v-.9) < 0)
            back = left + (t-left)*(.9-prev)/(v-prev);
        prev = v;
    }
};

void run(std::istream& in) {
    std::string line;
    int n = 0, m = 0;
    while (std::getline(in,line)) {
        if (line.starts_with("No. Variables:")) n = std::stoi(line.substr(14));
        if (line.starts_with("No. Points:")) m = std::stoi(line.substr(11));
        if (line.starts_with("Variables:")) break;
    }
    if (n < 2 || m < 2) throw std::runtime_error("missing samples");
    std::vector<Node> nodes(n);
    for (int i = 0; i < n; ++i) {
        std::getline(in,line);
        std::istringstream def(line);
        int id;
        std::string tag;
        if (!(def >> id >> tag) || id != i || (i == 0 ? tag != "time" : !tag.starts_with("v(")))
            throw std::runtime_error("unknown output column");
        if (i) nodes[i].name = tag.substr(2, tag.size()-3);
    }
    std::getline(in,line);
    if (line != "Binary:" || sizeof(double) != 8) throw std::runtime_error("expected real binary64 trace");
    std::vector<double> data(n);
    double left = -1;
    for (int j = 0; j < m; ++j) {
        in.read(reinterpret_cast<char*>(data.data()), n*sizeof(double));
        if (!in || !(data[0] > left) || (j == 0 && data[0] != 0)) throw std::runtime_error("invalid row");
        for (int i = 1; i < n; ++i) nodes[i].observe(data[i],data[0],left);
        left = data[0];
    }
    if (std::abs(left - 700e-12) > 1e-18 || in.peek() != EOF)
        throw std::runtime_error("incomplete or extended analysis");
    std::cout << std::setprecision(17);
    for (int i = 1; i < n; ++i) {
        auto& z = nodes[i];
        std::cout << z.name << ' ' << z.peak << ' ' << z.at << ' ' << z.first << ' ' << z.back << '\n';
    }
}
}

int main(int argc, char** argv) {
    if (argc != 2) return 2;
    std::ifstream in(argv[1], std::ios::binary);
    try { run(in); }
    catch (const std::exception& e) { std::cerr << e.what() << '\n'; return 1; }
}
