#include "linear.hpp"
#include <algorithm>

#include <chrono>
#include <cmath>
#include <iostream>
#include <numeric>
#include <random>

using namespace mirch;

int main(int argc, char** argv) try {
    int w = argc > 1 ? std::stoi(argv[1]) : 64;
    int h = argc > 2 ? std::stoi(argv[2]) : w;
    if (w <= 0 || h <= 0 || w > 10000000 / h) throw std::invalid_argument("invalid mesh size");
    int n = w * h;
    Stats stats;
    Linear solver;
    Entries a;
    a.reserve(5*n);
    int center = 0;
    // Unit resistors between neighbors, one unit shunt and 1 A injection
    // per node. Manufacturing the RHS gives exactly 1 V at every node.
    for (int i = 0; i < n; ++i) {
        if (i == (h/2)*w+w/2) center = int(a.size());
        a.push_back({i,i,1.0+(i>=w)+(i<n-w)+(i%w!=0)+(i%w!=w-1)});
        if (i >= w) a.push_back({i,i-w,-1});
        if (i < n-w) a.push_back({i,i+w,-1});
        if (i%w) a.push_back({i,i-1,-1});
        if (i%w != w-1) a.push_back({i,i+1,-1});
    }
    if (argc > 3) {
        vector<int> perm(n);
        std::iota(perm.begin(), perm.end(), 0);
        std::shuffle(perm.begin(), perm.end(), std::mt19937(std::stoi(argv[3])));
        for (auto& e : a) {
            e.row = perm[e.row];
            e.col = perm[e.col];
        }
    }
    Vec b(n,1);
    auto run = [&] {
        auto start = std::chrono::steady_clock::now();
        solver.solve(a, b, stats);
        auto elapsed = std::chrono::steady_clock::now() - start;
        for (int i = 0; i < n; ++i)
            if (!(std::abs(b[i] - 1) <= 1e-11))
                throw std::runtime_error("wrong voltage at " + std::to_string(i));
        return std::chrono::duration<double,std::milli>(elapsed).count();
    };
    double initial = run();
    a[center].value += 0.5;
    b.assign(n,1);
    b[a[center].row] += 0.5;
    double edited = run();
    if (argc > 1)
        std::cout << "initial_ms=" << initial << " edited_ms=" << edited
                  << " worst_backward_error=" << stats.worst_backward_error
                  << " edited_columns=" << stats.factor_columns-n << "/" << n << '\n';
    else if (stats.factor_columns - n > 2*w)
        throw std::runtime_error("center edit propagated beyond two mesh widths");
} catch (const std::exception& e) {
    std::cerr << "mesh: " << e.what() << '\n';
    return 1;
}
