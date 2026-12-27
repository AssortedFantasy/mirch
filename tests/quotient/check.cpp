#include "quotient_refine.hpp"
#include "analysis.hpp"
#include <algorithm>
#include <cassert>
#include <cmath>
#include <map>
#include <numeric>
#include <random>

namespace {
using namespace mirch;

struct Arc { int p, q, label; };

// Reference refinement by repeated full sweeps. Count only external arcs,
// omitting the diagonal compensation and work queue of the real refiner.
vector<int> reference(const vector<bool>& port, const vector<Arc>& arcs) {
    const int n = int(port.size());
    vector<int> cls(n);
    for (int i = 0; i < n; ++i) if (port[i]) cls[i] = i+1;
    using Signature = vector<std::pair<int,int>>;
    for (;;) {
        vector<Signature> sig(n);
        for (auto [i,j,label] : arcs)
            if (cls[i] != cls[j]) sig[i].emplace_back(label,cls[j]);
        std::map<Signature,int> first;
        vector<int> next(n);
        for (int i = 0; i < n; ++i) {
            std::sort(sig[i].begin(),sig[i].end());
            sig[i].emplace_back(-1,cls[i]);
            next[i] = first.emplace(sig[i],i).first->second;
        }
        if (next == cls) return cls;
        cls.swap(next);
    }
}

void compare(std::mt19937& rng) {
    int n = 3 + rng()%30;
    vector<bool> port(n);
    for (int i = 0; i < n; ++i) port[i] = rng()%7 == 0;
    fold::Partition graph(port);
    vector<Arc> arcs;
    const int m = rng() % (n*4);
    for (int i = 0; i < m; ++i) {
        Arc a{int(rng()%n),int(rng()%n),int(rng()%3)};
        int repeat = 1 + rng()%3;
        for (int k = 0; k < repeat; ++k) arcs.push_back(a);
        graph.arc(a.p,a.q,a.label,repeat);
    }
    vector<int> actual(n);
    std::iota(actual.begin(),actual.end(),0);
    graph.refine(actual);
    assert(actual == reference(port,arcs));
}

void long_ladder() {
    // One disturbance propagates all the way down both paths. Each
    // extra hop costs one full graph sweep in the reference algorithm.
    constexpr int n = 12000;
    vector<bool> port(2*n+1);
    port[0] = true;
    fold::Partition graph(port);
    for (int i = 1; i <= 2*n; ++i) {
        int prev = i == n+1 ? 0 : i-1;
        graph.arc(i,prev,1);
        graph.arc(prev,i,1);
    }
    vector<int> actual(port.size());
    std::iota(actual.begin(),actual.end(),0);
    graph.refine(actual);
    for (int i = 1; i <= n; ++i) assert(actual[i] == i && actual[n+i] == i);
}

void exact_sums() {
    auto sum = [](std::initializer_list<double> terms) {
        fold::Weight w;
        for (double x : terms) w.add(x);
        vector<uint64_t> key;
        w.append(key);
        return key;
    };
    double huge = std::numeric_limits<double>::max();
    double tiny = std::numeric_limits<double>::denorm_min();
    assert(sum({huge,tiny,-huge}) == sum({tiny}));
    assert(sum({huge,huge,tiny,-huge}) != sum({huge}));
    for (int i = -1073; i < 1024; ++i) {
        double x = std::ldexp(1.,i);
        assert(sum({x/2,x/2}) == sum({x}));
        assert(sum({-x,x/2,x/2}).empty());
        assert(sum({x,tiny}) != sum({x}));
        double near = std::nextafter(x,0.);
        assert(sum({near,x-near}) == sum({x}));
        assert(sum({x,-near}) == sum({x-near}));
    }
}

void moving_storage() {
    // A programmatic time-varying capacitor cannot be matched or scaled
    // using the static value alone, even behind an ideal rail.
    Circuit c, out;
    c.opt.analysis = Analysis::Tran;
    c.nodes = 2;
    c.names = {"a","b"};
    for (int i = 0; i < 2; ++i) {
        auto& r = c.devices.emplace_back();
        r.pin[0] = i;
        r.value = 1000;
        auto& d = c.devices.emplace_back();
        d.pin[0] = i;
        d.value = 1e-12;
        d.kind = Kind::C;
    }
    assert(quotient(c,out) && out.nodes == 1);
    c.devices.back().source = {Wave::PWL, {0,1e-12,1e-9,2e-12}};
    assert(!quotient(c,out));
}
} // namespace

int main() {
    std::mt19937 rng(87);
    for (int k = 0; k < 1500; ++k) compare(rng);
    long_ladder();
    exact_sums();
    moving_storage();
}
