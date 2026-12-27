// Direct current and charge checks, independent of stepping or a reference engine.
#include "mirch.hpp"
#include "device_plan.hpp"

#include <cmath>
#include <iomanip>
#include <iostream>
#include <numeric>

using namespace mirch;

namespace {
void compare(double value, double expected, double tolerance, const string& what) {
    if (!(std::abs(value - expected) <= tolerance)) {
        std::cerr << std::setprecision(17) << what << " got " << value
                  << ", expected " << expected << " within " << tolerance << '\n';
        throw Error("E_TEST", "CMG terminal check failed");
    }
}

void gate_paths() {
    Device d;
    d.kind = Kind::NMOS;
    d.name = "Mgate";
    d.pin = {0,1,2,3};
    d.model.level = 111;
    d.l = 30e-9;
    if (!osdi_gate_current(d)) throw Error("E_TEST","unprepared CMG gate called insulated");
    for (int mask = 0; mask < 4; ++mask) {
        Circuit c;
        c.names = {"d","g","s","e"};
        c.nodes = 4;
        d.model.osdi_params = std::make_shared<vector<std::pair<string,double>>>(
            std::initializer_list<std::pair<string,double>>{
                {"rdsmod",2}, {"igcmod",mask&1}, {"igbmod",mask>>1}});
        c.devices = {d};
        prepare_osdi(c);
        const auto& part = c.devices.front();
        System s;
        s.f.resize(c.nodes);
        s.q.resize(c.nodes);
        DeviceOutput output(s);
        stamp_osdi(part,{0.7,0.8,0,0},output,nullptr);
        if (osdi_gate_current(part) != (mask != 0) || (s.f[1] != 0) != (mask != 0))
            throw Error("E_TEST","CMG gate selectors disagree with DC gate current");
    }
}

void check(bool pmos, int rds, double temperature, double drain) {
    Device d;
    d.name = "Mtest";
    d.kind = pmos ? Kind::PMOS : Kind::NMOS;
    d.pin = {0,1,2,3};
    d.model.name = "test";
    d.model.level = 111;
    d.model.osdi_params = std::make_shared<vector<std::pair<string,double>>>(
        std::initializer_list<std::pair<string,double>>{{"rdsmod",rds}});
    d.nfin = 3;
    d.l = 30e-9;
    Circuit c;
    c.names = {"d","g","s","e"};
    c.nodes = 4;
    c.opt.temp_c = temperature;
    c.devices = {d};
    prepare_osdi(c);
    prepare_osdi(c); // a second call must preserve the indices
    const auto& device = c.devices.front();
    if (osdi_gate_current(device)) throw Error("E_TEST","default CMG gate paths enabled");
    int n = c.nodes;
    compare(n, rds == 1 ? 6 : 4, 0, "terminal and series node count");
    Vec x{drain,0.8,0.1,0};
    if (rds == 1) {
        x.push_back(drain - 0.015);
        x.push_back(0.11);
    }
    if (pmos) for (double& v : x) v = 0.8-v;
    auto evaluate = [&](const Device& dev) {
        System s;
        s.f.resize(n);
        s.q.resize(n);
        DeviceOutput output(s);
        stamp_osdi(dev,x,output,nullptr);
        return s;
    };
    auto reference = evaluate(device);
    compare(std::accumulate(reference.f.begin(),reference.f.end(),0.),0,1e-16,"sum I");
    compare(std::accumulate(reference.q.begin(),reference.q.end(),0.),0,1e-29,"sum Q");
    for (int k = 0; k < n; ++k) {
        for (double h : {1e-5,5e-6}) {
            double saved = x[k];
            x[k] = saved+h;
            auto plus = evaluate(device);
            x[k] = saved-h;
            auto minus = evaluate(device);
            x[k] = saved;
            for (int j = 0; j < n; ++j) {
                auto diff = [&](const Entries& entries, double observed, double floor,
                                const char* name) {
                    double exact = 0;
                    for (auto e : entries) if (e.row == j && e.col == k) exact += e.value;
                    compare(observed,exact,floor+2e-5*std::abs(exact),
                            string(name) + "(" + c.names[j] + "," + c.names[k] + ")");
                };
                diff(reference.df,(plus.f[j]-minus.f[j])/(2*h),1e-12,"G");
                diff(reference.dq,(plus.q[j]-minus.q[j])/(2*h),1e-23,"C");
            }
        }
    }
    Device alias = device;
    // Alternate private voltages without changing a single external pin
    // when RDSMOD creates contact nodes. Reuse must check these bits too.
    int k = n-1;
    const double saved = x[k];
    x[k] += 0.015;
    auto other = evaluate(alias);
    if (other.f == reference.f && other.q == reference.q && rds == 1)
        throw Error("E_TEST", "CMG contact bias was ignored");
    auto same = [](const Entries& a, const Entries& b) {
        return std::equal(a.begin(),a.end(),b.begin(),b.end(),[](auto& p, auto& q) {
            return p.row == q.row && p.col == q.col && p.value == q.value;
        });
    };
    for (int i = 0; i < 8; ++i) {
        x[k] = saved + (i%2 ? 0.015 : 0);
        auto replay = evaluate(i%2 ? alias : device);
        const auto& ref = i%2 ? other : reference;
        if (replay.f != ref.f || replay.q != ref.q ||
            !same(replay.df,ref.df) || !same(replay.dq,ref.dq))
            throw Error("E_TEST", "CMG stamp changed with evaluation order");
    }
}
} // namespace

int main(int argc, char** argv) try {
    if (argc != 2) throw Error("E_TEST","Expected one explicit OSDI file");
    load_osdi(argv[1]);
    gate_paths();
    for (bool pmos : {false,true})
        for (int rds : {0,1,2})
            for (double temp : {-40.,27.,125.})
                for (double drain : {0.,0.7}) {
                    try { check(pmos,rds,temp,drain); }
                    catch (...) {
                        std::cerr << "PMOS=" << pmos << " RDSMOD=" << rds
                                  << " temp=" << temp << " drain=" << drain << '\n';
                        throw;
                    }
                }
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
