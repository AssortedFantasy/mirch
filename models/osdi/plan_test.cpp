// Exercise the same mutable CMG handles through both stamp paths.
#include "device_plan.hpp"
#include "compact_threads.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <iostream>

using namespace mirch;

namespace {
bool same(double a, double b) {
    return std::bit_cast<uint64_t>(a) == std::bit_cast<uint64_t>(b);
}

void compare(const System& a, const System& b) {
    auto entries = [](const Entry& x, const Entry& y) {
        return x.row == y.row && x.col == y.col && same(x.value,y.value);
    };
    if (!std::ranges::equal(a.f,b.f,same) || !std::ranges::equal(a.q,b.q,same) ||
        !std::ranges::equal(a.df,b.df,entries) || !std::ranges::equal(a.dq,b.dq,entries))
        throw Error("E_TEST","CMG plan disagrees with the ordered scalar stamp");
}

Circuit bank(bool contacts, int count = 64) {
    Circuit c;
    c.opt.analysis = Analysis::Tran;
    c.nodes = count+3;
    for (int j = 0; j < c.nodes; ++j) c.names.push_back("v" + std::to_string(j));
    Device d;
    d.model.name = "nf";
    d.model.level = 111;
    d.model.osdi_params = std::make_shared<vector<std::pair<string,double>>>(
        std::initializer_list<std::pair<string,double>>{
            {"rdsmod",contacts}, {"rgatemod",contacts}, {"rgext",5}});
    d.l = 30e-9;
    d.nfin = 3;
    for (int j = 0; j < count; ++j) {
        d.name = "M" + std::to_string(j);
        d.kind = contacts && j%2 ? Kind::PMOS : Kind::NMOS;
        d.pin = {count,j,count+1,count+2};
        if (contacts && j%4 == 0) d.pin = {j,j,-1,-1};
        c.devices.push_back(d);
    }
    prepare_osdi(c);
    return c;
}

void predictor() {
    Circuit c;
    c.opt.analysis = Analysis::Tran;
    c.opt.atol = 1e-6;
    c.nodes = 17;
    for (int j = 0; j < c.nodes; ++j) {
        c.names.push_back("v" + std::to_string(j));
        Device& d = c.devices.emplace_back();
        d.name = "M" + std::to_string(j);
        d.kind = Kind::NMOS;
        d.model.name = "nf";
        d.model.level = 107;
        d.l = 21e-9;
        d.nfin = 3;
        d.pin = {j,j,-1,-1};
    }
    prepare_osdi(c);
    DevicePlan plan(c);
    System a, b, ref;
    Vec x(c.size(),0);
    for (int j = 0; j < 17; ++j) {
        x[j] = .64;
        x[c.devices[j].osdi_start] = .64;
    }
    plan.evaluate(x,0,a);
    plan.evaluate(x,0,b);
    Vec y = x;
    y[0] += 5e-6;
    y[1] += 1e-3;
    y[c.devices[2].osdi_start+3] += 2e-5; // Only a private contact moves.
    plan.evaluate(y,0,0,a,nullptr,nullptr,&b);
    if (plan.osdi_predictions() != 15)
        throw Error("E_TEST","Expected the large pin and contact moves to bypass the CMG predictor");
    // Both D and G of M0 move. Include every contribution to the
    // repeated coordinate and check currents as well as charges.
    auto tangent = [&](double v, const Entries& jac) {
        for (auto [r,k,d] : jac) if (r == 0) v += d*(y[k]-x[k]);
        return v;
    };
    auto near = [](double v, double target) {
        return std::abs(v-target) <= 16*std::numeric_limits<double>::epsilon()*std::abs(target);
    };
    if (!near(a.f[0],tangent(b.f[0],b.df)) || !near(a.q[0],tangent(b.q[0],b.dq)))
        throw Error("E_TEST","Bad CMG prediction at tied pins");
    // The next physical stamp must equal scalar evaluation bit for bit.
    plan.evaluate(y,0,a);
    stamp(c,y,0,ref);
    compare(a,ref);
    // A retry with a stale buffer must fall back to the physical law.
    plan.evaluate(x,0,0,a,nullptr,nullptr,&b);
    stamp(c,x,0,ref);
    compare(a,ref);
    if (plan.osdi_predictions() != 15) throw Error("E_TEST","Used a stale CMG tangent");
    plan.evaluate(y,0,0,a,nullptr,nullptr,&a);
    if (plan.osdi_predictions() != 30) throw Error("E_TEST","Skipped in-place prediction");
    plan.evaluate(y,0,a);
    stamp(c,y,0,ref);
    compare(a,ref);

    // Two equal steps outside the tangent radius. The direction of
    // device 1 then changes at a private contact, while 0 keeps moving.
    Vec z = y;
    z[0] += 4e-5;
    z[1] += 4e-5;
    plan.evaluate(z,0,0,a,nullptr,nullptr,&a);
    if (plan.osdi_predictions() != 45) throw Error("E_TEST","Expected two fresh CMG stamps");
    plan.evaluate(z,0,b);
    Vec w = z;
    w[0] += 4e-5;
    w[c.devices[1].osdi_start+3] += 4e-5;
    plan.evaluate(w,0,0,a,nullptr,nullptr,&b);
    if (plan.osdi_predictions() != 61) throw Error("E_TEST","Expected one directional CMG prediction");
    stamp(c,w,0,ref);
    auto closer = [&](int node, double estimate, double exact, double base, const Entries& jac) {
        for (auto [r,k,d] : jac) if (r == node) base += d*(w[k]-z[k]);
        return std::abs(estimate-exact) < .1*std::abs(base-exact);
    };
    int intrinsic = c.devices[0].osdi_start;
    if (!closer(intrinsic,a.f[intrinsic],ref.f[intrinsic],b.f[intrinsic],b.df) ||
        !closer(0,a.q[0],ref.q[0],b.q[0],b.dq))
        throw Error("E_TEST","Directional CMG prediction missed curvature");
    plan.evaluate(w,0,0,a,nullptr,nullptr,&a);
    compare(a,ref);

    // Device 0 turns back and device 1 turns through a right angle.
    // Two full evaluations then break the chain of corrections.
    w[0] -= 4e-5;
    w[1] += 4e-5;
    plan.evaluate(w,0,0,a,nullptr,nullptr,&a);
    if (plan.osdi_predictions() != 76) throw Error("E_TEST","Predicted through a turn");
    plan.evaluate(w,0,a);
    plan.evaluate(w,0,a);
    w[0] -= 4e-5;
    w[1] += 4e-5;
    plan.evaluate(w,0,0,a,nullptr,nullptr,&a);
    if (plan.osdi_predictions() != 91) throw Error("E_TEST","Used an old CMG direction");
}

void interleave() {
    auto c = bank(false);
    DevicePlan plan(c);
    System before, between, after;
    Vec on(c.size(),0.8);
    on[64] = 0.7;
    on[65] = 0.1;
    on[66] = 0;
    Vec off = on;
    std::fill_n(off.begin(),64,0.1);
    // The module holds pointers into its last Jacobian. A parallel write
    // must never leave the old bias and currents paired with new G and C.
    plan.evaluate(on,0,between);
    stamp(c,on,0,before);
    plan.evaluate(off,0,between);
    stamp(c,on,0,after);
    compare(before,after);
    if (between.f == before.f) throw Error("E_TEST","CMG gate change had no effect");
    // CMG 111 shares the same predictor with CMG 107. Retain exact
    // stamps for the large excursion and refresh after every prediction.
    auto y = off;
    y[1] += 1e-9;
    y[0] += .2;
    plan.evaluate(y,0,0,between,nullptr,nullptr,&between);
    if (plan.osdi_predictions() != 63) throw Error("E_TEST","CMG 111 prediction count");
    plan.evaluate(y,0,between);
    stamp(c,y,0,after);
    compare(between,after);
}

void exercise(const Circuit& c, const string& first) {
    Circuit fresh = c;
    prepare_osdi(fresh); // independent scratch and cache for the scalar reference
    DevicePlan plan(c);
    System a, b, ref;
    Vec x(c.size()), scale, expected;
    for (int k = 0; k < 144; ++k) {
        System& trial = k%2 ? a : b;
        for (int j = 0; j < c.size(); ++j) x[j] = 0.35 + 0.35*std::sin(0.011*j*k);
        if (k == 5 || k == 135) {
            const Vec saved = x;
            x[1] = infinity;
            x[c.devices.size()-2] = std::numeric_limits<double>::quiet_NaN();
            try {
                plan.evaluate(x,0,trial,&scale);
                throw Error("E_TEST","accepted nonfinite CMG biases");
            } catch (const Error& e) {
                if (e.code != "E_DEVICE" || string(e.what()).find(first + " ") == string::npos)
                    throw;
            }
            x = saved;
        }
        plan.evaluate(x,0,trial,&scale);
        stamp(fresh,x,0,ref,&expected);
        compare(trial,ref);
        if (!std::ranges::equal(scale,expected,same))
            throw Error("E_TEST","CMG current scale disagrees with scalar stamp");
    }
}
}

int main(int argc, char** argv) try {
    if (argc == 3 && string(argv[2]) == "107") {
        load_osdi(argv[1]);
        predictor();
        return 0;
    }
    if (argc != 2) throw Error("E_TEST","Expected OSDI file, optionally followed by 107");
    load_osdi(argv[1]);
    interleave();
    auto c = bank(true);
    exercise(c,"M1");
    // Explicitly use contiguous ranges. Rotating by four devices alone
    // preserves ownership under the automatic four-way interleave.
    compact_threads = 3;
    c = bank(true);
    exercise(c,"M1");
    // Repartition after setup. One handle can now appear in multiple lanes.
    std::rotate(c.devices.begin(),c.devices.begin()+4,c.devices.end());
    exercise(c,"M62");
    // Check uneven ranges with a larger explicit limit. Inject errors
    // in the first and last range and reuse both buffers after each.
    compact_threads = 8;
    exercise(bank(true,257),"M1");
} catch (const std::exception& e) {
    std::cerr << e.what() << "\nReplay out/osdi-plan-test $OSDI\n";
    return 1;
}
