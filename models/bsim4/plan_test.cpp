// Compare the compiled BSIM4 scatter with the ordered scalar device loop,
// including failures that must not invalidate a later successful trial.
#include "bsim_team.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <iostream>

using namespace mirch;

namespace {
void check(bool ok, const string& what) {
    if (!ok) throw std::runtime_error("BSIM4 plan mismatch in " + what);
}

bool same(double a, double b) {
    return std::bit_cast<std::uint64_t>(a) == std::bit_cast<std::uint64_t>(b);
}

void compare(const Entries& a, const Entries& b, const string& what) {
    check(a.size() == b.size(), what + " length");
    for (size_t j = 0; j < a.size(); ++j)
        if (a[j].row != b[j].row || a[j].col != b[j].col || !same(a[j].value,b[j].value))
            check(false, what + " entry " + std::to_string(j));
}

Circuit devices() {
    Circuit c;
    c.opt.analysis = Analysis::Tran;
    c.nodes = 74;
    for (int j = 0; j < c.nodes; ++j) c.names.push_back("v" + std::to_string(j));
    for (int j = 0; j < 64; ++j) {
        auto& d = c.devices.emplace_back();
        d.name = "M" + std::to_string(j);
        d.model.level = 54;
        d.model.bsim_version = std::array{"4.5", "4.6.5", "4.7", "4.8.3"}[j%4];
        d.kind = j%8 < 4 ? Kind::NMOS : Kind::PMOS;
        const int rail = d.kind == Kind::NMOS ? -1 : 73;
        d.pin = {64+j%9, j, rail, rail};
        if (j%5 == 0) d.pin[0] = d.pin[1]; // repeated coordinates
        if (j%3 == 0) d.bsim_params.emplace_back("rbodymod", 1);
        if (j%4 == 0) {
            auto& load = c.devices.emplace_back();
            load.kind = j%8 ? Kind::R : Kind::C;
            load.pin = {64+j%9, -1, -1, -1};
            load.value = j%8 ? 1e4 : 1e-15;
        }
    }
    prepare_bsim(c);
    return c;
}

void limits() {
    // A process can hold two independent plans. Their worker counts
    // must respect one shared limit even if neither has dispatched yet.
    for (unsigned cap : {0u, 1u, 3u, 32u}) {
        compact_threads = cap;
        auto c = devices();
        BsimTeam first, second;
        for (const auto& d : c.devices) if (d.bsim) {
            first.tasks.emplace_back().handle = d.bsim;
            second.tasks.emplace_back().handle = d.bsim;
        }
        unsigned width = BsimTeam::width(c,first.tasks.size());
        check(width <= BsimTeam::limit && width <= (cap ? cap : 4), "configured limit");
#ifdef __linux__
        cpu_set_t allowed;
        if (sched_getaffinity(0, sizeof allowed, &allowed) == 0) {
            unsigned cpus = CPU_COUNT(&allowed);
            check(width == std::min({BsimTeam::limit,cap ? cap : 4u,cpus}), "CPU affinity");
        }
#endif
        first.start(c);
        second.start(c);
        if (!cap) check(first.lanes == 1 && second.lanes == 1, "serial startup");
        else check(first.lanes + second.lanes - 1 <= width, "simultaneous plans");
    }
    compact_threads = 0;
}

void predictor(Circuit& c) {
    c.opt.atol = 1e-6;
    DevicePlan plan(c);
    System a, b, ref;
    Vec x(c.size(),.6);
    x[73] = .8;
    x[5] = .800001;
    auto y = x;
    y[0] += 5e-6; // tied D and G on M0
    y[1] += 2e-5; // gate motion outside radius
    y[5] = .799999; // PMOS channel reversal inside radius
    auto body = std::ranges::find(c.devices,"M3",&Device::name);
    check(body!=c.devices.end() && body->bsim_count>0,"expected body contacts");
    y[body->bsim_start] += 2e-5;
    plan.evaluate(x,0,a);
    plan.evaluate(y,0,0,b,nullptr,nullptr,&a);
    check(plan.bsim_predictions()==61,"voltage, private pin and reversal guards");
    auto tangent = [&](double initial, const Entries& jac, double actual) {
        for (auto [i,j,d] : jac) if (!i) initial += d*(y[j]-x[j]);
        check(std::abs(initial-actual) <= 16*std::numeric_limits<double>::epsilon()*std::abs(initial),
              "tied-pin tangent");
    };
    tangent(a.f[0],a.df,b.f[0]);
    tangent(a.q[0],a.dq,b.q[0]);
    auto physical = [&](const Vec& point) {
        stamp(c,point,0,ref);
        compare(b.df,ref.df,"physical G");
        compare(b.dq,ref.dq,"physical C");
        check(std::ranges::equal(b.f,ref.f,same) && std::ranges::equal(b.q,ref.q,same),"physical F,Q");
    };
    // No prediction from another prediction or an old derivative buffer.
    plan.evaluate(y,0,0,b,nullptr,nullptr,&b);
    physical(y);
    plan.evaluate(x,0,0,b,nullptr,nullptr,&a);
    physical(x);
    check(plan.bsim_predictions()==61,"reused a stale or predicted stamp");
    plan.evaluate(y,0,0,b,nullptr,nullptr,&b);
    check(plan.bsim_predictions()==122,"in-place prediction");
    plan.evaluate(y,0,b);
    physical(y);
    auto bad = x;
    bad[1] = infinity;
    try {
        plan.evaluate(bad,0,a);
        check(false,"accepted failed physical stamp");
    } catch (const Error& e) {
        check(e.code == "E_DEVICE","failed stamp diagnostic");
    }
    // Some workers may have completed before the error. Their new
    // device bias must never be paired with the old physical derivatives.
    plan.evaluate(x,0,0,b,nullptr,nullptr,&b);
    check(plan.bsim_predictions()==122,"prediction after a failed stamp");
    physical(x);

    // First move outside the tangent radius, then continue on the
    // same line. A change of direction at a body contact must force
    // a physical stamp even when the external pins keep moving.
    auto z = x;
    z[0] += 4e-5;
    z[3] += 4e-5;
    plan.evaluate(z,0,0,b,nullptr,nullptr,&b);
    check(plan.bsim_predictions()==184,"no curvature from an unrelated trial");
    plan.evaluate(z,0,b);
    physical(z);
    auto w = z;
    w[0] += 4e-5;
    w[3] += 4e-5;
    w[body->bsim_start] += 4e-5;
    plan.evaluate(w,0,0,b,nullptr,nullptr,&b);
    check(plan.bsim_predictions()==247,"direction and private contact guards");
    plan.evaluate(w,0,0,b,nullptr,nullptr,&b);
    physical(w);

    // M5 stays in its old orientation at the predictor, then the
    // corrected solution crosses Vds=0. Its next trial moves further
    // in the same direction. Never extrapolate across that old corner.
    w[5] = .800002;
    plan.evaluate(w,0,0,b,nullptr,nullptr,&b);
    check(plan.bsim_predictions()==311,"small predictor before reversal");
    w[5] = .79996;
    plan.evaluate(w,0,b);
    w[5] = .79992;
    plan.evaluate(w,0,0,b,nullptr,nullptr,&b);
    check(plan.bsim_predictions()==374,"direction crossed intrinsic channel reversal");
    plan.evaluate(w,0,b);
    physical(w);
}

void run(const Circuit& c, const string& first) {
    DevicePlan plan(c);
    System a, b, direct;
    Vec x(c.size()), scale, reference;
    for (int k = 0; k < 144; ++k) {
        for (int j = 0; j < c.size(); ++j) x[j] = 0.3 + 0.3*std::sin(0.01*j*k);
        System& s = k%2 ? a : b;
        if (k == 8 || k == 141) {
            x[1] = infinity;
            x[62] = std::numeric_limits<double>::quiet_NaN();
            try {
                plan.evaluate(x, 0, s, &scale);
                check(false, "accepted nonfinite biases");
            } catch (const Error& e) {
                check(e.code == "E_DEVICE" && string(e.what()).find(first + " BSIM4") != string::npos,
                      "first failed device " + string(e.what()));
            }
            x[1] = x[62] = 0.1;
        }
        plan.evaluate(x, 0, s, &scale);
        stamp(c,x,0,direct,&reference);
        for (int j = 0; j < c.size(); ++j)
            check(same(s.f[j],direct.f[j]) && same(s.q[j],direct.q[j]) && same(scale[j],reference[j]),
                  c.names[j]);
        compare(s.df,direct.df,"df");
        compare(s.dq,direct.dq,"dq");
    }
}
}

int main() {
    try {
        limits();
        auto c = devices();
        predictor(c);
        run(c, "M1");
        compact_threads = 3;
        c = devices();
        run(c, "M1");
        // Keep the prepared handles while reordering the devices. A handle
        // could now occur in two lanes, so ownership needs revalidation.
        std::rotate(c.devices.begin(), c.devices.begin()+4, c.devices.end());
        run(c, "M62");
    } catch (const std::exception& e) {
        std::cerr << e.what() << "\nReplay out/bsim-plan-test\n";
        return 1;
    }
}
