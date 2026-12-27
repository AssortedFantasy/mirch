// Compare the compiled BSIM4 scatter with the ordered scalar device loop,
// including failures that must not invalidate a later successful trial.
#include "device_plan.hpp"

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
        auto c = devices();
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
