#include "compiled_plan.hpp"
#include "device_plan.hpp"
#include "mirch.hpp"
#include "physics_ir.hpp"
#include "physics_models.hpp"
#include "physics_simd.hpp"
#include "sensitivity.hpp"

#include <bit>
#include <charconv>
#include <chrono>
#include <filesystem>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

using namespace mirch;

namespace {
std::string number(double x) {
    char text[32];
    auto result = std::to_chars(text, text+sizeof(text), x);
    assert(result.ec == std::errc{});
    return {text, result.ptr};
}

void close(const std::string& what, double actual, double expected,
           double abs_tol = 1e-12, double rel_tol = 1e-9) {
    if (std::isfinite(actual) &&
        std::abs(actual - expected) <= abs_tol + rel_tol * std::abs(expected))
        return;
    std::cerr.precision(17);
    std::cerr << "FAIL " << what << ": expected " << expected
              << ", got " << actual << " (diff=" << std::abs(actual - expected) << ")\n";
    throw std::runtime_error("test failure: " + what);
}

uint64_t ulp_diff(double a, double b) {
    // Monotone unsigned bit order with both signs of zero at the same
    // position. Even opposite finite extremes have a representable gap.
    auto rank = [](double x) {
        constexpr uint64_t sign = uint64_t{1} << 63;
        auto magnitude = std::bit_cast<uint64_t>(std::abs(x));
        return std::signbit(x) ? sign - magnitude : sign + magnitude;
    };
    auto ia = rank(a), ib = rank(b);
    return ia > ib ? ia - ib : ib - ia;
}

Circuit parse_inline(const std::string& deck, const std::string& tag) {
    namespace fs = std::filesystem;
    auto id = std::chrono::steady_clock::now().time_since_epoch().count();
    auto dir = fs::temp_directory_path() / ("mirch-compiler-" + std::to_string(id));
    if (!fs::create_directory(dir)) throw std::runtime_error("temporary directory collision");
    auto path = dir / (tag + ".cir");
    std::ofstream(path) << deck;
    Circuit c = parse(path);
    fs::remove(path);
    fs::remove(dir);
    return c;
}

double jac_entry(const Entries& e, int r, int c) {
    double s = 0.0;
    for (const auto& x : e)
        if (x.row == r && x.col == c) s += x.value;
    return s;
}

// Compare each available vector backend with scalar libm over this
// sample. Each operation has its own ULP and absolute tolerance.
void test_simd_math() {
    assert(ulp_diff(-0., 0.) == 0);
    assert(ulp_diff(-1., std::nextafter(-1., 0.)) == 1);
    assert(ulp_diff(-1.e300, 1.e300) > (uint64_t{1} << 63));
    std::vector<double> inputs;
    for (int i = -600; i <= 600; ++i) inputs.push_back(i * 0.5);
    for (int i = -200; i <= 200; ++i) inputs.push_back(i * 0.01);
    for (double v : {0.0, -0.0, 1e-20, -1e-20, 1e-10, -1e-10, 0.2499, 0.2501, -0.2499, -0.2501,
                     0.5, 1.0, 1.4142, 1.4143, 2.0, 18.9, 19.1, -18.9, -19.1, 34.9, 35.1, -34.9, -35.1,
                     699.9, 700.1, -699.9, -700.1, 715.0, -750.0})
        inputs.push_back(v);
    while (inputs.size() % 8 != 0) inputs.push_back(0.123);

    std::vector<double> pos_inputs;
    for (int e = -250; e <= 250; e += 3) {
        pos_inputs.push_back(std::ldexp(1.0, e));
        pos_inputs.push_back(std::ldexp(1.37, e));
        pos_inputs.push_back(std::ldexp(1.79, e));
    }
    for (double v : {1e-300, 1e-12, 0.75, 0.999999, 1.0, 1.000001, 1.41421356, 2.0, 1e100})
        pos_inputs.push_back(v);
    while (pos_inputs.size() % 8 != 0) pos_inputs.push_back(1.0);

    SimdBackend best = detect_simd_backend();
    std::vector<SimdBackend> backends = {SimdBackend::Scalar};
    if (best == SimdBackend::AVX2 || best == SimdBackend::AVX512) backends.push_back(SimdBackend::AVX2);
    if (best == SimdBackend::AVX512) backends.push_back(SimdBackend::AVX512);
#if defined(__aarch64__) && defined(__ARM_NEON)
    assert(best == SimdBackend::NEON);
    assert(select_backend(SimdBackend::AVX512) == SimdBackend::Scalar);
    backends.push_back(best);

    // Odd tail, extreme neighbors and nonuniform points near reduction
    // boundaries. Compare the actual tile dispatcher with scalar libm.
    uint64_t seed = 1848;
    for (int i = 0; i < 65537; ++i) {
        seed = seed * 6364136223846793005ULL + 1;
        double x = (seed >> 11) * 0x1p-53;
        inputs.push_back((x - .5) * (i % 2 ? 2. : 1400.));
        pos_inputs.push_back(std::ldexp(.5 + x, (i % 2044) - 1022));
    }
    for (double x : {std::numeric_limits<double>::denorm_min(),
                     std::numeric_limits<double>::max(), 1.0, 0x1p-1022}) {
        inputs.push_back(x);
        inputs.push_back(-x);
        pos_inputs.push_back(x);
        pos_inputs.push_back(1.011);
    }
#else
    assert(select_backend(SimdBackend::NEON) == SimdBackend::Scalar);
#endif

    auto check_op = [&](IrOp op, const std::vector<double>& xs, uint64_t max_ulp, double abs_floor) {
        std::vector<double> ref(xs.size()), got(xs.size());
        simd_test_math_vec(op, xs.data(), ref.data(), xs.size(), SimdBackend::Scalar);
        for (SimdBackend b : backends) {
            if (b == SimdBackend::Scalar) continue;
            simd_test_math_vec(op, xs.data(), got.data(), xs.size(), b);
            for (size_t i = 0; i < xs.size(); ++i) {
                if (ref[i] == got[i]) continue;
                bool finite = std::isfinite(ref[i]) && std::isfinite(got[i]);
                auto u = ulp_diff(ref[i], got[i]);
                if (!finite || (u > max_ulp && std::abs(ref[i] - got[i]) > abs_floor)) {
                    std::cerr.precision(17);
                    std::cerr << "SIMD math mismatch op=" << int(op) << " backend=" << simd_backend_name(b)
                              << " x=" << xs[i] << " ref=" << ref[i] << " got=" << got[i]
                              << " ulp=" << u << "\n";
                    throw std::runtime_error("SIMD math accuracy failure");
                }
            }
        }
    };

    check_op(IrOp::Exp, inputs, 4, 1e-300);
    check_op(IrOp::Expm1, inputs, 4, 1e-300);
    check_op(IrOp::Tanh, inputs, 4, 1e-16);
    check_op(IrOp::Softplus, inputs, 6, 1e-16);
    check_op(IrOp::Sigmoid, inputs, 4, 1e-300);
    check_op(IrOp::Log, pos_inputs, 4, 1e-16);
    // Log1p on x > -0.99
    std::vector<double> l1p;
    for (double v : inputs) if (v > -0.99) l1p.push_back(v);
    while (l1p.size() % 8 != 0) l1p.push_back(0.1);
    check_op(IrOp::Log1p, l1p, 4, 1e-16);

    if (best == SimdBackend::NEON) {
        double inf = std::numeric_limits<double>::infinity();
        for (auto op : {IrOp::Exp, IrOp::Expm1, IrOp::Log, IrOp::Log1p,
                        IrOp::Tanh, IrOp::Softplus, IrOp::Sigmoid}) {
            double xs[]{1.011, inf, NAN, 1.011, 1.011, -inf, 1.011};
            double ys[7];
            simd_test_math_vec(op, xs, ys, 7, best);
            // The odd tail and any extreme neighbor must not change
            // which approximation evaluates the ordinary lane.
            assert(ys[0] == ys[3] && ys[0] == ys[4] && ys[0] == ys[6]);
            for (int i : {1, 2, 5}) {
                double ref = eval_scalar_op(op, xs[i], 0, 0);
                assert(ys[i] == ref || (std::isnan(ys[i]) && std::isnan(ref)));
            }
        }
    }
}

// Charge-conserving channel — FD Jacobians, charge conservation, symmetry,
//    reciprocity, VJP, parameter sensitivities, Stage 1/2/3 specialization & dead-feature pruning.
void test_ekv_mos_physics() {
    auto make_dev = [](Kind kind, double gamma, double lambda, double theta, double ucrit,
                       double cox, double cgso, double cgdo) {
        Circuit c;
        c.names = {"d", "g", "s", "b"};
        c.nodes = 4;
        c.opt.temp_c = 27.0;
        Device& d = c.devices.emplace_back();
        d.name = "M1";
        d.kind = kind;
        d.pin = {0, 1, 2, 3};
        d.model.level = 2;
        const auto& em = ekv_mos_model();
        d.physics = std::make_shared<PhysicsDeviceData>();
        d.physics->model = &em;
        d.physics->params.resize(em.params.size(), 0.0);
        double sign = kind == Kind::PMOS ? -1.0 : 1.0;
        d.physics->params[0] = sign;
        d.physics->params[1] = sign * 0.4;
        d.physics->params[2] = 200e-6;
        d.physics->params[3] = cox;
        d.physics->params[4] = 0.7;
        d.physics->params[5] = gamma;
        d.physics->params[6] = lambda;
        d.physics->params[7] = theta;
        d.physics->params[8] = ucrit;
        d.physics->params[9] = cgso;
        d.physics->params[10] = cgdo;
        d.physics->params[14] = 27.0;
        d.physics->params[15] = 1.5e-3;
        d.physics->params[16] = -1.5;
        d.physics->params[17] = 2e-6;
        d.physics->params[18] = 0.18e-6;
        d.physics->params[19] = 1.0;
        prepare_physics(c);
        return c;
    };

    for (Kind kind : {Kind::NMOS, Kind::PMOS}) {
        double sgn = kind == Kind::PMOS ? -1.0 : 1.0;
        Circuit c = make_dev(kind, 0.4, 0.06, 0.12, 2e6, 1.2e-2, 2e-10, 2e-10);
        // Biases covering: strong saturation, linear, subthreshold, accumulation, body bias, reversal.
        std::vector<Vec> biases = {
            {sgn * 1.2, sgn * 1.1, 0.0, 0.0},
            {sgn * 0.15, sgn * 1.1, 0.0, 0.0},
            {sgn * 0.8, sgn * 0.25, 0.0, 0.0},
            {sgn * 0.5, sgn * -0.4, 0.0, 0.0},
            {sgn * 1.0, sgn * 1.2, sgn * 0.3, sgn * -0.2},
            {sgn * 0.0, sgn * 1.1, sgn * 1.2, 0.0}, // Source/drain reversal.
            {sgn * 0.5, sgn * 1.0, sgn * 0.5, 0.0}  // Vds = 0 reciprocity point.
        };
        for (const Vec& x0 : biases) {
            System s, hi, lo;
            stamp(c, x0, 0.0, s);
            // KCL and conservation of terminal charge.
            double fsum = std::accumulate(s.f.begin(), s.f.end(), 0.0);
            double qsum = std::accumulate(s.q.begin(), s.q.end(), 0.0);
            close("EKV KCL", fsum, 0.0, 1e-18, 0.0);
            close("EKV charge conservation", qsum, 0.0, 1e-28, 0.0);

            // Finite-difference check on ALL 4x4 dF/dx and dQ/dx entries.
            Vec x = x0;
            const double h = 1e-6;
            for (int j = 0; j < 4; ++j) {
                x[j] = x0[j] + h; stamp(c, x, 0.0, hi);
                x[j] = x0[j] - h; stamp(c, x, 0.0, lo);
                x[j] = x0[j];
                for (int i = 0; i < 4; ++i) {
                    close("EKV dF", jac_entry(s.df, i, j), (hi.f[i] - lo.f[i]) / (2 * h), 1e-11, 1e-6);
                    close("EKV dQ", jac_entry(s.dq, i, j), (hi.q[i] - lo.q[i]) / (2 * h), 1e-22, 1e-6);
                }
            }
        }

        // Source/drain reversal symmetry.
        System fwd, rev;
        stamp(c, {sgn * 1.2, sgn * 1.1, sgn * 0.1, 0.0}, 0.0, fwd);
        stamp(c, {sgn * 0.1, sgn * 1.1, sgn * 1.2, 0.0}, 0.0, rev);
        close("EKV reversal Id", rev.f[0], -fwd.f[0], 1e-15, 1e-13);
        close("EKV reversal Qd<->Qs", rev.q[0], fwd.q[2], 1e-25, 1e-13);
        close("EKV reversal Qg", rev.q[1], fwd.q[1], 1e-25, 1e-13);
        close("EKV reversal Qb", rev.q[3], fwd.q[3], 1e-25, 1e-13);

        // Exact symmetry at Vds = 0 even with body effect: Cdg==Csg, Cgd==Cgs, Cds==Csd.
        System vds0;
        stamp(c, {sgn * 0.3, sgn * 1.1, sgn * 0.3, 0.0}, 0.0, vds0);
        close("EKV Vds=0 symmetry Cdg==Csg", jac_entry(vds0.dq, 0, 1), jac_entry(vds0.dq, 2, 1), 1e-24, 1e-12);
        close("EKV Vds=0 symmetry Cgd==Cgs", jac_entry(vds0.dq, 1, 0), jac_entry(vds0.dq, 1, 2), 1e-24, 1e-12);
        close("EKV Vds=0 reciprocity Cds==Csd", jac_entry(vds0.dq, 0, 2), jac_entry(vds0.dq, 2, 0), 1e-24, 1e-12);

        // Ward-Dutton 40/60 partitioning in strong saturation & exact Cdg==Cgd reciprocity at Vds=0 (gamma=0).
        Circuit c_int = make_dev(kind, 0.0, 0.0, 0.0, 0.0, 1e-2, 0.0, 0.0);
        System vds0_int;
        stamp(c_int, {sgn * 0.3, sgn * 1.1, sgn * 0.3, 0.0}, 0.0, vds0_int);
        close("EKV Vds=0 exact reciprocity Cdg==Cgd", jac_entry(vds0_int.dq, 0, 1), jac_entry(vds0_int.dq, 1, 0), 1e-24, 1e-12);
        System sat;
        stamp(c_int, {sgn * 2.0, sgn * 1.2, 0.0, 0.0}, 0.0, sat);
        close("EKV Ward-Dutton 40/60 Qd/Qs", sat.q[0] / sat.q[2], 4.0 / 6.0, 1e-9, 1e-7);
        // Non-reciprocity in saturation (real Ward-Dutton transcapacitance: Cdg != Cgd).
        assert(std::abs(jac_entry(sat.dq, 0, 1) - jac_entry(sat.dq, 1, 0)) > 1e-16);

        // Exact Adjoint VJP (dF/dx^T u, dQ/dx^T u) and Parameter Sensitivities vs FD.
        const auto& ak = cached_adjoint_kernel(ekv_mos_model());
        Vec x0 = {sgn * 1.2, sgn * 1.1, sgn * 0.1, sgn * -0.15};
        Vec uf = {0.7, -0.3, 0.5, -0.2};
        Vec uq = {0.4, 0.8, -0.6, 0.1};
        std::vector<double> vf, vq, gf, gq;
        ak.evaluate(x0, 0.0, c.devices[0].physics->params, uf, uq, &vf, &vq, &gf, &gq);
        System s;
        stamp(c, x0, 0.0, s);
        for (int j = 0; j < 4; ++j) {
            double ref_f = 0, ref_q = 0;
            for (int i = 0; i < 4; ++i) {
                ref_f += uf[i] * jac_entry(s.df, i, j);
                ref_q += uq[i] * jac_entry(s.dq, i, j);
            }
            close("EKV VJP dF^T*u", vf[j], ref_f, 1e-15, 1e-12);
            close("EKV VJP dQ^T*u", vq[j], ref_q, 1e-25, 1e-12);
        }
        // Check parameter sensitivities w (17), l (18), vto (1), kp (2), cox (3), gamma (5), lambda (6).
        for (size_t gi = 0; gi < ak.diff_params.size(); ++gi) {
            int p = ak.diff_params[gi];
            double orig = c.devices[0].physics->params[p];
            if (orig == 0.0) continue;
            double dp = std::max(1e-8 * std::abs(orig), 1e-14);
            System hi, lo;
            c.devices[0].physics->params[p] = orig + dp; stamp(c, x0, 0.0, hi);
            c.devices[0].physics->params[p] = orig - dp; stamp(c, x0, 0.0, lo);
            c.devices[0].physics->params[p] = orig;
            double fd_f = 0, fd_q = 0;
            for (int i = 0; i < 4; ++i) {
                fd_f += uf[i] * (hi.f[i] - lo.f[i]) / (2 * dp);
                fd_q += uq[i] * (hi.q[i] - lo.q[i]) / (2 * dp);
            }
            close("EKV dF/dp " + ekv_mos_model().params[p].name, gf[gi], fd_f, 1e-10, 2e-5);
            close("EKV dQ/dp " + ekv_mos_model().params[p].name, gq[gi], fd_q, 1e-20, 2e-5);
        }
    }

    // Elimination of zero parameters and grounded pins.
    Circuit full = make_dev(Kind::NMOS, 0.4, 0.05, 0.1, 2e6, 1e-2, 2e-10, 2e-10);
    Circuit stripped = make_dev(Kind::NMOS, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
    stripped.devices[0].pin = {0, 1, -1, -1}; // grounded source & bulk.
    resolve_physics_pins(stripped.devices[0], stripped.devices[0].physics->resolved_pins);

    CompiledPlan plan_full(full);
    CompiledPlan plan_stripped(stripped);
    auto sf = plan_full.stats();
    auto ss = plan_stripped.stats();
    assert(ss.total_bias_ops < sf.total_bias_ops / 3);
    assert(ss.csc_nnz < sf.csc_nnz);
    // With no body effect or field terms the analytic expression depends
    // only on the temperature-scaled threshold, mobility and thermal voltage.
    for (double t : {27., 85., -40., 27.}) {
        plan_stripped.update_temperature(t);
        System actual;
        plan_stripped.evaluate_direct({1., 1., 0., 0.}, 0, 0, actual);
        double tk = t + 273.15, vt = tk * 1.380649e-23 / 1.602176634e-19;
        double beta = 200e-6 * 2.0 / 0.18 * std::pow(tk/300.15, -1.5);
        auto term = [&](double v) {
            double x = (1. - v - .4 + 1.5e-3*(t - 27.))/(2*vt);
            return std::pow(std::log1p(std::exp(x)), 2);
        };
        close("thermal threshold and mobility", actual.f[0], 2*beta*vt*vt*(term(0)-term(1)),
              1e-18, 1e-12);
    }
    // Inversion-layer field saturation should not make Id fall with Vds.
    double previous = 0;
    for (int i=0; i<=60; ++i) {
        System state;
        plan_full.evaluate_direct({i*.05, 1., 0., 0.}, 0, 0, state);
        assert(state.f[0] >= previous);
        previous = state.f[0];
    }
    Vec x_t = {1.0, 1.0, 0.0, 0.0};
    System s27, s85_rehoist, s85_fresh;
    plan_full.evaluate_direct(x_t, 0, 0, s27);
    plan_full.update_temperature(85.0);
    plan_full.evaluate_direct(x_t, 0, 0, s85_rehoist);
    full.opt.temp_c = 85.0;
    prepare_physics(full);
    CompiledPlan plan_85(full);
    plan_85.evaluate_direct(x_t, 0, 0, s85_fresh);
    assert(std::abs(s85_rehoist.f[0] - s27.f[0]) > 1e-6); // Resolve the measured temperature response.
    close("Stage-3 temp re-hoist F", s85_rehoist.f[0], s85_fresh.f[0], 1e-15, 1e-13);
    close("Stage-3 temp re-hoist Q", s85_rehoist.q[1], s85_fresh.q[1], 1e-25, 1e-13);
}

// Nonlinear Saturating Magnetic Inductor — DC, AC incremental L_diff, nonlinear
//    transient flux conservation, and Adjoint Sensitivity.
void test_sat_inductor() {
    // AC biased small-signal inductance: I_dc = 10 mA = Isat => L_diff = L0 * sech^2(1.0).
    {
        Circuit c = parse_inline(R"(
I1 0 mid DC 10m AC 1
L1 mid 0 l0=10u isat=10m rser=1
.ac freq=159154.94309189535
.measure z_re v(mid) real
.measure z_im v(mid) imag
.end
)", "satl_ac");
        Stats st;
        auto res = ac(c, st);
        double sech1 = 1.0 / std::cosh(1.0);
        double l_diff = 10e-6 * sech1 * sech1;
        double omega = 2.0 * std::acos(-1.0) * 159154.94309189535;
        close("satL AC Re(Z) = Rser", res[0].value, 1.0, 1e-12, 1e-10);
        close("satL AC Im(Z) = omega*L0*sech^2(1)", res[1].value, omega * l_diff, 1e-10, 1e-10);
    }

    // Nonlinear transient: flux conservation integral(v_L) dt == Phi(i(t)) - Phi(0).
    {
        Circuit c = parse_inline(R"(
V1 in 0 PWL(0 0 10n 5 5u 5)
R1 in lx 100
L1 lx 0 l0=100u isat=20m
.tran to=2u maxstep=20n rtol=1e-7 atol=1e-10
.measure i_end i(L1) at=2u
.measure flux_int v(lx) integral from=0 to=2u
.end
)", "satl_tran");
        Stats st;
        Meter meter(c);
        transient(c, [&](double t, const Vec& x) { meter.sample(t, x); }, st);
        auto res = meter.finish();
        double i_end = res[0].value;
        double phi_exact = 100e-6 * 20e-3 * std::tanh(i_end / 20e-3);
        close("satL transient flux conservation", res[1].value, phi_exact, 1e-10, 1e-5);
        // Saturation accelerates current rise: compare against unsaturated linear L=100u (where i(2u) ~ 5/100*(1-e^-2) = 43.2mA)
        assert(i_end > 45e-3);

        // Adjoint sensitivity d(i_end)/dL0 and d(i_end)/dIsat vs centered FD.
        auto sens = sensitivity(c);
        auto run_i = [](double l0, double isat) {
            std::string deck =
                "V1 in 0 PWL(0 0 10n 5 5u 5)\nR1 in lx 100\nL1 lx 0 l0=" +
                number(l0) + " isat=" + number(isat) + "\n"
                ".tran to=2u maxstep=20n rtol=1e-7 atol=1e-10\n"
                ".measure i_end i(L1) at=2u\n.end\n";
            Circuit cc = parse_inline(deck, "satl_fd");
            Stats s; Meter m(cc);
            transient(cc, [&](double t, const Vec& x) { m.sample(t, x); }, s);
            return m.finish()[0].value;
        };
        double dl = 1e-9, di = 1e-6;
        double fd_l0 = (run_i(100e-6 + dl, 20e-3) - run_i(100e-6 - dl, 20e-3)) / (2 * dl);
        double fd_is = (run_i(100e-6, 20e-3 + di) - run_i(100e-6, 20e-3 - di)) / (2 * di);
        double adj_l0 = 0, adj_is = 0;
        for (size_t i = 0; i < sens.parameters.size(); ++i) {
            if (sens.parameters[i] == "L1.l0") adj_l0 = sens.gradients[0][i];
            if (sens.parameters[i] == "L1.isat") adj_is = sens.gradients[0][i];
        }
        close("satL adjoint d(i)/dL0", adj_l0, fd_l0, 1e-3, 5e-3);
        close("satL adjoint d(i)/dIsat", adj_is, fd_is, 1e-3, 5e-3);
    }
}

// Electro-Thermal Self-Heating Diode with internal private node @D1[dt].
void test_thermal_diode() {
    // DC steady state: verify self-consistent dT == Rth * V_d * I_d.
    {
        Circuit c = parse_inline(R"(
V1 in 0 2.0
R1 in d 20
.model dth d is=1e-14 n=1.0 rth=250 cth=1u eg=1.11 xti=3.0
D1 d 0 dth
.op
.measure vd v(d)
.measure dt v(@D1[dt])
.measure id i(V1)
.end
)", "thdiode_dc");
        Stats st;
        Vec x = op(c, st);
        Meter m(c); m.sample(0, x);
        auto res = m.finish();
        double vd = res[0].value, dt = res[1].value, id = -res[2].value;
        assert(dt > 1.0); // Significant self-heating (> 1 K).
        close("thermal diode DC dT = Rth * V * I", dt, 250.0 * vd * id, 1e-11, 1e-11);

        // DC Adjoint sensitivity d(dt)/dRth vs centered FD.
        auto sens = sensitivity(c);
        auto run_dt = [](double rth) {
            std::string deck =
                "V1 in 0 2.0\nR1 in d 20\n"
                ".model dth d is=1e-14 n=1.0 rth=" + number(rth) + " cth=1u eg=1.11 xti=3.0\n"
                "D1 d 0 dth\n.op\n.measure dt v(@D1[dt])\n.end\n";
            Circuit cc = parse_inline(deck, "thdiode_fd");
            Stats s; Vec xx = op(cc, s);
            Meter mm(cc); mm.sample(0, xx);
            return mm.finish()[0].value;
        };
        double dr = 1e-3;
        double fd_rth = (run_dt(250.0 + dr) - run_dt(250.0 - dr)) / (2 * dr);
        double adj_rth = 0;
        for (size_t i = 0; i < sens.parameters.size(); ++i)
            if (sens.parameters[i] == "D1.rth") adj_rth = sens.gradients[1][i];
        close("thermal diode DC adjoint d(dT)/dRth", adj_rth, fd_rth, 1e-8, 1e-5);
    }

    // AC electro-thermal impedance: low frequency (thermal coupled) vs high frequency (isothermal).
    {
        auto run_ac = [](double freq) {
            std::string deck =
                "I1 0 d DC 50m AC 1\n"
                ".model dth d is=1e-14 n=1.0 rth=250 cth=1u eg=1.11 xti=3.0\n"
                "D1 d 0 dth\n.ac freq=" + number(freq) + "\n"
                ".measure z_re v(d) real\n.measure z_im v(d) imag\n.end\n";
            Circuit c = parse_inline(deck, "thdiode_ac");
            Stats s;
            return ac(c, s);
        };
        // Thermal pole f_th = 1 / (2*pi*250*1e-6) = 636.6 Hz.
        auto lo = run_ac(1.0);     // f << f_th: self-heating lowers small-signal Z_re.
        auto mid = run_ac(636.6);  // f ~ f_th: strong imaginary thermal phase shift.
        auto hi = run_ac(1e7);     // f >> f_th: thermal cap shorts dT, purely isothermal.
        assert(lo[0].value < hi[0].value);       // Negative electro-thermal feedback on V at fixed I.
        assert(std::abs(mid[1].value) > 0.01);   // Clear reactive thermal pole.
        close("thermal diode AC high-freq Im(Z) -> 0", hi[1].value, 0.0, 1e-4, 1e-4);
    }

    // Transient self-heating step response: dT rises from 0 toward steady-state.
    {
        Circuit c = parse_inline(R"(
I1 0 d PWL(0 0 1u 50m 1m 50m)
.model dth d is=1e-14 n=1.0 rth=250 cth=1u eg=1.11 xti=3.0
D1 d 0 dth
.tran to=1m maxstep=10u rtol=1e-6 atol=1e-9
.measure dt_early v(@D1[dt]) at=50u
.measure dt_late v(@D1[dt]) at=1m
.end
)", "thdiode_tran");
        Stats st;
        Meter m(c);
        transient(c, [&](double t, const Vec& x) { m.sample(t, x); }, st);
        auto res = m.finish();
        assert(res[0].value > 0.5 && res[1].value > res[0].value * 2.0);
    }
}

// 6. Real Interconnected EKV-WD Circuits: Inverter + Ring Oscillator + Differential Pair + Coupled Chain.
void test_ekv_circuits() {
    // 6A: EKV Inverter transient + DC + AC + Adjoint Sensitivity.
    {
        Circuit c = parse_inline(R"(
Vdd vdd 0 1.8
Vin in 0 PWL(0 0 100p 0 200p 1.8 1n 1.8)
.model n2 ekvn vto=0.4 kp=250u cox=12m gamma=0.35 phi=0.7 lambda=0.05 theta=0.1 ucrit=2e6 cgso=200p cgdo=200p
.model p2 ekvp vto=-0.4 kp=120u cox=12m gamma=0.35 phi=0.7 lambda=0.05 theta=0.1 ucrit=2e6 cgso=200p cgdo=200p
Mp out in vdd vdd p2 w=4u l=0.18u
Mn out in 0 0 n2 w=2u l=0.18u
Cl out 0 20f
.tran to=1n maxstep=10p rtol=1e-6 atol=1e-9
.measure t_fall v(out) fall=1 level=0.9 from=0 to=1n
.measure v_end v(out) at=1n
.end
)", "ekv_inv");
        Stats st;
        Meter m(c);
        transient(c, [&](double t, const Vec& x) { m.sample(t, x); }, st);
        auto res = m.finish();
        assert(res[0].status == "ok" && res[0].value > 150e-12 && res[0].value < 400e-12);
        close("EKV inverter final output low", res[1].value, 0.0, 1e-4, 1e-4);

        // Adjoint sensitivity d(t_fall)/d(Mn.w) vs finite difference.
        auto sens = sensitivity(c);
        double adj_wn = 0, adj_vton = 0;
        for (size_t i = 0; i < sens.parameters.size(); ++i) {
            if (sens.parameters[i] == "Mn.w") adj_wn = sens.gradients[0][i];
            if (sens.parameters[i] == "Mn.vto") adj_vton = sens.gradients[0][i];
        }
        auto run_tf = [](double wn) {
            std::string deck =
                "Vdd vdd 0 1.8\nVin in 0 PWL(0 0 100p 0 200p 1.8 1n 1.8)\n"
                ".model n2 ekvn vto=0.4 kp=250u cox=12m gamma=0.35 phi=0.7 lambda=0.05 theta=0.1 ucrit=2e6 cgso=200p cgdo=200p\n"
                ".model p2 ekvp vto=-0.4 kp=120u cox=12m gamma=0.35 phi=0.7 lambda=0.05 theta=0.1 ucrit=2e6 cgso=200p cgdo=200p\n"
                "Mp out in vdd vdd p2 w=4u l=0.18u\n"
                "Mn out in 0 0 n2 w=" + number(wn) + " l=0.18u\n"
                "Cl out 0 20f\n.tran to=1n maxstep=10p rtol=1e-6 atol=1e-9\n"
                ".measure t_fall v(out) fall=1 level=0.9 from=0 to=1n\n.end\n";
            Circuit cc = parse_inline(deck, "ekv_inv_fd");
            Stats s; Meter mm(cc);
            transient(cc, [&](double t, const Vec& x) { mm.sample(t, x); }, s);
            return mm.finish()[0].value;
        };
        double dw = 1e-9;
        double fd_wn = (run_tf(2e-6 + dw) - run_tf(2e-6 - dw)) / (2 * dw);
        assert(adj_wn < 0.0);    // Wider NMOS pulls down faster.
        assert(adj_vton > 0.0);  // Higher NMOS Vth pulls down slower.
        close("EKV inverter adjoint d(t_fall)/dWn", adj_wn, fd_wn, 1e-7, 2e-2);
    }

    // 6B: 5-stage EKV Ring Oscillator (self-sustained nonlinear charge oscillation).
    {
        Circuit c = parse_inline(R"(
Vdd vdd 0 1.8
.model n2 ekvn vto=0.4 kp=250u cox=12m gamma=0.3 lambda=0.05 theta=0.1 ucrit=2e6 cgso=150p cgdo=150p
.model p2 ekvp vto=-0.4 kp=120u cox=12m gamma=0.3 lambda=0.05 theta=0.1 ucrit=2e6 cgso=150p cgdo=150p
Mp1 n1 n5 vdd vdd p2 w=4u l=0.18u
Mn1 n1 n5 0 0 n2 w=2u l=0.18u
Mp2 n2 n1 vdd vdd p2 w=4u l=0.18u
Mn2 n2 n1 0 0 n2 w=2u l=0.18u
Mp3 n3 n2 vdd vdd p2 w=4u l=0.18u
Mn3 n3 n2 0 0 n2 w=2u l=0.18u
Mp4 n4 n3 vdd vdd p2 w=4u l=0.18u
Mn4 n4 n3 0 0 n2 w=2u l=0.18u
Mp5 n5 n4 vdd vdd p2 w=4u l=0.18u
Mn5 n5 n4 0 0 n2 w=2u l=0.18u
C1 n1 0 15f
C2 n2 0 15f
C3 n3 0 15f
C4 n4 0 15f
C5 n5 0 15f
Ikick 0 n1 PWL(0 0 10p 100u 50p 0)
.tran to=5n maxstep=15p rtol=1e-5 atol=1e-8
.measure r1 v(n1) rise=1 level=0.9 from=0.2n to=5n
.measure r2 v(n1) rise=2 level=0.9 from=0.2n to=5n
.measure r3 v(n1) rise=3 level=0.9 from=0.2n to=5n
.end
)", "ekv_ring5");
        Stats st;
        Meter m(c);
        transient(c, [&](double t, const Vec& x) { m.sample(t, x); }, st);
        auto res = m.finish();
        assert(res[0].status == "ok" && res[1].status == "ok" && res[2].status == "ok");
        double p1 = res[1].value - res[0].value;
        double p2 = res[2].value - res[1].value;
        assert(p1 > 50e-12 && p1 < 2e-9);
        close("EKV 5-stage ring oscillator periodic stability", p1, p2, 5e-12, 5e-2);
    }

    // 6C: EKV Differential Pair (DC symmetry + AC differential gain).
    {
        Circuit c = parse_inline(R"(
Vdd vdd 0 1.8
Vin_p inp 0 DC 0.9 AC 0.5
Vin_n inn 0 DC 0.9 AC -0.5
Itail tail 0 200u
Rd1 vdd outp 4k
Rd2 vdd outn 4k
.model n2 ekvn vto=0.4 kp=250u cox=12m gamma=0.35 phi=0.7 lambda=0.04 theta=0.1
M1 outp inp tail 0 n2 w=10u l=0.5u
M2 outn inn tail 0 n2 w=10u l=0.5u
.ac freq=1Meg
.measure gain_mag v(outp,outn) mag
.end
)", "ekv_diffpair");
        Stats st;
        Vec xdc = op(c, st);
        // Exact DC symmetry: v(outp) == v(outn) == 1.8 - 100u*4k = 1.4 V.
        int i_outp = -1, i_outn = -1;
        for (int i = 0; i < c.nodes; ++i) {
            if (c.names[i] == "outp") i_outp = i;
            if (c.names[i] == "outn") i_outn = i;
        }
        close("EKV diffpair DC symmetry", xdc[i_outp], xdc[i_outn], 1e-13, 1e-13);
        close("EKV diffpair DC Vout = 1.4V", xdc[i_outp], 1.4, 1e-12, 1e-12);
        auto res_ac = ac(c, st);
        assert(res_ac[0].value > 2.0 && res_ac[0].value < 20.0);
    }

    // 6D: Multi-stage coupled EKV chain with parasitics: verify native SIMD vs Scalar vs
    //     unfolded DC-rail exact agreement on distinct biases, reversals, and topology edit.
    {
        std::string deck = "Vdd vdd 0 1.8\nVin n0 0 PWL(0 0 50p 1.8 1n 1.8)\n"
            ".model n2 ekvn vto=0.4 kp=250u cox=12m gamma=0.35 phi=0.7 lambda=0.05 theta=0.1 ucrit=2e6 cgso=150p cgdo=150p\n"
            ".model p2 ekvp vto=-0.4 kp=120u cox=12m gamma=0.35 phi=0.7 lambda=0.05 theta=0.1 ucrit=2e6 cgso=150p cgdo=150p\n";
        const int N = 67; // A full tile followed by a partial SIMD vector.
        for (int i = 0; i < N; ++i) {
            std::string in = "n" + std::to_string(i);
            std::string out = "n" + std::to_string(i + 1);
            double wn = 1.5e-6 * (1.0 + 0.02 * (i % 7)); // Varying geometry per instance.
            double wp = 3.0e-6 * (1.0 + 0.02 * (i % 5));
            deck += "Mp" + std::to_string(i) + " " + out + " " + in + " vdd vdd p2 w=" + number(wp) + " l=0.18u\n";
            deck += "Mn" + std::to_string(i) + " " + out + " " + in + " 0 0 n2 w=" + number(wn) + " l=0.18u\n";
            deck += "Cl" + std::to_string(i) + " " + out + " 0 10f\n";
            if (i > 0) deck += "Cc" + std::to_string(i) + " n" + std::to_string(i - 1) + " " + out + " 2f\n";
        }
        deck += ".tran to=2n maxstep=20p rtol=1e-6 atol=1e-9\n.measure v_end v(n67) at=2n\n.end\n";
        Circuit c = parse_inline(deck, "ekv_chain32");

        // Evaluate distinct arbitrary biases across native SIMD, Scalar, and legacy stamp().
        Vec x(c.size(), 0.0);
        for (int i = 0; i < c.nodes; ++i) {
            if (c.names[i] == "vdd") x[i] = 1.8;
            else x[i] = 0.9 + 0.85 * std::sin(0.73 * i + 0.2); // Distinct non-repeating biases.
        }
        CompiledPlan p_native(c, {SimdBackend::Auto, true, true});
        CompiledPlan p_scalar(c, {SimdBackend::Scalar, false, true});
        System s_fast, s_scal, s_ref;
        Vec c_fast, c_scal, c_ref;
        p_native.evaluate_direct(x, 0.5e-9, 0.5e-9, s_fast, &c_fast);
        p_scalar.evaluate_direct(x, 0.5e-9, 0.5e-9, s_scal, &c_scal);
        stamp(c, x, 0.5e-9, s_ref, &c_ref);

        for (int i = 0; i < c.size(); ++i) {
            close("chain native vs stamp F", s_fast.f[i], s_ref.f[i], 1e-14, 1e-12);
            close("chain native vs stamp Q", s_fast.q[i], s_ref.q[i], 1e-24, 1e-12);
            close("chain Scalar vs stamp F", s_scal.f[i], s_ref.f[i], 1e-14, 1e-12);
        }
        for (int i = 0; i < c.nodes; ++i)
            close("chain native vs stamp |I|", c_fast[i], c_ref[i], 1e-14, 1e-12);

        // A full, unfolded Jacobian must match at every coordinate, even
        // where no triplet is present or the current derivative is zero.
        for (auto backend : {SimdBackend::Auto, SimdBackend::AVX2, SimdBackend::Scalar}) {
            CompiledPlan p(c, {backend, false, false});
            System y;
            p.evaluate_direct(x, 0.5e-9, 0.5e-9, y);
            for (auto [values, derivatives, eps] : {
                std::tuple{&y.csc->df_val, &s_ref.df, 1e-15},
                std::tuple{&y.csc->dq_val, &s_ref.dq, 1e-26}}) {
                Vec expected(values->size());
                for (auto e : *derivatives) {
                    int slot = y.csc->pattern->find_slot(e.row, e.col);
                    if (slot < 0) assert(e.value == 0);
                    else expected[slot] += e.value;
                }
                for (size_t i=0; i<expected.size(); ++i)
                    close("CSC derivative", values->at(i), expected[i], eps, 1e-11);
            }
        }

        // Verify the projected rail solve against the full triplet system.
        Vec rhs_fast = s_fast.f, rhs_ref = s_ref.f;
        for (double& v : rhs_fast) v = -v;
        for (double& v : rhs_ref) v = -v;
        // Zero Vdd constraint residual so folded DC rail column elimination is exact.
        for (const auto& d : c.devices)
            if (d.kind == Kind::V && d.name == "Vdd") { rhs_fast[d.branch] = rhs_ref[d.branch] = 0.0; }
        Linear lin_fast, lin_ref;
        Stats st1, st2;
        lin_fast.solve(s_fast, 1e11, rhs_fast, st1);
        lin_ref.solve(s_ref, 1e11, rhs_ref, st2);
        for (int i = 0; i < c.size(); ++i)
            close("chain Direct-CSC vs Triplet solve dx", rhs_fast[i], rhs_ref[i], 1e-12, 1e-10);
    }
}

// BDF applies native C, L and MOS overlap capacitance to increments.
// Mutual flux and nonlinear charge still belong to Q. A ramp with
// equal endpoints has a fixed derivative but is not a native C.
void test_split_storage() {
    Circuit c = parse_inline(R"(
V1 rail 0 1
C1 rail a 2p
C2 rail 0 c0=3p c1=3p t0=1u t1=2u
C3 a 0 c0=4p vc1=.2 vc2=.3
M1 b rail a 0 n w=1u l=.5u
.model n nmos (vto=.4 kp=200u cgs=5p cgd=7p)
L1 a 0 1m
L2 b 0 4m
K12 L1 L2 .5
.tran to=3u
.measure q i(V1) integral
.end
)", "mixed_storage");
    assert(use_compiled_plan(c));
    DevicePlan plan(c);
    plan.split_storage();
    CompiledPlan split(c, {.split_storage=true});
    System full, raw, direct, clipped;
    Vec x(c.size());
    for (int t = 0; t < 13; ++t) {
        double time = t * .5e-6;
        for (int i = 0; i < c.size(); ++i) x[i] = .5*std::cos(.7*(i+t));
        stamp(c, x, time, full);
        plan.evaluate(x, time, raw);
        split.evaluate_direct(x, time, time, direct, nullptr, true, nullptr, true);
        split.evaluate_direct(x, time, time, clipped);
        Vec reconstructed = direct.q;
        plan.add_storage(x, reconstructed);
        for (int i = 0; i < c.size(); ++i) {
            close("split Q", direct.q[i], raw.q[i], 1e-26, 1e-13);
            close("clipped Q", clipped.q[i], raw.q[i], 1e-26, 1e-13);
            close("reconstructed Q", reconstructed[i], full.q[i], 1e-26, 1e-13);
            for (int j = 0; j < c.size(); ++j) {
                int slot = direct.csc->pattern->find_slot(i,j);
                double d = slot < 0 ? 0 : direct.csc->dq_val[slot];
                double expected = jac_entry(full.dq,i,j);
                close("split CSC", d, expected, 1e-26, 1e-13);
                close("split triplets", jac_entry(direct.dq,i,j), expected, 1e-26, 1e-13);
            }
        }
    }
}

void test_constant_motion() {
    Circuit c = parse_inline(R"(
V1 rail 0 1
C1 rail 0 c0=2p c1=2p t0=1u t1=2u
.tran to=3u
.measure q i(V1) integral
.end
)", "equal");
    CompiledPlan fixed(c);
    auto& p = c.devices.at(1).physics->params;
    assert(!fixed.has_time_varying_charge());
    Vec points, product, slope;
    fixed.breakpoints(points);
    assert(points.empty());
    Vec x{1.25, 0.}, weights{2., 0.};
    System y;
    for (double t : {0., 1e-6, 1.5e-6, 2e-6, 3e-6}) {
        fixed.evaluate_direct(x, t, t, y);
        fixed.evaluate_dq_dt(x, t, slope);
        fixed.evaluate_vjp_x(x, t, Vec(c.size()), weights, product);
        int slot = y.csc->pattern->find_slot(0, 0);
        assert(slot >= 0 && y.csc->dq_val[slot] == p[0]);
        assert(y.q[0] == p[0]*x[0] && product[0] == p[0]*weights[0]);
        assert(slope == Vec(c.size()));
    }

    // One ulp of actual motion must still earn a time-dependent stamp.
    auto edit = p;
    edit[1] = std::nextafter(p[0], infinity);
    assert(!fixed.update_instance_params(1, edit));
    Circuit changed = c;
    prepare_physics(changed);
    changed.devices.at(1).physics->params = edit;
    CompiledPlan moving(changed);
    assert(moving.has_time_varying_charge());
    moving.evaluate_dq_dt(x, 1.5e-6, slope);
    close("tiny motion", slope[0], x[0]*(edit[1]-edit[0])/(edit[3]-edit[2]), 0., 1e-15);
}

void test_rebind() {
    Circuit c = parse_inline(R"(
V1 in 0 1.2
.model n ekvn cgs=1p cgd=.2p
M1 out in 0 0 n w=1u l=.2u
M2 z in 0 0 n w=1u l=.2u
R1 in out 100
R2 in z 100
.op
.measure bias v(out)
.end
)", "rebind");
    CompiledPlan plan(c, {SimdBackend::Auto, true, false});
    Vec x(c.size(), .6);
    x[0] = 1.2;
    System current, reference;
    plan.evaluate_direct(x, 0, 0, current);
    System saved = current;
    auto params = c.devices.at(2).physics->params;
    params[0] = -1;
    assert(!plan.update_instance_params(2, params));
    params[0] = 1;
    params[17] = 2e-6;
    assert(plan.update_instance_params(2, params));
    plan.update_temperature(85.);
    Circuit changed = c;
    changed.opt.temp_c = 85.;
    prepare_physics(changed);
    changed.devices.at(2).physics->params[17] = params[17];
    for (double rail : {1.2, 1.1, 1.2}) {
        x[0] = rail;
        plan.evaluate_direct(x, 0, 0, current);
        stamp(changed, x, 0, reference);
        for (int i=0; i<c.size(); ++i) {
            close("edited current", current.f[i], reference.f[i], 1e-16, 1e-12);
            close("edited charge", current.q[i], reference.q[i], 1e-25, 1e-12);
        }
    }
    assert(saved.csc != current.csc && saved.f != current.f);

    // Mixed legacy devices keep their original evaluator. The opaque
    // stamps contribute to both the matrix and the transpose product.
    Circuit mixed = parse_inline(R"(
.model ideal d is=1e-12
D1 d 0 ideal
D2 d 0 hot
.model hot d is=1e-14 rth=200 cth=1u
R1 d 0 1k
.op
.measure rise v(@D2[dt])
.end
)", "mixed");
    CompiledPlan m(mixed);
    assert(m.has_opaque_devices());
    Vec bias{.55,1.}, uf{.5,-.2}, uq{3.,4.}, product, expected(mixed.size());
    stamp(mixed, bias, 0, reference);
    for (auto e : reference.df) expected[e.col] += uf[e.row]*e.value;
    for (auto e : reference.dq) expected[e.col] += uq[e.row]*e.value;
    m.evaluate_vjp_x(bias, 0, uf, uq, product);
    m.evaluate_direct(bias,0,0,current);
    for (int i=0; i<mixed.size(); ++i) {
        close("mixed transpose", product[i], expected[i], 1e-16, 1e-12);
        close("mixed stamp", current.f[i], reference.f[i], 1e-16, 1e-12);
    }
}

void test_comparator() {
    PhysicsModel relay;
    relay.id = "relay";
    relay.ports = {{"output"},{"input"}};
    relay.build = [](PhysicsBuilder& b) {
        b.add_F(0, b.var(0) - ir_select(b.var(1) > 0.5, 5., 0.));
    };
    relay.finalize();
    // A constant derivative is insufficient for a linear step when
    // the intercept changes with the input.
    auto k = compile_kernel(relay, {});
    assert(!k.is_linear);
    assert(k.out_df.size() == 1 && k.out_df[0].col == 0);
    KernelCompileSpec grounded;
    grounded.port_class = {0,-1};
    assert(compile_kernel(relay, grounded).is_linear);
}

// A mixed law exercises libm fallback instructions interleaved with
// vector arithmetic. Compare both AD directions to explicit partials,
// including a tile tail and a different Jacobian in every lane.
void test_behavior_math() {
    PhysicsModel law;
    law.id = "mixed_math";
    law.ports = {{"x"},{"y"}};
    law.build = [](PhysicsBuilder& b) {
        Expr x = b.var(0), y = b.var(1);
        auto unary = [](IrOp op, Expr a) { return a.graph()->unary(op,a.id()); };
        auto pair = [&](IrOp op) { return x.graph()->binary(op,x.id(),y.id()); };
        b.add_F(0,unary(IrOp::Cos,unary(IrOp::Sin,x)) + unary(IrOp::Sinh,x)
                  + unary(IrOp::Log10,y) + pair(IrOp::Atan2) + pair(IrOp::Hypot)
                  + unary(IrOp::Floor,y) + ir_pow(x,y));
    };
    law.finalize();
    auto kernel = compile_kernel(law,{});
    auto adjoint = compile_adjoint_kernel(law);
    constexpr int count = 11;
    Vec params{300.15}, hoisted;
    kernel.eval_setup(params,hoisted);
    SoaBatchData batch;
    batch.build(kernel,std::vector<Vec>(count,hoisted));
    assert(kernel.out_f.size() == 1 && kernel.out_df.size() == 2);
    for (auto backend : {SimdBackend::Scalar, SimdBackend::AVX2, SimdBackend::Auto}) {
        SimdWorkspace ws;
        ws.ensure(kernel.num_regs,kernel.num_live_vars);
        for (int i=0; i<count; ++i) {
            ws.vars[i] = .05 + .04*i;
            ws.vars[kSimdTileWidth+i] = 1.25 + .2*i;
        }
        execute_tile(batch,0,count,0,ws,backend);
        for (int i=0; i<count; ++i) {
            double x = ws.vars[i], y = ws.vars[kSimdTileWidth+i];
            double r = std::hypot(x,y);
            double f = std::cos(std::sin(x)) + std::sinh(x) + std::log10(y)
                     + std::atan2(x,y) + r + std::floor(y) + std::pow(x,y);
            double dx = -std::sin(std::sin(x))*std::cos(x) + std::cosh(x)
                      + y/(r*r) + x/r + y*std::pow(x,y-1);
            double dy = 1/(std::log(10.)*y) - x/(r*r) + y/r + std::log(x)*std::pow(x,y);
            auto read = [&](const OutputSlot& out) { return ws.regs[kSimdTileWidth*out.slot+i]; };
            close("law",read(kernel.out_f[0]),f,1e-13,1e-13);
            for (const auto& out : kernel.out_df)
                close("forward",read(out),out.col ? dy : dx,1e-13,1e-13);
            Vec df;
            adjoint.evaluate({x,y},0,params,{1,0},{0,0},&df,nullptr,nullptr,nullptr);
            close("reverse x",df[0],dx,1e-13,1e-13);
            close("reverse y",df[1],dy,1e-13,1e-13);
        }
    }
}

void test_hessian_zero_adjoint() {
    // 1. Minimal model f(x) = x * (x / k) evaluated at x = 0:
    //    df/dx = 2*x/k = 0 at x = 0, so first-order adjoint through the product
    //    vanishes, yet d^2f/dx^2 = 2/k and d^2f/(dx dk) = 0 must stay exact.
    PhysicsModel quad;
    quad.id = "test_quad";
    quad.ports = {{"p", false, false, 0.0}};
    quad.params = {{"k", Stage::Model, 2.5, true, false, true}};
    quad.build = [](PhysicsBuilder& b) {
        Expr x = b.var(0);
        Expr k = b.param("k");
        b.add_F(0, x * (x / k));
    };
    quad.finalize();
    HessianKernel hk = compile_hessian_kernel(quad);
    Vec x{0.0}, params{2.5, 300.15}, uf{1.0}, vf{1.0}, uq{0.0}, vq{0.0};
    Vec hxf, hxq, hpf, hpq;
    hk.evaluate(x, 0.0, params, uf, vf, uq, vq, &hxf, &hxq, &hpf, &hpq);
    close("hessian quad d2f/dx2 at x=0", hxf[0], 2.0 / 2.5, 1e-15, 1e-14);
    close("hessian quad d2f/dxdk at x=0", hpf[0], 0.0, 1e-15, 1e-14);

    // Nonzero x = 3.0: d2f/dx2 = 2/k, d2f/(dx dk) = -2*x / k^2
    x[0] = 3.0;
    hk.evaluate(x, 0.0, params, uf, vf, uq, vq, &hxf, &hxq, &hpf, &hpq);
    close("hessian quad d2f/dx2 at x=3", hxf[0], 2.0 / 2.5, 1e-15, 1e-14);
    close("hessian quad d2f/dxdk at x=3", hpf[0], -2.0 * 3.0 / (2.5 * 2.5), 1e-15, 1e-14);

    // 2. Thermal diode row F_dt = dt/rth - V*I(V, dt) at V = 0, dt = 0:
    //    dF_dt/dV = 0 at V = 0, yet d^2F_dt/dV^2 = -2*g with g = Is / Vt!
    const auto& td = thermal_diode_model();
    const auto& thk = cached_hessian_kernel(td);
    Vec tparams(td.params.size());
    for (size_t i = 0; i < td.params.size(); ++i) tparams[i] = td.params[i].default_value;
    tparams[td.find_param("is")] = 0.01;
    tparams[td.find_param("rth")] = 1.0;
    tparams[td.temp_k_param] = 300.15;
    // Ports: [anode=0, cathode=1, internal_dt=2, sink=3]
    Vec tx{0.0, 0.0, 0.0, 0.0};
    Vec tuf{0.0, 0.0, 1.0, 0.0}; // adjoint on dt row only
    Vec tvf{1.0, 0.0, 0.0, 0.0}; // AC excitation on anode V = 1
    Vec tuq(4, 0.0), tvq(4, 0.0);
    thk.evaluate(tx, 0.0, tparams, tuf, tvf, tuq, tvq, &hxf, &hxq, &hpf, &hpq);
    const double vt = 1.380649e-23 * 300.15 / 1.602176634e-19;
    const double g = 0.01 / vt;
    close("thermal_diode d2F_dt/dV^2 at V=0", hxf[0], -2.0 * g, 1e-12, 1e-12);
    close("thermal_diode d2F_dt/dVdVc at V=0", hxf[1], +2.0 * g, 1e-12, 1e-12);
}

} // namespace

int main() {
    test_simd_math();
    test_ekv_mos_physics();
    test_sat_inductor();
    test_thermal_diode();
    test_constant_motion();
    test_split_storage();
    test_rebind();
    test_ekv_circuits();
    test_comparator();
    test_behavior_math();
    test_hessian_zero_adjoint();
    return 0;
}
