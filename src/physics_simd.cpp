#include "physics_simd.hpp"

#include <algorithm>
#include <cmath>
#include <cstring>

#if defined(__x86_64__) || defined(_M_X64)
#include <immintrin.h>
#define MIRCH_X86_64 1
#else
#define MIRCH_X86_64 0
#endif

namespace mirch {

SimdBackend detect_simd_backend() {
#if MIRCH_X86_64 && (defined(__GNUC__) || defined(__clang__))
    static const SimdBackend detected = []() {
        if (__builtin_cpu_supports("avx512f") &&
            __builtin_cpu_supports("avx512dq") &&
            __builtin_cpu_supports("avx512vl") &&
            __builtin_cpu_supports("fma")) {
            return SimdBackend::AVX512;
        }
        if (__builtin_cpu_supports("avx2") && __builtin_cpu_supports("fma")) {
            return SimdBackend::AVX2;
        }
        return SimdBackend::Scalar;
    }();
    return detected;
#else
    return SimdBackend::Scalar;
#endif
}

SimdBackend select_backend(SimdBackend requested) {
    const auto supported = detect_simd_backend();
    return requested == SimdBackend::Auto ? supported : std::min(requested, supported);
}

const char* simd_backend_name(SimdBackend b) {
    if (b == SimdBackend::Auto) b = detect_simd_backend();
    switch (b) {
    case SimdBackend::AVX512: return "avx512";
    case SimdBackend::AVX2: return "avx2";
    default: return "scalar";
    }
}

void SoaBatchData::build(const CompiledKernel& kernel,
                         const std::vector<std::vector<double>>& per_instance) {
    count = static_cast<int>(per_instance.size());
    padded = ((count + 7) / 8) * 8;
    if (padded == 0) padded = 8;
    num_hoisted = kernel.num_hoisted;
    hoisted_is_uniform.assign(num_hoisted, 1);
    hoisted_uniform.assign(num_hoisted, 0.0);
    if (num_hoisted > 0) {
        hoisted_lanes.resize(static_cast<size_t>(num_hoisted) * padded, 0.0);
        for (int h = 0; h < num_hoisted; ++h) {
            double first = count > 0 ? per_instance[0][h] : 0.0;
            hoisted_uniform[h] = first;
            bool all_same = true;
            double* dst = hoisted_lanes.data() + static_cast<size_t>(h) * padded;
            for (int i = 0; i < count; ++i) {
                double v = per_instance[i][h];
                dst[i] = v;
                if (v != first) all_same = false;
            }
            // Pad tail lanes with lane 0 so inactive SIMD lanes never hit divide-by-zero/NaN.
            for (int i = count; i < padded; ++i) dst[i] = first;
            hoisted_is_uniform[h] = all_same ? 1 : 0;
        }
    }
    ops = kernel.bias_ops;
    for (auto& ins : ops) {
        if (ins.op == IrOp::LoadHoistedLane && ins.a < num_hoisted && hoisted_is_uniform[ins.a])
            ins.op = IrOp::LoadHoistedUniform;
    }
}

void SoaBatchData::update_lane(int lane, const std::vector<double>& hoisted) {
    if (lane < 0 || lane >= count) return;
    bool changed_uniform = false;
    for (int h = 0; h < num_hoisted; ++h) {
        double v = hoisted[h];
        double* dst = hoisted_lanes.data() + static_cast<size_t>(h) * padded;
        dst[lane] = v;
        if (lane == 0) {
            for (int i = count; i < padded; ++i) dst[i] = v;
        }
        if (hoisted_is_uniform[h] && v != hoisted_uniform[h]) {
            hoisted_is_uniform[h] = 0;
            changed_uniform = true;
        }
    }
    if (changed_uniform) {
        for (auto& ins : ops) {
            if (ins.op == IrOp::LoadHoistedUniform && ins.a < num_hoisted && !hoisted_is_uniform[ins.a])
                ins.op = IrOp::LoadHoistedLane;
        }
    }
}

namespace {

// --- Portable Scalar Backend ---

void execute_tile_scalar(const SoaBatchData& batch, int offset, int tile_count,
                         double time, SimdWorkspace& ws) {
    double* regs = ws.regs.data();
    const double* vars = ws.vars.data();
    const double* hlanes = batch.hoisted_lanes.data();
    const int stride = batch.padded;

    for (const auto& ins : batch.ops) {
        double* __restrict__ d = regs + static_cast<size_t>(ins.dst) * kSimdTileWidth;
        switch (ins.op) {
        case IrOp::LoadConst: {
            const double v = ins.imm;
            for (int i = 0; i < tile_count; ++i) d[i] = v;
            break;
        }
        case IrOp::LoadHoistedUniform: {
            const double v = batch.hoisted_uniform[ins.a];
            for (int i = 0; i < tile_count; ++i) d[i] = v;
            break;
        }
        case IrOp::LoadHoistedLane: {
            const double* __restrict__ s = hlanes + static_cast<size_t>(ins.a) * stride + offset;
            for (int i = 0; i < tile_count; ++i) d[i] = s[i];
            break;
        }
        case IrOp::LoadVar: {
            const double* __restrict__ s = vars + static_cast<size_t>(ins.a) * kSimdTileWidth;
            for (int i = 0; i < tile_count; ++i) d[i] = s[i];
            break;
        }
        case IrOp::LoadTime:
            for (int i = 0; i < tile_count; ++i) d[i] = time;
            break;
        case IrOp::Neg: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            for (int i = 0; i < tile_count; ++i) d[i] = -a[i];
            break;
        }
        case IrOp::Sqrt: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            for (int i = 0; i < tile_count; ++i) d[i] = std::sqrt(a[i]);
            break;
        }
        case IrOp::Exp: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            for (int i = 0; i < tile_count; ++i) d[i] = std::exp(a[i]);
            break;
        }
        case IrOp::Expm1: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            for (int i = 0; i < tile_count; ++i) d[i] = std::expm1(a[i]);
            break;
        }
        case IrOp::Log: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            for (int i = 0; i < tile_count; ++i) d[i] = std::log(a[i]);
            break;
        }
        case IrOp::Log1p: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            for (int i = 0; i < tile_count; ++i) d[i] = std::log1p(a[i]);
            break;
        }
        case IrOp::Tanh: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            for (int i = 0; i < tile_count; ++i) d[i] = std::tanh(a[i]);
            break;
        }
        case IrOp::Softplus: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            for (int i = 0; i < tile_count; ++i) d[i] = eval_softplus(a[i]);
            break;
        }
        case IrOp::Sigmoid: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            for (int i = 0; i < tile_count; ++i) d[i] = eval_sigmoid(a[i]);
            break;
        }
        case IrOp::Abs: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            for (int i = 0; i < tile_count; ++i) d[i] = std::abs(a[i]);
            break;
        }
        case IrOp::Add: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            const double* __restrict__ b = regs + static_cast<size_t>(ins.b) * kSimdTileWidth;
            for (int i = 0; i < tile_count; ++i) d[i] = a[i] + b[i];
            break;
        }
        case IrOp::Sub: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            const double* __restrict__ b = regs + static_cast<size_t>(ins.b) * kSimdTileWidth;
            for (int i = 0; i < tile_count; ++i) d[i] = a[i] - b[i];
            break;
        }
        case IrOp::Mul: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            const double* __restrict__ b = regs + static_cast<size_t>(ins.b) * kSimdTileWidth;
            for (int i = 0; i < tile_count; ++i) d[i] = a[i] * b[i];
            break;
        }
        case IrOp::Div: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            const double* __restrict__ b = regs + static_cast<size_t>(ins.b) * kSimdTileWidth;
            for (int i = 0; i < tile_count; ++i) d[i] = a[i] / b[i];
            break;
        }
        case IrOp::Pow: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            const double* __restrict__ b = regs + static_cast<size_t>(ins.b) * kSimdTileWidth;
            for (int i = 0; i < tile_count; ++i) d[i] = std::pow(a[i], b[i]);
            break;
        }
        case IrOp::Min: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            const double* __restrict__ b = regs + static_cast<size_t>(ins.b) * kSimdTileWidth;
            for (int i = 0; i < tile_count; ++i) d[i] = a[i] < b[i] ? a[i] : b[i];
            break;
        }
        case IrOp::Max: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            const double* __restrict__ b = regs + static_cast<size_t>(ins.b) * kSimdTileWidth;
            for (int i = 0; i < tile_count; ++i) d[i] = a[i] > b[i] ? a[i] : b[i];
            break;
        }
        case IrOp::CmpLt: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            const double* __restrict__ b = regs + static_cast<size_t>(ins.b) * kSimdTileWidth;
            for (int i = 0; i < tile_count; ++i) d[i] = a[i] < b[i] ? 1.0 : 0.0;
            break;
        }
        case IrOp::CmpLe: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            const double* __restrict__ b = regs + static_cast<size_t>(ins.b) * kSimdTileWidth;
            for (int i = 0; i < tile_count; ++i) d[i] = a[i] <= b[i] ? 1.0 : 0.0;
            break;
        }
        case IrOp::CmpGt: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            const double* __restrict__ b = regs + static_cast<size_t>(ins.b) * kSimdTileWidth;
            for (int i = 0; i < tile_count; ++i) d[i] = a[i] > b[i] ? 1.0 : 0.0;
            break;
        }
        case IrOp::CmpGe: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            const double* __restrict__ b = regs + static_cast<size_t>(ins.b) * kSimdTileWidth;
            for (int i = 0; i < tile_count; ++i) d[i] = a[i] >= b[i] ? 1.0 : 0.0;
            break;
        }
        case IrOp::Select: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            const double* __restrict__ b = regs + static_cast<size_t>(ins.b) * kSimdTileWidth;
            const double* __restrict__ c = regs + static_cast<size_t>(ins.c) * kSimdTileWidth;
            for (int i = 0; i < tile_count; ++i) d[i] = (a[i] != 0.0) ? b[i] : c[i];
            break;
        }
        case IrOp::Fma: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            const double* __restrict__ b = regs + static_cast<size_t>(ins.b) * kSimdTileWidth;
            const double* __restrict__ c = regs + static_cast<size_t>(ins.c) * kSimdTileWidth;
            for (int i = 0; i < tile_count; ++i) d[i] = std::fma(a[i], b[i], c[i]);
            break;
        }
        case IrOp::Fnma: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            const double* __restrict__ b = regs + static_cast<size_t>(ins.b) * kSimdTileWidth;
            const double* __restrict__ c = regs + static_cast<size_t>(ins.c) * kSimdTileWidth;
            for (int i = 0; i < tile_count; ++i) d[i] = std::fma(-a[i], b[i], c[i]);
            break;
        }
        case IrOp::Fms: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            const double* __restrict__ b = regs + static_cast<size_t>(ins.b) * kSimdTileWidth;
            const double* __restrict__ c = regs + static_cast<size_t>(ins.c) * kSimdTileWidth;
            for (int i = 0; i < tile_count; ++i) d[i] = std::fma(a[i], b[i], -c[i]);
            break;
        }
        default:
            break;
        }
    }
}

#if MIRCH_X86_64 && (defined(__GNUC__) || defined(__clang__))

// --- AVX-512 Vector Math ---

constexpr double kInvLn2 = 1.44269504088896340736;
constexpr double kLn2Hi = 0x1.62e42fee00000p-1; // Exact 32-bit mantissa -> k*kLn2Hi exact for |k|<=1024
constexpr double kLn2Lo = 0x1.a39ef35793c76p-33;
constexpr double kSqrt2 = 1.41421356237309504880;

// Taylor coefficients 1/n! for exp(r) on |r| <= ln(2)/2 (degree 13).
constexpr double kExpC2  = 1.0 / 2.0;
constexpr double kExpC3  = 1.0 / 6.0;
constexpr double kExpC4  = 1.0 / 24.0;
constexpr double kExpC5  = 1.0 / 120.0;
constexpr double kExpC6  = 1.0 / 720.0;
constexpr double kExpC7  = 1.0 / 5040.0;
constexpr double kExpC8  = 1.0 / 40320.0;
constexpr double kExpC9  = 1.0 / 362880.0;
constexpr double kExpC10 = 1.0 / 3628800.0;
constexpr double kExpC11 = 1.0 / 39916800.0;
constexpr double kExpC12 = 1.0 / 479001600.0;
constexpr double kExpC13 = 1.0 / 6227020800.0;

// Odd polynomial coefficients 1/(2k+1) for log(m) = 2*s*(1 + s^2/3 + ... + s^18/19) on |s| <= 0.1716.
constexpr double kLogC1 = 1.0 / 3.0;
constexpr double kLogC2 = 1.0 / 5.0;
constexpr double kLogC3 = 1.0 / 7.0;
constexpr double kLogC4 = 1.0 / 9.0;
constexpr double kLogC5 = 1.0 / 11.0;
constexpr double kLogC6 = 1.0 / 13.0;
constexpr double kLogC7 = 1.0 / 15.0;
constexpr double kLogC8 = 1.0 / 17.0;
constexpr double kLogC9 = 1.0 / 19.0;

__attribute__((target("avx512f,avx512dq,avx512vl,fma")))
inline __m512d avx512_abs_pd(__m512d x) {
    return _mm512_andnot_pd(_mm512_set1_pd(-0.0), x);
}

__attribute__((target("avx512f,avx512dq,avx512vl,fma")))
inline __m512d avx512_exp_poly_m1(__m512d r) {
    // Estrin evaluation of r + r^2*(c2 + r*c3 + ...).
    __m512d r2 = _mm512_mul_pd(r, r);
    __m512d r4 = _mm512_mul_pd(r2, r2);
    __m512d r8 = _mm512_mul_pd(r4, r4);

    __m512d p01 = _mm512_fmadd_pd(r, _mm512_set1_pd(kExpC3), _mm512_set1_pd(kExpC2));
    __m512d p23 = _mm512_fmadd_pd(r, _mm512_set1_pd(kExpC5), _mm512_set1_pd(kExpC4));
    __m512d p45 = _mm512_fmadd_pd(r, _mm512_set1_pd(kExpC7), _mm512_set1_pd(kExpC6));
    __m512d p67 = _mm512_fmadd_pd(r, _mm512_set1_pd(kExpC9), _mm512_set1_pd(kExpC8));
    __m512d p89 = _mm512_fmadd_pd(r, _mm512_set1_pd(kExpC11), _mm512_set1_pd(kExpC10));
    __m512d pAB = _mm512_fmadd_pd(r, _mm512_set1_pd(kExpC13), _mm512_set1_pd(kExpC12));

    __m512d q0 = _mm512_fmadd_pd(r2, p23, p01);
    __m512d q1 = _mm512_fmadd_pd(r2, p67, p45);
    __m512d q2 = _mm512_fmadd_pd(r2, pAB, p89);

    __m512d s0 = _mm512_fmadd_pd(r4, q1, q0);
    __m512d tail = _mm512_fmadd_pd(r8, q2, s0);
    return _mm512_fmadd_pd(r2, tail, r);
}

__attribute__((target("avx512f,avx512dq,avx512vl,fma")))
inline __m512d avx512_exp_pd(__m512d x) {
    __mmask8 bad = _mm512_cmp_pd_mask(avx512_abs_pd(x), _mm512_set1_pd(700.0), _CMP_NLE_UQ);
    __m512d k = _mm512_roundscale_pd(_mm512_mul_pd(x, _mm512_set1_pd(kInvLn2)),
                                     _MM_FROUND_TO_NEAREST_INT | _MM_FROUND_NO_EXC);
    __m512d r = _mm512_fnmadd_pd(k, _mm512_set1_pd(kLn2Hi), x);
    r = _mm512_fnmadd_pd(k, _mm512_set1_pd(kLn2Lo), r);
    __m512d p = _mm512_add_pd(_mm512_set1_pd(1.0), avx512_exp_poly_m1(r));
    __m512d res = _mm512_scalef_pd(p, k);
    if (__builtin_expect(bad != 0, 0)) {
        alignas(64) double vx[8], vr[8];
        _mm512_store_pd(vx, x);
        _mm512_store_pd(vr, res);
        for (int i = 0; i < 8; ++i)
            if (bad & (1u << i)) vr[i] = std::exp(vx[i]);
        res = _mm512_load_pd(vr);
    }
    return res;
}

__attribute__((target("avx512f,avx512dq,avx512vl,fma")))
inline __m512d avx512_expm1_pd(__m512d x) {
    __mmask8 bad = _mm512_cmp_pd_mask(avx512_abs_pd(x), _mm512_set1_pd(700.0), _CMP_NLE_UQ);
    __m512d k = _mm512_roundscale_pd(_mm512_mul_pd(x, _mm512_set1_pd(kInvLn2)),
                                     _MM_FROUND_TO_NEAREST_INT | _MM_FROUND_NO_EXC);
    __m512d r = _mm512_fnmadd_pd(k, _mm512_set1_pd(kLn2Hi), x);
    r = _mm512_fnmadd_pd(k, _mm512_set1_pd(kLn2Lo), r);
    __m512d pm1 = avx512_exp_poly_m1(r);
    __m512d scaled = _mm512_sub_pd(_mm512_scalef_pd(_mm512_add_pd(_mm512_set1_pd(1.0), pm1), k),
                                   _mm512_set1_pd(1.0));
    __mmask8 kzero = _mm512_cmp_pd_mask(k, _mm512_setzero_pd(), _CMP_EQ_OQ);
    __m512d res = _mm512_mask_blend_pd(kzero, scaled, pm1);
    if (__builtin_expect(bad != 0, 0)) {
        alignas(64) double vx[8], vr[8];
        _mm512_store_pd(vx, x);
        _mm512_store_pd(vr, res);
        for (int i = 0; i < 8; ++i)
            if (bad & (1u << i)) vr[i] = std::expm1(vx[i]);
        res = _mm512_load_pd(vr);
    }
    return res;
}

__attribute__((target("avx512f,avx512dq,avx512vl,fma")))
inline __m512d avx512_log_poly_s(__m512d s) {
    __m512d s2 = _mm512_mul_pd(s, s);
    __m512d s4 = _mm512_mul_pd(s2, s2);
    __m512d s8 = _mm512_mul_pd(s4, s4);

    __m512d p0 = _mm512_fmadd_pd(s2, _mm512_set1_pd(kLogC2), _mm512_set1_pd(kLogC1));
    __m512d p1 = _mm512_fmadd_pd(s2, _mm512_set1_pd(kLogC4), _mm512_set1_pd(kLogC3));
    __m512d p2 = _mm512_fmadd_pd(s2, _mm512_set1_pd(kLogC6), _mm512_set1_pd(kLogC5));
    __m512d p3 = _mm512_fmadd_pd(s2, _mm512_set1_pd(kLogC8), _mm512_set1_pd(kLogC7));

    __m512d q0 = _mm512_fmadd_pd(s4, p1, p0);
    __m512d q1 = _mm512_fmadd_pd(s4, p3, p2);
    __m512d poly = _mm512_fmadd_pd(s8, _mm512_fmadd_pd(s8, _mm512_set1_pd(kLogC9), q1), q0);
    __m512d two_s = _mm512_add_pd(s, s);
    return _mm512_fmadd_pd(_mm512_mul_pd(two_s, s2), poly, two_s);
}

__attribute__((target("avx512f,avx512dq,avx512vl,fma")))
inline __m512d avx512_log_pd(__m512d x) {
    __mmask8 lo = _mm512_cmp_pd_mask(x, _mm512_set1_pd(2.2250738585072014e-308), _CMP_NGE_UQ);
    __mmask8 hi = _mm512_cmp_pd_mask(x, _mm512_set1_pd(1.7976931348623157e+308), _CMP_NLE_UQ);
    __mmask8 bad = lo | hi;
    __m512d e = _mm512_getexp_pd(x);
    __m512d m = _mm512_getmant_pd(x, _MM_MANT_NORM_1_2, _MM_MANT_SIGN_zero);
    __mmask8 gt = _mm512_cmp_pd_mask(m, _mm512_set1_pd(kSqrt2), _CMP_GT_OQ);
    m = _mm512_mask_mul_pd(m, gt, m, _mm512_set1_pd(0.5));
    e = _mm512_mask_add_pd(e, gt, e, _mm512_set1_pd(1.0));
    __m512d s = _mm512_div_pd(_mm512_sub_pd(m, _mm512_set1_pd(1.0)),
                              _mm512_add_pd(m, _mm512_set1_pd(1.0)));
    __m512d log_m = avx512_log_poly_s(s);
    __m512d res = _mm512_fmadd_pd(e, _mm512_set1_pd(kLn2Hi),
                                  _mm512_fmadd_pd(e, _mm512_set1_pd(kLn2Lo), log_m));
    if (__builtin_expect(bad != 0, 0)) {
        alignas(64) double vx[8], vr[8];
        _mm512_store_pd(vx, x);
        _mm512_store_pd(vr, res);
        for (int i = 0; i < 8; ++i)
            if (bad & (1u << i)) vr[i] = std::log(vx[i]);
        res = _mm512_load_pd(vr);
    }
    return res;
}

__attribute__((target("avx512f,avx512dq,avx512vl,fma")))
inline __m512d avx512_log1p_pd(__m512d x) {
    __mmask8 small = _mm512_cmp_pd_mask(avx512_abs_pd(x), _mm512_set1_pd(0.25), _CMP_LE_OQ);
    __m512d s_small = _mm512_div_pd(x, _mm512_add_pd(_mm512_set1_pd(2.0), x));
    __m512d res_small = avx512_log_poly_s(s_small);
    if (small == 0xFF) return res_small;
    __m512d res_large = avx512_log_pd(_mm512_add_pd(_mm512_set1_pd(1.0), x));
    return _mm512_mask_blend_pd(small, res_large, res_small);
}

__attribute__((target("avx512f,avx512dq,avx512vl,fma")))
inline __m512d avx512_tanh_pd(__m512d x) {
    __m512d sign_mask = _mm512_set1_pd(-0.0);
    __m512d sign = _mm512_and_pd(x, sign_mask);
    __m512d ax = _mm512_andnot_pd(sign_mask, x);
    __m512d e = avx512_expm1_pd(_mm512_mul_pd(_mm512_set1_pd(-2.0), ax));
    __m512d mag = _mm512_div_pd(_mm512_xor_pd(e, sign_mask),
                                _mm512_add_pd(_mm512_set1_pd(2.0), e));
    __mmask8 sat = _mm512_cmp_pd_mask(ax, _mm512_set1_pd(19.0), _CMP_GT_OQ);
    mag = _mm512_mask_blend_pd(sat, mag, _mm512_set1_pd(1.0));
    return _mm512_xor_pd(mag, sign);
}

__attribute__((target("avx512f,avx512dq,avx512vl,fma")))
inline __m512d avx512_softplus_pd(__m512d x) {
    __m512d zero = _mm512_setzero_pd();
    __m512d ax = avx512_abs_pd(x);
    __m512d e = avx512_exp_pd(_mm512_sub_pd(zero, ax));
    __m512d mid = _mm512_add_pd(_mm512_max_pd(x, zero), avx512_log1p_pd(e));
    __mmask8 hi = _mm512_cmp_pd_mask(x, _mm512_set1_pd(35.0), _CMP_GT_OQ);
    __mmask8 lo = _mm512_cmp_pd_mask(x, _mm512_set1_pd(-35.0), _CMP_LT_OQ);
    __m512d res = _mm512_mask_blend_pd(hi, mid, x);
    if (__builtin_expect(lo != 0, 0)) {
        __m512d ex = avx512_exp_pd(x);
        res = _mm512_mask_blend_pd(lo, res, ex);
    }
    return res;
}

__attribute__((target("avx512f,avx512dq,avx512vl,fma")))
inline __m512d avx512_sigmoid_pd(__m512d x) {
    __m512d zero = _mm512_setzero_pd();
    __m512d one = _mm512_set1_pd(1.0);
    __m512d ax = avx512_abs_pd(x);
    __m512d e = avx512_exp_pd(_mm512_sub_pd(zero, ax));
    __m512d inv = _mm512_div_pd(one, _mm512_add_pd(one, e));
    __mmask8 neg = _mm512_cmp_pd_mask(x, zero, _CMP_LT_OQ);
    return _mm512_mask_mul_pd(inv, neg, e, inv);
}

__attribute__((target("avx512f,avx512dq,avx512vl,fma")))
inline __m512d avx512_pow_pd(__m512d a, __m512d b) {
    __mmask8 bad = _mm512_cmp_pd_mask(a, _mm512_setzero_pd(), _CMP_NGT_UQ);
    __m512d res = avx512_exp_pd(_mm512_mul_pd(b, avx512_log_pd(a)));
    if (__builtin_expect(bad != 0, 0)) {
        alignas(64) double va[8], vb[8], vr[8];
        _mm512_store_pd(va, a);
        _mm512_store_pd(vb, b);
        _mm512_store_pd(vr, res);
        for (int i = 0; i < 8; ++i)
            if (bad & (1u << i)) vr[i] = std::pow(va[i], vb[i]);
        res = _mm512_load_pd(vr);
    }
    return res;
}

// Strip-mined L1-resident AVX-512 tile executor (8 doubles per vector, up to 8 vectors = 64 lanes).
__attribute__((target("avx512f,avx512dq,avx512vl,fma")))
void execute_tile_avx512(const SoaBatchData& batch, int offset, int tile_count,
                         double time, SimdWorkspace& ws) {
    double* regs = ws.regs.data();
    const double* vars = ws.vars.data();
    const double* hlanes = batch.hoisted_lanes.data();
    const int stride = batch.padded;
    const int nvecs = (tile_count + 7) >> 3;
    const __m512d zero = _mm512_setzero_pd();
    const __m512d one = _mm512_set1_pd(1.0);
    const __m512d sign_bit = _mm512_set1_pd(-0.0);

    for (const auto& ins : batch.ops) {
        double* __restrict__ d = regs + static_cast<size_t>(ins.dst) * kSimdTileWidth;
        switch (ins.op) {
        case IrOp::LoadConst: {
            __m512d v = _mm512_set1_pd(ins.imm);
            for (int u = 0; u < nvecs; ++u) _mm512_store_pd(d + u * 8, v);
            break;
        }
        case IrOp::LoadHoistedUniform: {
            __m512d v = _mm512_set1_pd(batch.hoisted_uniform[ins.a]);
            for (int u = 0; u < nvecs; ++u) _mm512_store_pd(d + u * 8, v);
            break;
        }
        case IrOp::LoadHoistedLane: {
            const double* __restrict__ s = hlanes + static_cast<size_t>(ins.a) * stride + offset;
            for (int u = 0; u < nvecs; ++u)
                _mm512_store_pd(d + u * 8, _mm512_load_pd(s + u * 8));
            break;
        }
        case IrOp::LoadVar: {
            const double* __restrict__ s = vars + static_cast<size_t>(ins.a) * kSimdTileWidth;
            for (int u = 0; u < nvecs; ++u)
                _mm512_store_pd(d + u * 8, _mm512_load_pd(s + u * 8));
            break;
        }
        case IrOp::LoadTime: {
            __m512d v = _mm512_set1_pd(time);
            for (int u = 0; u < nvecs; ++u) _mm512_store_pd(d + u * 8, v);
            break;
        }
        case IrOp::Neg: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            for (int u = 0; u < nvecs; ++u)
                _mm512_store_pd(d + u * 8, _mm512_xor_pd(_mm512_load_pd(a + u * 8), sign_bit));
            break;
        }
        case IrOp::Abs: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            for (int u = 0; u < nvecs; ++u)
                _mm512_store_pd(d + u * 8, _mm512_andnot_pd(sign_bit, _mm512_load_pd(a + u * 8)));
            break;
        }
        case IrOp::Sqrt: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            for (int u = 0; u < nvecs; ++u)
                _mm512_store_pd(d + u * 8, _mm512_sqrt_pd(_mm512_load_pd(a + u * 8)));
            break;
        }
        case IrOp::Exp: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            for (int u = 0; u < nvecs; ++u)
                _mm512_store_pd(d + u * 8, avx512_exp_pd(_mm512_load_pd(a + u * 8)));
            break;
        }
        case IrOp::Expm1: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            for (int u = 0; u < nvecs; ++u)
                _mm512_store_pd(d + u * 8, avx512_expm1_pd(_mm512_load_pd(a + u * 8)));
            break;
        }
        case IrOp::Log: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            for (int u = 0; u < nvecs; ++u)
                _mm512_store_pd(d + u * 8, avx512_log_pd(_mm512_load_pd(a + u * 8)));
            break;
        }
        case IrOp::Log1p: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            for (int u = 0; u < nvecs; ++u)
                _mm512_store_pd(d + u * 8, avx512_log1p_pd(_mm512_load_pd(a + u * 8)));
            break;
        }
        case IrOp::Tanh: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            for (int u = 0; u < nvecs; ++u)
                _mm512_store_pd(d + u * 8, avx512_tanh_pd(_mm512_load_pd(a + u * 8)));
            break;
        }
        case IrOp::Softplus: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            for (int u = 0; u < nvecs; ++u)
                _mm512_store_pd(d + u * 8, avx512_softplus_pd(_mm512_load_pd(a + u * 8)));
            break;
        }
        case IrOp::Sigmoid: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            for (int u = 0; u < nvecs; ++u)
                _mm512_store_pd(d + u * 8, avx512_sigmoid_pd(_mm512_load_pd(a + u * 8)));
            break;
        }
        case IrOp::Add: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            const double* __restrict__ b = regs + static_cast<size_t>(ins.b) * kSimdTileWidth;
            for (int u = 0; u < nvecs; ++u)
                _mm512_store_pd(d + u * 8, _mm512_add_pd(_mm512_load_pd(a + u * 8), _mm512_load_pd(b + u * 8)));
            break;
        }
        case IrOp::Sub: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            const double* __restrict__ b = regs + static_cast<size_t>(ins.b) * kSimdTileWidth;
            for (int u = 0; u < nvecs; ++u)
                _mm512_store_pd(d + u * 8, _mm512_sub_pd(_mm512_load_pd(a + u * 8), _mm512_load_pd(b + u * 8)));
            break;
        }
        case IrOp::Mul: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            const double* __restrict__ b = regs + static_cast<size_t>(ins.b) * kSimdTileWidth;
            for (int u = 0; u < nvecs; ++u)
                _mm512_store_pd(d + u * 8, _mm512_mul_pd(_mm512_load_pd(a + u * 8), _mm512_load_pd(b + u * 8)));
            break;
        }
        case IrOp::Div: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            const double* __restrict__ b = regs + static_cast<size_t>(ins.b) * kSimdTileWidth;
            for (int u = 0; u < nvecs; ++u)
                _mm512_store_pd(d + u * 8, _mm512_div_pd(_mm512_load_pd(a + u * 8), _mm512_load_pd(b + u * 8)));
            break;
        }
        case IrOp::Pow: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            const double* __restrict__ b = regs + static_cast<size_t>(ins.b) * kSimdTileWidth;
            for (int u = 0; u < nvecs; ++u)
                _mm512_store_pd(d + u * 8, avx512_pow_pd(_mm512_load_pd(a + u * 8), _mm512_load_pd(b + u * 8)));
            break;
        }
        case IrOp::Min: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            const double* __restrict__ b = regs + static_cast<size_t>(ins.b) * kSimdTileWidth;
            for (int u = 0; u < nvecs; ++u)
                _mm512_store_pd(d + u * 8, _mm512_min_pd(_mm512_load_pd(a + u * 8), _mm512_load_pd(b + u * 8)));
            break;
        }
        case IrOp::Max: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            const double* __restrict__ b = regs + static_cast<size_t>(ins.b) * kSimdTileWidth;
            for (int u = 0; u < nvecs; ++u)
                _mm512_store_pd(d + u * 8, _mm512_max_pd(_mm512_load_pd(a + u * 8), _mm512_load_pd(b + u * 8)));
            break;
        }
        case IrOp::CmpLt: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            const double* __restrict__ b = regs + static_cast<size_t>(ins.b) * kSimdTileWidth;
            for (int u = 0; u < nvecs; ++u) {
                __mmask8 m = _mm512_cmp_pd_mask(_mm512_load_pd(a + u * 8), _mm512_load_pd(b + u * 8), _CMP_LT_OQ);
                _mm512_store_pd(d + u * 8, _mm512_mask_blend_pd(m, zero, one));
            }
            break;
        }
        case IrOp::CmpLe: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            const double* __restrict__ b = regs + static_cast<size_t>(ins.b) * kSimdTileWidth;
            for (int u = 0; u < nvecs; ++u) {
                __mmask8 m = _mm512_cmp_pd_mask(_mm512_load_pd(a + u * 8), _mm512_load_pd(b + u * 8), _CMP_LE_OQ);
                _mm512_store_pd(d + u * 8, _mm512_mask_blend_pd(m, zero, one));
            }
            break;
        }
        case IrOp::CmpGt: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            const double* __restrict__ b = regs + static_cast<size_t>(ins.b) * kSimdTileWidth;
            for (int u = 0; u < nvecs; ++u) {
                __mmask8 m = _mm512_cmp_pd_mask(_mm512_load_pd(a + u * 8), _mm512_load_pd(b + u * 8), _CMP_GT_OQ);
                _mm512_store_pd(d + u * 8, _mm512_mask_blend_pd(m, zero, one));
            }
            break;
        }
        case IrOp::CmpGe: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            const double* __restrict__ b = regs + static_cast<size_t>(ins.b) * kSimdTileWidth;
            for (int u = 0; u < nvecs; ++u) {
                __mmask8 m = _mm512_cmp_pd_mask(_mm512_load_pd(a + u * 8), _mm512_load_pd(b + u * 8), _CMP_GE_OQ);
                _mm512_store_pd(d + u * 8, _mm512_mask_blend_pd(m, zero, one));
            }
            break;
        }
        case IrOp::Select: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            const double* __restrict__ b = regs + static_cast<size_t>(ins.b) * kSimdTileWidth;
            const double* __restrict__ c = regs + static_cast<size_t>(ins.c) * kSimdTileWidth;
            for (int u = 0; u < nvecs; ++u) {
                __mmask8 m = _mm512_cmp_pd_mask(_mm512_load_pd(a + u * 8), zero, _CMP_NEQ_UQ);
                _mm512_store_pd(d + u * 8, _mm512_mask_blend_pd(m, _mm512_load_pd(c + u * 8), _mm512_load_pd(b + u * 8)));
            }
            break;
        }
        case IrOp::Fma: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            const double* __restrict__ b = regs + static_cast<size_t>(ins.b) * kSimdTileWidth;
            const double* __restrict__ c = regs + static_cast<size_t>(ins.c) * kSimdTileWidth;
            for (int u = 0; u < nvecs; ++u)
                _mm512_store_pd(d + u * 8, _mm512_fmadd_pd(_mm512_load_pd(a + u * 8), _mm512_load_pd(b + u * 8), _mm512_load_pd(c + u * 8)));
            break;
        }
        case IrOp::Fnma: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            const double* __restrict__ b = regs + static_cast<size_t>(ins.b) * kSimdTileWidth;
            const double* __restrict__ c = regs + static_cast<size_t>(ins.c) * kSimdTileWidth;
            for (int u = 0; u < nvecs; ++u)
                _mm512_store_pd(d + u * 8, _mm512_fnmadd_pd(_mm512_load_pd(a + u * 8), _mm512_load_pd(b + u * 8), _mm512_load_pd(c + u * 8)));
            break;
        }
        case IrOp::Fms: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            const double* __restrict__ b = regs + static_cast<size_t>(ins.b) * kSimdTileWidth;
            const double* __restrict__ c = regs + static_cast<size_t>(ins.c) * kSimdTileWidth;
            for (int u = 0; u < nvecs; ++u)
                _mm512_store_pd(d + u * 8, _mm512_fmsub_pd(_mm512_load_pd(a + u * 8), _mm512_load_pd(b + u * 8), _mm512_load_pd(c + u * 8)));
            break;
        }
        default:
            break;
        }
    }
}

// --- AVX2 + FMA Vector Math ---

__attribute__((target("avx2,fma")))
inline __m256d avx2_abs_pd(__m256d x) {
    return _mm256_andnot_pd(_mm256_set1_pd(-0.0), x);
}

__attribute__((target("avx2,fma")))
inline __m256d avx2_scalef_pd(__m256d p, __m256d k) {
    __m128i ki = _mm256_cvtpd_epi32(k);
    __m256i k64 = _mm256_cvtepi32_epi64(ki);
    __m256i exp_bits = _mm256_slli_epi64(_mm256_add_epi64(k64, _mm256_set1_epi64x(1023)), 52);
    return _mm256_mul_pd(p, _mm256_castsi256_pd(exp_bits));
}

__attribute__((target("avx2,fma")))
inline __m256d avx2_exp_poly_m1(__m256d r) {
    __m256d r2 = _mm256_mul_pd(r, r);
    __m256d r4 = _mm256_mul_pd(r2, r2);
    __m256d r8 = _mm256_mul_pd(r4, r4);

    __m256d p01 = _mm256_fmadd_pd(r, _mm256_set1_pd(kExpC3), _mm256_set1_pd(kExpC2));
    __m256d p23 = _mm256_fmadd_pd(r, _mm256_set1_pd(kExpC5), _mm256_set1_pd(kExpC4));
    __m256d p45 = _mm256_fmadd_pd(r, _mm256_set1_pd(kExpC7), _mm256_set1_pd(kExpC6));
    __m256d p67 = _mm256_fmadd_pd(r, _mm256_set1_pd(kExpC9), _mm256_set1_pd(kExpC8));
    __m256d p89 = _mm256_fmadd_pd(r, _mm256_set1_pd(kExpC11), _mm256_set1_pd(kExpC10));
    __m256d pAB = _mm256_fmadd_pd(r, _mm256_set1_pd(kExpC13), _mm256_set1_pd(kExpC12));

    __m256d q0 = _mm256_fmadd_pd(r2, p23, p01);
    __m256d q1 = _mm256_fmadd_pd(r2, p67, p45);
    __m256d q2 = _mm256_fmadd_pd(r2, pAB, p89);

    __m256d s0 = _mm256_fmadd_pd(r4, q1, q0);
    __m256d tail = _mm256_fmadd_pd(r8, q2, s0);
    return _mm256_fmadd_pd(r2, tail, r);
}

__attribute__((target("avx2,fma")))
inline __m256d avx2_exp_pd(__m256d x) {
    int bad = _mm256_movemask_pd(_mm256_cmp_pd(avx2_abs_pd(x), _mm256_set1_pd(700.0), _CMP_NLE_UQ));
    __m256d k = _mm256_round_pd(_mm256_mul_pd(x, _mm256_set1_pd(kInvLn2)),
                                _MM_FROUND_TO_NEAREST_INT | _MM_FROUND_NO_EXC);
    __m256d r = _mm256_fnmadd_pd(k, _mm256_set1_pd(kLn2Hi), x);
    r = _mm256_fnmadd_pd(k, _mm256_set1_pd(kLn2Lo), r);
    __m256d p = _mm256_add_pd(_mm256_set1_pd(1.0), avx2_exp_poly_m1(r));
    __m256d res = avx2_scalef_pd(p, k);
    if (__builtin_expect(bad != 0, 0)) {
        alignas(32) double vx[4], vr[4];
        _mm256_store_pd(vx, x);
        _mm256_store_pd(vr, res);
        for (int i = 0; i < 4; ++i)
            if (bad & (1 << i)) vr[i] = std::exp(vx[i]);
        res = _mm256_load_pd(vr);
    }
    return res;
}

__attribute__((target("avx2,fma")))
inline __m256d avx2_expm1_pd(__m256d x) {
    int bad = _mm256_movemask_pd(_mm256_cmp_pd(avx2_abs_pd(x), _mm256_set1_pd(700.0), _CMP_NLE_UQ));
    __m256d k = _mm256_round_pd(_mm256_mul_pd(x, _mm256_set1_pd(kInvLn2)),
                                _MM_FROUND_TO_NEAREST_INT | _MM_FROUND_NO_EXC);
    __m256d r = _mm256_fnmadd_pd(k, _mm256_set1_pd(kLn2Hi), x);
    r = _mm256_fnmadd_pd(k, _mm256_set1_pd(kLn2Lo), r);
    __m256d pm1 = avx2_exp_poly_m1(r);
    __m256d scaled = _mm256_sub_pd(avx2_scalef_pd(_mm256_add_pd(_mm256_set1_pd(1.0), pm1), k),
                                   _mm256_set1_pd(1.0));
    __m256d kzero = _mm256_cmp_pd(k, _mm256_setzero_pd(), _CMP_EQ_OQ);
    __m256d res = _mm256_blendv_pd(scaled, pm1, kzero);
    if (__builtin_expect(bad != 0, 0)) {
        alignas(32) double vx[4], vr[4];
        _mm256_store_pd(vx, x);
        _mm256_store_pd(vr, res);
        for (int i = 0; i < 4; ++i)
            if (bad & (1 << i)) vr[i] = std::expm1(vx[i]);
        res = _mm256_load_pd(vr);
    }
    return res;
}

__attribute__((target("avx2,fma")))
inline __m256d avx2_log_poly_s(__m256d s) {
    __m256d s2 = _mm256_mul_pd(s, s);
    __m256d s4 = _mm256_mul_pd(s2, s2);
    __m256d s8 = _mm256_mul_pd(s4, s4);

    __m256d p0 = _mm256_fmadd_pd(s2, _mm256_set1_pd(kLogC2), _mm256_set1_pd(kLogC1));
    __m256d p1 = _mm256_fmadd_pd(s2, _mm256_set1_pd(kLogC4), _mm256_set1_pd(kLogC3));
    __m256d p2 = _mm256_fmadd_pd(s2, _mm256_set1_pd(kLogC6), _mm256_set1_pd(kLogC5));
    __m256d p3 = _mm256_fmadd_pd(s2, _mm256_set1_pd(kLogC8), _mm256_set1_pd(kLogC7));

    __m256d q0 = _mm256_fmadd_pd(s4, p1, p0);
    __m256d q1 = _mm256_fmadd_pd(s4, p3, p2);
    __m256d poly = _mm256_fmadd_pd(s8, _mm256_fmadd_pd(s8, _mm256_set1_pd(kLogC9), q1), q0);
    __m256d two_s = _mm256_add_pd(s, s);
    return _mm256_fmadd_pd(_mm256_mul_pd(two_s, s2), poly, two_s);
}

__attribute__((target("avx2,fma")))
inline __m256d avx2_log_pd(__m256d x) {
    __m256d bad_v = _mm256_or_pd(
        _mm256_cmp_pd(x, _mm256_set1_pd(2.2250738585072014e-308), _CMP_NGE_UQ),
        _mm256_cmp_pd(x, _mm256_set1_pd(1.7976931348623157e+308), _CMP_NLE_UQ));
    int bad = _mm256_movemask_pd(bad_v);

    __m256i xi = _mm256_castpd_si256(x);
    __m256i exp_i = _mm256_sub_epi64(_mm256_srli_epi64(xi, 52), _mm256_set1_epi64x(1023));
    // Pack 4 int64 exponents into 4 int32 and convert to double.
    alignas(32) int64_t ei[4];
    _mm256_store_si256(reinterpret_cast<__m256i*>(ei), exp_i);
    __m256d e = _mm256_set_pd(double(ei[3]), double(ei[2]), double(ei[1]), double(ei[0]));
    __m256i mant_bits = _mm256_or_si256(
        _mm256_and_si256(xi, _mm256_set1_epi64x(0x000FFFFFFFFFFFFFULL)),
        _mm256_set1_epi64x(0x3FF0000000000000ULL));
    __m256d m = _mm256_castsi256_pd(mant_bits);
    __m256d gt = _mm256_cmp_pd(m, _mm256_set1_pd(kSqrt2), _CMP_GT_OQ);
    m = _mm256_blendv_pd(m, _mm256_mul_pd(m, _mm256_set1_pd(0.5)), gt);
    e = _mm256_blendv_pd(e, _mm256_add_pd(e, _mm256_set1_pd(1.0)), gt);
    __m256d s = _mm256_div_pd(_mm256_sub_pd(m, _mm256_set1_pd(1.0)),
                              _mm256_add_pd(m, _mm256_set1_pd(1.0)));
    __m256d log_m = avx2_log_poly_s(s);
    __m256d res = _mm256_fmadd_pd(e, _mm256_set1_pd(kLn2Hi),
                                  _mm256_fmadd_pd(e, _mm256_set1_pd(kLn2Lo), log_m));
    if (__builtin_expect(bad != 0, 0)) {
        alignas(32) double vx[4], vr[4];
        _mm256_store_pd(vx, x);
        _mm256_store_pd(vr, res);
        for (int i = 0; i < 4; ++i)
            if (bad & (1 << i)) vr[i] = std::log(vx[i]);
        res = _mm256_load_pd(vr);
    }
    return res;
}

__attribute__((target("avx2,fma")))
inline __m256d avx2_log1p_pd(__m256d x) {
    __m256d small = _mm256_cmp_pd(avx2_abs_pd(x), _mm256_set1_pd(0.25), _CMP_LE_OQ);
    __m256d res_small = avx2_log_poly_s(_mm256_div_pd(x, _mm256_add_pd(_mm256_set1_pd(2.0), x)));
    if (_mm256_movemask_pd(small) == 0xF) return res_small;
    __m256d res_large = avx2_log_pd(_mm256_add_pd(_mm256_set1_pd(1.0), x));
    return _mm256_blendv_pd(res_large, res_small, small);
}

__attribute__((target("avx2,fma")))
inline __m256d avx2_tanh_pd(__m256d x) {
    __m256d sign_mask = _mm256_set1_pd(-0.0);
    __m256d sign = _mm256_and_pd(x, sign_mask);
    __m256d ax = _mm256_andnot_pd(sign_mask, x);
    __m256d e = avx2_expm1_pd(_mm256_mul_pd(_mm256_set1_pd(-2.0), ax));
    __m256d mag = _mm256_div_pd(_mm256_xor_pd(e, sign_mask),
                                _mm256_add_pd(_mm256_set1_pd(2.0), e));
    __m256d sat = _mm256_cmp_pd(ax, _mm256_set1_pd(19.0), _CMP_GT_OQ);
    mag = _mm256_blendv_pd(mag, _mm256_set1_pd(1.0), sat);
    return _mm256_xor_pd(mag, sign);
}

__attribute__((target("avx2,fma")))
inline __m256d avx2_softplus_pd(__m256d x) {
    __m256d zero = _mm256_setzero_pd();
    __m256d ax = avx2_abs_pd(x);
    __m256d e = avx2_exp_pd(_mm256_sub_pd(zero, ax));
    __m256d mid = _mm256_add_pd(_mm256_max_pd(x, zero), avx2_log1p_pd(e));
    __m256d hi = _mm256_cmp_pd(x, _mm256_set1_pd(35.0), _CMP_GT_OQ);
    __m256d lo = _mm256_cmp_pd(x, _mm256_set1_pd(-35.0), _CMP_LT_OQ);
    __m256d res = _mm256_blendv_pd(mid, x, hi);
    if (__builtin_expect(_mm256_movemask_pd(lo) != 0, 0)) {
        res = _mm256_blendv_pd(res, avx2_exp_pd(x), lo);
    }
    return res;
}

__attribute__((target("avx2,fma")))
inline __m256d avx2_sigmoid_pd(__m256d x) {
    __m256d zero = _mm256_setzero_pd();
    __m256d one = _mm256_set1_pd(1.0);
    __m256d ax = avx2_abs_pd(x);
    __m256d e = avx2_exp_pd(_mm256_sub_pd(zero, ax));
    __m256d inv = _mm256_div_pd(one, _mm256_add_pd(one, e));
    __m256d neg = _mm256_cmp_pd(x, zero, _CMP_LT_OQ);
    return _mm256_blendv_pd(inv, _mm256_mul_pd(e, inv), neg);
}

__attribute__((target("avx2,fma")))
inline __m256d avx2_pow_pd(__m256d a, __m256d b) {
    int bad = _mm256_movemask_pd(_mm256_cmp_pd(a, _mm256_setzero_pd(), _CMP_NGT_UQ));
    __m256d res = avx2_exp_pd(_mm256_mul_pd(b, avx2_log_pd(a)));
    if (__builtin_expect(bad != 0, 0)) {
        alignas(32) double va[4], vb[4], vr[4];
        _mm256_store_pd(va, a);
        _mm256_store_pd(vb, b);
        _mm256_store_pd(vr, res);
        for (int i = 0; i < 4; ++i)
            if (bad & (1 << i)) vr[i] = std::pow(va[i], vb[i]);
        res = _mm256_load_pd(vr);
    }
    return res;
}

__attribute__((target("avx2,fma")))
void execute_tile_avx2(const SoaBatchData& batch, int offset, int tile_count,
                       double time, SimdWorkspace& ws) {
    double* regs = ws.regs.data();
    const double* vars = ws.vars.data();
    const double* hlanes = batch.hoisted_lanes.data();
    const int stride = batch.padded;
    const int nvecs = (tile_count + 3) >> 2;
    const __m256d zero = _mm256_setzero_pd();
    const __m256d one = _mm256_set1_pd(1.0);
    const __m256d sign_bit = _mm256_set1_pd(-0.0);

    for (const auto& ins : batch.ops) {
        double* __restrict__ d = regs + static_cast<size_t>(ins.dst) * kSimdTileWidth;
        switch (ins.op) {
        case IrOp::LoadConst: {
            __m256d v = _mm256_set1_pd(ins.imm);
            for (int u = 0; u < nvecs; ++u) _mm256_store_pd(d + u * 4, v);
            break;
        }
        case IrOp::LoadHoistedUniform: {
            __m256d v = _mm256_set1_pd(batch.hoisted_uniform[ins.a]);
            for (int u = 0; u < nvecs; ++u) _mm256_store_pd(d + u * 4, v);
            break;
        }
        case IrOp::LoadHoistedLane: {
            const double* __restrict__ s = hlanes + static_cast<size_t>(ins.a) * stride + offset;
            for (int u = 0; u < nvecs; ++u)
                _mm256_store_pd(d + u * 4, _mm256_load_pd(s + u * 4));
            break;
        }
        case IrOp::LoadVar: {
            const double* __restrict__ s = vars + static_cast<size_t>(ins.a) * kSimdTileWidth;
            for (int u = 0; u < nvecs; ++u)
                _mm256_store_pd(d + u * 4, _mm256_load_pd(s + u * 4));
            break;
        }
        case IrOp::LoadTime: {
            __m256d v = _mm256_set1_pd(time);
            for (int u = 0; u < nvecs; ++u) _mm256_store_pd(d + u * 4, v);
            break;
        }
        case IrOp::Neg: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            for (int u = 0; u < nvecs; ++u)
                _mm256_store_pd(d + u * 4, _mm256_xor_pd(_mm256_load_pd(a + u * 4), sign_bit));
            break;
        }
        case IrOp::Abs: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            for (int u = 0; u < nvecs; ++u)
                _mm256_store_pd(d + u * 4, _mm256_andnot_pd(sign_bit, _mm256_load_pd(a + u * 4)));
            break;
        }
        case IrOp::Sqrt: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            for (int u = 0; u < nvecs; ++u)
                _mm256_store_pd(d + u * 4, _mm256_sqrt_pd(_mm256_load_pd(a + u * 4)));
            break;
        }
        case IrOp::Exp: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            for (int u = 0; u < nvecs; ++u)
                _mm256_store_pd(d + u * 4, avx2_exp_pd(_mm256_load_pd(a + u * 4)));
            break;
        }
        case IrOp::Expm1: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            for (int u = 0; u < nvecs; ++u)
                _mm256_store_pd(d + u * 4, avx2_expm1_pd(_mm256_load_pd(a + u * 4)));
            break;
        }
        case IrOp::Log: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            for (int u = 0; u < nvecs; ++u)
                _mm256_store_pd(d + u * 4, avx2_log_pd(_mm256_load_pd(a + u * 4)));
            break;
        }
        case IrOp::Log1p: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            for (int u = 0; u < nvecs; ++u)
                _mm256_store_pd(d + u * 4, avx2_log1p_pd(_mm256_load_pd(a + u * 4)));
            break;
        }
        case IrOp::Tanh: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            for (int u = 0; u < nvecs; ++u)
                _mm256_store_pd(d + u * 4, avx2_tanh_pd(_mm256_load_pd(a + u * 4)));
            break;
        }
        case IrOp::Softplus: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            for (int u = 0; u < nvecs; ++u)
                _mm256_store_pd(d + u * 4, avx2_softplus_pd(_mm256_load_pd(a + u * 4)));
            break;
        }
        case IrOp::Sigmoid: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            for (int u = 0; u < nvecs; ++u)
                _mm256_store_pd(d + u * 4, avx2_sigmoid_pd(_mm256_load_pd(a + u * 4)));
            break;
        }
        case IrOp::Add: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            const double* __restrict__ b = regs + static_cast<size_t>(ins.b) * kSimdTileWidth;
            for (int u = 0; u < nvecs; ++u)
                _mm256_store_pd(d + u * 4, _mm256_add_pd(_mm256_load_pd(a + u * 4), _mm256_load_pd(b + u * 4)));
            break;
        }
        case IrOp::Sub: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            const double* __restrict__ b = regs + static_cast<size_t>(ins.b) * kSimdTileWidth;
            for (int u = 0; u < nvecs; ++u)
                _mm256_store_pd(d + u * 4, _mm256_sub_pd(_mm256_load_pd(a + u * 4), _mm256_load_pd(b + u * 4)));
            break;
        }
        case IrOp::Mul: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            const double* __restrict__ b = regs + static_cast<size_t>(ins.b) * kSimdTileWidth;
            for (int u = 0; u < nvecs; ++u)
                _mm256_store_pd(d + u * 4, _mm256_mul_pd(_mm256_load_pd(a + u * 4), _mm256_load_pd(b + u * 4)));
            break;
        }
        case IrOp::Div: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            const double* __restrict__ b = regs + static_cast<size_t>(ins.b) * kSimdTileWidth;
            for (int u = 0; u < nvecs; ++u)
                _mm256_store_pd(d + u * 4, _mm256_div_pd(_mm256_load_pd(a + u * 4), _mm256_load_pd(b + u * 4)));
            break;
        }
        case IrOp::Pow: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            const double* __restrict__ b = regs + static_cast<size_t>(ins.b) * kSimdTileWidth;
            for (int u = 0; u < nvecs; ++u)
                _mm256_store_pd(d + u * 4, avx2_pow_pd(_mm256_load_pd(a + u * 4), _mm256_load_pd(b + u * 4)));
            break;
        }
        case IrOp::Min: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            const double* __restrict__ b = regs + static_cast<size_t>(ins.b) * kSimdTileWidth;
            for (int u = 0; u < nvecs; ++u)
                _mm256_store_pd(d + u * 4, _mm256_min_pd(_mm256_load_pd(a + u * 4), _mm256_load_pd(b + u * 4)));
            break;
        }
        case IrOp::Max: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            const double* __restrict__ b = regs + static_cast<size_t>(ins.b) * kSimdTileWidth;
            for (int u = 0; u < nvecs; ++u)
                _mm256_store_pd(d + u * 4, _mm256_max_pd(_mm256_load_pd(a + u * 4), _mm256_load_pd(b + u * 4)));
            break;
        }
        case IrOp::CmpLt: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            const double* __restrict__ b = regs + static_cast<size_t>(ins.b) * kSimdTileWidth;
            for (int u = 0; u < nvecs; ++u)
                _mm256_store_pd(d + u * 4, _mm256_blendv_pd(zero, one, _mm256_cmp_pd(_mm256_load_pd(a + u * 4), _mm256_load_pd(b + u * 4), _CMP_LT_OQ)));
            break;
        }
        case IrOp::CmpLe: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            const double* __restrict__ b = regs + static_cast<size_t>(ins.b) * kSimdTileWidth;
            for (int u = 0; u < nvecs; ++u)
                _mm256_store_pd(d + u * 4, _mm256_blendv_pd(zero, one, _mm256_cmp_pd(_mm256_load_pd(a + u * 4), _mm256_load_pd(b + u * 4), _CMP_LE_OQ)));
            break;
        }
        case IrOp::CmpGt: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            const double* __restrict__ b = regs + static_cast<size_t>(ins.b) * kSimdTileWidth;
            for (int u = 0; u < nvecs; ++u)
                _mm256_store_pd(d + u * 4, _mm256_blendv_pd(zero, one, _mm256_cmp_pd(_mm256_load_pd(a + u * 4), _mm256_load_pd(b + u * 4), _CMP_GT_OQ)));
            break;
        }
        case IrOp::CmpGe: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            const double* __restrict__ b = regs + static_cast<size_t>(ins.b) * kSimdTileWidth;
            for (int u = 0; u < nvecs; ++u)
                _mm256_store_pd(d + u * 4, _mm256_blendv_pd(zero, one, _mm256_cmp_pd(_mm256_load_pd(a + u * 4), _mm256_load_pd(b + u * 4), _CMP_GE_OQ)));
            break;
        }
        case IrOp::Select: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            const double* __restrict__ b = regs + static_cast<size_t>(ins.b) * kSimdTileWidth;
            const double* __restrict__ c = regs + static_cast<size_t>(ins.c) * kSimdTileWidth;
            for (int u = 0; u < nvecs; ++u) {
                __m256d m = _mm256_cmp_pd(_mm256_load_pd(a + u * 4), zero, _CMP_NEQ_UQ);
                _mm256_store_pd(d + u * 4, _mm256_blendv_pd(_mm256_load_pd(c + u * 4), _mm256_load_pd(b + u * 4), m));
            }
            break;
        }
        case IrOp::Fma: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            const double* __restrict__ b = regs + static_cast<size_t>(ins.b) * kSimdTileWidth;
            const double* __restrict__ c = regs + static_cast<size_t>(ins.c) * kSimdTileWidth;
            for (int u = 0; u < nvecs; ++u)
                _mm256_store_pd(d + u * 4, _mm256_fmadd_pd(_mm256_load_pd(a + u * 4), _mm256_load_pd(b + u * 4), _mm256_load_pd(c + u * 4)));
            break;
        }
        case IrOp::Fnma: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            const double* __restrict__ b = regs + static_cast<size_t>(ins.b) * kSimdTileWidth;
            const double* __restrict__ c = regs + static_cast<size_t>(ins.c) * kSimdTileWidth;
            for (int u = 0; u < nvecs; ++u)
                _mm256_store_pd(d + u * 4, _mm256_fnmadd_pd(_mm256_load_pd(a + u * 4), _mm256_load_pd(b + u * 4), _mm256_load_pd(c + u * 4)));
            break;
        }
        case IrOp::Fms: {
            const double* __restrict__ a = regs + static_cast<size_t>(ins.a) * kSimdTileWidth;
            const double* __restrict__ b = regs + static_cast<size_t>(ins.b) * kSimdTileWidth;
            const double* __restrict__ c = regs + static_cast<size_t>(ins.c) * kSimdTileWidth;
            for (int u = 0; u < nvecs; ++u)
                _mm256_store_pd(d + u * 4, _mm256_fmsub_pd(_mm256_load_pd(a + u * 4), _mm256_load_pd(b + u * 4), _mm256_load_pd(c + u * 4)));
            break;
        }
        default:
            break;
        }
    }
}

__attribute__((target("avx512f,avx512dq,avx512vl,fma")))
void math_test_avx512(IrOp op, const double* in, double* out, size_t n) {
    size_t i = 0;
    for (; i + 8 <= n; i += 8) {
        __m512d x = _mm512_loadu_pd(in + i);
        __m512d r = x;
        switch (op) {
        case IrOp::Exp: r = avx512_exp_pd(x); break;
        case IrOp::Expm1: r = avx512_expm1_pd(x); break;
        case IrOp::Log: r = avx512_log_pd(x); break;
        case IrOp::Log1p: r = avx512_log1p_pd(x); break;
        case IrOp::Tanh: r = avx512_tanh_pd(x); break;
        case IrOp::Softplus: r = avx512_softplus_pd(x); break;
        case IrOp::Sigmoid: r = avx512_sigmoid_pd(x); break;
        default: break;
        }
        _mm512_storeu_pd(out + i, r);
    }
    for (; i < n; ++i) {
        double x = in[i];
        switch (op) {
        case IrOp::Exp: out[i] = std::exp(x); break;
        case IrOp::Expm1: out[i] = std::expm1(x); break;
        case IrOp::Log: out[i] = std::log(x); break;
        case IrOp::Log1p: out[i] = std::log1p(x); break;
        case IrOp::Tanh: out[i] = std::tanh(x); break;
        case IrOp::Softplus: out[i] = eval_softplus(x); break;
        case IrOp::Sigmoid: out[i] = eval_sigmoid(x); break;
        default: out[i] = x; break;
        }
    }
}

__attribute__((target("avx2,fma")))
void math_test_avx2(IrOp op, const double* in, double* out, size_t n) {
    size_t i = 0;
    for (; i + 4 <= n; i += 4) {
        __m256d x = _mm256_loadu_pd(in + i);
        __m256d r = x;
        switch (op) {
        case IrOp::Exp: r = avx2_exp_pd(x); break;
        case IrOp::Expm1: r = avx2_expm1_pd(x); break;
        case IrOp::Log: r = avx2_log_pd(x); break;
        case IrOp::Log1p: r = avx2_log1p_pd(x); break;
        case IrOp::Tanh: r = avx2_tanh_pd(x); break;
        case IrOp::Softplus: r = avx2_softplus_pd(x); break;
        case IrOp::Sigmoid: r = avx2_sigmoid_pd(x); break;
        default: break;
        }
        _mm256_storeu_pd(out + i, r);
    }
    for (; i < n; ++i) {
        double x = in[i];
        switch (op) {
        case IrOp::Exp: out[i] = std::exp(x); break;
        case IrOp::Expm1: out[i] = std::expm1(x); break;
        case IrOp::Log: out[i] = std::log(x); break;
        case IrOp::Log1p: out[i] = std::log1p(x); break;
        case IrOp::Tanh: out[i] = std::tanh(x); break;
        case IrOp::Softplus: out[i] = eval_softplus(x); break;
        case IrOp::Sigmoid: out[i] = eval_sigmoid(x); break;
        default: out[i] = x; break;
        }
    }
}

#endif // MIRCH_X86_64

} // namespace

void execute_tile(const SoaBatchData& batch, int offset, int tile_count,
                  double time, SimdWorkspace& ws, SimdBackend backend) {
    if (tile_count <= 0) return;
    backend = select_backend(backend);
    // For single-device batches, scalar avoids padding/mask overhead.
    if (tile_count == 1 && backend != SimdBackend::Scalar && batch.count == 1) {
        execute_tile_scalar(batch, offset, tile_count, time, ws);
        return;
    }
#if MIRCH_X86_64 && (defined(__GNUC__) || defined(__clang__))
    if (backend == SimdBackend::AVX512) {
        execute_tile_avx512(batch, offset, tile_count, time, ws);
        return;
    }
    if (backend == SimdBackend::AVX2) {
        execute_tile_avx2(batch, offset, tile_count, time, ws);
        return;
    }
#endif
    execute_tile_scalar(batch, offset, tile_count, time, ws);
}

void simd_test_math_vec(IrOp op, const double* in, double* out, size_t n, SimdBackend backend) {
    backend = select_backend(backend);
#if MIRCH_X86_64 && (defined(__GNUC__) || defined(__clang__))
    if (backend == SimdBackend::AVX512) {
        math_test_avx512(op, in, out, n);
        return;
    }
    if (backend == SimdBackend::AVX2) {
        math_test_avx2(op, in, out, n);
        return;
    }
#endif
    for (size_t i = 0; i < n; ++i) {
        double x = in[i];
        switch (op) {
        case IrOp::Exp: out[i] = std::exp(x); break;
        case IrOp::Expm1: out[i] = std::expm1(x); break;
        case IrOp::Log: out[i] = std::log(x); break;
        case IrOp::Log1p: out[i] = std::log1p(x); break;
        case IrOp::Tanh: out[i] = std::tanh(x); break;
        case IrOp::Softplus: out[i] = eval_softplus(x); break;
        case IrOp::Sigmoid: out[i] = eval_sigmoid(x); break;
        default: out[i] = x; break;
        }
    }
}

} // namespace mirch
