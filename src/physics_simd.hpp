#pragma once

#include "physics_ir.hpp"

#include <cstddef>
#include <cstdlib>
#include <memory>
#include <vector>

namespace mirch {

enum class SimdBackend : uint8_t {
    Auto = 0,
    Scalar = 1,
    AVX2 = 2,
    AVX512 = 3,
    NEON = 4
};

// Detect best runtime SIMD backend supported by this CPU.
SimdBackend detect_simd_backend();
SimdBackend select_backend(SimdBackend requested);
const char* simd_backend_name(SimdBackend b);

// 64-byte aligned contiguous double array for tiled SoA lanes.
class AlignedDoubles {
    double* data_ = nullptr;
    size_t size_ = 0;
    size_t capacity_ = 0;
public:
    AlignedDoubles() = default;
    ~AlignedDoubles() { reset(); }
    AlignedDoubles(const AlignedDoubles&) = delete;
    AlignedDoubles& operator=(const AlignedDoubles&) = delete;
    AlignedDoubles(AlignedDoubles&& o) noexcept
        : data_(o.data_), size_(o.size_), capacity_(o.capacity_) {
        o.data_ = nullptr;
        o.size_ = o.capacity_ = 0;
    }
    AlignedDoubles& operator=(AlignedDoubles&& o) noexcept {
        if (this != &o) {
            reset();
            data_ = o.data_;
            size_ = o.size_;
            capacity_ = o.capacity_;
            o.data_ = nullptr;
            o.size_ = o.capacity_ = 0;
        }
        return *this;
    }

    void reset() {
        if (data_) std::free(data_);
        data_ = nullptr;
        size_ = capacity_ = 0;
    }

    void resize(size_t n, double fill = 0.0) {
        if (n > capacity_) {
            reset();
            size_t padded = ((n + 7) / 8) * 8;
            size_t bytes = padded * sizeof(double);
            if (bytes == 0) bytes = 64;
            data_ = static_cast<double*>(std::aligned_alloc(64, bytes));
            if (!data_) throw std::bad_alloc();
            capacity_ = padded;
        }
        size_ = n;
        for (size_t i = 0; i < capacity_; ++i) data_[i] = fill;
    }

    double* data() { return data_; }
    const double* data() const { return data_; }
    size_t size() const { return size_; }
    size_t capacity() const { return capacity_; }
    double& operator[](size_t i) { return data_[i]; }
    double operator[](size_t i) const { return data_[i]; }
};

// Tile size for L1-resident strip-mined execution: 64 doubles = 8 AVX-512 vectors = 512 B/reg.
constexpr int kSimdTileWidth = 64;

// Reusable scratch workspace for executing CompiledKernel batches with zero heap allocation.
struct SimdWorkspace {
    // regs[reg_idx * kSimdTileWidth + lane_in_tile]
    AlignedDoubles regs;
    // vars[var_idx * kSimdTileWidth + lane_in_tile]
    AlignedDoubles vars;

    void ensure(int num_regs, int num_vars) {
        size_t need_r = static_cast<size_t>(std::max(1, num_regs)) * kSimdTileWidth;
        if (regs.size() < need_r) regs.resize(need_r, 0.0);
        size_t need_v = static_cast<size_t>(std::max(1, num_vars)) * kSimdTileWidth;
        if (vars.size() < need_v) vars.resize(need_v, 0.0);
    }
};

// SoA storage for a homogeneous structural group of M instances sharing one CompiledKernel.
struct SoaBatchData {
    int count = 0;       // Actual number of instances M
    int padded = 0;      // Padded to multiple of 8 for safe AVX-512 loads
    int num_hoisted = 0;
    // hoisted_is_uniform[h] == 1 if all M instances share identical hoisted_uniform[h].
    std::vector<uint8_t> hoisted_is_uniform;
    std::vector<double> hoisted_uniform;
    // Per-lane SoA hoisted values: hoisted_lanes[h * padded + i] (only needed if !uniform).
    AlignedDoubles hoisted_lanes;
    // Specialized copy of bias_ops with LoadHoistedLane upgraded to LoadHoistedUniform where uniform!
    std::vector<VmInstr> ops;

    // Build SoA hoisted tables from per-instance hoisted vectors (size M x num_hoisted).
    void build(const CompiledKernel& kernel, const std::vector<std::vector<double>>& per_instance);

    // Update a single lane's hoisted values in-place (for fast geometry/param edits).
    void update_lane(int lane, const std::vector<double>& hoisted);
};

// Execute one tile [offset, offset + tile_count) (with 1 <= tile_count <= kSimdTileWidth)
// of a SoaBatchData using the selected SIMD backend.
// Caller must fill ws.vars[v * kSimdTileWidth + 0..tile_count-1] (and pad remaining lanes up to
// multiple of 8 with lane 0's value to avoid NaN/Inf in unused padded lanes).
// Output registers live in ws.regs[slot * kSimdTileWidth + 0..tile_count-1].
void execute_tile(const SoaBatchData& batch,
                  int offset,
                  int tile_count,
                  double time,
                  SimdWorkspace& ws,
                  SimdBackend backend = SimdBackend::Auto);

// Direct entry points for comparing selected SIMD transcendental results with libm.
void simd_test_math_vec(IrOp op, const double* in, double* out, size_t n, SimdBackend backend);

} // namespace mirch
