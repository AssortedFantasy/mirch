#pragma once

#include "compact_threads.hpp"
#include "device_plan.hpp"

#include <algorithm>
#include <cmath>
#include <atomic>
#include <bit>
#include <chrono>
#include <functional>
#include <map>
#include <thread>
#ifdef __linux__
#include <sched.h>
#endif

namespace mirch {

// The first DevicePlan stamp records physical pin order and disjoint ranges
// in both derivative arrays. Each later evaluation writes those ranges and
// private I,Q. The caller accumulates I,Q in the original circuit order.
struct CompactPair { unsigned char row, col; };

template<class ModelHandle, size_t Capacity>
struct CompactTask {
    using Position = CompactPair;
    std::shared_ptr<ModelHandle> handle;
    int n, node[Capacity];
    size_t df, dq, first;
    unsigned count;
    double i[Capacity]{}, q[Capacity]{};
    const CompactPrediction* prediction;
    double bias[Capacity];
    long long predicted = 0;
    bool charge_ready = false;

    // One more physical point lets us estimate curvature along a
    // smooth trajectory without retaining a second pair of matrices.
    struct History {
        double v[Capacity], i[Capacity], q[Capacity];
        bool ready = false, pending = false;
    } prior;

    // A predictor request at B records its physical base A, even when
    // B needs the full law. Allow one verification at corrected C.
    // The next request can use A and C. An extra solve forgets A.
    void age_history() {
        prior.ready = prior.pending;
        prior.pending = false;
    }

    // For u = t*d, where d is the preceding displacement, the quadratic
    // correction to the tangent at x is t² [F(x-d) - F(x) + G(x)d].
    // For almost parallel steps bound the unresolved mixed term
    // |u| |u - t*d|. Never amplify a short noisy step without limit.
    double direction(const double* delta, double motion, double radius) const {
        double dot = 0, norm = 0;
        for (int j = 0; j < n; ++j) {
            double step = bias[j]-prior.v[j];
            if (std::abs(step) > 2*prediction->smooth_radius) return 0;
            norm += step*step;
            dot += step*delta[j];
        }
        if (!(dot > 0 && dot <= 4*norm)) return 0;
        double t = dot/norm;
        for (int j = 0; j < n; ++j)
            if (motion*std::abs(delta[j]-t*(bias[j]-prior.v[j])) > radius*radius) return 0;
        return t;
    }

    // The caller may request this only for an intermediate correction.
    // Keep the physical model cache untouched. Include every private
    // unknown in the motion test, even when an external pin is tied.
    template<class Pair>
    bool extrapolate(const vector<Pair>& pairs, const double* v, System& s, double scale = 1) {
        double delta[Capacity], motion = 0;
        for (int j = 0; j < n; ++j) {
            delta[j] = v[j] - bias[j];
            if (!(std::abs(delta[j]) <= prediction->smooth_radius)) {
                prior.ready = prior.pending = false;
                return false;
            }
            motion = std::max(motion,std::abs(delta[j]));
        }

        // A stationary in-place tangent is already complete. It
        // supplies no direction for the following correction.
        if (motion == 0 && &s == prediction->base) {
            prior.ready = prior.pending = false;
            ++predicted;
            charge_ready = false;
            return true;
        }

        // Remember the physical base even when changing direction
        // prevents a prediction. Never remember predicted currents.
        double radius = prediction->radius * (prior.ready ? scale : 1);
        bool curve = motion > radius;
        double t = curve && prior.ready ? direction(delta,motion,radius) : 0;
        prior.ready = prior.pending = true;
        if (t > 0) {
            // Combine both G products into one pass, likewise for C.
            for (int j = 0; j < n; ++j) {
                delta[j] += t*t*(bias[j]-prior.v[j]);
                double f = i[j], charge = q[j];
                i[j] += t*t*(prior.i[j]-f);
                q[j] += t*t*(prior.q[j]-charge);
                prior.i[j] = f;
                prior.q[j] = charge;
            }
        } else {
            std::copy_n(i,n,prior.i);
            std::copy_n(q,n,prior.q);
        }
        std::copy_n(bias,n,prior.v);
        if (curve && t == 0) return false;

        const System& base = *prediction->base;
        for (unsigned j = 0; j < count; ++j) {
            const auto& pair = pairs[first+j];
            double g = base.df[df+j].value, c = base.dq[dq+j].value;
            i[pair.row] += g * delta[pair.col];
            q[pair.row] += c * delta[pair.col];
            if (&s != &base) {
                s.df[df+j].value = g;
                s.dq[dq+j].value = c;
            }
        }
        if (curve) for (int j = 0; j < n; ++j)
            if (!std::isfinite(i[j]) || !std::isfinite(q[j])) return false;
        ++predicted;
        charge_ready = false;
        return true;
    }

    // The local index starts at 0 for bulk MOS and 1 for CMG, which
    // reserves index 0 for the collapsed ground node.
    void pins(const Device& d, int base, int start, int extra) {
        n = base + 4 + extra;
        if (n > int(Capacity)) throw Error("E_PATTERN",d.name + " too many compact device pins.");
        if (base) node[0] = -1;
        for (int j = 0; j < 4; ++j) node[base+j] = d.pin[j];
        for (int j = 0; j < extra; ++j) node[base+4+j] = start+j;
    }

    static CompactPair coordinate(int row, int col) {
        return {static_cast<unsigned char>(row), static_cast<unsigned char>(col)};
    }

    // Record either the local coordinates or the model's packed slot
    // after verifying both derivative ranges in physical pin order.
    template<class Index, class Encode = decltype(&coordinate)>
    void bind(const Device& d, vector<Index>& pairs, const unsigned* columns,
              const System& s, size_t f, size_t charge, Encode encode = coordinate) {
        first = pairs.size();
        df = f;
        dq = charge;
        auto mismatch = [&] {
            throw Error("E_PATTERN", d.name + " inconsistent compact device derivative ranges.");
        };
        const size_t entries = s.df.size() - df;
        if (entries != s.dq.size() - dq) mismatch();
        pairs.resize(first + entries);
        count = 0;
        for (int j = 0; j < n; ++j) {
            if (node[j] < 0) continue;
            for (unsigned bits = columns[j]; bits; bits &= bits - 1) {
                int k = std::countr_zero(bits);
                if (k >= n) mismatch();
                if (node[k] < 0) continue;
                if (count >= entries) mismatch();
                const auto& a = s.df[df + count];
                const auto& b = s.dq[dq + count];
                if (a.row != node[j] || a.col != node[k] ||
                    b.row != a.row || b.col != a.col) mismatch();
                pairs[first + count++] = encode(j,k);
            }
        }
        if (count != entries) mismatch();
    }

    void collect(DeviceOutput& s, Vec* currents) const {
        for (int j = 0; j < n; ++j) {
            int r = node[j];
            if (r < 0) continue;
            s.f[r] += i[j];
            if (currents) (*currents)[r] += std::abs(i[j]);
            s.q[r] += q[j];
        }
        s.df.advance(count);
        s.dq.advance(count);
    }
};

// Independent plans can coexist (including mixed families that cannot
// share a dispatch). Keep an explicit process limit across those plans.
inline std::atomic_flag compact_team_in_use{};

template<class Task, unsigned Limit>
struct CompactTeam {
    static constexpr unsigned limit = Limit;
    static_assert(limit >= 1);

    // Interleave small plans so repeating cells revisit the same private
    // caches instead of paying for each distinct bias in every lane.
    static constexpr size_t min_devices = 16;
    static constexpr size_t full_team = 1024;
    static bool interleaved(size_t n) { return !compact_threads && n < full_team; }
    static unsigned lane(size_t i, size_t n, unsigned count) {
        return interleaved(n) ? i % count : i * count / n;
    }

    static unsigned width(const Circuit& c, size_t n) {
        if (limit == 1 || c.opt.analysis != Analysis::Tran || n < min_devices) return 1;
        unsigned cap = interleaved(n) ? std::min(4u,limit) : limit;
        if (compact_threads) cap = std::min(cap,compact_threads);
        if (cap == 1) return 1;
#ifdef __linux__
        cpu_set_t allowed;
        if (sched_getaffinity(0, sizeof allowed, &allowed) != 0) return 1;
        unsigned cpu = CPU_COUNT(&allowed);
#else
        unsigned cpu = std::thread::hardware_concurrency();
#endif
        return std::clamp(cpu, 1u, cap);
    }

    vector<Task> tasks;
    vector<typename Task::Position> pairs;
    using Clock = std::chrono::steady_clock;
    struct alignas(64) Worker {
        std::thread thread;
        size_t begin = 0, end = 0;
        Clock::duration elapsed{};
    };
    std::array<Worker, limit> workers;
    unsigned lanes = 1;

    void start(const Circuit& c) {
        const unsigned count = width(c,tasks.size());
        if (count > 1 && partition(count)) schedule(count,tasks.size());
    }

    // Keep only one pool awake for both models. The partner's prebound
    // task ranges are independent of ours and the shared stage buffers.
    template<class Other>
    bool combine(const Circuit& c, const std::shared_ptr<Other>& other) {
        const unsigned count = width(c,tasks.size());
        if (count <= 1 || count != Other::width(c,other->tasks.size()) ||
            !partition(count) || !other->partition(count)) return false;
        partner = [other](unsigned lane, const Vec& x, System& s) noexcept {
            if (lane == stop) other->serial(x,s);
            else other->part(lane,x,s);
        };
        schedule(count,tasks.size() + other->tasks.size());
        return true;
    }

private:
    template<class, unsigned> friend struct CompactTeam;

    unsigned stride = 1;
    bool partition(unsigned width) {
        const size_t n = tasks.size();
        stride = interleaved(n) ? width : 1;
        for (auto& worker : workers) worker.begin = worker.end = 0;
        // Regions can reorder devices or change the population. No mutable
        // model handle may occur in more than one lane of this actual plan.
        std::map<const void*, unsigned> owners;
        for (size_t i = 0; i < n; ++i) {
            unsigned owner = lane(i,n,width);
            auto [it, first] = owners.emplace(tasks[i].handle.get(), owner);
            if (!first && it->second != owner) return false;
            auto& w = workers[owner];
            if (!w.end) w.begin = i;
            w.end = i+1;
        }
        return true;
    }

    void part(unsigned lane, const Vec& x, System& s) noexcept {
        const auto& w = workers[lane];
        for (size_t i = w.begin; i < w.end; i+=stride) tasks[i].evaluate(pairs,x,s);
    }
    void serial(const Vec& x, System& s) noexcept {
        for (auto& t : tasks) t.evaluate(pairs,x,s);
    }

    std::function<void(unsigned,const Vec&,System&)> partner;

    // Give cheap cache hits and predictions time to reveal themselves
    // before creating any threads. Require consecutive expensive windows
    // so one descheduled dispatch cannot trigger the larger CPU budget.
    unsigned pending = 0, expensive = 0;
    size_t volume = 0;

    // Once the average lane could qualify for its own team, expect
    // enough work per lane to amortize a wakeup. Spend less time
    // spinning while the caller factors the next matrix.
    bool long_lanes(unsigned count) const { return volume >= min_devices * count; }

    void schedule(unsigned count, size_t devices) {
        volume = devices;
        if (compact_threads || devices >= full_team) start_lanes(count);
        else pending = count;
    }

    void start_lanes(unsigned count) {
        if (compact_threads && compact_team_in_use.test_and_set(std::memory_order_relaxed)) return;
        lanes = count;
        cursor.store(lanes, std::memory_order_relaxed);
        try {
            launch();
        } catch (const std::system_error&) {
            retire();
        }
    }

    void launch() {
        for (unsigned i = 1; i < lanes; ++i) {
            workers[i].thread = std::thread([this] {
                const unsigned spins = long_lanes(lanes) ? 512u :
                                       (partner || lanes > 4 ? 1024u : 4096u);
                for (;;) {
                    unsigned next;
                    for (unsigned spin = 0; (next = cursor.load(std::memory_order_relaxed)) == lanes; ++spin) {
                        if (spin < spins) pause();
                        else cursor.wait(lanes, std::memory_order_relaxed);
                    }
                    if (next == stop) return;
                    claim(next);
                }
            });
        }
    }

    // A lane owns a disjoint range of mutable model handles. Any thread
    // can evaluate it, once. A late wakeup can miss a dispatch entirely.
    // Only a successful claim acquires the current buffers, even if the
    // cursor has wrapped back to the same index on a later dispatch.
    void claim(unsigned next) {
        while (next < lanes) {
            if (!cursor.compare_exchange_weak(next, next+1, std::memory_order_acquire,
                                              std::memory_order_relaxed)) continue;
            evaluate(next);
            if (remaining.fetch_sub(1, std::memory_order_release) == 1) remaining.notify_one();
            next = cursor.load(std::memory_order_relaxed);
        }
    }

    void retire() {
        cursor.store(stop, std::memory_order_release);
        cursor.notify_all();
        for (auto& w : workers)
            if (w.thread.joinable()) w.thread.join();
        if (lanes > 1 && compact_threads) compact_team_in_use.clear(std::memory_order_relaxed);
        lanes = 1;
    }

public:
    ~CompactTeam() { retire(); }

    void run(const Vec& x, System& s) {
        if (pending) {
            auto begin = Clock::now();
            serial(x,s);
            if (partner) partner(stop,x,s);
            wall += Clock::now() - begin;
            // Keep at least 512 devices per sample and require three
            // consecutive expensive samples even on large active chains.
            const unsigned window = long_lanes(pending) ? 16 : 32;
            if (++dispatches == window) {
                expensive = wall > std::chrono::nanoseconds(750*window*volume) ? expensive+1 : 0;
                wall = {};
                dispatches = 0;
                if (expensive >= 3) {
                    start_lanes(pending);
                    pending = 0;
                }
            }
            return;
        }
        if (lanes == 1 || cooldown) {
            if (cooldown) --cooldown;
            serial(x,s);
            if (partner) partner(stop,x,s);
            return;
        }
        auto start = Clock::now();
        point = &x;
        system = &s;
        // Reserve lane zero for the caller. It can finish unclaimed
        // ranges itself instead of waiting for a descheduled worker.
        remaining.store(lanes-1, std::memory_order_relaxed);
        cursor.store(1, std::memory_order_release);
        cursor.notify_all();
        evaluate(0);
        claim(cursor.load(std::memory_order_relaxed));
        // All decrements are RMWs. Acquiring zero observes the writes
        // from every completed lane before we release the stage buffers.
        unsigned value;
        for (unsigned spin = 0; (value = remaining.load(std::memory_order_acquire)); ++spin) {
            if (spin < 1024) pause();
            else remaining.wait(value, std::memory_order_acquire);
        }
        point = nullptr;
        system = nullptr;
        // Workers can sleep between sparse solves. Measure useful lane
        // time against the whole dispatch, including wakeup and waiting.
        // A single descheduled worker is either an overhead or the only
        // active lane. Neither case saves time for the caller.
        wall += Clock::now() - start;
        for (unsigned i = 0; i < lanes; ++i) work += workers[i].elapsed;
        if ((++dispatches & 127) == 0) {
            // A short scheduling delay need not serialize a long solve.
            // Back off in serial windows while contention persists.
            if (wall * 10 >= work * 9) {
                cooldown = backoff;
                backoff = std::min(4096u,2*backoff);
            } else backoff = 128;
            wall = work = {};
        }
    }

private:
    static constexpr unsigned stop = ~0u;
    unsigned cooldown = 0, backoff = 128;
    Clock::duration wall{}, work{};
    unsigned dispatches = 0;
    alignas(64) std::atomic<unsigned> cursor{0};
    alignas(64) std::atomic<unsigned> remaining{0};
    const Vec* point = nullptr; // borrowed between release/acquire barriers
    System* system = nullptr;

    static void pause() {
#if defined(__i386__) || defined(__x86_64__)
        __builtin_ia32_pause();
#elif defined(__aarch64__)
        __asm__ volatile("yield");
#endif
    }

    void evaluate(unsigned lane) {
        auto begin = Clock::now();
        auto& w = workers[lane];
        part(lane,*point,*system);
        if (partner) partner(lane,*point,*system);
        w.elapsed = Clock::now()-begin;
    }
};

} // namespace mirch
