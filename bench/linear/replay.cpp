// Benchmark-only TU. Both solver families receive identical ordered stamps,
// assembly, pivot retry policy on a failed guard and acceptance criteria.
#include "error.hpp"
#include <klu.h>
#include "session.hpp"
#include <chrono>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <random>
#include <sys/resource.h>
#include "nodal_linear.hpp"

namespace mirch {
namespace {
using Pattern = vector<std::pair<int,int>>;
struct Frame {
    int step, stage, iter;
    std::shared_ptr<const Pattern> pattern;
    Vec values, b, reference;
    string failure;
};
struct Step { double time, end; bool accepted = false; };
struct Trace {
    // Same storage layout, different cost of assembly on replay.
    bool assembled = true;
    vector<Frame> frames;
    vector<Step> steps;
    std::shared_ptr<const Pattern> pattern;
    void record(const Entries& a, Vec& b, int stage, int iter, auto&& solve) {
        if (!pattern || a.size() != pattern->size() ||
            !std::equal(a.begin(), a.end(), pattern->begin(), [](Entry e, auto p) {
                return e.row == p.first && e.col == p.second;
            })) {
            auto indices = std::make_shared<Pattern>();
            for (auto e : a) indices->emplace_back(e.row, e.col);
            pattern = indices;
        }
        auto& f = frames.emplace_back(int(steps.size())-1, stage, iter, pattern, Vec{}, b, Vec{}, "");
        f.values.reserve(a.size());
        for (auto e : a) f.values.push_back(e.value);
        try { solve(); }
        catch (const Error& e) {
            f.failure = e.code;
            throw;
        }
        f.reference = b;
    }
    void dump(const string& path) const {
        // Native byte order. Emit metadata for all attempts, including
        // Newton failures and rejected steps. Omit duplicate coordinates.
        std::ofstream stream;
        stream.exceptions(std::ios::failbit | std::ios::badbit);
        stream.open(path, std::ios::binary);
        auto write = [&](auto x) { stream.write(reinterpret_cast<const char*>(&x), sizeof x); };
        auto numbers = [&](const Vec& values) {
            stream.write(reinterpret_cast<const char*>(values.data()), 8*values.size());
        };
        stream.write(assembled ? "MIRCLU02" : "MIRCLU01",8);
        write(int(steps.size())); write(int(frames.size()));
        for (auto s : steps) { write(s.time); write(s.end); write(int(s.accepted)); }
        const Pattern* last = nullptr;
        for (const auto& f : frames) {
            write(f.step); write(f.stage); write(f.iter); write(int(f.b.size()));
            write(last == f.pattern.get() ? 0 : int(f.pattern->size()));
            if (last != f.pattern.get()) {
                for (auto [i,j] : *f.pattern) { write(i); write(j); }
                last = f.pattern.get();
            }
            numbers(f.values); numbers(f.b);
            write(int(f.failure.size()));
            if (f.failure.empty()) numbers(f.reference);
            else stream << f.failure;
        }
        stream.close();
    }
    void load(const string& path) {
        std::ifstream in;
        in.exceptions(std::ios::failbit | std::ios::badbit);
        in.open(path, std::ios::binary | std::ios::ate);
        std::streamoff left = in.tellg();
        in.seekg(0);
        auto ensure = [&](bool ok) {
            if (!ok) throw std::runtime_error("malformed linear trace");
        };
        auto bytes = [&](void* dst, size_t count) {
            ensure(count <= size_t(left));
            in.read(static_cast<char*>(dst), count);
            left -= count;
        };
        auto integer = [&] { int i; bytes(&i, sizeof i); ensure(i >= 0); return i; };
        auto numbers = [&](Vec& v, size_t n) {
            ensure(n <= size_t(left)/sizeof(double));
            v.resize(n);
            bytes(v.data(), sizeof(double)*n);
        };
        char magic[8];
        bytes(magic,8);
        assembled = string(magic,8) == "MIRCLU02";
        ensure(assembled || string(magic,8) == "MIRCLU01");
        int attempts = integer(), count = integer();
        for (int i=0; i<attempts; ++i) {
            Step s;
            bytes(&s.time,8); bytes(&s.end,8); s.accepted = integer();
            steps.push_back(s);
        }
        for (int i=0; i<count; ++i) {
            Frame f;
            f.step = integer(); f.stage = integer(); f.iter = integer();
            ensure(f.step < attempts && f.stage >= 1 && f.stage <= 2);
            int n = integer(), length = integer();
            if (length) {
                auto indices = std::make_shared<Pattern>();
                for (int t=0; t<length; ++t) {
                    int row = integer(), col = integer();
                    ensure(row < n && col < n);
                    indices->emplace_back(row,col);
                }
                pattern = indices;
            }
            ensure(pattern && (length || (!frames.empty() && frames.back().b.size() == size_t(n))));
            f.pattern = pattern;
            numbers(f.values,pattern->size()); numbers(f.b,n);
            int k = integer();
            if (k) {
                ensure(k < 256);
                f.failure.resize(k); bytes(f.failure.data(),k);
            } else numbers(f.reference,n);
            frames.push_back(std::move(f));
        }
        ensure(left == 0);
    }
} trace;
// Scope capture to the integrator's NodalLinear. DC initialization, slope
// projections and any other linear solves are outside this experiment.
struct Recorder : NodalLinear {
    static inline Recorder* active = nullptr;
    struct Capture {
        explicit Capture(Recorder* recorder) { active = recorder; }
        ~Capture() { active = nullptr; }
    };
    void begin(double t, double end) { trace.steps.push_back({t,end}); }
    int stage = 0, iter = 0;
    void mark(bool second, int k) { stage = int(second)+1; iter = k; }
    void solve(auto&&... args) {
        Capture scope(this);
        NodalLinear::solve(args...);
    }
    void resolve(Vec& b, Stats& stats) {
        Capture scope(this);
        NodalLinear::resolve(b,stats);
    }
    static void capture(const auto& a, Vec& rhs, auto&& solve) {
        if (!active) return solve();
        Entries assembled;
        assembled.reserve(a.row.size());
        for (int j=0; j<a.n; ++j)
            for (int k=a.col[j]; k<a.col[j+1]; ++k)
                assembled.push_back({a.row[k], j, a.values[k]});
        trace.record(assembled,rhs,active->stage,active->iter,solve);
    }
};
} // namespace
} // namespace mirch

// Only this translation unit defines Linear::Data, just as in production.
#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wsubobject-linkage"
#endif
#include "instrumented_linear.hpp"
#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC diagnostic pop
#endif

#include "instrumented.hpp"

namespace mirch {
namespace {
using Clock = std::chrono::steady_clock;
long long elapsed(Clock::time_point start) {
    return std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now()-start).count();
}
struct ReplayProfile {
    long long analysis = 0, factor = 0, refactor = 0, apply = 0;
    int builds = 0, changed = 0, misses = 0;
    size_t fill = 0;
};

#include "klu.hpp"

template<class Backend>
struct Timed : Backend {
    ReplayProfile metrics;
    bool profile_calls = false;
    void factor(Matrix& a, Stats& stats, auto... options) {
        ++metrics.builds;
        if (!profile_calls) return Backend::factor(a,stats,options...);
        auto start = Clock::now();
        try { Backend::factor(a,stats,options...); }
        catch (...) {
            // KLU analysis time also includes attempts ending in a singularity.
            metrics.factor += elapsed(start);
            throw;
        }
        metrics.factor += elapsed(start);
        size_t count;
        if constexpr (std::is_same_v<Backend,Klu>) {
            auto n = this->numeric;
            count = n->lnz + n->unz + n->nzoff - n->n;
        } else count = this->terms.size() + a.n;
        metrics.fill = std::max(metrics.fill, count);
    }
    bool refactor(Matrix& a, Stats& stats) {
        auto start = profile_calls ? Clock::now() : Clock::time_point{};
        bool ok = Backend::refactor(a,stats);
        if (profile_calls) metrics.refactor += elapsed(start);
        ++metrics.changed;
        metrics.misses += !ok;
        return ok;
    }
    void apply(Vec& x) {
        if (!profile_calls) return Backend::apply(x);
        auto start = Clock::now();
        Backend::apply(x);
        metrics.apply += elapsed(start);
    }
};

// Independent row audit on the coalesced, unscaled system before permutation.
double audit(const Matrix& a, const Vec& b, const Vec& x) {
    vector<long double> r(b.begin(),b.end()), s(a.n);
    for (int i=0; i<a.n; ++i) s[i] = std::abs(b[i]);
    for (int j=0; j<a.n; ++j)
        for (int k=a.col[j]; k<a.col[j+1]; ++k) {
            long double y = (long double)a.values[k]*x[j];
            r[a.row[k]] -= y;
            s[a.row[k]] += std::abs(y);
        }
    double error = 0;
    for (int i=0; i<a.n; ++i) {
        if (!std::isfinite(r[i])) throw std::runtime_error("nonfinite solution");
        if (s[i]) error = std::max(error, double(std::abs(r[i])/s[i]));
    }
    return error;
}

template<class Backend>
bool replay(const string& name, int rep) {
    GuardedSolver<Timed<Backend>> solver;
    auto& engine = solver.sparse;
    bool profile = rep < 0;
    engine.profile_calls = profile;
    if constexpr (std::is_same_v<Backend,Klu>) {
        engine.analysis = profile ? &engine.metrics.analysis : nullptr;
        engine.fresh = name == "fresh";
        engine.reuse = !engine.fresh && name != "pivot";
        if (name == "unscaled") engine.options.scale = 0;
    }
    Stats stats;
    Entries a;
    Vec x;
    auto* last = static_cast<const Pattern*>(nullptr);
    double delta = 0, eta = 0;
    long long ns = 0;
    int failure = 0, missed = 0, mismatch = 0;
    for (const auto& f : trace.frames) {
        if (last != f.pattern.get()) {
            last = f.pattern.get(); a.clear();
            for (auto [i,j] : *last) a.push_back({i,j,0});
        }
        for (size_t k=0; k<a.size(); ++k) a[k].value = f.values[k];
        x = f.b;
        if (x.size() <= dense_limit) throw std::runtime_error("increase fixture to force sparse path");
        auto start = Clock::now();
        try {
            solver.solve(a,x,stats);
        } catch (const Error& e) {
            ns += elapsed(start);
            ++failure;
            if (f.failure != e.code) ++mismatch;
            continue;
        }
        ns += elapsed(start);
        if (!f.failure.empty()) { ++missed; continue; }
        if (profile) {
            eta = std::max(eta,audit(solver.a,f.b,x));
            for (size_t j=0; j<x.size(); ++j)
                delta = std::max(delta,std::abs(x[j]-f.reference[j]));
        }
    }
    const auto& p = engine.metrics;
    struct rusage mem;
    getrusage(RUSAGE_SELF, &mem);
    std::cout << "{\"engine\":\"" << name << "\",\"rep\":" << rep
              << ",\"n\":" << solver.a.n << ",\"nnz\":" << solver.a.row.size()
              << ",\"trace\":\"" << (trace.assembled ? "MIRCLU02" : "MIRCLU01") << "\""
              << ",\"frames\":" << trace.frames.size() << ",\"ns\":" << ns
              << ",\"rejected\":" << std::count_if(trace.steps.begin(),trace.steps.end(),
                                                      [](auto s) {return !s.accepted;})
              << ",\"attempts\":" << trace.steps.size()
              << ",\"builds\":" << p.builds << ",\"refresh\":" << p.changed
              << ",\"misses\":" << p.misses << ",\"columns\":" << stats.factor_columns
              << ",\"solves\":" << stats.solves << ",\"eta\":" << stats.worst_backward_error
              << ",\"underflow\":" << stats.underflow_rows
              << ",\"failures\":" << failure << ",\"wrong_status\":" << (missed+mismatch)
              << ",\"peak_KiB\":" << mem.ru_maxrss;
    if (profile)
        std::cout << ",\"analysis_ns\":" << p.analysis << ",\"factor_ns\":" << p.factor-p.analysis
                  << ",\"refactor_ns\":" << p.refactor << ",\"apply_ns\":" << p.apply
                  << ",\"fill\":" << p.fill << ",\"max_dx\":" << delta << ",\"audit_eta\":" << eta;
    std::cout << "}\n";
    return !missed && !mismatch && eta <= error_limit && delta <= 1e-7;
}

void pivots() {
    Entries a{{0,0,2},{1,0,1},{0,1,1},{1,1,1}};
    for (int j=2; j<32; ++j) a.push_back({j,j,1});
    Linear solver;
    Stats stats;
    int offset = 0;
    for (double p : {2.,0.,1.,2.}) {
        a[0].value = p;
        Vec b(32);
        b[0] = 1;
        trace.steps.push_back({double(offset),double(offset+1),p!=1});
        ++offset;
        try { trace.record(a,b,1,0,[&] { solver.solve(a,b,stats); }); }
        catch (const Error& e) {
            if (p != 1 || e.code != "E_SINGULAR") throw;
            continue;
        }
        if (p == 1 || b[0] != 1/(p-1) || b[1] != -b[0])
            throw std::runtime_error("pivot check failed");
    }
}
} // namespace
} // namespace mirch

int main(int argc, char** argv) try {
    using namespace mirch;
    if (argc < 3 || argc > 4)
        throw std::runtime_error("usage: replay DECK|TRACE.bin|pivot REPEATS [OUTPUT.bin]");
    if (string(argv[1]) == "pivot") pivots();
    else if (string(argv[1]).ends_with(".bin")) trace.load(argv[1]);
    else {
        auto c = parse(argv[1]);
        prepare_models(c);
        if (c.opt.analysis != Analysis::Tran) throw std::runtime_error("requires .tran");
        Stats stats;
        transient(c,[](double t, const Vec&) {
            if (t != 0) {
                if (trace.steps.empty()) throw std::runtime_error("sample outside linear trace");
                trace.steps.back().accepted = true;
            }
        },stats);
        auto accepted = std::count_if(trace.steps.begin(),trace.steps.end(),
                                      [](auto s) { return s.accepted; });
        if (accepted != stats.steps || std::ssize(trace.steps) != accepted + stats.rejected)
            throw std::runtime_error("linear trace and transient step counts disagree");
    }
    if (trace.frames.empty()) throw std::runtime_error("empty linear trace");
    if (argc == 4) trace.dump(argv[3]);
    std::mt19937 rng(479);
    vector<string> methods{"mirch","fresh","pivot","klu","unscaled"};
    if (auto* only = std::getenv("ENGINE")) {
        if (std::find(methods.begin(),methods.end(),only) == methods.end())
            throw std::runtime_error("unknown ENGINE");
        methods = {only};
    }
    std::cout << std::setprecision(17);
    bool good = true;
    for (int i=-1; i<std::stoi(argv[2]); ++i) {
        std::shuffle(methods.begin(),methods.end(),rng);
        for (auto& method : methods) {
            bool ok = method == "mirch" ? replay<Sparse>(method,i) : replay<Klu>(method,i);
            if (!ok) std::cerr << "reference discrepancy on " << method << ", rep " << i << '\n';
            good &= ok;
        }
    }
    return good ? 0 : 1;
} catch (const std::exception& e) {
    std::cerr << "replay: " << e.what() << '\n';
    return 1;
}
