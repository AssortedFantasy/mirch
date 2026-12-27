// Included in the private solver namespace of the replay and CLI variants.
struct Klu {
    klu_common options;
    klu_numeric* numeric = nullptr;
    klu_symbolic* symbolic = nullptr;
    vector<int> row, col;
    bool fresh = false, reuse = true;
    long long* analysis = nullptr;
    Klu() { klu_defaults(&options); }
    ~Klu() {
        klu_free_numeric(&numeric,&options);
        klu_free_symbolic(&symbolic,&options);
    }
    void factor(Matrix& a, Stats& stats) {
        klu_free_numeric(&numeric,&options);
        if (fresh || a.col != col || a.row != row) klu_free_symbolic(&symbolic,&options);
        if (!symbolic) {
            using Timer = std::chrono::steady_clock;
            auto start = analysis ? Timer::now() : Timer::time_point{};
            if (!fresh) { col = a.col; row = a.row; }
            symbolic = klu_analyze(a.n,a.col.data(),a.row.data(),&options);
            if (!symbolic) throw Error("E_KLU","symbolic analysis failed");
            if (analysis) *analysis += std::chrono::duration_cast<std::chrono::nanoseconds>(
                                         Timer::now()-start).count();
        }
        stats.factor_columns += a.n;
        numeric = klu_factor(a.col.data(),a.row.data(),a.values.data(),symbolic,&options);
        // NodalLinear may recover an otherwise singular weak return by
        // changing coordinates. Preserve the same typed failure as Sparse.
        if (!numeric && options.status == KLU_SINGULAR)
            throw LinearFailure("E_SINGULAR", "KLU singular matrix", options.singular_col);
        if (!numeric) throw Error("E_KLU", "KLU factor failed " + std::to_string(options.status));
    }
    bool refactor(Matrix& a, Stats& stats) {
        if (!reuse) return false;
        stats.factor_columns += a.n;
        return klu_refactor(a.col.data(),a.row.data(),a.values.data(),symbolic,numeric,&options)
            && options.status == KLU_OK;
    }
    void apply(Vec& b) {
        if (!klu_solve(symbolic,numeric,int(b.size()),1,b.data(),&options))
            throw Error("E_KLU","solve failed");
    }
};
