#include "linear.hpp"
#include "wide_float.hpp"
#include "linear_rounding.hpp"
#include "csc.hpp"
#include "diagnose.hpp"
#include "contact_schur.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <numeric>
#include <set>
#include <sstream>
#include <type_traits>

namespace mirch {
namespace {

constexpr int dense_limit = 16;
constexpr double error_limit = 1e-10;

// Avoid absolute pivot thresholds. An isolated attofarad may be perfectly
// conditioned. Check for cancellation in the individual reduced entry.
bool unreliable(double x, double scale) {
    return !std::isfinite(x) || std::abs(x) <= 4 * std::numeric_limits<double>::epsilon() * scale;
}

[[noreturn]] void singular(int col) {
    throw LinearFailure("E_SINGULAR", "zero or unresolved pivot at unknown " + std::to_string(col)
                + " (zero based). Check DC paths, ideal source loops and conditioning", col);
}

// View df followed by alpha*dq, without copying either stamp sequence.
struct Derivatives {
    const Entries& df;
    const Entries* dq = nullptr;
    double alpha = 0;
    const std::shared_ptr<const JacobianLayout>* token = nullptr;
    size_t size() const { return df.size() + (dq ? dq->size() : 0); }
    const Entry& operator[](size_t k) const {
        return k < df.size() ? df[k] : (*dq)[k-df.size()];
    }
    const JacobianLayout* layout() const { return token ? token->get() : nullptr; }
};

// Build one scatter plan from the ordered device stamps into CSC. Keep
// structural zeros so a device can switch on without a symbolic rebuild.
struct Matrix {
    int n = -1;
    vector<std::pair<int,int>> pattern;
    vector<int> col, row, begin, stamps;
    struct Fixed { int row, col, slot; };
    vector<Fixed> constraints, driven;
    // After singleton substitution a row such as a smooth PWM gate
    // law may have just one unknown left. Cache these rows structurally
    // and check their pivot again on each numeric factorization.
    void driven_rows() {
        driven.clear();
        if (constraints.size() < 2) return;
        vector<bool> fixed(n);
        for (auto e : constraints) fixed[e.col] = true;
        for (int i = 0; i < n; ++i) {
            if (starts[i+1]-starts[i] < 3) continue;
            int free = 0, pivot = -1;
            for (int k = starts[i]; k < starts[i+1]; ++k)
                if (!fixed[products[k].col]) { pivot = k; ++free; }
            if (free == 1) driven.push_back({i,products[pivot].col,products[pivot].slot});
        }
    }
    // The row view shares every coefficient with the CSC. It preserves
    // ascending column order and keeps both residual sums in registers.
    struct Product { int col, slot; };
    vector<Product> products;
    vector<int> starts;
    Vec values, previous;
    std::shared_ptr<const JacobianLayout> layout;
    std::shared_ptr<const CscPattern> csc_pattern;
    size_t split = 0;
    struct Target { int slot, col; };
    struct Single { Target dst; int stamp; };
    struct Pair { Target dst; int conductance, charge; };
    vector<Single> singles;
    vector<Pair> pairs;
    vector<Target> dynamic, scaled;
    vector<unsigned char> dirty;
    vector<int> dirty_columns, variable_columns;
    double last_alpha = 0;

    bool matches_compiled(const CompiledCsc& csc, int size) const {
        return csc_pattern && csc.pattern.get() == csc_pattern.get() && size == n;
    }
    void setup_compiled(const CompiledCsc& csc, int size) {
        const auto& pat = *csc.pattern;
        if (pat.n != size)
            throw Error("E_INDEX", "compiled CSC dimension differs from right-hand side");
        n = size;
        layout.reset();
        pattern.clear();
        begin.clear();
        stamps.clear();
        split = 0;
        col = pat.col;
        row = pat.row;
        constraints.resize(pat.constraints.size());
        for (size_t i = 0; i < pat.constraints.size(); ++i)
            constraints[i] = {pat.constraints[i].row, pat.constraints[i].col, pat.constraints[i].slot};
        starts = pat.starts;
        products.resize(pat.products.size());
        for (size_t i = 0; i < pat.products.size(); ++i)
            products[i] = {pat.products[i].col, pat.products[i].slot};
        driven_rows();
        dynamic.resize(pat.dynamic.size());
        for (size_t i = 0; i < pat.dynamic.size(); ++i)
            dynamic[i] = {pat.dynamic[i].slot, pat.dynamic[i].col};
        scaled.resize(pat.scaled.size());
        for (size_t i = 0; i < pat.scaled.size(); ++i)
            scaled[i] = {pat.scaled[i].slot, pat.scaled[i].col};
        dirty.assign(n, 0);
        dirty_columns.clear();
        values.clear();
        previous.clear();
        variable_columns.clear();
        for (auto [slot, j] : dynamic)
            if (variable_columns.empty() || variable_columns.back() != j) variable_columns.push_back(j);
        csc_pattern = csc.pattern;
    }
    bool gather_compiled(const CompiledCsc& csc, double alpha, bool reuse) {
        const double* df = csc.df_val.data();
        const double* dq = csc.dq_val.data();
        const size_t nnz = row.size();
        if (reuse && values.size() == nnz) {
            for (int j : dirty_columns) dirty[j] = 0;
            dirty_columns.clear();
            auto refresh = [&](const vector<Target>& group) {
                for (auto [t, j] : group) {
                    double x = alpha != 0.0 ? df[t] + alpha * dq[t] : df[t];
                    if (x == values[t]) continue;
                    if (!std::isfinite(x))
                        throw Error("E_NONFINITE", "nonfinite matrix coefficient");
                    values[t] = x;
                    if (!dirty[j]) {
                        dirty[j] = 1;
                        dirty_columns.push_back(j);
                    }
                }
            };
            refresh(dynamic);
            if (alpha != last_alpha) refresh(scaled);
            last_alpha = alpha;
            return dirty_columns.empty();
        }
        values.resize(nnz);
        if (alpha != 0.0) {
            for (size_t t = 0; t < nnz; ++t) {
                double x = df[t] + alpha * dq[t];
                if (!std::isfinite(x)) throw Error("E_NONFINITE", "nonfinite matrix coefficient");
                values[t] = x;
            }
        } else {
            for (size_t t = 0; t < nnz; ++t) {
                double x = df[t];
                if (!std::isfinite(x)) throw Error("E_NONFINITE", "nonfinite matrix coefficient");
                values[t] = x;
            }
        }
        last_alpha = alpha;
        return false;
    }
    bool has_fast_dirty() const { return bool(layout) || bool(csc_pattern); }

    bool matches(const Derivatives& a, int size) const {
        if (csc_pattern) return false;
        if (size != n || split != a.df.size() || stamps.size() != a.size()) return false;
        if (a.layout() || layout) return a.layout() == layout.get();
        if (pattern.size() != a.size()) return false;
        for (size_t k = 0; k < a.size(); ++k)
            if (pattern[k].first != a[k].row || pattern[k].second != a[k].col) return false;
        return true;
    }
    void setup(const Derivatives& a, int size) {
        csc_pattern.reset();
        if (a.size() > std::numeric_limits<int>::max())
            throw Error("E_INDEX", "too many entries in linear system");
        n = size;
        layout.reset();
        split = a.df.size();
        pattern.clear();
        col.assign(n+1, 0);
        row.clear();
        vector<int> slot(a.size());
        vector<int> head(n, -1), next(a.size()), last(n, -1);
        for (int k = int(a.size())-1; k >= 0; --k) {
            auto [i,j,v] = a[k];
            if (i < 0 || j < 0 || i >= n || j >= n)
                throw Error("E_INDEX", "matrix entry outside the linear system");
            next[k] = head[j];
            head[j] = k;
        }
        for (int j = 0; j < n; ++j) {
            for (int k = head[j]; k >= 0; k = next[k]) {
                int i = a[k].row;
                if (last[i] < col[j]) {
                    last[i] = int(row.size());
                    row.push_back(i);
                }
                slot[k] = last[i];
            }
            col[j+1] = int(row.size());
        }
        // In a row with a single coefficient, the unknown is explicit.
        // last[i] and the first slot coincide exactly for such rows.
        constraints.clear();
        for (int j = 0; j < n; ++j)
            for (int t = col[j]; t < col[j+1]; ++t) {
                int i = row[t];
                if (last[i] == t) constraints.push_back({i,j,t});
                last[i] = -1;
            }
        begin.assign(row.size()+1, 0);
        for (int i : slot) ++begin[i+1];
        std::partial_sum(begin.begin(), begin.end(), begin.begin());
        stamps.resize(a.size());
        vector<int> pos = begin;
        for (int k = 0; k < int(a.size()); ++k) stamps[pos[slot[k]]++] = k;
        starts.assign(n+1, 0);
        for (int i : row) ++starts[i+1];
        std::partial_sum(starts.begin(), starts.end(), starts.begin());
        products.resize(row.size());
        pos = starts;
        for (int j = 0; j < n; ++j)
            for (int t = col[j]; t < col[j+1]; ++t)
                products[pos[row[t]]++] = {j,t};
        driven_rows();
        variable_columns.clear();
        if (!a.layout()) {
            for (size_t k = 0; k < a.size(); ++k) {
                const Entry& e = a[k];
                pattern.emplace_back(e.row,e.col);
            }
            return;
        }
        const auto& f = a.layout()->fixed_df;
        const auto& q = a.layout()->fixed_dq;
        if ((!f.empty() && f.size() != split) || (!q.empty() && q.size() != a.size()-split))
            throw Error("E_INDEX", "compiled Jacobian mask size differs from stamp count");

        // A CSC destination is dynamic if ANY of its summands can move.
        // Charge-only changes need refreshing only when alpha changes.
        singles.clear();
        pairs.clear();
        dynamic.clear();
        scaled.clear();
        dirty.assign(n,0);
        dirty_columns.clear();
        for (int j = 0; j < n; ++j)
            for (int t = col[j]; t < col[j+1]; ++t) {
                bool variable = false, charge = false;
                for (int p = begin[t]; p < begin[t+1]; ++p) {
                    size_t k = stamps[p];
                    if (k < split) variable |= f.empty() || !f[k];
                    else {
                        variable |= q.empty() || !q[k-split];
                        charge = true;
                    }
                }
                if (!variable) {
                    if (charge) scaled.push_back({t,j});
                    continue;
                }
                if (variable_columns.empty() || variable_columns.back() != j)
                    variable_columns.push_back(j);
                // Local conductance and matching charge stamps often
                // form a single pair. Bind their input offsets directly,
                // so copied stage states can use the same plan.
                int k = stamps[begin[t]], count = begin[t+1]-begin[t];
                if (count == 1 && !charge) singles.push_back({{t,j},k});
                else if (count == 2 && size_t(k) < split && charge)
                    pairs.push_back({{t,j},k,stamps[begin[t]+1]-int(split)});
                else dynamic.push_back({t,j});
            }
        layout = *a.token;
    }
    template<bool with_charge>
    bool gather(const Derivatives& a, bool reuse) {
        auto value = [&](int k) {
            if constexpr (with_charge) {
                if (size_t(k) >= split) return a.alpha * (*a.dq)[k-split].value;
            }
            return a.df[k].value;
        };
        auto coefficient = [&](size_t i) {
            int p = begin[i], stop = begin[i+1];
            if (stop-p == 1) return value(stamps[p]);
            if (stop-p == 2) return value(stamps[p]) + value(stamps[p+1]);
            return detail::stamp_sum(p,stop,[&](int t){ return value(stamps[t]); }).hi;
        };
        if (layout && reuse) {
            bool batch = pairs.size() > 2*size_t(n);
            if (batch) std::fill(dirty.begin(),dirty.end(),0);
            else for (int j : dirty_columns) dirty[j] = 0;
            dirty_columns.clear();
            auto write = [&](Target dst, double x) {
                auto [t,j] = dst;
                if (x == values[t]) return;
                if (!std::isfinite(x))
                    throw Error("E_NONFINITE", "nonfinite matrix coefficient");
                values[t] = x;
                if (!dirty[j]) {
                    dirty[j] = 1;
                    dirty_columns.push_back(j);
                }
            };
            // Each pair owns its CSC slot. With many pairs per column,
            // collect changes without a separate branch at every stamp,
            // then append each dirty column once before other writes.
            if (batch) {
                for (auto [dst,g,q] : pairs) {
                    auto [t,j] = dst;
                    double x = a.df[g].value + a.alpha*(*a.dq)[q].value;
                    if (!std::isfinite(x))
                        throw Error("E_NONFINITE", "nonfinite matrix coefficient");
                    dirty[j] |= x != values[t];
                    values[t] = x;
                }
                for (int j : variable_columns) if (dirty[j]) dirty_columns.push_back(j);
            } else {
                for (auto [dst,g,q] : pairs) write(dst,a.df[g].value + a.alpha*(*a.dq)[q].value);
            }
            for (auto [dst,k] : singles) write(dst,a.df[k].value);
            for (auto dst : dynamic) write(dst,coefficient(dst.slot));
            if (a.alpha != last_alpha)
                for (auto dst : scaled) write(dst,coefficient(dst.slot));
            last_alpha = a.alpha;
            return dirty_columns.empty();
        }
        previous.swap(values);
        values.resize(row.size());
        for (size_t t = 0; t < row.size(); ++t) values[t] = coefficient(t);
        for (double v : values)
            if (!std::isfinite(v)) throw Error("E_NONFINITE", "nonfinite matrix coefficient");
        last_alpha = a.alpha;
        return reuse && values == previous;
    }
};

// On a failed pivot, retry partial pivoting relative to each original
// row's largest magnitude. Round the row weights to powers of two. For a
// fixed pivot order the Schur complements simply inherit these row factors,
// so only the comparisons change. Keep the actual arithmetic, cancellation
// histories, replay checks and solves in the original units.
Vec pivot_weights(const Matrix& a) {
    Vec weight(a.n);
    for (size_t t = 0; t < a.row.size(); ++t)
        weight[a.row[t]] = std::max(weight[a.row[t]],std::abs(a.values[t]));
    int lo = std::numeric_limits<int>::max(), hi = std::numeric_limits<int>::min();
    for (double& w : weight) {
        if (!w) return {};
        int exponent = std::ilogb(w);
        lo = std::min(lo,exponent);
        hi = std::max(hi,exponent);
        // Limit growth of an unscaled multiplier to 2^1000.
        w = std::scalbn(1.,std::clamp(-exponent,-500,500));
    }
    // Don't perturb the singularity diagnostic on similarly sized rows.
    if (hi-lo < 24) return {};
    return weight;
}

struct Dense {
    Vec lu, scale;
    vector<int> pivot;
    int rank[dense_limit];

    void factor(const Matrix& a, Stats& stats, Vec weights = {}) {
        int n = a.n;
        pivot.resize(n);
        lu.assign(n*n, 0);
        for (int j = 0; j < n; ++j)
            for (int t = a.col[j]; t < a.col[j+1]; ++t)
                lu[a.row[t]*n+j] = a.values[t];
        scale.resize(n*n);
        for (int t = 0; t < n*n; ++t) scale[t] = std::abs(lu[t]);

        for (int k = 0; k < n; ++k) {
            ++stats.factor_columns;
            int p = k;
            if (weights.empty()) {
                for (int i = k+1; i < n; ++i)
                    if (std::abs(lu[i*n+k]) > std::abs(lu[p*n+k])) p = i;
            } else {
                auto score = [&](int i) {
                    return static_cast<long double>(std::abs(lu[i*n+k]))*weights[i];
                };
                for (int i = k+1; i < n; ++i) if (score(i) > score(p)) p = i;
            }
            // Prefer a row that directly fixes this variable, including
            // a source held constant across a Newton correction. This
            // avoids cancellation propagating into entire quiet branches.
            double floor = 1e-12 * std::abs(lu[p*n+k]);
            for (int i = k; i < n; ++i) {
                double x = lu[i*n+k];
                if (std::abs(x) < floor || unreliable(x, scale[i*n+k])) continue;
                if (std::all_of(lu.begin()+i*n+k+1, lu.begin()+(i+1)*n,
                                [](double v) { return v == 0; })) {
                    p = i;
                    break;
                }
            }
            pivot[k] = p;
            if (unreliable(lu[p*n+k], scale[p*n+k])) singular(k);
            if (p != k) {
                if (!weights.empty()) std::swap(weights[k],weights[p]);
                for (int j = 0; j < n; ++j) {
                    std::swap(lu[p*n+j], lu[k*n+j]);
                    std::swap(scale[p*n+j], scale[k*n+j]);
                }
            }
            for (int i = k+1; i < n; ++i) {
                if (lu[i*n+k] == 0) continue;
                double m = (lu[i*n+k] /= lu[k*n+k]);
                for (int j = k+1; j < n; ++j) {
                    double delta = m * lu[k*n+j];
                    lu[i*n+j] -= delta;
                    scale[i*n+j] += std::abs(delta);
                }
            }
        }
        if (a.layout) {
            int order[dense_limit];
            std::iota(order,order+n,0);
            for (int i = 0; i < n; ++i) std::swap(order[i],order[pivot[i]]);
            for (int i = 0; i < n; ++i) rank[order[i]] = i;
        }
    }

    // Left-looking replay in saved row order. An unchanged prefix in the
    // compiled matrix leaves the corresponding factor columns untouched.
    bool refactor(const Matrix& a, Stats& stats) {
        int n = a.n;
        int start = n;
        for (int j : a.dirty_columns) start = std::min(start,j);
        for (int k = start; k < n; ++k) {
            ++stats.factor_columns;
            double work[dense_limit]{};
            for (int t = a.col[k]; t < a.col[k+1]; ++t)
                work[rank[a.row[t]]] = a.values[t];
            double history = std::abs(work[k]);
            for (int j = 0; j < k; ++j) {
                double u = lu[j*n+k] = work[j];
                if (u == 0) continue;
                history += std::abs(lu[k*n+j]*u);
                for (int i = j+1; i < n; ++i) work[i] -= lu[i*n+j]*u;
            }
            double p = lu[k*n+k] = work[k];
            if (unreliable(p,history)) return false;
            for (int i = k+1; i < n; ++i) {
                if (!std::isfinite(work[i]) || std::abs(p) < 0.1*std::abs(work[i])) return false;
                lu[i*n+k] = work[i]/p;
            }
        }
        return true;
    }
    void apply(Vec& x) const {
        int n = int(x.size());
        for (int k = 0; k < n; ++k) std::swap(x[k], x[pivot[k]]);
        for (int i = 0; i < n; ++i) {
            double y = x[i];
            for (int j = 0; j < i; ++j) y -= lu[i*n+j] * x[j];
            x[i] = y;
        }
        for (int i = n-1; i >= 0; --i) {
            double y = x[i];
            for (int j = i+1; j < n; ++j) y -= lu[i*n+j] * x[j];
            x[i] = y / lu[i*n+i];
        }
    }
};

// Breadth-first nested dissection on the graph of A + Aᵀ. Every
// edge spans at most one level, even when a device stamps only one
// direction. Eliminating both sides delays fill across the separator.
struct Partition {
    vector<int> start, edges;
    vector<int>& order;
    vector<int> level, queue, scratch, mark;

    Partition(const Matrix& a, vector<int>& order)
        : start(a.n+1), order(order), level(a.n, -2), queue(a.n), scratch(a.n) {
        for (int i : a.row) ++start[i+1];
        for (int j = 0; j < a.n; ++j) start[j+1] += start[j] + a.col[j+1] - a.col[j];
        edges.resize(start.back());
        vector<int> pos = start;
        for (int j = 0; j < a.n; ++j)
            for (int t = a.col[j]; t < a.col[j+1]; ++t) {
                int i = a.row[t];
                edges[pos[j]++] = i;
                edges[pos[i]++] = j;
            }
    }

    int bfs(int seed) {
        level[seed] = 0;
        queue[0] = seed;
        int tail = 1;
        for (int h = 0; h < tail; ++h) {
            int j = queue[h];
            for (int t = start[j]; t < start[j+1]; ++t) {
                int i = edges[t];
                if (level[i] == -1) {
                    queue[tail++] = i;
                    level[i] = level[j] + 1;
                }
            }
        }
        return tail;
    }
    // Track the evolving degree inside a leaf and at its boundary.
    // Eliminating a vertex connects each internal neighbor to all its
    // external neighbors too. A static edge count misses this fill and
    // can keep favoring vertices with expensive routes to a separator.
    void leaf(int first, int n) {
        using Mask = std::uint64_t;
        Mask neighbors[64]{}, boundary[64]{};
        int degree[64], outside[64]{}, pins[64], count = 0;
        for (int i = 0; i < n; ++i) level[order[first+i]] = i;
        for (int i = 0; i < n; ++i) {
            int j = order[first+i];
            for (int t = start[j]; t < start[j+1]; ++t) {
                int k = level[edges[t]];
                if (k < 0) {
                    ++outside[i];
                    if (count > 64) continue;
                    auto p = std::find(pins,pins+count,edges[t]);
                    if (p == pins+count) {
                        if (++count > 64) continue;
                        *p = edges[t];
                    }
                    boundary[i] |= Mask{1} << (p-pins);
                } else if (k != i) neighbors[i] |= Mask{1} << k;
            }
        }
        // A second word per vertex fits most separators. On a wider
        // boundary keep the original fixed penalty for external edges.
        auto score = [&](int i) {
            int ext = count <= 64 ? 2*std::popcount(boundary[i]) : outside[i];
            return ext + 2*std::popcount(neighbors[i]);
        };
        for (int i = 0; i < n; ++i) degree[i] = score(i);
        for (int t = 0; t < n; ++t) {
            int best = 0;
            for (int i = 1; i < n; ++i)
                if (degree[i] < degree[best]) best = i;
            scratch[t] = order[first+best];
            level[scratch[t]] = -2;
            degree[best] = std::numeric_limits<int>::max();
            for (Mask bits = neighbors[best]; bits; bits &= bits-1) {
                int i = std::countr_zero(bits);
                neighbors[i] |= neighbors[best];
                neighbors[i] &= ~((Mask{1} << i) | (Mask{1} << best));
                boundary[i] |= boundary[best];
                degree[i] = score(i);
            }
        }
        std::copy_n(scratch.begin(), n, order.begin()+first);
    }

    // Tight local blocks can be nearly cliques even when the whole system
    // is sparse. A graph separator that cuts through many such blocks may
    // expose most of their pins at once. Try exact minimum degree while the
    // evolving neighborhoods remain small. On broader meshes, leave the
    // order untouched and use separator recursion instead.
    bool local_order(int first, int end) {
        constexpr size_t max_width = 96, max_degree = 192;
        mark.resize(order.size(),-1);
        vector<vector<int>> adj(end-first);
        std::set<std::pair<int,int>> by_degree;
        for (int i = first; i < end; ++i) {
            int j = order[i];
            auto& v = adj[i-first];
            scratch[j] = i;
            for (int t = start[j]; t < start[j+1]; ++t)
                if (edges[t] != j) v.push_back(edges[t]);
            std::sort(v.begin(),v.end());
            v.erase(std::unique(v.begin(),v.end()),v.end());
            by_degree.emplace(int(v.size()),i);
        }
        vector<int> trial;
        trial.reserve(end-first);
        for (int t = first; t < end; ++t) {
            auto it = by_degree.begin();
            int pivot = order[it->second];
            const auto& neighbors = adj[it->second-first];
            by_degree.erase(it);
            // A small final front can be dense even after a long run of
            // cheap eliminations. Keep it, but avoid paying for broad
            // fronts throughout a large two-dimensional mesh.
            if (neighbors.size() > max_width || (neighbors.size() > 24 && end-t > 128))
                return false;
            trial.push_back(pivot);
            // Removing a vertex connects its surviving neighbors. Terminals
            // delayed until after this pass contribute to degree but require
            // no explicit clique updates on their own rows.
            for (int j : neighbors) {
                if (level[j] < 0) continue;
                auto& v = adj[scratch[j]-first];
                int before = int(v.size());
                v.erase(std::find(v.begin(),v.end(),pivot));
                for (int i : v) mark[i] = j;
                for (int i : neighbors)
                    if (i != j && mark[i] != j) v.push_back(i);
                for (int i : v) mark[i] = -1;
                if (v.size() > max_degree) return false;
                if (before != int(v.size())) {
                    by_degree.erase({before,scratch[j]});
                    by_degree.emplace(int(v.size()),scratch[j]);
                }
            }
        }
        std::copy(trial.begin(),trial.end(),order.begin()+first);
        return true;
    }

    // On a network with directional layers a breadth-first cut can
    // expose every layer at once. Find a second direction by walking
    // across the median layer. Half the sum or difference of two graph
    // distances still changes by at most one along every edge.
    void project_cut(int first, int end, int& lo, int& hi, int& cut) {
        int n = end-first;
        auto walk = [&](int seed) {
            for (int i = first; i < end; ++i) level[order[i]] = -1;
            bfs(seed);
        };
        for (int i = first; i < end; ++i) scratch[order[i]] = level[order[i]];
        walk(queue[lo]);
        int far = n-1;
        while (scratch[queue[far]] != cut) --far;
        walk(queue[far]);

        // Keep level and scratch intact until the winning cut is known.
        auto height = [&](int j, int sign) {
            return int((static_cast<std::int64_t>(scratch[j]) + sign*level[j]) >> 1);
        };
        auto boundary = [&](int j, int h, int sign) {
            for (int p = start[j]; p < start[j+1]; ++p) {
                int v = edges[p];
                if (level[v] >= 0 && height(v,sign) > h) return true;
            }
            return false;
        };
        struct Layer { int count = 0, exposed = 0; };
        vector<Layer> layers;
        int direction = 0, best = 0;
        double score = .8*(hi-lo);
        for (int sign : {1,-1}) {
            int low = height(order[first],sign), high = low;
            for (int i = first; i < end; ++i) {
                int h = height(order[i],sign);
                low = std::min(low,h);
                high = std::max(high,h);
            }
            layers.assign(high-low+1,{});
            for (int i = first; i < end; ++i) {
                int j = order[i], h = height(j,sign);
                ++layers[h-low].count;
                if (boundary(j,h,sign)) ++layers[h-low].exposed;
            }
            int count = 0;
            for (int h = low; h <= high; ++h) {
                count += layers[h-low].count;
                int width = layers[h-low].exposed;
                int left = count-width, right = n-count;
                if (width < 3 || std::min(left,right) < n/3) continue;
                double trial = width*(1+2.*std::abs(left-right)/n);
                if (trial < score) {
                    score = trial;
                    direction = sign;
                    best = h;
                    lo = left;
                    hi = count;
                }
            }
        }
        if (!direction) {
            for (int i = first; i < end; ++i) level[order[i]] = scratch[order[i]];
            return;
        }
        // Only points of the cut touching the high side are needed.
        // Every other point at this height can join the low side.
        for (int i = first; i < end; ++i) {
            int j = order[i], h = height(j,direction);
            queue[j] = h > best ? 2 : h == best && boundary(j,h,direction);
        }
        for (int i = first; i < end; ++i) level[order[i]] = queue[order[i]];
        cut = 1;
    }

    void split(int first, int end, bool try_local = true) {
        int n = end - first;
        if (n <= 64) return leaf(first, n);
        for (int p = first; p < end; ++p) level[order[p]] = -1;
        int count = bfs(order[first]);
        if (count != n) {
            // A removed hub, interface or separator may leave several
            // islands. Preserve the degree ordering within each island.
            vector<int> ends;
            int next = first;
            for (int p = first; p < end; ++p) {
                if (p != first) {
                    if (level[order[p]] != -1) continue;
                    count = bfs(order[p]);
                }
                next += count;
                for (int q = 0; q < count; ++q) scratch[queue[q]] = next;
                ends.push_back(next);
            }
            for (int p = first; p < end; ++p) level[order[p]] = -2;
            std::stable_sort(order.begin()+first, order.begin()+end, [&](int i, int j) {
                return scratch[i] < scratch[j];
            });
            for (int stop : ends) {
                split(first, stop, try_local);
                first = stop;
            }
            return;
        }
        int mid = first, stop = end;
        // A second traversal starts at a far endpoint.
        for (int p = first; p < end; ++p) level[order[p]] = -1;
        bfs(queue[n-1]);
        // A narrow layer order is already banded. Global degree ties
        // can otherwise interleave one real/imaginary chain ahead of
        // the other and turn a tapped AC ladder into a dense clique.
        // Wider strips pay for keeping the entire exposed edge active.
        // For them, let the recursive separator schedule take over.
        constexpr int width = 4;
        bool banded = n >= 128;
        for (int i = width; i < n && banded; ++i)
            banded = level[queue[i]] != level[queue[i-width]];
        if (banded) {
            std::copy_n(queue.begin(), n, order.begin()+first);
            for (int i = 0; i < n; ++i) level[queue[i]] = -2;
            return;
        }
        int cut = level[queue[n/2]];
        int lo = n/2, hi = n/2 + 1;
        while (lo > 0 && level[queue[lo-1]] == cut) --lo;
        while (hi < n && level[queue[hi]] == cut) ++hi;
        // Wide five-point stencils already have good separators and
        // would usually exceed the local elimination budget.
        if (try_local && n >= 128 &&
            (hi-lo <= 24 || std::any_of(order.begin()+first,order.begin()+end,
                [&](int j) { return start[j+1]-start[j] > 10; })) &&
            local_order(first,end)) {
            for (int p = first; p < end; ++p) level[order[p]] = -2;
            return;
        }
        // Reserve the extra graph walks for unusually wide layers.
        if (hi-lo >= 12 && 1LL*(hi-lo)*(hi-lo) > n)
            project_cut(first,end,lo,hi,cut);
        if (hi-lo >= 3 && hi-lo <= n/4) {
            mid = first + lo;
            stop = end - (hi-lo);
            int l = first, r = mid, s = stop;
            for (int k = first; k < end; ++k) {
                int j = order[k];
                int p = level[j] < cut ? l++ : level[j] > cut ? r++ : s++;
                scratch[p] = j;
            }
            std::copy(scratch.begin()+first, scratch.begin()+end, order.begin()+first);
        }
        for (int k = first; k < end; ++k) level[order[k]] = -2;
        if (first < mid) {
            split(first, mid, false);
            split(mid, stop, false);
        }
    }
};

// Left-looking LU. Each column stores U above the pivot in topological
// order, then L below the pivot. U indices are earlier factor columns.
// L indices are original rows, including those selected as later pivots.
struct Sparse {
    struct Column {
        size_t begin, split, end;
        int row;
        bool panel = false;
        double pivot;
    };
    // A U term remembers where its L column contributes to the saved
    // pivot. A column-relative offset fits in the padding on x86-64.
    static constexpr int unvisited = -2, absent = -1;
    struct Term { int index, offset = unvisited; double value = 0; };
    vector<Column> columns;
    vector<Term> terms;
    vector<int> order, changed, position;
    Vec x, scale;

    // Some neighboring columns of L have exactly the same rows after
    // their internal triangle. Align their tails after pivoting. Moving a
    // complete (row, value) pair within one scatter preserves its action,
    // even when the next column turns out to have a different row set.
    void group_lower(vector<int>& where) {
        auto align = [&](const Column& left, const Column& right) {
            size_t size = left.end-left.split;
            if (size != 1+right.end-right.split) return false;
            auto* dst = terms.data()+left.split;
            for (size_t i = 0; i < size; ++i) where[dst[i].index] = int(i);
            for (size_t i = 0; i < size; ++i) {
                int row = i ? terms[right.split+i-1].index : right.row;
                // An absent row can have a stale offset from another column.
                size_t j = where[row];
                if (j >= size || dst[j].index != row) return false;
                where[dst[i].index] = int(j);
                std::swap(dst[i],dst[j]);
            }
            return true;
        };
        for (int k = 0; k < int(columns.size())-3; ++k) {
            Column* c = &columns[k];
            if (c[3].end-c[3].split >= 12 && align(c[2],c[3]) &&
                align(c[1],c[2]) && align(c[0],c[1])) {
                c->panel = true;
                k += 3;
            }
        }
    }

    // Solve a four-column triangle, then visit each shared target once.
    // Keep the original sequence of subtractions. During refactorization
    // also save the four U entries and accumulate all four contributions
    // to the cancellation check on the next pivot.
    double scatter_four(const Column* c, Vec& dst, Term* u = nullptr,
                        int row = -1, double history = 0) const {
        const auto *l0 = &terms[c[0].split], *l1 = &terms[c[1].split],
                   *l2 = &terms[c[2].split], *l3 = &terms[c[3].split];
        double u0 = dst[c[0].row];
        double u1 = dst[c[1].row] - u0*l0[0].value;
        double u2 = dst[c[2].row] - u0*l0[1].value - u1*l1[0].value;
        double u3 = dst[c[3].row] - u0*l0[2].value - u1*l1[1].value - u2*l2[0].value;
        l0 += 3; l1 += 2; l2 += 1;
        size_t size = c[3].end-c[3].split;
        if (u) {
            u[0].value = u0;
            u[1].value = u1;
            u[2].value = u2;
            u[3].value = u3;
            for (int i = 0; i < 4; ++i) dst[c[i].row] = 0;
            int& offset = u[3].offset;
            if (offset == unvisited) {
                offset = absent;
                for (size_t i = 0; i < size; ++i)
                    if (l3[i].index == row) { offset = int(i); break; }
            }
            if (offset >= 0) {
                history += std::abs(u0*l0[offset].value);
                history += std::abs(u1*l1[offset].value);
                history += std::abs(u2*l2[offset].value);
                history += std::abs(u3*l3[offset].value);
            }
        } else {
            dst[c[1].row] = u1;
            dst[c[2].row] = u2;
            dst[c[3].row] = u3;
        }
        for (size_t i = 0; i < size; ++i) {
            double& v = dst[l3[i].index];
            v -= u0*l0[i].value;
            v -= u1*l1[i].value;
            v -= u2*l2[i].value;
            v -= u3*l3[i].value;
        }
        return history;
    }

    // Triangular scatter into one column. The reach set supplies a complete
    // list of rows to visit and clear, even when an update cancels to zero.
    template<bool fixed, bool cache = false>
    bool update(const Matrix& a, int k, bool* changed_pivot = nullptr,
                const double* weights = nullptr) {
        int j = order[k];
        Column& c = columns[k];
        for (int t = a.col[j]; t < a.col[j+1]; ++t) {
            x[a.row[t]] = a.values[t];
            if (!cache) scale[a.row[t]] = std::abs(a.values[t]);
        }
        double diagonal = x[j];
        double history = cache ? std::abs(x[c.row]) : 0;
        for (size_t t = c.begin; t < c.split; ++t) {
            const auto& dep = columns[terms[t].index];
            if constexpr (cache) {
                // A panel is usable only if this U column consumes
                // all four pivots consecutively in their original order.
                int j = terms[t].index;
                if (dep.panel && t+3 < c.split && terms[t+1].index == j+1 &&
                    terms[t+2].index == j+2 && terms[t+3].index == j+3) {
                    history = scatter_four(&dep,x,&terms[t],c.row,history);
                    t += 3;
                    continue;
                }
            }
            double u = terms[t].value = x[dep.row];
            x[dep.row] = 0;
            if constexpr (cache) {
                // Only the saved pivot needs the cancellation test on
                // replay. Learn its position once, on the first update.
                int& offset = terms[t].offset;
                if (offset == unvisited) {
                    offset = absent;
                    for (size_t s = dep.split; s < dep.end; ++s) {
                        if (terms[s].index == c.row) {
                            offset = int(s-dep.split);
                            break;
                        }
                    }
                }
                if (offset >= 0) history += std::abs(u * terms[dep.split + offset].value);
            } else scale[dep.row] = 0;
            for (size_t s = dep.split; s < dep.end; ++s) {
                int i = terms[s].index;
                double delta = u * terms[s].value;
                x[i] -= delta;
                if (!cache) scale[i] += std::abs(delta);
            }
        }
        // On replay reject a weak saved pivot and rebuild with new row
        // choices. A fresh factorization includes the pivot in the tail.
        double peak = 0;
        size_t best = c.split, first = best;
        for (size_t t = c.split; t < c.end; ++t) {
            int i = terms[t].index;
            double z = std::abs(x[i]);
            if (z > peak) { peak = z; first = best = t; }
            else if (changed_pivot && z == peak && z != 0) {
                // A branch can stamp equal and opposite coefficients at a
                // shared terminal and a private contact. Break exact ties
                // by least cancellation first, then shortest original row.
                int p = terms[best].index;
                auto width = [&](int r) { return a.starts[r+1] - a.starts[r]; };
                if (scale[i] < scale[p] || (scale[i] == scale[p] && width(i) < width(p)))
                    best = t;
            }
        }
        if (!fixed) {
            if (peak == 0) singular(j);
            // A node connected through contact currents may acquire its
            // first strong diagonal only after those currents have been
            // eliminated. Keep that node's equation local if this diagonal
            // clears the same relative and cancellation guards as replay.
            if (changed_pivot && partition(a) && std::abs(diagonal) < 0.1*peak && std::abs(x[j]) >= 0.1*peak &&
                !unreliable(x[j],scale[j])) {
                for (size_t t = c.split; t < c.end; ++t)
                    if (terms[t].index == j) { best = t; break; }
            }
            if (weights) {
                auto score = [&](size_t t) {
                    int i = terms[t].index;
                    return static_cast<long double>(std::abs(x[i]))*weights[i];
                };
                for (size_t t = c.split; t < c.end; ++t)
                    if (score(t) > score(best)) best = t;
            }
            if (changed_pivot && first != best) *changed_pivot = true;
            c.row = terms[best].index;
            terms[best] = terms.back();
            terms.pop_back();
            --c.end;
        }
        c.pivot = x[c.row];
        if (unreliable(c.pivot, cache ? history : scale[c.row]) || (fixed && std::abs(c.pivot) < 0.1 * peak)) {
            if (fixed) return false;
            singular(j);
        }
        x[c.row] = 0;
        if (!cache) scale[c.row] = 0;
        for (size_t t = c.split; t < c.end; ++t) {
            int i = terms[t].index;
            terms[t].value = x[i] / c.pivot;
            x[i] = 0;
            if (!cache) scale[i] = 0;
        }
        return true;
    }

    static bool partition(const Matrix& a) {
        return a.n >= 128 && a.row.size()*2 >= size_t(a.n)*7;
    }

    void factor(const Matrix& a, Stats& stats, bool degree_only = false) {
        int n = a.n;
        columns.resize(n);
        order.resize(n);
        std::iota(order.begin(), order.end(), 0);
        // Postpone hubs, in particular shared rails. Stable ties retain
        // locality along ladders and device chains.
        vector<int> degree(n);
        for (int i : a.row) ++degree[i];
        for (int j = 0; j < n; ++j) degree[j] += a.col[j+1] - a.col[j];
        std::stable_sort(order.begin(), order.end(), [&](int i, int j) {
            return degree[i] < degree[j];
        });
        if (!degree_only && partition(a)) {
            // A small set of moving columns forms an exact interface at
            // a fixed step. Put it last, including internal controls.
            int end = n;
            while (end && degree[order[end-1]] > 64) --end;
            vector<char> border(n);
            int limit = std::min(32,n/8);
            if (!a.variable_columns.empty() && int(a.variable_columns.size()) <= limit) {
                for (int j : a.variable_columns) border[j] = 1;
            } else {
                // Without a small certified set, use the neighborhood of
                // explicit voltage constraints as a structural hint.
                vector<char> forced(n);
                for (auto e : a.constraints) forced[e.col] = 1;
                for (int j = 0; j < n; ++j) {
                    for (int t = a.col[j]; t < a.col[j+1]; ++t) {
                        int i = a.row[t];
                        if (forced[j] || forced[i]) border[j] = border[i] = 1;
                    }
                }
            }
            // Large retained interfaces can make the Schur complement dense.
            if (std::count(border.begin(),border.end(),1) <= limit)
                end = std::stable_partition(order.begin(),order.begin()+end,
                                            [&](int i) {return !border[i];}) - order.begin();
            if (end >= 128) Partition(a, order).split(0,end);
        }
        if (a.has_fast_dirty()) {
            position.resize(n);
            for (int k = 0; k < n; ++k) position[order[k]] = k;
        }
        // A local choice can change cancellation in a later column. If that
        // pivot fails, retry with the first maximum in each column. Reuse
        // the ordering and its scratch space, rebuilding all factor data.
        // A global degree order can grow dense on a thin ladder. Limit
        // the recovery attempt to twice the original factor storage.
        size_t limit = degree_only ? 2*(terms.size()+n) : std::numeric_limits<size_t>::max();
        bool changed_pivot = false;
        try {
            eliminate(a, stats, degree, &changed_pivot, limit);
        } catch (const LinearFailure& e) {
            if (!changed_pivot || e.code != "E_SINGULAR") throw;
            ++stats.factors;
            eliminate(a, stats, degree, nullptr, limit);
        }
    }

    void retry(const Matrix& a, Stats& stats, const Vec& weights) {
        vector<int> scan(a.n);
        // An early failure has only a partial factor to estimate fill.
        size_t limit = 2*(terms.size()+a.row.size()+a.n);
        eliminate(a,stats,scan,nullptr,limit,weights.data());
    }

    void eliminate(const Matrix& a, Stats& stats, vector<int>& scan, bool* changed_pivot,
                   size_t limit, const double* weights = nullptr) {
        int n = a.n;
        x.assign(n, 0);
        scale.assign(n, 0);
        terms.clear();
        terms.reserve(a.row.size());
        vector<int> rank(n, -1), seen(n, -1), free_rows;
        struct Frame { int col, left; size_t next; };
        vector<Frame> stack;
        for (int k = 0; k < n; ++k) {
            auto& c = columns[k];
            c.panel = false;
            scan[k] = -1;
            c.begin = terms.size();
            free_rows.clear();
            // Iterative DFS over previous L columns avoids call-stack
            // growth on a path spanning the entire network.
            auto visit = [&](int r) {
                if (seen[r] == k) return;
                seen[r] = k;
                int p = rank[r];
                if (p < 0) free_rows.push_back(r);
                else {
                    const auto& dep = columns[p];
                    int left = scan[p] >= 0 ? scan[p] : int(dep.end-dep.split);
                    stack.push_back({p,left,dep.split});
                }
            };
            int j = order[k];
            for (int t = a.col[j]; t < a.col[j+1]; ++t) {
                visit(a.row[t]);
                while (!stack.empty()) {
                    Frame& f = stack.back();
                    if (f.left-- > 0) {
                        visit(terms[f.next++].index);
                    } else {
                        terms.push_back({f.col});
                        stack.pop_back();
                    }
                }
            }
            std::reverse(terms.begin()+c.begin, terms.end());
            c.split = terms.size();
            for (int i : free_rows) terms.push_back({i});
            c.end = terms.size();
            if (c.end > limit)
                throw LinearFailure("E_BACKWARD","Alternate sparse ordering exceeded fill budget",j);
            ++stats.factor_columns;
            update<false>(a, k, changed_pivot, weights);
            rank[c.row] = k;
            // Suppose this DFS reached pivot p and the new pivot row
            // occurs in L(:,p). All still-free rows in L(:,p) occur in
            // L(:,k) too. After visiting the new pivot, scanning any
            // trailing free rows would only rediscover them. Prune
            // precisely that suffix, preserving DFS order and every
            // numeric entry, even with unsymmetric stamps and zeros.
            for (size_t t = c.begin; t < c.split; ++t) {
                int p = terms[t].index;
                if (scan[p] >= 0) continue;
                const auto& dep = columns[p];
                if (dep.end-dep.split < 12) continue;
                size_t stop = dep.end;
                while (stop > dep.split && rank[terms[stop-1].index] < 0) --stop;
                if (stop > dep.split && terms[stop-1].index == c.row)
                    scan[p] = int(stop-dep.split);
            }
        }
        // Avoid setup on narrow factors. Reuse the now-dead rank map.
        if (terms.size() > 16*size_t(n)) group_lower(rank);
    }

    bool refactor(const Matrix& a, Stats& stats) {
        changed.resize(a.n);
        // Very short columns cost less to scan directly than to index.
        bool cache = terms.size() > 4*size_t(a.n);
        int first = 0;
        if (a.has_fast_dirty() && a.dirty_columns.size() < size_t(a.n)/4) {
            first = a.n;
            for (int j : a.dirty_columns) first = std::min(first, position[j]);
        }
        bool touched = false;
        for (int k = first; k < a.n; ++k) {
            const Column& c = columns[k];
            int j = order[k];
            // An unchanged input column is reusable iff its complete
            // triangular dependency cone was also unchanged.
            bool dirty = a.has_fast_dirty() ? bool(a.dirty[j]) :
                !std::equal(a.values.begin()+a.col[j], a.values.begin()+a.col[j+1],
                            a.previous.begin()+a.col[j]);
            // Delayed ports often leave an unchanged interior prefix.
            // Its triangular dependencies cannot have changed yet.
            if (touched)
                for (size_t t = c.begin; t < c.split && !dirty; ++t)
                    dirty = terms[t].index >= first && changed[terms[t].index];
            changed[k] = dirty;
            touched |= dirty;
            if (dirty) {
                ++stats.factor_columns;
                if (!(cache ? update<true,true>(a, k) : update<true>(a, k))) return false;
            }
        }
        return true;
    }

    void apply(Vec& b) {
        // The forward solve scatters in original row coordinates. Save
        // each settled value in pivot order, so the upper solve can use
        // the column index directly with no lookup through the pivot map.
        int n = int(b.size());
        for (int k = 0; k < n; ++k) {
            const auto& c = columns[k];
            if (c.panel) {
                scatter_four(&c,b);
                for (int i = 0; i < 4; ++i) x[k+i] = b[columns[k+i].row];
                k += 3;
                continue;
            }
            double v = x[k] = b[c.row];
            for (size_t t = c.split; t < c.end; ++t)
                b[terms[t].index] -= terms[t].value * v;
        }
        for (int k = n-1; k >= 0; --k) {
            const auto& c = columns[k];
            double v = b[order[k]] = x[k] / c.pivot;
            for (size_t t = c.begin; t < c.split; ++t)
                x[terms[t].index] -= terms[t].value * v;
        }
        std::fill(x.begin(), x.end(), 0);
    }
};
// A replay can substitute another sparse backend while keeping assembly,
// pivot recovery, refinement and residual acceptance identical.
template<class Engine>
struct GuardedSolver {
    Matrix a;
    Dense dense;
    Engine sparse;
    using Contacts = detail::ContactSchur<Matrix,Sparse>;
    std::unique_ptr<Contacts> contacts;
    bool tried_contacts = false;
    Vec solution, correction;
    vector<long double> residual, denominator;
    // Only needed when long double has the exponent range of double.
    // Keep the usual unscaled arrays for pivot and correction heuristics.
    static constexpr bool narrow = detail::narrow_exponent;
    vector<detail::ScaledRow> scaled_rows;
    bool valid = false;

    // Follow homogeneous rows with one coefficient left. Inspect just
    // those rows in the product view, then propagate through the CSC.
    // XOR recovers the remaining column without another traversal.
    void restore_zeros(const Vec& b, bool substitute = false) {
        vector<int> count(a.n), key(a.n), queue;
        vector<long double> remaining;
        if (substitute) remaining.assign(b.begin(),b.end());
        vector<bool> fixed(a.n);
        for (int i = 0; i < a.n; ++i) {
            if (!substitute && b[i] != 0) continue;
            for (int t = a.starts[i]; t < a.starts[i+1]; ++t) {
                auto [j,k] = a.products[t];
                if (a.values[k] == 0) continue;
                ++count[i];
                key[i] ^= j;
            }
            if (count[i] == 1) queue.push_back(i);
        }
        for (size_t t = 0; t < queue.size(); ++t) {
            int row = queue[t];
            if (count[row] == 0) continue;
            int j = key[row];
            double x = 0;
            if (substitute && remaining[row] != 0) {
                for (int u = a.starts[row]; u < a.starts[row+1]; ++u) {
                    auto [col, k] = a.products[u];
                    if (col == j) x = double(remaining[row] / a.values[k]);
                }
                if (!std::isfinite(x)) continue;
            }
            solution[j] = x;
            fixed[j] = true;
            for (int p = a.col[j]; p < a.col[j+1]; ++p) {
                int i = a.row[p];
                if (a.values[p] == 0 || (!substitute && b[i] != 0)) continue;
                if (substitute) remaining[i] -= static_cast<long double>(a.values[p]) * x;
                key[i] ^= j;
                if (--count[i] == 1) queue.push_back(i);
            }
        }
        if (substitute)
            for (int i = 0; i < a.n; ++i)
                if (remaining[i] != 0) count[i] = 0;
        // Keep homogeneous square blocks after removing known inputs.
        // After removing singleton pivots, any surviving row i whose
        // column i also survives can be in such a block. Propagate every
        // possible nonzero column through its dependent rows. What remains
        // is closed and square, hence nonsingular whenever A is nonsingular.
        queue.clear();
        for (int i = 0; i < a.n; ++i)
            if (!count[i] && !fixed[i]) queue.push_back(i);
        for (size_t t = 0; t < queue.size(); ++t) {
            int j = queue[t];
            for (int p = a.col[j]; p < a.col[j+1]; ++p) {
                int i = a.row[p];
                if (a.values[p] == 0 || !count[i] || fixed[i]) continue;
                count[i] = 0;
                queue.push_back(i);
            }
        }
        for (int j = 0; j < a.n; ++j) if (count[j] && !fixed[j]) solution[j] = 0;
    }

    // Most solves need only the maximum. On crossing the requested limit,
    // restart from row zero and save every residual and denominator. With a
    // tighter target, try local corrections before restoring exact zeros.
    template<bool save = false>
    double error(const Vec& b, double limit = error_limit) {
        // Restore explicit constraints before evaluating ALL equations.
        // A grounded ideal source may force dx=0 exactly. Any roundoff
        // in dx gives unit relative error in that row, even after multiple
        // refinement passes. Recheck adjoining KCL after this correction.
        for (auto [i,j,t] : a.constraints)
            solution[j] = b[i] / a.values[t];
        for (auto [i,j,t] : a.driven) if (std::abs(a.values[t]) == 1) {
            // In a saturated tanh tail the prescribed correction can be
            // tiny. Restore it before the full audit to avoid refining
            // the entire network on an already determined variable.
            // Keep the solved value if large inputs nearly cancel.
            long double sum = b[i], magnitude = std::abs(sum);
            for (int k = a.starts[i]; k < a.starts[i+1]; ++k) {
                auto [col,slot] = a.products[k];
                if (col == j) continue;
                long double term = static_cast<long double>(a.values[slot]) * solution[col];
                sum -= term;
                magnitude += std::abs(term);
            }
            if (magnitude <= 16*std::abs(sum)) solution[j] = sum*a.values[t];
        }
        for (double value : solution)
            if (!std::isfinite(value)) return infinity;
        if constexpr (save) {
            residual.resize(a.n);
            denominator.resize(a.n);
            if constexpr (narrow) scaled_rows.clear();
        }
        using Ratio = std::conditional_t<detail::compensated_rows,double,long double>;
        Ratio worst = 0;
        auto record = [&](int i, auto r, auto d) {
            // Divide only for contenders. Equality includes a product
            // rounded up to the same representable value as |r|.
            if (d != 0 && std::abs(r) >= d*worst)
                worst = std::max(worst,Ratio(std::abs(r)/d));
            if constexpr (save) {
                residual[i] = r;
                denominator[i] = d;
            }
        };
        auto native_row = [&](int i) {
            long double r = b[i], d = std::abs(r);
            for (int t = a.starts[i]; t < a.starts[i+1]; ++t) {
                auto [j,k] = a.products[t];
                long double v = static_cast<long double>(a.values[k]) * solution[j];
                r -= v;
                d += std::abs(v);
            }
            if (!std::isfinite(d)) return false;
            record(i,r,d);
            return true;
        };
        for (int i = 0; i < a.n; ++i) {
            if constexpr (detail::compensated_rows) {
                detail::ProductSum sum{b[i]};
                double scale = std::abs(b[i]);
                for (int t = a.starts[i]; t < a.starts[i+1]; ++t) {
                    auto [j,k] = a.products[t];
                    scale += std::abs(sum.product(-a.values[k],solution[j]));
                }
                double r = sum.value();
                if (detail::in_range(r,scale,limit)) {
                    record(i,r,scale);
                } else if constexpr (narrow) {
                    auto row = detail::scaled_row(i,b[i],[&](auto add) {
                        for (int t = a.starts[i]; t < a.starts[i+1]; ++t) {
                            auto [j,k] = a.products[t];
                            add(a.values[k],solution[j]);
                        }
                    });
                    if (!std::isfinite(row.denominator)) return infinity;
                    record(i,row.residual,row.denominator);
                    if constexpr (save) {
                        if (row.denominator) scaled_rows.push_back(row);
                        residual[i] = std::scalbn(row.residual,-row.shift);
                        denominator[i] = std::scalbn(row.denominator,-row.shift);
                    }
                } else if (!native_row(i)) return infinity;
            } else if (!native_row(i)) return infinity;
            if (!save && worst > limit) {
                if (limit == error_limit) restore_zeros(b);
                return error<true>(b);
            }
        }
        return double(worst);
    }

    // A contact drop may come from subtracting two nearly equal voltages.
    // Another row measures the same drop directly against the tiny current
    // at a weak terminal. Try cancelling that residual with one variable,
    // minimizing the largest relative disturbance in all its other rows.
    // Skip hubs so the trial costs at most a bounded number of visits per
    // stored entry. The updated residual only steers the next substitution.
    static constexpr double target = 8e-13;
    bool correct_local() {
        bool changed = false;
        for (int i = 0; i < a.n; ++i) {
            long double r = residual[i], d = denominator[i];
            if (!d || std::abs(r) <= d*target) continue;
            long double best = std::abs(r)/d, delta = 0;
            int column = -1;
            for (int t = a.starts[i]; t < a.starts[i+1]; ++t) {
                auto [j,k] = a.products[t];
                if (!a.values[k] || a.col[j+1]-a.col[j] > 16) continue;
                long double dx = r/a.values[k];
                if (std::abs(dx) > 1e-3L*std::abs(solution[j])) continue;
                long double growth = 0;
                for (int p = a.col[j]; p < a.col[j+1]; ++p) {
                    int h = a.row[p];
                    if (h == i || !a.values[p]) continue;
                    if (!denominator[h]) { growth = best; break; }
                    growth = std::max(growth,std::abs(dx*a.values[p])/denominator[h]);
                    if (growth >= best) break;
                }
                if (growth < best) {
                    best = growth;
                    delta = dx;
                    column = j;
                }
            }
            if (column < 0) continue;
            double old = solution[column];
            solution[column] += delta;
            delta = static_cast<long double>(solution[column])-old;
            for (int p = a.col[column]; p < a.col[column+1]; ++p)
                residual[a.row[p]] -= delta*a.values[p];
            changed = true;
        }
        return changed;
    }

    // The target is opportunistic. Preserve a previously acceptable solve
    // if polishing fails. Every changed answer must pass the full original
    // row audit. Save residuals up front only after a troubled solve.
    // Keep small systems and narrow ladders on the original path.
    bool save_next = false;
    double initial_error(const Vec& rhs, Stats& s) {
        if (!Sparse::partition(a)) return error(rhs);
        double eta = save_next ? error<true>(rhs) : error(rhs,target);
        save_next = eta > target;
        if (!save_next || !std::isfinite(eta)) return eta;
        if (eta < 1e-3) {
            correction = solution;
            if (correct_local()) {
                double trial = error<true>(rhs);
                if (trial <= target) return trial;
                if (trial < eta) eta = trial;
                else {
                    solution.swap(correction);
                    eta = error<true>(rhs);
                }
            }
            if (eta <= error_limit) {
                // In a static solve try one full correction when local
                // substitutions stalled. Avoid paying for extra solves at
                // every time step and every projected defect.
                if (a.last_alpha) return eta;
                correction.assign(residual.begin(),residual.end());
                apply(correction,s);
                for (int i = 0; i < a.n; ++i) {
                    double prior = solution[i];
                    solution[i] += correction[i];
                    correction[i] = prior;
                }
                double trial = error<true>(rhs);
                if (trial < eta) return trial;
                solution.swap(correction);
                return eta;
            }
        }
        restore_zeros(rhs);
        return error<true>(rhs);
    }

    // At the bottom of the subnormal range, rounding a correct x[j] to
    // binary64 can exceed the componentwise budget. Allow at most half a
    // subnormal quantum in each affected unknown. Only accept rows whose
    // ENTIRE scale is below 1e-300 and preserve the measured raw error.
    bool rounded_subnormal(Stats& stats) {
        int affected = 0;
        size_t next = 0;
        for (int i = 0; i < a.n; ++i) {
            long double r = residual[i], d = denominator[i];
            int shift = 0;
            if constexpr (narrow) {
                if (next < scaled_rows.size() && scaled_rows[next].row == i) {
                    auto row = scaled_rows[next++];
                    r = row.residual;
                    d = row.denominator;
                    shift = row.shift;
                }
            }
            long double excess = std::abs(r) - error_limit * d;
            if (excess <= 0) continue;
            auto terms = [&](auto add) {
                for (int t = a.starts[i]; t < a.starts[i+1]; ++t) {
                    auto [j,k] = a.products[t];
                    add(a.values[k],solution[j]);
                }
            };
            if (!detail::subnormal_rounding(excess,denominator[i],shift,terms)) return false;
            ++affected;
        }
        if (affected) stats.underflow_rows += affected;
        return affected > 0;
    }

    void apply(Vec& b, Stats& s) {
        ++s.solves;
        if (a.n <= dense_limit) dense.apply(b);
        else if (contacts && contacts->active) contacts->apply(b);
        else sparse.apply(b);
    }

    bool refactor(Stats& s) {
        if constexpr (std::is_same_v<Sparse,Engine>) {
            // Try elimination only on a repeated transient layout. A
            // full solve has already checked the original topology.
            if (!tried_contacts && a.layout && a.last_alpha && a.n >= 128) {
                tried_contacts = true;
                auto trial = std::make_unique<Contacts>();
                if (trial->bind(a)) contacts = std::move(trial);
            }
            // Never update stale full factors with just the changes
            // since a reduced solve. Consecutive misses can still
            // update the last successful full factorization.
            if (contacts) {
                bool was_reduced = contacts->active;
                if (a.last_alpha && contacts->refactor(a,s)) return true;
                if (was_reduced) return false;
            }
        }
        return sparse.refactor(a,s);
    }

    void solve(const Entries& entries, Vec& rhs, Stats& s) {
        solve(Derivatives{entries}, rhs, s);
    }

    void solve_compiled(const CompiledCsc& csc, double alpha, Vec& rhs, Stats& s) {
        bool reuse = valid;
        valid = false;
        if (!a.matches_compiled(csc, int(rhs.size()))) {
            reuse = false;
            a.setup_compiled(csc, int(rhs.size()));
        }
        if (!reuse) contacts.reset();
        bool ready = a.gather_compiled(csc, alpha, reuse);
        if (!ready && reuse && a.n > dense_limit) {
            ++s.factors;
            ready = sparse.refactor(a, s);
        }
        finish(rhs, s, ready);
    }

    void solve(const Derivatives& entries, Vec& rhs, Stats& s) {
        // Invalidate before touching any storage. Even an exception midway
        // through assembly must prevent reuse of partially updated factors.
        bool reuse = valid;
        valid = false;
        if (!a.matches(entries, int(rhs.size()))) {
            reuse = false;
            a.setup(entries, int(rhs.size()));
        }
        if (!reuse) {
            contacts.reset();
            tried_contacts = false;
        }
        bool ready = entries.dq ? a.gather<true>(entries, reuse)
                                : a.gather<false>(entries, reuse);
        if (!ready && reuse && (a.n > dense_limit || a.layout)) {
            ++s.factors;
            ready = a.n > dense_limit ? refactor(s) : dense.refactor(a, s);
        }
        finish(rhs, s, ready);
    }

    void resolve(Vec& rhs, Stats& s) {
        bool ok = valid && rhs.size() == size_t(a.n);
        valid = false;
        if (!ok) throw Error("E_LINEAR", "no compatible matrix for repeated solve");
        finish(rhs, s, true);
    }

    void refine(const Vec& rhs, Stats& s, double& eta, bool selective) {
        long double frontier = 0;
        // Preserve the static solve's earlier pivot retry. Near-ideal
        // clamps there can require a different order for accuracy even
        // when further corrections meet the backward error threshold.
        const int budget = selective && a.last_alpha ? 36 : 3;
        for (int it = 0; it < budget && eta > error_limit && std::isfinite(eta); ++it) {
            // A clamped node can separate KCL rows with wildly different
            // scales. Solving again for roundoff on an already balanced
            // large row can swamp every correction on a small row. On a
            // last retry mask ONLY the correction RHS. Recompute and check
            // every original equation after each solve.
            if (selective) {
                long double largest = 0;
                for (int i = 0; i < a.n; ++i) {
                    if (std::abs(residual[i]) <= error_limit * denominator[i]) residual[i] = 0;
                    else largest = std::max(largest,denominator[i]);
                }
                // At the quiet end of a distributed line the maximum
                // *relative* error can stay near one while corrections
                // settle hundreds of decades of progressively smaller
                // rows. Continue only while the largest failing row
                // shrinks rapidly. This never changes the acceptance test.
                if (it%3 == 0) {
                    if (it && !(largest < frontier/16)) {
                        eta = error<true>(rhs); // restore the unmasked residual
                        break;
                    }
                    frontier = largest;
                }
            }
            // A subnormal residual can round to zero on conversion,
            // even when the corresponding correction is representable.
            // Rescale the entire correction system by a power of two.
            bool tiny = std::any_of(residual.begin(), residual.end(), [](long double r) {
                return r != 0 && std::abs(r) < std::numeric_limits<double>::min();
            });
            if constexpr (narrow) for (auto row : scaled_rows) tiny |= row.shift > 900;
            if (tiny) {
                correction.resize(a.n);
                for (int i = 0; i < a.n; ++i) correction[i] = residual[i] * 0x1p512L;
                if constexpr (narrow) for (auto row : scaled_rows)
                    correction[row.row] = selective && std::abs(row.residual) <= error_limit * row.denominator
                        ? 0 : std::scalbn(row.residual,512-row.shift);
                apply(correction, s);
                tiny = std::all_of(correction.begin(), correction.end(),
                                   [](double v) { return std::isfinite(v); });
            }
            if (!tiny) {
                correction.assign(residual.begin(), residual.end());
                apply(correction, s);
            }
            bool improved = false;
            for (int i = 0; i < a.n; ++i) {
                double old = solution[i];
                solution[i] += tiny ? correction[i] * 0x1p-512 : correction[i];
                improved |= solution[i] != old;
            }
            if (improved || selective) eta = error(rhs);
            if (!improved) break;
        }
    }

    // A clamped diode can drive 1e-200 A into a rail supplying milliamps.
    // LU can lose that entire branch current on every refinement. Recover
    // small currents from the rows that determine them. A column with one
    // remaining row is a leaf. Ignore much less sensitive rows only when
    // choosing that order. Keep zero-scale equations and evaluate every
    // original coefficient during substitution and the final error check.
    bool recover_leaves(const Vec& rhs) {
        vector<int> count(a.n), row(a.n), queue;
        vector<long double> cutoff(a.n, infinity);
        auto active = [&](int i, int j, int k) {
            return a.values[k] != 0 && denominator[i] <= cutoff[j] * std::abs(a.values[k]);
        };
        for (int j = 0; j < a.n; ++j) {
            for (int k = a.col[j]; k < a.col[j+1]; ++k) {
                long double d = denominator[a.row[k]];
                if (a.values[k] && d)
                    cutoff[j] = std::min(cutoff[j], d / std::abs(a.values[k]) / error_limit);
            }
            for (int k = a.col[j]; k < a.col[j+1]; ++k) if (active(a.row[k],j,k)) {
                ++count[j];
                row[j] ^= a.row[k];
            }
            if (count[j] == 1) queue.push_back(j);
        }
        vector<std::pair<int,int>> leaves;
        for (size_t t = 0; t < queue.size(); ++t) {
            int j = queue[t];
            if (count[j] != 1) continue;
            int i = row[j];
            leaves.emplace_back(i,j);
            for (int u = a.starts[i]; u < a.starts[i+1]; ++u) {
                auto [col,k] = a.products[u];
                if (!active(i,col,k)) continue;
                row[col] ^= i;
                if (--count[col] == 1) queue.push_back(col);
            }
        }
        for (auto it = leaves.rbegin(); it != leaves.rend(); ++it) {
            auto [i,j] = *it;
            long double r = rhs[i], pivot = 0;
            for (int u = a.starts[i]; u < a.starts[i+1]; ++u) {
                auto [col,k] = a.products[u];
                if (col == j) pivot = a.values[k];
                else r -= static_cast<long double>(a.values[k]) * solution[col];
            }
            solution[j] = static_cast<double>(r / pivot);
        }
        return !leaves.empty();
    }

    // A correct tiny differential can still disappear if two large,
    // matched inputs dominate the row's backward-error denominator.
    // Remove the directly prescribed unknowns, solve for the remainder
    // with the same LU, then check both formulations at their own scales.
    void separate_drives(const Vec& rhs, Stats& s, double& eta) {
        if (a.constraints.size() < 2) return;
        int nonzero = 0;
        for (auto e : a.constraints)
            if (rhs[e.row] && ++nonzero == 2) break;
        if (nonzero < 2) return;
        Vec fixed(a.n);
        for (auto [i,j,k] : a.constraints)
            fixed[j] = rhs[i] / a.values[k];
        Vec drive(a.n);
        bool cancellation = false;
        for (int i = 0; i < a.n; ++i) {
            long double sum = rhs[i], low = 0, scale = 0;
            int terms = 0;
            for (int t = a.starts[i]; t < a.starts[i+1]; ++t) {
                auto [j,k] = a.products[t];
                if (fixed[j] == 0. || a.values[k] == 0.) continue;
                long double v = -static_cast<long double>(a.values[k])*fixed[j];
                long double next = sum+v;
                low += std::abs(sum) >= std::abs(v) ? (sum-next)+v : (v-next)+sum;
                sum = next;
                scale += std::abs(v);
                ++terms;
            }
            long double r = sum + low;
            if (terms >= 2 && std::abs(r) < scale * error_limit) {
                cancellation = true;
                // Even an 80-bit product can lose the whole differential.
                // Only retry when binary64 can also hold the product tails.
                detail::Expansion exact;
                exact.add(rhs[i]);
                bool in_range = true;
                for (int t = a.starts[i]; t < a.starts[i+1]; ++t) {
                    auto [j,k] = a.products[t];
                    if (fixed[j] == 0. || a.values[k] == 0.) continue;
                    if (!exact.product(-a.values[k],fixed[j])) {
                        in_range = false;
                        break;
                    }
                }
                if (in_range && std::isfinite(exact.value())) r = exact.value();
            }
            drive[i] = double(r);
            if (!std::isfinite(drive[i]) || (r != 0 && drive[i] == 0)) return;
        }
        if (!cancellation) return;
        for (auto e : a.constraints) drive[e.row] = 0;
        auto saved = std::move(solution);
        solution = drive;
        apply(solution,s);
        double reduced = error(drive);
        if (reduced > error_limit) refine(drive,s,reduced,false);
        if (reduced <= error_limit) {
            for (auto e : a.constraints) solution[e.col] = fixed[e.col];
            eta = error(rhs);
            if (eta <= error_limit) return;
        }
        solution = std::move(saved);
        eta = error(rhs);
    }

    void factor(Stats& s) {
        if (contacts) contacts->active = false;
        ++s.factors;
        try {
            if (a.n <= dense_limit) dense.factor(a, s);
            else sparse.factor(a, s);
        } catch (const LinearFailure& failure) {
            if constexpr (std::is_base_of_v<Sparse,Engine>) {
                if (failure.code == "E_SINGULAR") {
                    auto weights = pivot_weights(a);
                    if (!weights.empty()) {
                        ++s.factors;
                        try {
                            if (a.n <= dense_limit) dense.factor(a,s,std::move(weights));
                            else sparse.retry(a,s,weights);
                            return;
                        } catch (const LinearFailure&) {
                            // Preserve the first diagnostic, including the
                            // pivot index, if the alternate order also fails.
                        }
                    }
                }
            }
            throw;
        }
    }

    void finish(Vec& rhs, Stats& s, bool ready) {
        for (double v : rhs)
            if (!std::isfinite(v)) throw Error("E_NONFINITE", "nonfinite right hand side");
        bool reordered = false, weighted = false;
        for (;;) {
            if (!ready && !reordered) factor(s);
            solution = rhs;
            apply(solution, s);
            double eta = initial_error(rhs,s);
            separate_drives(rhs,s,eta);
            if (eta > error_limit) {
                refine(rhs, s, eta, false);
                if ((!ready || a.last_alpha) && eta > error_limit) refine(rhs, s, eta, true);
                if (!ready && eta > error_limit && std::isfinite(eta) && recover_leaves(rhs))
                    eta = error(rhs);
                // Matched drives can cancel exactly at a differential
                // input, exposing a homogeneous block only after nonzero
                // singleton substitution. Validate every original row.
                if (!ready && eta > error_limit && std::isfinite(eta)) {
                    restore_zeros(rhs,true);
                    eta = error(rhs);
                }
            }
            if (eta <= error_limit || (std::isfinite(eta) && rounded_subnormal(s))) {
                s.worst_backward_error = std::max(s.worst_backward_error, eta);
                rhs.swap(solution);
                valid = true;
                return;
            }
            if (!ready) {
                if (!std::isfinite(eta)) throw Error("E_NONFINITE", "nonfinite linear solution");
                // A weakly coupled tail can be many decades below
                // the drive. Changing the elimination order can avoid
                // cancellation that componentwise refinement cannot
                // repair. Keep every guard, even on the new factors.
                if constexpr (std::is_base_of_v<Sparse,Engine>) {
                    if (!reordered && Sparse::partition(a)) {
                        ++s.factors;
                        try {
                            sparse.factor(a,s,true);
                            reordered = true;
                            continue;
                        } catch (const LinearFailure&) {
                            // Preserve the failed balance below if the
                            // alternate order loses a pivot or fills in.
                        }
                    }
                    // Along an attenuating chain, even ordinary residual
                    // corrections can swamp a tiny remote response. Retry
                    // with pivot candidates measured in units of the row's
                    // actual backward-error denominator. Give homogeneous
                    // zero-scale rows the highest weight. This changes only
                    // the pivot order. Recheck every original equation.
                    if (!weighted) {
                        Vec weights(a.n);
                        for (int i = 0; i < a.n; ++i) {
                            // Bound the exponent before conversion. This also
                            // keeps 53-bit long double builds off ilogbl.
                            long double d = std::clamp(denominator[i],0x1p-500L,0x1p500L);
                            int e = std::ilogb(double(d));
                            if (d < std::scalbn(1.,e)) --e; // cast rounded up to a power of two
                            weights[i] = std::scalbn(1.,-e);
                        }
                        ++s.factors;
                        try {
                            if (a.n <= dense_limit) dense.factor(a,s,std::move(weights));
                            else sparse.retry(a,s,weights);
                            weighted = reordered = true;
                            continue;
                        } catch (const LinearFailure&) {
                            // Keep the measured residual on a failed retry.
                        }
                    }
                }
                int row = 0;
                while (row < a.n && std::abs(residual[row]) <= error_limit * denominator[row]) ++row;
                if constexpr (narrow) for (auto r : scaled_rows)
                    if (std::abs(r.residual) > error_limit * r.denominator) row = std::min(row,r.row);
                std::ostringstream detail;
                detail.precision(17);
                detail << "componentwise backward error " << eta << " exceeds " << error_limit
                       << ", first failing row " << row << " (zero based). Check scaling and conditioning";
                throw LinearFailure("E_BACKWARD", detail.str(), row);
            }
            ready = false;
        }
    }
};

} // namespace

struct Linear::Data : GuardedSolver<Sparse> {};

Linear::Linear() : data(new Data) {}
Linear::~Linear() { delete data; }
void Linear::solve(const Entries& entries, Vec& rhs, Stats& stats) {
    data->solve(entries, rhs, stats);
}
void Linear::solve(const System& sys, double alpha, Vec& rhs, Stats& stats) {
    if (sys.csc && sys.csc->pattern) {
        data->solve_compiled(*sys.csc, alpha, rhs, stats);
        return;
    }
    data->solve(Derivatives{sys.df, &sys.dq, alpha, &sys.layout}, rhs, stats);
}
void Linear::solve(const Entries& df, const Entries& dq, double alpha, Vec& rhs, Stats& stats) {
    data->solve(Derivatives{df, &dq, alpha}, rhs, stats);
}
void Linear::resolve(Vec& rhs, Stats& stats) {
    data->resolve(rhs, stats);
}
} // namespace mirch
