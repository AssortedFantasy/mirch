#include "junction_diode.hpp"
#include "nodal_linear.hpp"
#include "csc.hpp"
#include "stamp.hpp"
#include "diagnose.hpp"
#include "physics_models.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>

namespace mirch {

// Join ungrounded series contacts and ideal voltage constraints. Their
// internal currents depend only on differences, as do their branch rows.
// Keep private temperature nodes and all branch currents independent.
vector<int> contact_groups(const Circuit& c, bool floating_only, ContactMode mode) {
    bool separated = mode != ContactMode::Bias;
    vector<int> parent(c.nodes+1);
    std::iota(parent.begin(),parent.end(),0);
    // In AC a fixed reference may terminate even a very weak return
    // (e.g. a 100 GOhm bias resistor). Cutting the group there exposes
    // the common voltage of the sensor without moving the reference.
    Vec ground_path, contact;
    if (mode == ContactMode::DCCut) contact.assign(c.nodes,infinity);
    if (separated) {
        ground_path.assign(c.nodes,infinity);
        for (const auto& d : c.devices) if (d.kind == Kind::V || d.kind == Kind::R) {
            int a = d.pin[0], b = d.pin[1];
            if (a < 0) std::swap(a,b);
            if (!contact.empty() && a >= 0 && b >= 0 && d.kind == Kind::R && a != b) {
                contact[a] = std::min(contact[a], d.value);
                contact[b] = std::min(contact[b], d.value);
            }
            if (a >= 0 && b < 0)
                ground_path[a] = std::min(ground_path[a], d.kind == Kind::V ? 0. : d.value);
        }
    }
    auto find = [&](int i) {
        while (parent[i] != i) {
            parent[i] = parent[parent[i]];
            i = parent[i];
        }
        return i;
    };
    for (const auto& d : c.devices) {
        switch (d.kind) {
        case Kind::E: {
            if (!separated) return {};
            if (mode == ContactMode::DCCut || std::abs(d.value) != 1) break;
            // An ideal follower referenced to the same node at both
            // ports enforces equal voltages, but carries its own current.
            // Only suggest a common coordinate. Retain every branch row.
            auto [p,n,cp,cn] = d.pin;
            if (d.value < 0) std::swap(cp,cn);
            if (p == cp) {
                std::swap(p,n);
                std::swap(cp,cn);
            }
            if (n == cn && p >= 0 && cp >= 0) parent[find(p)] = find(cp);
            break;
        }
        case Kind::C:
            if (mode != ContactMode::ACWithCapacitors || !d.value) break;
            [[fallthrough]];
        case Kind::V: case Kind::R: case Kind::L: {
            int a = d.pin[0], b = d.pin[1];
            if (separated) {
                if (a < 0 || b < 0) break;
                double path = std::min(ground_path[a],ground_path[b]);
                // A leakage bridge between two biased islands can be
                // stronger than either ground return, yet far weaker
                // than both islands' internal conductances. Keep their
                // common voltages independent in the cut equations.
                if (!contact.empty() && d.kind == Kind::R &&
                    d.value * std::sqrt(std::numeric_limits<double>::epsilon()) >
                    std::min(contact[a],contact[b])) break;
                if (path == 0 || (d.kind == Kind::R && d.value >= path)) break;
            }
            if (floating_only || (a >= 0 && b >= 0))
                parent[find(b < 0 ? c.nodes : b)] = find(a < 0 ? c.nodes : a);
            break;
        }
        case Kind::I: case Kind::D: case Kind::K:
            break;
        case Kind::Physics:
            if (separated) break;
            if (thermal_sink_pin(d) < 0 && !junction_diode(d)) return {};
            break;
        default: if (!separated) return {};
        }
    }
    int ground = find(c.nodes);
    for (int i=0; i<c.nodes; ++i) parent[i] = find(i);
    bool changed = false;
    for (int i=0; i<c.nodes; ++i) {
        if (parent[i] == ground) parent[i] = i;
        changed |= parent[i] != i;
    }
    if (!changed) return {};
    parent.pop_back();
    return parent;
}

// For each contact group test its common voltage against the original
// electrical rows. A small ||A*1|| compared with || |A|*1 || predicts
// cancellation even when elimination rounds a zero pivot up. Switch
// bases when the subtraction threatens half the significand. This only
// selects coordinates, it never changes the solve's error allowance.
void select_weak_contacts(vector<int>& root, const System& s, double alpha) {
    const int n = int(root.size());
    Vec row(n), scale(n), anchor(n), total(n);
    auto add = [&](Entry e, double weight) {
        if (e.row >= n || e.col >= n || root[e.row] != root[e.col]) return;
        row[e.row] += weight * e.value;
        scale[e.row] += std::abs(weight * e.value);
    };
    for (auto e : s.df) add(e,1);
    if (alpha) for (auto e : s.dq) add(e,alpha);
    for (int i=0; i<n; ++i) {
        anchor[root[i]] += std::abs(row[i]);
        total[root[i]] += scale[i];
    }
    bool change = false;
    const double threshold = std::sqrt(std::numeric_limits<double>::epsilon());
    for (int i=0; i<n; ++i) {
        if (anchor[root[i]] > threshold * total[root[i]]) root[i] = i;
        change |= root[i] != i;
    }
    if (!change) root.clear();
}

// x_i = y_i + y_root for each non-root node. Form the common column
// from individual stamps *before* rounding g_wire + g_leak. Bind its
// expanded layout once, so Linear can compile the usual compensated
// CSC gather and track exactly which factor columns need updating.
struct NodalLinear::Transform {
    System matrix;
    std::shared_ptr<const JacobianLayout> source;
    struct Copy { size_t from, to; };
    vector<Copy> refresh_f, refresh_q;

    // Keep the independent original-coordinate check. Sort the indices
    // once, then sum each coefficient in stamp order in long double.
    // Save the sums across resolve(), even if the caller has re-stamped.
    struct Term { int row, col; size_t index; };
    struct Product { int col; long double value; };
    vector<Term> order;
    vector<Product> products;
    vector<size_t> starts;
    struct Sum { size_t first, end, product; };
    vector<Sum> dynamic, scaled;
    size_t split;
    double last_alpha;
    Vec solution;

    Transform(const System& s, double alpha, size_t n, const vector<int>& root)
        : source(s.layout), starts(n+1), split(s.df.size()), last_alpha(alpha) {
        auto layout = std::make_shared<JacobianLayout>();
        auto expand = [&](const Entries& in, Entries& out, vector<Copy>& refresh,
                          vector<unsigned char>& fixed, const vector<unsigned char>& mask,
                          size_t offset) {
            if (!mask.empty() && mask.size() != in.size())
                throw Error("E_INDEX","contact Jacobian mask size differs from stamp count");
            for (size_t k=0; k<in.size(); ++k) {
                auto e = in[k];
                if (size_t(e.row) >= n || size_t(e.col) >= n)
                    throw Error("E_INDEX","contact matrix entry outside the linear system");
                order.push_back({e.row,e.col,offset+k});
                auto append = [&](int col) {
                    fixed.push_back(!mask.empty() && mask[k]);
                    if (!fixed.back()) refresh.push_back({k,out.size()});
                    out.push_back({e.row,col,e.value});
                };
                append(e.col);
                if (e.col < int(root.size()) && root[e.col] != e.col) append(root[e.col]);
            }
        };
        const vector<unsigned char> none;
        expand(s.df,matrix.df,refresh_f,layout->fixed_df,source ? source->fixed_df : none,0);
        if (alpha)
            expand(s.dq,matrix.dq,refresh_q,layout->fixed_dq,source ? source->fixed_dq : none,s.df.size());
        matrix.layout = std::move(layout);

        std::stable_sort(order.begin(),order.end(),[](Term a, Term b) {
            return a.row < b.row || (a.row == b.row && a.col < b.col);
        });
        for (size_t k=0; k<order.size();) {
            auto [row,col,index] = order[k];
            size_t first = k;
            bool moving = false, charge = false;
            do {
                auto j = order[k++].index;
                if (j < s.df.size()) moving |= !source || source->fixed_df.empty() || !source->fixed_df[j];
                else {
                    charge = true;
                    moving |= !source || source->fixed_dq.empty() || !source->fixed_dq[j-s.df.size()];
                }
            } while (k<order.size() && order[k].row == row && order[k].col == col);
            Sum sum{first,k,products.size()};
            if (moving) dynamic.push_back(sum);
            else if (charge) scaled.push_back(sum);
            products.push_back({col,coefficient(sum,s,alpha)});
            ++starts[row+1];
        }
        std::partial_sum(starts.begin(),starts.end(),starts.begin());
    }

    long double coefficient(Sum sum, const System& s, double alpha) const {
        long double value = 0;
        for (size_t p=sum.first; p<sum.end; ++p) {
            size_t k = order[p].index;
            value += k<s.df.size() ? s.df[k].value : alpha*s.dq[k-s.df.size()].value;
        }
        return value;
    }

    bool update(const System& s, double alpha, size_t n) {
        if (source != s.layout || starts.size() != n+1 || split != s.df.size() ||
            bool(last_alpha) != bool(alpha) ||
            order.size() != s.df.size() + (alpha ? s.dq.size() : 0)) return false;
        // Uncertified DC and diagnostic stamps can change shape even
        // when the entry count stays the same. Check before any writes.
        if (!source) {
            for (auto [i,j,k] : order) {
                const auto& e = k<s.df.size() ? s.df[k] : s.dq[k-s.df.size()];
                if (e.row != i || e.col != j) return false;
            }
        }
        for (auto [i,j] : refresh_f) matrix.df[j].value = s.df[i].value;
        for (auto [i,j] : refresh_q) matrix.dq[j].value = s.dq[i].value;
        for (auto sum : dynamic) products[sum.product].value = coefficient(sum,s,alpha);
        if (alpha != last_alpha)
            for (auto sum : scaled) products[sum.product].value = coefficient(sum,s,alpha);
        last_alpha = alpha;
        return true;
    }

    void restore(const vector<int>& root, Vec& rhs, Stats& stats) {
        for (size_t i=0; i<root.size(); ++i)
            if (root[i] != int(i)) solution[i] += solution[root[i]];
        for (int i=0; i<int(rhs.size()); ++i) {
            long double residual = rhs[i], scale = std::abs(residual);
            for (size_t p=starts[i]; p<starts[i+1]; ++p) {
                long double term = products[p].value*solution[products[p].col];
                residual -= term;
                scale += std::abs(term);
            }
            if (!std::isfinite(scale) || std::abs(residual) > 1e-10L*scale)
                throw LinearFailure("E_BACKWARD", "Unresolved original balance after changing voltage coordinates", i);
            if (scale) stats.worst_backward_error = std::max(stats.worst_backward_error,
                                                             double(std::abs(residual)/scale));
        }
        rhs.swap(solution);
    }
};

NodalLinear::NodalLinear() = default;
NodalLinear::~NodalLinear() = default;

void NodalLinear::prepare(const Circuit& c) {
    ready = false;
    transform.reset();
    root = contact_groups(c);
    screen = !root.empty();
}

void NodalLinear::solve(const Circuit& c, const System& s, double alpha, Vec& rhs,
                        Stats& stats, const Vec& state, double time) {
    ready = false;
    gauge=false;
    if (alpha && !stats.dc_floating.empty()) {
        vector<bool> empty(rhs.size(),true);
        Entries df, dq;
        if (s.csc) {
            const auto& a=*s.csc;
            const auto& p=*a.pattern;
            for (int j=0; j<p.n; ++j) for (int k=p.col[j]; k<p.col[j+1]; ++k) {
                if (a.df_val[k]) df.push_back({p.row[k],j,a.df_val[k]});
                if (a.dq_val[k]) dq.push_back({p.row[k],j,a.dq_val[k]});
            }
        } else {
            df=s.df;
            dq=s.dq;
        }
        for (const auto* terms : {&df,&dq})
            for (auto [i,j,v] : *terms) if (v) empty[i]=empty[j]=false;
        // When off, both the row and column are exactly zero. Choose
        // zero Newton correction. Never add a physical current or allow
        // this convention to replace an active device equation.
        for (int i : stats.dc_floating) if (empty[i] && !s.f[i]) {
            gauge=true;
            df.push_back({i,i,1});
        }
        if (gauge) {
            factor.solve(df,dq,alpha,rhs,stats);
            ready=true;
            return;
        }
    }
    // A late singularity may select coordinates after direct assembly.
    // Only that first attempt needs to recover omitted individual stamps.
    System raw;
    auto unassembled = [&]() -> const System& {
        if (!s.csc || s.layout) return s;
        if (raw.f.empty()) stamp(c,state,time,raw);
        return raw;
    };
    if (screen) {
        screen = false;
        select_weak_contacts(root,unassembled(),alpha);
    }
    if (root.empty()) {
        try {
            if (alpha == 0 && !s.csc) factor.solve(s.df,rhs,stats);
            else factor.solve(s,alpha,rhs,stats);
            ready = true;
            return;
        } catch (const LinearFailure& e) {
            if (e.code != "E_SINGULAR") throw;
            root = contact_groups(c,false);
            if (root.empty()) throw;
        }
    }

    const auto& stamps = unassembled();
    if (!transform || !transform->update(stamps,alpha,rhs.size()))
        transform = std::make_unique<Transform>(stamps,alpha,rhs.size(),root);
    transform->solution = rhs;
    factor.solve(transform->matrix,alpha,transform->solution,stats);
    transform->restore(root,rhs,stats);
    ready = true;
}

void NodalLinear::resolve(Vec& rhs, Stats& stats) {
    if (!ready) throw Error("E_LINEAR","no compatible matrix for repeated nodal solve");
    ready = false;
    if (transform && !gauge) {
        transform->solution = rhs;
        factor.resolve(transform->solution,stats);
        transform->restore(root,rhs,stats);
    } else factor.resolve(rhs,stats);
    ready = true;
}

} // namespace mirch
