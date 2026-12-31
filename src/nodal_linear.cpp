#include "winding_kcl.hpp"
#include "junction_diode.hpp"
#include "nodal_linear.hpp"
#include "wide_float.hpp"
#include "linear_rounding.hpp"
#include "csc.hpp"
#include "stamp.hpp"
#include "storage.hpp"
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
    bool separated = mode != ContactMode::Bias && mode != ContactMode::Flying;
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
        if (mode == ContactMode::Flying && d.kind != Kind::C && d.kind != Kind::V) continue;
        // A winding carries current across a bus boundary. On a short
        // step even tightly coupled terminals can be far apart in voltage.
        if (mode == ContactMode::Winding && d.kind == Kind::L) continue;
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
            if ((mode != ContactMode::ACWithCapacitors && mode != ContactMode::Flying) || !d.value) break;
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
        // An island whose KCL contains only branch currents (e.g. a
        // winding between series junctions) has no voltage stamps to
        // cancel. Forming absolute voltages from its differences can
        // instead lose accuracy in the external junction equations.
        if (!total[root[i]] || anchor[root[i]] > threshold * total[root[i]]) root[i] = i;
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
    // once, then collect duplicate stamps before forming row products.
    // Save the sums across resolve(), even if the caller has re-stamped.
    struct Term { int row, col; size_t index; };
    struct Product { int col; detail::ProductSum value; };
    vector<Term> order;
    vector<Product> products;
    vector<size_t> starts;
    struct Sum { size_t first, end, product; };
    vector<Sum> dynamic, scaled;
    size_t split;
    double last_alpha;
    Vec solution;
    vector<int> cuts;
    Vec balance;

    // Flying groups sum KCL as well as changing voltage coordinates.
    // Ordinary contact groups change only the columns.
    void sum_cuts(Vec& rhs, const vector<int>& root) const {
        if (cuts.empty()) return;
        for (int i = 0; i < int(root.size()); ++i)
            if (root[i] != i) rhs[root[i]] += rhs[i];
    }

    void drive(const Vec& rhs, const vector<int>& root, const Vec* endpoint = nullptr) {
        solution = rhs;
        sum_cuts(solution,root);
        // Only the linear SDIRK shortcut knows the second drive here.
        // Preserve its static sum before adding opposing C*dV currents.
        if (!endpoint || cuts.empty()) return;
        balance.resize(root.size());
        for (int r : cuts) balance[r] = -(*endpoint)[r];
        for (int i = 0; i < int(root.size()); ++i)
            if (root[i] != i) balance[root[i]] -= (*endpoint)[i];
    }

    Transform(const System& s, double alpha, size_t n, const vector<int>& root, bool flying)
        : source(s.layout), starts(n+1), split(s.df.size()), last_alpha(alpha) {
        auto layout = std::make_shared<JacobianLayout>();
        if (flying) {
            vector<bool> seen(root.size());
            for (int i = 0; i < int(root.size()); ++i)
                if (root[i] != i && !seen[root[i]]) {
                    cuts.push_back(root[i]);
                    seen[root[i]] = true;
                }
        }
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
                auto emit = [&]() {
                    append(e.col);
                    if (e.col < int(root.size()) && root[e.col] != e.col) append(root[e.col]);
                };
                emit();
                if (flying && e.row < int(root.size()) && root[e.row] != e.row) {
                    e.row = root[e.row];
                    emit();
                }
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

    detail::ProductSum coefficient(Sum sum, const System& s, double alpha) const {
        auto stamp = [&](size_t p) {
            size_t k = order[p].index;
            return k<s.df.size() ? s.df[k].value : alpha*s.dq[k-s.df.size()].value;
        };
        // A small shunt between opposing conductances can disappear
        // even if every individual addition uses 113-bit precision.
        if (sum.first+1 == sum.end) return {stamp(sum.first)};
        return detail::stamp_sum(sum.first,sum.end,stamp);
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

    void verify(const Vec& rhs, Stats& stats, Vec* correction) const {
        for (int i=0; i<int(rhs.size()); ++i) {
            auto check = [&](auto r, auto scale, int shift = 0) {
                if (!std::isfinite(scale) || !std::isfinite(r))
                    throw LinearFailure("E_BACKWARD", "Unresolved original balance after changing voltage coordinates", i);
                if (std::abs(r) > decltype(scale)(1e-10L)*scale) {
                    // Reverse-biased junction conductance times its voltage
                    // increment can be less than a single current quantum.
                    // Audit the original coefficients with Linear's bound.
                    auto terms = [&](auto add) {
                        for (size_t p=starts[i]; p<starts[i+1]; ++p) {
                            auto [col,c] = products[p];
                            add(static_cast<long double>(c.hi)+c.lo,solution[col]);
                        }
                    };
                    long double excess = std::abs(r) - 1e-10L*scale;
                    if (detail::subnormal_rounding(excess,std::scalbn(scale,-shift),shift,terms)) {
                        ++stats.underflow_rows;
                        stats.worst_backward_error = std::max(stats.worst_backward_error,double(std::abs(r)/scale));
                        return;
                    }
                    double delta = std::scalbn(r,-shift);
                    if (!correction || !delta || !std::isfinite(delta))
                        throw LinearFailure("E_BACKWARD", "Unresolved original balance after changing voltage coordinates", i);
                    if (correction->empty()) correction->resize(rhs.size());
                    (*correction)[i] = delta;
                    return;
                }
                if (scale) stats.worst_backward_error = std::max(stats.worst_backward_error,
                                                                 double(std::abs(r)/scale));
            };
            if constexpr (detail::compensated_rows) {
                auto terms = [&](auto add) {
                    for (size_t p=starts[i]; p<starts[i+1]; ++p) {
                        auto [col,c] = products[p];
                        add(c.hi,solution[col],c.lo);
                    }
                };
                detail::ProductSum dot{rhs[i]};
                double scale = std::abs(rhs[i]);
                terms([&](double a, double x, double tail) {
                    double term = dot.product(-a,x);
                    if (tail) term += dot.product(-tail,x);
                    scale += std::abs(term);
                });
                if (detail::in_range(dot.value(),scale,1e-10)) {
                    check(dot.value(),scale);
                    continue;
                }
                if constexpr (detail::narrow_exponent) {
                    auto row = detail::scaled_row(i,rhs[i],terms);
                    check(row.residual,row.denominator,row.shift);
                    continue;
                }
            }
            long double residual = rhs[i], scale = std::abs(residual);
            for (size_t p=starts[i]; p<starts[i+1]; ++p) {
                auto [col,c] = products[p];
                long double term = (static_cast<long double>(c.hi)+c.lo)*solution[col];
                residual -= term;
                scale += std::abs(term);
            }
            check(residual,scale);
        }
    }

    void restore(const vector<int>& root, Vec& rhs, Stats& stats, Linear& factor) {
        auto expand = [&](Vec& x) {
            for (size_t i=0; i<root.size(); ++i)
                if (root[i] != int(i)) x[i] += x[root[i]];
        };
        expand(solution);
        // A quiet winding's voltage can be the difference of nearly
        // opposite updates. Refine unresolved rows in the selected basis
        // once, add in terminal coordinates, then require every original
        // row to pass. Feeding back already balanced C/h terms can swamp
        // a correction many orders below the common voltage.
        Vec correction;
        verify(rhs,stats,&correction);
        if (!correction.empty()) {
            sum_cuts(correction,root);
            factor.resolve(correction,stats);
            expand(correction);
            for (size_t i=0; i<solution.size(); ++i) solution[i] += correction[i];
            verify(rhs,stats,nullptr);
        }
        rhs.swap(solution);
    }
};

// When all paths out of a floating island are Shockley junctions,
// adding its node equations eliminates the internal currents exactly.
// For matched opposing saturation currents even the constant -Is terms
// cancel. In reverse bias the remaining exponentials can determine the
// common voltage long after every individual diode rounds to -Is.
// Replace one KCL row by log(sum outgoing tails) - log(sum incoming
// tails). This changes neither the zeros nor the terminal currents.
// The integrator still checks every original physical row at acceptance.
struct NodalLinear::DiodeCuts {
    struct Term { int p, n; double is, scale; };
    struct Cut { int row; vector<Term> side[2]; double transit; };
    vector<Cut> cuts;
    vector<bool> removed;
    System system;

    void prepare(const Circuit& c) {
        auto eligible = [](const Device& d) {
            return d.kind == Kind::D || (junction_diode(d) && !layout_diode(d) &&
                                        !junction_depletion(d) && !junction_breakdown(d));
        };
        if (c.prebias || std::count_if(c.devices.begin(),c.devices.end(),eligible) < 2) return;
        vector<int> root(c.nodes+1);
        std::iota(root.begin(),root.end(),0);
        auto find = [&](int node) {
            int i = node < 0 ? c.nodes : node;
            while (i != root[i]) i = root[i] = root[root[i]];
            return i;
        };
        // A storage element crossing the cut would also carry dQ/dt.
        // Keep every non-junction two-terminal flow inside one component.
        for (const auto& d : c.devices) if (!eligible(d)) {
            if (d.kind == Kind::I && d.source.wave == Wave::DC && d.value == 0) continue;
            switch (d.kind) {
            case Kind::K: break;
            case Kind::Physics:
                if (!d.physics->behavior && !junction_diode(d) && !saturating_coil(d)) return;
                [[fallthrough]];
            case Kind::E: case Kind::G: case Kind::F: case Kind::H:
            case Kind::I: case Kind::L: case Kind::R: case Kind::V: case Kind::C:
                root[find(d.pin[0])] = find(d.pin[1]);
                break;
            default: return;
            }
        }
        vector<int> index(c.nodes+1,-1);
        for (const auto& d : c.devices) if (eligible(d)) {
            int p = d.pin[0], n = d.pin[1];
            if (find(p) == find(n)) continue;
            auto [is,scale] = d.kind == Kind::D ? diode_data(d.model,c.opt.temp_c)
                : junction_forward(d,c.opt.temp_c+273.15);
            for (int side : {0,1}) {
                int i = find(side ? n : p);
                if (i == find(-1)) continue;
                bool series = junction_diode(d);
                double tt = series ? junction_transit(d,c.opt.temp_c+273.15) : 0;
                if (index[i] < 0) {
                    index[i] = int(cuts.size());
                    cuts.push_back({i,{},tt});
                }
                auto& cut = cuts[index[i]];
                if (tt != cut.transit) cut.transit = -1;
                cut.side[side].push_back(
                    {series ? d.physics_start : p,series ? -1 : n,is,scale});
            }
        }
        // With a common transit time, the net junction current J obeys
        // J + TT dJ/dt = 0. The DC initial value J=0 then persists.
        std::erase_if(cuts,[&](Cut& cut) {
            if (cut.transit < 0 || (cut.transit && c.opt.given)) return true;
            auto& [a,b] = cut.side;
            if (a.size() != b.size()) return true;
            for (auto& group : cut.side)
                std::sort(group.begin(),group.end(),[](auto x,auto y){return x.is < y.is;});
            for (size_t j=0; j<a.size(); ++j) if (a[j].is != b[j].is) return true;
            return false;
        });
        if (cuts.empty()) return;
        removed.resize(c.size());
        for (auto& cut : cuts) removed[cut.row] = true;
    }

    void apply(Vec& rhs, const Vec* state, Entries* matrix = nullptr) const {
        for (auto& cut : cuts) {
            rhs[cut.row] = 0;
            if (!state) continue;
            for (int side : {0,1}) {
                const auto& group = cut.side[side];
                auto exponent = [&](Term t) {
                    return std::log(t.is) + (get(*state,t.p)-get(*state,t.n))/t.scale;
                };
                double peak = -infinity, sum = 0;
                for (auto t : group) peak = std::max(peak,exponent(t));
                for (auto t : group) sum += std::exp(exponent(t)-peak);
                double sign = side ? -1 : 1;
                rhs[cut.row] -= sign*(peak+std::log(sum));
                if (matrix) for (auto t : group) {
                    double g = sign*std::exp(exponent(t)-peak)/(sum*t.scale);
                    if (t.p>=0) matrix->push_back({cut.row,t.p,g});
                    if (t.n>=0) matrix->push_back({cut.row,t.n,-g});
                }
            }
        }
    }

    const System& replace(const System& s, Vec& rhs, const Vec& state, bool tangent) {
        auto copy = [&](const Entries& in, Entries& out) {
            out.clear();
            for (auto e : in) if (e.row >= int(removed.size()) || !removed[e.row]) out.push_back(e);
        };
        copy(s.df,system.df);
        copy(s.dq,system.dq);
        apply(rhs,&state,&system.df);
        // Storage predictions and slope drives are internal flows.
        if (tangent) apply(rhs,nullptr);
        return system;
    }
};


NodalLinear::NodalLinear() = default;
NodalLinear::~NodalLinear() = default;

// A short step through a flying capacitor can round away *both* return
// paths in G + alpha C. The resulting common voltage is unconstrained,
// even when the solver happens to find a pivot with good backward error.
// The switch network is fixed between events. Predict which islands are
// at risk once, keeping source-clamped plates in the grounded component.
void NodalLinear::prepare_floating(const Circuit& c, bool linear_sdirk) {
    if (cuts) return;
    linear_stages = linear_sdirk;
    // A winding has no direct shunt in the plate KCL. A behavioral
    // current (e.g. a switch) can also leave only the passive return.
    if (!linear_stages && std::none_of(c.devices.begin(),c.devices.end(),[](const Device& d) {
        return d.kind == Kind::L ||
               (d.physics && d.physics->behavior && !d.physics_count && d.branch < 0);
    })) return;
    if (winding_storage_only(c) && weak_winding_return(c)) {
        // Sum KCL across each floating bus before eliminating its
        // contacts. Only a winding branch row has a dynamic term.
        root = contact_groups(c,false,ContactMode::Winding);
        sum_flying = !root.empty();
        return;
    }
    if (std::none_of(c.devices.begin(),c.devices.end(),[](const Device& d) {
        return d.kind == Kind::C && d.pin[0] >= 0 && d.pin[1] >= 0;
    })) return;
    auto group = contact_groups(c,true,ContactMode::Flying);
    if (group.empty()) return;
    Vec cap(c.nodes), path(c.nodes), conductance(c.nodes);
    vector<bool> nonlinear(c.nodes);
    for (const auto& d : c.devices) {
        if (d.kind == Kind::V || d.kind == Kind::L || d.kind == Kind::K || d.kind == Kind::I) continue;
        // A stateless behavioral law contributes only to G. Keep all
        // its rows in the transformed system and the backward check.
        if (d.physics && d.physics->behavior && !d.physics_count) continue;
        // The channel stores no charge without overlap. The junction
        // model puts all storage on a private differential voltage.
        // Its external terminals contribute only the branch current.
        if (junction_diode(d) || ((d.kind == Kind::NMOS || d.kind == Kind::PMOS) &&
            d.model.level == 1 && !d.physics && !d.model.cgs && !d.model.cgd)) continue;
        // A nonlinear device elsewhere need not disqualify a tank.
        // Keep its own terminals out of the basis. A junction crossing
        // the group can carry charge and constrain the common voltage.
        if (!linear_stages && (d.kind == Kind::D || junction_diode(d) ||
            ((d.kind == Kind::NMOS || d.kind == Kind::PMOS) && d.model.level == 1))) {
            for (int pin : d.pin) if (pin >= 0 && pin < c.nodes) nonlinear[group[pin]] = true;
            continue;
        }
        if (d.kind != Kind::C && d.kind != Kind::R) return;
        int p = d.pin[0] < 0 ? -1 : group[d.pin[0]];
        int n = d.pin[1] < 0 ? -1 : group[d.pin[1]];
        if (d.kind == Kind::C && p >= 0 && p == n) cap[p] += std::abs(d.value);
        if (d.kind == Kind::R && d.branch < 0 && p != n) {
            // Even a closed switch can lead to an open return further
            // along a chain. Screen for the weakest switch path, but
            // factor and check the actual conductance on every step.
            double r = std::abs(d.value);
            if (d.model.relay) r = std::max(d.model.relay->ron,d.model.relay->roff);
            for (int pin : {d.pin[0],d.pin[1]}) if (pin >= 0) {
                path[group[pin]] += 1 / r;
                conductance[pin] += 1 / r;
            }
        }
    }
    // Replace the KCL row at the strongest resistive return. This
    // keeps weak branch currents in their own equations, independent
    // of which way a flying capacitor was drawn.
    vector<int> anchor(c.nodes,-1);
    for (int i = 0; i < c.nodes; ++i) {
        int& a = anchor[group[i]];
        if (a < 0 || conductance[i] > conductance[a]) a = i;
    }
    // Each capacitor contributes four entries. As for weak contacts,
    // change basis before cancellation costs half the significand.
    double threshold = 4 * std::sqrt(std::numeric_limits<double>::epsilon());
    for (int i = 0; i < c.nodes; ++i) {
        int r = group[i];
        if (anchor[r] == i || !cap[r]) continue;
        if (!linear_stages && (!path[r] || nonlinear[r])) continue;
        double alpha = path[r] / (threshold * cap[r]);
        flying.push_back({i,anchor[r],alpha});
        upper = std::min(upper,alpha);
    }
}

// The static currents of an isolated capacitor group sum to zero.
// Carrying a residual through the trapezoid recurrence would alternate
// its sign, converting a tiny KCL imbalance into a voltage ripple on
// a high-impedance return. Keep the independent differential rows.
void NodalLinear::balance_floating(Vec& history) const {
    for (auto plate : flying) history[plate.group] = 0;
    for (auto plate : flying) history[plate.group] -= history[plate.node];
}

void NodalLinear::select_floating(int nodes, double alpha) {
    lower = 0;
    upper = infinity;
    transform.reset();
    root.resize(nodes);
    std::iota(root.begin(),root.end(),0);
    bool changed = false;
    for (auto [i,r,limit] : flying) {
        if (alpha >= limit) {
            root[i] = r;
            changed = true;
            lower = std::max(lower,limit);
        } else upper = std::min(upper,limit);
    }
    if (!changed) root.clear();
    sum_flying = changed;
}

void NodalLinear::prepare(const Circuit& c, bool diode_cuts) {
    cuts.reset();
    if (diode_cuts) {
        cuts = std::make_unique<DiodeCuts>();
        cuts->prepare(c);
        if (cuts->cuts.empty()) cuts.reset();
    }
    ready = false;
    transform.reset();
    root = contact_groups(c);
    screen = !root.empty();
}

const System& NodalLinear::cut_equations(const System& s, Vec& rhs, const Vec& state,
                                          const vector<int>& group, const vector<bool>*& replaced) {
    if (!cuts) return s;
    // Rail contacts (R/V/L) are internal to a junction island. Replace
    // the group's summed row, never one of its independent member rows.
    for (auto& cut : cuts->cuts) {
        cuts->removed[cut.row] = false;
        cut.row = group[cut.row];
        cuts->removed[cut.row] = true;
    }
    replaced = &cuts->removed;
    return cuts->replace(s,rhs,state,false);
}

void NodalLinear::solve(const Circuit& c, const System& input, double alpha, Vec& rhs,
                        Stats& stats, const Vec& state, double time, bool tangent) {
    const System& s = cuts ? cuts->replace(input,rhs,state,tangent) : input;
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
    // Retain any selected weak contact basis. Otherwise switch to
    // plate differences only while the companion conductance warrants it.
    if ((alpha < lower || alpha >= upper) && (sum_flying || root.empty()))
        select_floating(c.nodes,alpha);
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
        transform = std::make_unique<Transform>(stamps,alpha,rhs.size(),root,sum_flying);
    transform->drive(rhs,root,linear_stages ? &stamps.f : nullptr);
    try {
        factor.solve(transform->matrix,alpha,transform->solution,stats);
    } catch (const LinearFailure& e) {
        // The screened groups can protect a floating input and still
        // miss a grounded output whose leakage disappears under C/h.
        // Try the same broader contact basis as a late singularity.
        if (e.code != "E_SINGULAR" || sum_flying) throw;
        auto expanded = contact_groups(c,false);
        if (expanded.empty() || expanded == root) throw;
        root = std::move(expanded);
        transform = std::make_unique<Transform>(stamps,alpha,rhs.size(),root,false);
        transform->drive(rhs,root,linear_stages ? &stamps.f : nullptr);
        factor.solve(transform->matrix,alpha,transform->solution,stats);
    }
    transform->restore(root,rhs,stats,factor);
    ready = true;
}

void NodalLinear::resolve(Vec& rhs, Stats& stats, const Vec* iterate) {
    if (cuts) cuts->apply(rhs,iterate);
    if (!ready) throw Error("E_LINEAR","no compatible matrix for repeated nodal solve");
    ready = false;
    if (transform && !gauge) {
        if (linear_stages) {
            transform->solution = rhs;
            for (int r : transform->cuts) transform->solution[r] = transform->balance[r];
        } else transform->drive(rhs,root);
        factor.resolve(transform->solution,stats);
        transform->restore(root,rhs,stats,factor);
    } else factor.resolve(rhs,stats);
    ready = true;
}

} // namespace mirch
