#pragma once

#include "diagnose.hpp"
#include "stats.hpp"
#include "system.hpp"
#include "wide_float.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace mirch::detail {

// Condense many disjoint pairs of contacted device terminals before
// refactoring. Each has two internal voltages u and two explicit drops v
// in adjacent columns. The original equations, with external variables x,
// are
//
//     M u - G v + B x = f             G positive diagonal
//       u +   v - E x = d             E selects a terminal or ground
//     H u + E'G v + J x = b
//
// Contributions to the external rows add over all blocks. Eliminate v
// first to avoid subtracting two nearly equal terminal voltages. With
// D = I + G^-1 M, L = H + E'M and T = D^-1 (E - G^-1 B), the full
// response is u = z + T x, z = D^-1 (d + G^-1 f). Each pair adds
// E'B + LT to J and E'f - Lz to b. Recover v directly from the first
// equation. GuardedSolver still checks *all* original equations.
template<class Matrix, class Sparse>
class ContactSchur {
    static constexpr int width = 4;
    struct Fixed { int slot; double value; };
    struct Block {
        int first;
        int count = 0;
        int pins[width], terminal[2]; // index in pins or -1 for ground
        // One-based original slots. Zero denotes an absent coefficient.
        int m[2][2]{}, b[2][width]{}, h[2][width]{};
        int scatter[width][width];
        double resistance[2], M[2][2], B[2][width], L[2][width], T[2][width];
        double inv[2][2], z[2];

        int port(int node) {
            for (int k=0; k<count; ++k) if (pins[k] == node) return k;
            if (count == width) return -1;
            pins[count] = node;
            return count++;
        }

        // Require both incidence patterns and every sign. Check these
        // slots again on replay, even when the layout identity survives.
        bool contact(const Matrix& a, int j, vector<Fixed>& fixed) {
            int u = first+j, v = u+2;
            double g = 0, other = 0;
            int pin = -1;
            bool diagonal = false;
            if (a.col[v+1]-a.col[v] > 3) return false;
            for (int t=a.col[v]; t<a.col[v+1]; ++t) {
                int row = a.row[t];
                double value = a.values[t];
                if (row == v && value == 1) diagonal = true;
                else if (row == u && value < -1) g = -value;
                else if (row != u && row != v && value > 1 && pin < 0) {
                    other = value;
                    pin = row;
                } else return false;
                fixed.push_back({t,value});
            }
            if (!g || !diagonal || (pin >= 0 && g != other)) return false;
            if (a.starts[v+1]-a.starts[v] != 2+(pin >= 0)) return false;
            for (int k=a.starts[v]; k<a.starts[v+1]; ++k) {
                auto [col,t] = a.products[k];
                if (col == v) continue;
                double value = a.values[t];
                if (!((col == u && value == 1) || (col == pin && value == -1))) return false;
                fixed.push_back({t,value});
            }
            terminal[j] = pin < 0 ? -1 : port(pin);
            resistance[j] = 1/g;
            return true;
        }

        bool bind(const Matrix& a, vector<Fixed>& fixed) {
            if (!contact(a,0,fixed) || !contact(a,1,fixed)) return false;
            for (int j=0; j<2; ++j) {
                int u = first+j;
                for (int t=a.col[u]; t<a.col[u+1]; ++t) {
                    int r = a.row[t];
                    if (r == first || r == first+1) m[r-first][j] = t+1;
                    else if (r != u+2) {
                        int p = port(r);
                        if (p < 0) return false;
                        h[j][p] = t+1;
                    }
                }
                for (int k=a.starts[u]; k<a.starts[u+1]; ++k) {
                    auto [col,t] = a.products[k];
                    if (col == first || col == first+1 || col == u+2) continue;
                    int p = port(col);
                    if (p < 0) return false;
                    b[j][p] = t+1;
                }
            }
            return true;
        }

        bool reduce(const Vec& values, Vec& reduced, Vec& scale) {
            auto read = [&](int slot) { return slot ? values[slot-1] : 0.; };
            for (int j=0; j<2; ++j) {
                for (int k=0; k<2; ++k) M[j][k] = read(m[j][k]);
                for (int p=0; p<count; ++p) {
                    B[j][p] = read(b[j][p]);
                    L[j][p] = read(h[j][p]);
                }
            }
            // This tiny inverse has no pivoting. Permit it only when
            // both rows are safely dominant and comparable in scale.
            double a = 1+M[0][0]*resistance[0], d = 1+M[1][1]*resistance[1];
            double x = M[0][1]*resistance[0], y = M[1][0]*resistance[1];
            if (!(a >= .5 && d >= .5 && a <= 4*d && d <= 4*a &&
                  std::abs(x) <= .75*a && std::abs(y) <= .75*d)) return false;
            double det = a*d-x*y;
            if (!std::isfinite(det)) return false;
            double r = 1/det;
            inv[0][0] = d*r;  inv[0][1] = -x*r;
            inv[1][0] = -y*r; inv[1][1] = a*r;
            // A tied terminal can add both channel rows into a small
            // conductance H. Preserve H across their cancellation.
            if (terminal[0] >= 0 && terminal[0] == terminal[1]) {
                for (int j=0; j<2; ++j) {
                    auto& l = L[j][terminal[0]];
                    ProductSum sum{l};
                    sum.add(M[0][j]);
                    sum.add(M[1][j]);
                    l = sum.value();
                }
            } else for (int j=0; j<2; ++j) if (terminal[j] >= 0) {
                L[0][terminal[j]] += M[j][0];
                L[1][terminal[j]] += M[j][1];
            }
            for (int p=0; p<count; ++p) {
                double q0 = (terminal[0] == p)-B[0][p]*resistance[0];
                double q1 = (terminal[1] == p)-B[1][p]*resistance[1];
                T[0][p] = inv[0][0]*q0 + inv[0][1]*q1;
                T[1][p] = inv[1][0]*q0 + inv[1][1]*q1;
                for (int k=0; k<count; ++k) {
                    double u = L[0][k]*T[0][p], v = L[1][k]*T[1][p];
                    double w = terminal[0] == k ? B[0][p] : 0;
                    double z = terminal[1] == k ? B[1][p] : 0;
                    int t = scatter[k][p];
                    reduced[t] += ((u+v)+w)+z;
                    scale[t] += std::abs(u)+std::abs(v)+std::abs(w)+std::abs(z);
                }
            }
            return true;
        }

        void forward(const Vec& rhs, vector<ProductSum>& reduced) {
            double d0 = rhs[first+2]+resistance[0]*rhs[first];
            double d1 = rhs[first+3]+resistance[1]*rhs[first+1];
            z[0] = inv[0][0]*d0 + inv[0][1]*d1;
            z[1] = inv[1][0]*d0 + inv[1][1]*d1;
            for (int p=0; p<count; ++p) {
                auto& sum = reduced[pins[p]];
                sum.add(-L[0][p]*z[0]);
                sum.add(-L[1][p]*z[1]);
                if (terminal[0] == p) sum.add(rhs[first]);
                if (terminal[1] == p) sum.add(rhs[first+1]);
            }
        }

        void recover(Vec& rhs, const Vec& reduced) const {
            double u0 = z[0], u1 = z[1];
            double f0 = -rhs[first], f1 = -rhs[first+1];
            for (int p=0; p<count; ++p) {
                double x = reduced[pins[p]];
                u0 += x*T[0][p]; u1 += x*T[1][p];
                f0 += x*B[0][p]; f1 += x*B[1][p];
            }
            rhs[first] = u0;
            rhs[first+1] = u1;
            rhs[first+2] = resistance[0]*(f0+M[0][0]*u0+M[0][1]*u1);
            rhs[first+3] = resistance[1]*(f1+M[1][0]*u0+M[1][1]*u1);
        }
    };

    vector<Block> blocks;
    vector<int> external;
    vector<std::pair<int,int>> copy;
    vector<Fixed> fixed;
    Vec rhs, scale;
    vector<ProductSum> drive;
    Matrix core;
    Sparse factor;
    bool fresh = true;
public:
    bool active = false;

    bool bind(const Matrix& a) {
        vector<int> index(a.n,-1);
        for (int i=0; i<a.n;) {
            Block block{};
            block.first = i;
            auto start = fixed.size();
            if (i+3 < a.n && block.bind(a,fixed)) {
                blocks.push_back(block);
                i += 4;
            } else {
                fixed.resize(start);
                index[i] = int(external.size());
                external.push_back(i++);
            }
        }
        // Cover at least half the matrix before paying for the extra
        // symbolic layout. Keep the small dense path separate.
        if (blocks.size()*8 < size_t(a.n) || external.size() <= 16) return false;
        if (blocks.size() > (std::numeric_limits<int>::max()-a.row.size())/(width*width)) return false;
        Entries entries;
        for (int j : external) {
            for (int t=a.col[j]; t<a.col[j+1]; ++t) if (index[a.row[t]] >= 0) {
                copy.emplace_back(t,int(entries.size()));
                entries.push_back({index[a.row[t]],index[j],0});
            }
        }
        for (auto& block : blocks) {
            for (int p=0; p<block.count; ++p) {
                int& node = block.pins[p];
                node = index[node];
                if (node < 0) return false; // coupling between private blocks
            }
            for (int p=0; p<block.count; ++p) for (int k=0; k<block.count; ++k) {
                block.scatter[p][k] = int(entries.size());
                entries.push_back({block.pins[p],block.pins[k],0});
            }
        }
        core.setup({entries},int(external.size()));
        vector<int> slot(entries.size());
        for (size_t p=0; p<core.row.size(); ++p)
            for (int k=core.begin[p]; k<core.begin[p+1]; ++k) slot[core.stamps[k]] = int(p);
        for (auto& pair : copy) pair.second = slot[pair.second];
        for (auto& b : blocks)
            for (int p=0; p<b.count; ++p) for (int k=0; k<b.count; ++k)
                b.scatter[p][k] = slot[b.scatter[p][k]];
        rhs.resize(external.size());
        drive.resize(external.size());
        return true;
    }

    bool refactor(const Matrix& a, Stats& stats) {
        active = false;
        for (auto [t,value] : fixed) if (a.values[t] != value) return false;
        core.previous.swap(core.values);
        core.values.assign(core.row.size(),0);
        scale.assign(core.row.size(),0);
        for (auto [from,to] : copy) scale[to] = std::abs(core.values[to] = a.values[from]);
        bool rebuild = fresh;
        fresh = true; // any failed update invalidates the saved reduced factor
        for (auto& b : blocks) if (!b.reduce(a.values,core.values,scale)) return false;
        // Reject severe cancellation before passing J to the normal
        // pivot guards, which cannot see how these terms were formed.
        for (size_t t=0; t<scale.size(); ++t)
            if (!std::isfinite(scale[t]) || std::abs(core.values[t]) < 1e-10*scale[t]) return false;
        stats.factor_columns += 2*blocks.size();
        try {
            if (rebuild || !factor.refactor(core,stats)) factor.factor(core,stats);
        } catch (const LinearFailure&) {
            return false; // use the original pivot order and diagnostics
        }
        fresh = false;
        active = true;
        return true;
    }

    void apply(Vec& b) {
        // Opposing contact currents can dwarf a pin's net drive.
        // Even the full row residual can miss the lost differential.
        for (size_t i=0; i<external.size(); ++i) drive[i] = {b[external[i]]};
        for (auto& block : blocks) block.forward(b,drive);
        for (size_t i=0; i<external.size(); ++i) rhs[i] = drive[i].value();
        factor.apply(rhs);
        for (auto& block : blocks) block.recover(b,rhs);
        for (size_t i=0; i<external.size(); ++i) b[external[i]] = rhs[i];
    }
};

} // namespace mirch::detail
