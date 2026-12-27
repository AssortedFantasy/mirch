#include "tolerance_sign.hpp"
#include "error.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <map>
#include <numeric>

namespace mirch::tolerance {
namespace {

// Positive arithmetic only. For a finite positive IEEE binary64 number,
// stepping one bit in representation order rounds outwards.
double up(double x) {
    if (!(x >= 0 && x < std::numeric_limits<double>::max()))
        throw Error("E_RANGE", "upper endpoint overflow in sign proof");
    if (!x) return std::numeric_limits<double>::denorm_min();
    return std::bit_cast<double>(std::bit_cast<std::uint64_t>(x) + 1);
}
double down(double x) {
    if (!(x >= 0 && std::isfinite(x)))
        throw Error("E_RANGE", "uncertain pivot or lower endpoint in sign proof");
    return !x ? 0 : std::bit_cast<double>(std::bit_cast<std::uint64_t>(x) - 1);
}
double root_up(double x) {
    // Check the proposal even if the library square root is inexact.
    x = std::max(x,std::numeric_limits<double>::min());
    double root = up(std::sqrt(x));
    if (down(root*root) < x) root = up(root);
    if (down(root*root) < x) throw Error("E_RANGE", "unresolved energy bound");
    return root;
}
struct Range {
    double lo = 0, hi = 0;
    Range operator+(Range b) const { return {down(lo+b.lo), up(hi+b.hi)}; }
    Range operator-(Range b) const { return {down(lo-b.hi), up(hi-b.lo)}; }
    Range operator*(Range b) const { return {down(lo*b.lo), up(hi*b.hi)}; }
    Range operator/(Range b) const { return {down(lo/b.hi), up(hi/b.lo)}; }
};

// Hold a middle BFS level until both sides have been eliminated. The proof
// relies only on the resulting permutation. No grid geometry is required.
struct Ordering {
    vector<vector<int>> links;
    vector<int> level, queue, order;
    int bfs(int a, int b, int root) {
        for (int i=a; i<b; ++i) level[order[i]] = -1;
        queue[0] = root;
        level[root] = 0;
        int size = 1;
        for (int i=0; i<size; ++i) {
            int v = queue[i];
            for (int u : links[v]) if (level[u] == -1) {
                level[u] = level[v] + 1;
                queue[size++] = u;
            }
        }
        return size;
    }
    void split(int a, int b) {
        if (b-a < 24) return;
        int n = bfs(a,b,order[a]);
        if (n != b-a) {
            // Group all disconnected pieces once. Recursively peeling a
            // single component can exhaust the stack on independent islands.
            int tail = n;
            vector<int> cuts{a, a+n};
            for (int k=a; k<b; ++k) {
                int root = order[k];
                if (level[root] != -1) continue;
                int head = tail;
                queue[tail++] = root;
                level[root] = 0;
                while (head < tail) {
                    for (int u : links[queue[head++]]) if (level[u] == -1) {
                        level[u] = 0;
                        queue[tail++] = u;
                    }
                }
                cuts.push_back(a+tail);
            }
            for (int k=0; k<tail; ++k) {
                order[a+k] = queue[k];
                level[queue[k]] = -2;
            }
            for (size_t j=1; j<cuts.size(); ++j) split(cuts[j-1],cuts[j]);
            return;
        }
        int p = a, q = b;
        {
            bfs(a,b,queue[n-1]);
            int mid = level[queue[n/2]];
            auto first = order.begin();
            p = std::stable_partition(first+a,first+b,[&](int i){return level[i]<mid;}) - first;
            q = std::stable_partition(first+p,first+b,[&](int i){return level[i]>mid;}) - first;
        }
        for (int i=a; i<b; ++i) level[order[i]] = -2;
        if (a < p) split(a,p);
        if (p < q) split(p,q);
    }
    vector<int> build(const Network& net) {
        int n = net.order.size();
        links.resize(n);
        queue.resize(n);
        level.resize(n,-2);
        order.resize(n);
        for (auto& e : net.edges) {
            int a = net.free_id[e.a], b = net.free_id[e.b];
            if (e.active && a >= 0 && b >= 0) {
                links[a].push_back(b);
                links[b].push_back(a);
            }
        }
        std::iota(order.begin(),order.end(),0);
        split(0,n);
        vector<int> position(n), rank(net.n+1,-1);
        for (int i=0; i<n; ++i) position[order[i]] = i;
        for (int i : net.order) rank[i] = position[net.free_id[i]];
        return rank;
    }
};

void budget(bool ok) {
    if (!ok) throw Error("E_REFINE_SIZE", "graph too dense for --refine. Run without it");
}

} // namespace

Projector::Projector(const Network& net) {
    volatile double subnormal = std::numeric_limits<double>::denorm_min();
    if (!std::numeric_limits<double>::is_iec559 || std::numeric_limits<double>::digits != 53 ||
        !(subnormal + subnormal > subnormal))
        throw Error("E_FP", "sign proof requires binary64 with gradual underflow");

    // G = L D L'. Magnitudes of off-diagonal entries stay nonnegative,
    // with monotone interval updates. Store -L below unit diagonal.
    auto pos = Ordering{}.build(net);
    int n = net.order.size();
    vector<std::map<int,Range>> adj(n);
    vector<Range> diag(n);
    for (auto& e : net.edges) if (e.active) {
        int a = pos[e.a], b = pos[e.b];
        Range g = Range{1,1} / Range{e.r,e.r};
        if (a >= 0) diag[a] = diag[a] + g;
        if (b >= 0) diag[b] = diag[b] + g;
        if (a > b) std::swap(a,b);
        if (a >= 0) adj[a][b] = adj[a][b] + g;
    }
    size_t work = 0;
    for (int i=0; i<n; ++i) {
        Range pivot = diag[i];
        inverse.push_back(up(1/pivot.lo));
        work += adj[i].size()*adj[i].size();
        budget(work <= 100000000);
        for (auto j=adj[i].begin(); j!=adj[i].end(); ++j) {
            auto [a,g] = *j;
            Range l = g/pivot;
            diag[a] = diag[a] - l*g;
            for (auto k=std::next(j); k!=adj[i].end(); ++k) {
                auto& entry = adj[a][k->first];
                entry = entry + l*k->second;
            }
            j->second = l;
        }
    }

    // Rows of L^-T give harmonic extension coefficients. The filled
    // neighbors form a clique, hence their ancestor paths are prefixes of
    // this vertex's path. Retain intervals until AFTER differencing endpoints.
    struct Element { unsigned id; Range value; };
    vector<vector<Element>> y(n);
    size_t cells = 0;
    for (int i=n-1; i>=0; --i) {
        auto& v = y[i];
        size_t length = adj[i].empty() ? 0 : y[adj[i].begin()->first].size();
        cells += length+1;
        budget(cells <= 12000000);
        v.reserve(length+1);
        if (length)
            for (auto& p : y[adj[i].begin()->first]) v.push_back({p.id,{}});
        v.push_back({unsigned(i),{1,1}});
        for (auto [j,l] : adj[i]) {
            const auto& u = y[j];
            for (size_t t=0; t<u.size(); ++t)
                v[t].value = v[t].value + l*u[t].value;
        }
        adj[i].clear();
    }

    // Absolute enclosure of Z = L^-1 B, one sparse column per branch.
    columns.resize(net.edges.size());
    vector<Element> empty;
    size_t total = 0;
    for (size_t k=0; k<columns.size(); ++k) {
        auto& e = net.edges[k];
        if (!e.active) continue;
        int a = pos[e.a], b = pos[e.b];
        if (a < 0 || (b >= 0 && y[a].size() < y[b].size())) std::swap(a,b);
        auto& u = y[a];
        auto& v = b < 0 ? empty : y[b];
        total += u.size();
        budget(total <= 25000000);
        columns[k].reserve(u.size());
        for (size_t t=0; t<u.size(); ++t) {
            Range p = u[t].value, q = t < v.size() ? v[t].value : Range{};
            double r = up(std::max(p.hi-q.lo,q.hi-p.lo));
            if (!(r < std::numeric_limits<float>::max()))
                throw Error("E_RANGE", "unresolved extension coefficient");
            columns[k].push_back({u[t].id,std::nextafter(float(r),float(infinity))});
        }
    }
}

Vec Projector::apply(const Vec& x, bool checked) const {
    // |B' G^-1 B| x <= |Z|' D^-1 |Z| x for nonnegative x. A dot product
    // with m terms has <=2m rounded operations. For each positive primitive,
    // exact <= fl*(1+eps)+min_normal. Thus for 2m*eps < 1/2, inflating by
    // 1+4m*eps and adding 4m*min_normal covers relative and underflow errors.
    // The storage budget limits any one product to 25 million terms.
    auto enclose = [&](double sum, size_t count) {
        if (!checked || !count) return sum;
        double m = 4.0*count;
        return up(up(sum*(1+m*std::numeric_limits<double>::epsilon())) +
                  m*std::numeric_limits<double>::min());
    };
    Vec tmp(inverse.size()), result(x.size());
    size_t active = 0;
    for (size_t i=0; i<columns.size(); ++i) {
        if (columns[i].empty()) continue;
        ++active;
        for (auto t : columns[i]) tmp[t.row] += x[i]*t.weight;
    }
    for (size_t i=0; i<tmp.size(); ++i)
        tmp[i] = up(enclose(tmp[i],active)*inverse[i]);
    for (size_t i=0; i<columns.size(); ++i) {
        double sum = 0;
        for (auto t : columns[i]) sum += tmp[t.row]*t.weight;
        result[i] = enclose(sum,columns[i].size());
    }
    return result;
}

Vec Projector::radius(const Network& net, const Vec& center, const Vec& v, bool adjoint) const {
    // For true drop error y from a trial v, subtract KCL and solve with
    // nominal G. Since each injected ampere contributes at most one ampere
    // to any branch, the residual term is <= R_e ||residual||_1. The rest
    // is a nonnegative affine map of |y|. Either bound a finite expansion
    // with an energy tail or check a strict supersolution of the map.
    const double residual = net.residual(v,center,adjoint);
    size_t m = net.edges.size();
    Vec free(m), weight(m), delta(m), load(m), base(m);
    for (size_t k=0; k<m; ++k) {
        auto& e = net.edges[k];
        if (!e.active) continue;
        if (!center[k]) free[k] = up(std::abs(v[e.a]-v[e.b]));
        weight[k] = up(up(e.tol/down(1-e.tol))/e.r);
        base[k] = up(e.r*residual);
    }
    // In energy coordinates the transfer matrix is an orthogonal
    // projection. The norm of the *signed* perturbation operator is at most
    // tau even if the absolute majorant above fails to contract.
    double tau = 0, total_r = 0, energy = 0;
    for (size_t k=0; k<m; ++k) {
        auto& e = net.edges[k];
        if (!e.active) continue;
        tau = std::max(tau,up(e.tol/down(1-e.tol)));
        energy = up(energy + up(up(free[k]*free[k])/e.r));
        total_r = up(total_r+e.r);
    }
    if (tau < 1) {
        // Bound the full solution norm by the sum of forcing norms
        // divided by (1-tau). Each application gains another factor
        // tau on the unexpanded tail.
        double gap = down(1-tau);
        double mass = up(up(tau*tau)*energy);
        double noise = up(up(residual*residual)*total_r);
        double tail = up(up(root_up(mass)+root_up(noise))/gap);
        Vec radius(m,infinity);
        for (int iter=0; iter<=8; ++iter) {
            bool improved = false;
            for (size_t k=0; k<m; ++k) {
                double next = up(delta[k]+up(tail*root_up(net.edges[k].r)));
                if (next < radius[k]) improved = true;
                radius[k] = std::min(radius[k],next);
                load[k] = up(up(free[k]+delta[k])*weight[k]);
            }
            if (!improved || iter == 8) break;
            delta = apply(load,true);
            for (size_t k=0; k<m; ++k) delta[k] = up(delta[k]+base[k]);
            tail = up(tail*tau);
        }
        return radius;
    }
    bool check = false;
    for (int iter=0; iter<16; ++iter) {
        for (size_t k=0; k<m; ++k) load[k] = up(up(free[k]+delta[k])*weight[k]);
        auto next = apply(load,check);
        bool done = true;
        for (size_t k=0; k<m; ++k) {
            next[k] = up(next[k]+base[k]);
            if (next[k] >= delta[k]) done = false;
        }
        if (done && check) return delta;
        if (!done)
            for (size_t k=0; k<m; ++k) delta[k] = up(next[k]*1.06);
        check = done;
    }
    return {};
}
} // namespace mirch::tolerance
