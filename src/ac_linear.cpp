#include "ac_ports.hpp"
#include "nodal_linear.hpp"

#include <cmath>

namespace mirch {
namespace {

// A contact group carries a common voltage and local differences. Refining
// an assembled matrix cannot recover a weak return rounded out of its
// diagonal. Detect that risk with the response to a common unit voltage,
// considering real and reactive shunts together at the actual frequency.
template<int parts>
vector<int> select_contacts(const Circuit& c, const Entries& matrix, ContactMode mode = ContactMode::AC) {
    auto group = contact_groups(c,false,mode);
    if (group.empty()) return {};
    Vec common(parts*c.nodes), total(c.nodes), anchor(c.nodes);
    for (auto [row,col,a] : matrix) {
        int i = row/parts, j = col/parts;
        if (i >= c.nodes || j >= c.nodes || col%parts || group[i] != group[j]) continue;
        common[row] += a;
        total[group[i]] += std::abs(a);
    }
    for (int i=0; i<parts*c.nodes; ++i)
        anchor[group[i/parts]] += std::abs(common[i]);
    bool changed = false;
    const double threshold = std::sqrt(std::numeric_limits<double>::epsilon());
    for (int i=0; i<c.nodes; ++i) {
        int k = group[i];
        if (!total[k] || anchor[k] > threshold * total[k]) group[i] = i;
        changed |= group[i] != i;
    }
    if (!changed) group.clear();
    return group;
}

// Error-free addition retains drops below one ulp of the common voltage.
double two_sum(double a, double b, double& low) {
    double sum = a + b, d = sum - a;
    low = (a - (sum-d)) + (b-d);
    return sum;
}

template<int parts>
Vec restore(const vector<int>& group, Vec& x) {
    if (group.empty()) return {};
    Vec low(x.size());
    for (int i=0; i<int(group.size()); ++i) if (group[i] != i) {
        for (int k=0; k<parts; ++k) {
            int j = parts*i+k;
            x[j] = two_sum(x[parts*group[i]+k],x[j],low[j]);
        }
    }
    return low;
}

struct Sum {
    long double high = 0, low = 0;
    void add(long double x) {
        long double y = high + x;
        low += std::abs(high) >= std::abs(x) ? (high-y)+x : (x-y)+high;
        high = y;
    }
    long double value() const { return high + low; }
};

// The common voltage is fixed by net current *leaving* a contact group.
// Enforce that balance before factorization. Two opposite internal drives
// can each be many orders larger than the entire ground return.
template<int parts>
void sum_drives(const vector<int>& group, Vec& rhs) {
    if (group.empty()) return;
    vector<Sum> net(parts*group.size());
    for (int i=0; i<int(group.size()); ++i)
        for (int k=0; k<parts; ++k)
            net[parts*group[i]+k].add(rhs[parts*i+k]);
    for (int i=0; i<int(group.size()); ++i) if (group[i] == i)
        for (int k=0; k<parts; ++k)
            rhs[parts*i+k] = net[parts*i+k].value();
}

// Verify the original, unassembled device equations including nonlinear and
// private terminal rows. For terms at nearly the same voltage, subtract
// voltages before multiplying. Summing the coefficient of the common
// voltage separately retains a weak shunt among large opposing terms.
template<int parts>
int defect(const Circuit& c, const Entries& matrix, const Vec& x, const Vec& tail,
           const Vec& drive, Vec& rhs, bool refine) {
    struct Anchor {
        Sum coefficient;
        double weight = -1;
        int index = -1;
    };
    struct Row {
        Anchor common[parts];
        Sum residual;
        long double magnitude = 0;
        void add(long double term) {
            residual.add(term);
            magnitude += std::abs(term);
        }
    };
    vector<Row> rows(x.size());
    auto low = [&](int i) -> long double { return tail.empty() ? 0 : tail[i]; };
    // Choose the largest voltage product in each KCL row. A controlled
    // source may sense two remote voltages, both far from its output.
    for (auto [r,j,g] : matrix) if (r/parts < c.nodes && j/parts < c.nodes) {
        auto& a = rows[r].common[j%parts];
        double weight = std::abs(g*x[j]);
        if (weight > a.weight) {
            a.weight = weight;
            a.index = j;
        }
    }
    for (auto [r,j,g] : matrix) {
        auto& row = rows[r];
        auto& a = row.common[j%parts];
        int ref = a.index;
        if (j/parts < c.nodes && ref >= 0 && std::abs(x[j]-x[ref]) <= .25*std::abs(x[ref])) {
            a.coefficient.add(g);
            row.add(g*((x[j]-x[ref]) + (low(j)-low(ref))));
        } else {
            row.add(static_cast<long double>(g)*x[j]);
            if (!tail.empty()) row.add(g*low(j));
        }
    }
    int bad = -1;
    for (int r=0; r<int(x.size()); r+=parts) {
        long double error = 0, scale = 0;
        for (int k=0; k<parts; ++k) {
            auto& row = rows[r+k];
            row.add(-drive[r+k]);
            for (const auto& a : row.common) if (a.index >= 0)
                row.add(a.coefficient.value()*(x[a.index]+low(a.index)));
            error += std::abs(row.residual.value());
            scale += row.magnitude;
        }
        // A fixed ampere allowance could accept an entirely missing
        // current when the AC drive is small.
        if (bad < 0 && (!(error <= 1e-10L*scale) || !std::isfinite(scale))) bad = r/parts;
    }
    if (bad >= 0 || refine) {
        rhs.resize(x.size());
        for (size_t i=0; i<x.size(); ++i) rhs[i] = -rows[i].residual.value();
    }
    return bad;
}

template<int parts>
Vec solve_component(const Circuit& c, const Entries& matrix, Linear& factor, Vec& x, Stats& stats,
                    const Vec& drive, const vector<int>& group, bool reuse = false, bool refine = false,
                    const AcProjection& project = {}) {
    Vec rhs;
    sum_drives<parts>(group,x);
    if (reuse) factor.resolve(x,stats);
    else if (group.empty()) factor.solve(matrix,x,stats);
    else {
        // x_i = y_root + y_i. Transform both sides as T' A T y = T' b
        // so that the root equation sums the original KCL rows. Work
        // with raw entries before duplicate reduction in either block.
        Entries shifted;
        shifted.reserve(2*matrix.size());
        auto common = [&](int j) {
            return j/parts < c.nodes ? parts*group[j/parts]+j%parts : j;
        };
        for (auto e : matrix) {
            shifted.push_back(e);
            int i = common(e.row), j = common(e.col);
            if (j != e.col) shifted.push_back({e.row,j,e.value});
            if (i != e.row) {
                shifted.push_back({i,e.col,e.value});
                if (j != e.col) shifted.push_back({i,j,e.value});
            }
        }
        factor.solve(shifted,x,stats);
    }
    auto tail = restore<parts>(group,x);
    for (int pass=0; ; ++pass) {
        // A port can be almost perfectly matched. A small relative KCL
        // error need not resolve its *reflected* wave, so let the caller
        // ask for one correction even when the ordinary test passes.
        int bad = defect<parts>(c,matrix,x,tail,drive,rhs,refine);
        if (bad < 0 && (!refine || std::all_of(rhs.begin(),rhs.end(),[](double v){return v == 0;})))
            return tail;
        refine = false;
        if (pass == 4 && project && project(bad,x,tail)) {
            bad = defect<parts>(c,matrix,x,tail,drive,rhs,false);
            if (bad < 0) return tail;
        }
        if (pass == 4)
            throw Error("E_RESIDUAL", "AC small-signal balance unresolved at " +
                        (bad < c.size() ? c.names[bad] : "port") +
                        ". Check extreme admittance ratios.");
        sum_drives<parts>(group,rhs);
        factor.resolve(rhs,stats);
        auto extra = restore<parts>(group,rhs);
        if (tail.empty()) tail.resize(x.size());
        for (size_t j=0; j<x.size(); ++j) {
            x[j] = two_sum(x[j],rhs[j]+tail[j],tail[j]);
            if (!extra.empty()) tail[j] += extra[j];
        }
    }
}
} // namespace

Vec solve_ac_linear(const Circuit& c, const Entries& a, Linear& factor, Vec& x, Stats& stats, bool dc) {
    if (dc) return solve_component<1>(c,a,factor,x,stats,Vec(x),select_contacts<1>(c,a));
    return AcDrives(c,a,factor).solve(x,stats);
}

AcDrives::AcDrives(const Circuit& c, const Entries& a, Linear& solver)
    : circuit(c), matrix(a), factor(solver), group(select_contacts<2>(c,a)) {}

Vec AcDrives::solve(Vec& x, Stats& stats, bool refine, const AcProjection& project) {
    const Vec drive = x;
    const bool reuse = std::exchange(ready, false);
    Vec tail;
    try {
        tail = solve_component<2>(circuit,matrix,factor,x,stats,drive,group,reuse,refine,project);
    } catch (const Error& e) {
        // A coupling capacitor can also mask a much smaller shunt.
        // If a new drive reveals that risk, retain the new coordinates
        // with their matching factor for all subsequent right hand sides.
        if (e.code != "E_SINGULAR" && e.code != "E_BACKWARD" && e.code != "E_RESIDUAL") throw;
        auto reactive = select_contacts<2>(circuit,matrix,ContactMode::ACWithCapacitors);
        if (reactive.empty() || reactive == group) throw;
        group = std::move(reactive);
        x = drive;
        tail = solve_component<2>(circuit,matrix,factor,x,stats,drive,group,false,refine,project);
    }
    ready = true;
    return tail;
}

} // namespace mirch
