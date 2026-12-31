#include "error.hpp"
#include "ac_ports.hpp"
#include "nodal_linear.hpp"
#include "node_groups.hpp"
#include "wide_float.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <set>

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
        // The response of the common equation is the signed sum of
        // its terminal rows. A current sensor can put opposing terms
        // on different rows even when it imposes exactly zero drop.
        common[parts*group[i]+row%parts] += a;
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
    if (!changed) return {};
    // When there is one grounded return, keep its endpoint as the
    // common unknown. This avoids recovering it by cancellation and
    // leaves the local coordinates free to carry tiny branch drops.
    vector<int> pin(c.nodes,-1);
    for (const auto& d : c.devices) if (d.kind == Kind::R || (parts == 2 && d.kind == Kind::C)) {
        auto a = d.pin[0], b = d.pin[1];
        if (a < 0) std::swap(a,b);
        if (b >= 0 || a < 0) continue;
        auto& p = pin[group[a]];
        if (p == -1) p = a;
        else if (p != a) p = -2;
    }
    for (int& root : group) if (pin[root] >= 0) root = pin[root];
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

// Do not sum rounded local residuals to correct a common voltage. Even a
// single rounding error in an internal current may swamp the whole return.
// Cancel internal stamps by column before multiplying by any voltages.
template<int parts>
void correct_net(const vector<int>& group, const Entries& matrix, const Vec& drive,
                 const Vec& x, const Vec& tail, Vec& rhs) {
    if (group.empty()) return;
    vector<bool> active(group.size());
    for (int i=0; i<int(group.size()); ++i) if (group[i] != i) active[group[i]] = true;
    std::map<std::pair<int,int>,Sum> column;
    for (auto [r,j,g] : matrix) if (r/parts < int(group.size())) {
        int root = group[r/parts];
        if (active[root]) column[{parts*root+r%parts,j}].add(g);
    }
    vector<Sum> net(parts*group.size());
    for (int i=0; i<int(group.size()); ++i) if (active[group[i]])
        for (int k=0; k<parts; ++k) net[parts*group[i]+k].add(drive[parts*i+k]);
    for (const auto& [indices,g] : column) {
        auto [r,j] = indices;
        net[r].add(-g.value()*x[j]);
        if (!tail.empty()) net[r].add(-g.value()*tail[j]);
    }
    for (int i=0; i<int(group.size()); ++i) if (active[i])
        for (int k=0; k<parts; ++k) rhs[parts*i+k] = net[parts*i+k].value();
}

// An undriven passive subnetwork attached at just one node must be at
// that node's voltage. Even one bit of roundoff on a dangling loop can
// make its relative KCL error one. Walk from a driven terminal and treat
// each other drive as a back edge to the start. Every proposed
// equality still has to pass the original branch residuals.
template<int parts>
bool tie_idle(const Circuit& c, const Vec& drive, Vec& x, Vec& tail) {
    if (c.opt.analysis != (parts == 1 ? Analysis::TF : Analysis::AC) ||
        int(x.size()) != parts*c.size() || !c.cascades.empty())
        return false;
    auto active = [&](int i) { return drive[parts*i] || (parts == 2 && drive[parts*i+1]); };
    vector<bool> boundary(c.nodes+1);
    vector<int> driven;
    for (int i=0; i<c.nodes; ++i) if (active(i)) {
        boundary[i+1] = true;
        driven.push_back(i);
    }
    NodeGroups shorted(c.nodes+1);
    for (const auto& d : c.devices) if (d.kind == Kind::V && !active(d.branch))
        shorted.join(d.pin[0]+1,d.pin[1]+1);
    vector<vector<int>> adjacent(c.nodes+1);
    int sources = 0, start = 0;
    bool external = false;
    for (const auto& d : c.devices) {
        if (d.kind == Kind::I || (parts == 1 && d.kind == Kind::C)) continue;
        int a = d.pin[0]+1, b = d.pin[1]+1;
        if (d.kind == Kind::V) {
            // An unexcited voltage source is an ideal bridge. A driven
            // source instead fixes a difference across two boundaries.
            if (active(d.branch)) {
                ++sources;
                boundary[a] = boundary[b] = true;
                start = a;
            }
        } else if (d.kind != Kind::R && d.kind != Kind::C) {
            // Keep every terminal of other devices outside idle limbs,
            // including voltage controls. Connect their boundaries to
            // the graph root only, never to the electrical ground.
            if (d.physics || d.kind == Kind::OSDI) return false;
            external = true;
            for (int pin : d.pin) if (pin >= 0 && pin < c.nodes && !boundary[pin+1]) {
                boundary[pin+1] = true;
                adjacent[0].push_back(pin+1);
                adjacent[pin+1].push_back(0);
            }
            continue;
        } else {
            if (!(d.value > 0) || d.branch >= 0) return false;
            // A parallel passive edge across an ideal short carries
            // no current. Keep its matrix entries in every check.
            if (shorted.find(a) == shorted.find(b)) continue;
        }
        adjacent[a].push_back(b);
        adjacent[b].push_back(a);
    }
    // For one differential excitation the ground node itself draws zero
    // net current. Its entire limb may be idle. Require exact opposition.
    if (external || sources != 1 || !driven.empty()) start = 0;
    if (!external && !sources && driven.size() == 2 && drive[parts*driven[0]] == -drive[parts*driven[1]] &&
        (parts == 1 || drive[2*driven[0]+1] == -drive[2*driven[1]+1])) start = driven[0]+1;
    vector<int> parent(c.nodes+1), visit(c.nodes+1,-1), low(c.nodes+1), order{start}, stack{start};
    parent[start] = start;
    visit[start] = 0;
    while (!stack.empty()) {
        int i = stack.back();
        auto& row = adjacent[i];
        if (row.empty()) {
            stack.pop_back();
            low[parent[i]] = std::min(low[parent[i]],low[i]);
            continue;
        }
        int j = row.back();
        row.pop_back();
        if (visit[j] >= 0) {
            low[i] = std::min(low[i],visit[j]);
            continue;
        }
        parent[j] = i;
        visit[j] = int(order.size());
        low[j] = boundary[j] ? -1 : visit[j];
        order.push_back(j);
        stack.push_back(j);
    }
    vector<int> ref(c.nodes+1);
    ref[start] = start;
    for (int i : order) if (i != start) {
        int p = parent[i];
        ref[i] = ref[p] != p || low[i] >= visit[p] ? ref[p] : i;
    }
    bool changed = false;
    for (int i : order) if (i) {
        int anchor = ref[i] == ref[0] ? 0 : shorted.find(ref[i]);
        if (anchor == i) continue;
        changed = true;
        for (int k=0; k<parts; ++k) {
            int j = parts*(i-1)+k, p = parts*(anchor-1)+k;
            x[j] = anchor ? x[p] : 0;
            if (!tail.empty()) tail[j] = anchor ? tail[p] : 0;
        }
    }
    // An ideal bridge in an idle limb has zero current. So does a
    // lone voltage drive when no passive path connects its terminals.
    auto idle = [&](const Device& d) {
        int a = d.pin[0]+1, b = d.pin[1]+1;
        return visit[a] >= 0 && visit[b] >= 0 && ref[a] == ref[b];
    };
    bool open = !external && sources == 1 && driven.empty() && std::none_of(c.devices.begin(),c.devices.end(),
        [&](const Device& d){ return (d.kind == Kind::R || (parts == 2 && d.kind == Kind::C)) && !idle(d); });
    for (const auto& d : c.devices) if (d.kind == Kind::V && (idle(d) || open)) {
        for (int k=0; k<parts; ++k) {
            int j = parts*d.branch+k;
            changed |= x[j] != 0 || (!tail.empty() && tail[j] != 0);
            x[j] = 0;
            if (!tail.empty()) tail[j] = 0;
        }
    }
    return changed;
}

// A clamp at rest can leave an idle RC island inside an active circuit.
// Find rows driven only by voltage differences at the same rounded peak component.
// If a connected set of such rows has just one outside node, all internal
// phasors can equal that node's. Retain its low part too. A tiny external
// drive or a second boundary invalidates this argument. Recheck every row.
template<int parts>
bool tie_islands(const Circuit& c, const Entries& matrix, const Vec& drive,
                 Vec& x, Vec& low, double relative=0) {
    if (low.empty()) return false;
    struct Row { Sum sum[parts][parts]; bool external = false; };
    auto peak = [&](int i) {
        if constexpr (parts == 1) return std::abs(x[i]);
        else return std::max(std::abs(x[2*i]),std::abs(x[2*i+1]));
    };
    vector<Row> rows(c.nodes);
    for (auto [r,j,g] : matrix) if (g && r/parts < c.nodes) {
        auto& row = rows[r/parts];
        if (j/parts >= c.nodes ||
            std::abs(peak(r/parts)-peak(j/parts)) > relative*peak(r/parts))
            row.external = true;
        else row.sum[r%parts][j%parts].add(g);
    }
    for (int i = 0; i < c.nodes; ++i) {
        auto& row = rows[i];
        row.external |= drive[parts*i] || (parts == 2 && drive[2*i+1]);
        for (auto& part : row.sum) for (auto& coefficient : part)
            row.external |= coefficient.value() != 0;
    }
    NodeGroups groups(c.nodes);
    for (auto [r,j,g] : matrix)
        if (g && r/parts < c.nodes && !rows[r/parts].external) groups.join(r/parts,j/parts);
    vector<int> anchor(c.nodes, -1);
    for (int i = 0; i < c.nodes; ++i) if (rows[i].external) {
        auto& ref = anchor[groups.find(i)];
        ref = ref == -1 ? i : -2;
    }
    bool changed = false;
    for (int i = 0; i < c.nodes; ++i) {
        int ref = anchor[groups.find(i)];
        if (ref < 0 || ref == i) continue;
        for (int k=0; k<parts; ++k) {
            changed |= x[parts*i+k] != x[parts*ref+k] || low[parts*i+k] != low[parts*ref+k];
            x[parts*i+k] = x[parts*ref+k];
            low[parts*i+k] = low[parts*ref+k];
        }
    }
    // At DC an insulated gate may be driven through several contacts,
    // including private compact-model nodes. If the only remaining term
    // at the anchor is one branch current, that current must be zero.
    // Require the raw voltage coefficients to cancel in the same island.
    if constexpr (parts == 1) {
        vector<int> branch(c.nodes,-1);
        vector<Sum> net(c.nodes);
        for (auto [r,j,g] : matrix) if (g && r < c.nodes && anchor[groups.find(r)] == r) {
            if (j >= c.nodes) branch[r] = branch[r] == -1 ? j : -2;
            else if (groups.find(r) != groups.find(j)) branch[r] = -2;
            else net[r].add(g);
        }
        for (int i=0; i<c.nodes; ++i) {
            int j = branch[i];
            if (j < 0 || drive[i] || net[i].value() != 0) continue;
            changed |= x[j] != 0 || low[j] != 0;
            x[j] = low[j] = 0;
        }
    }
    return changed;
}

// Under a common drive, two *active* arms can have exactly the same
// response. Propose equalities from matching rounded phasors, but prove
// them from the raw equations before changing even a low word. If T
// expands m distinct unknowns, nonsingularity of A implies rank(AT)=m.
// If [AT,b] has just m distinct nonzero rows, b lies in the range of
// AT. The unique solution therefore satisfies every proposed equality.
template<int parts>
bool tie_responses(const Entries& matrix, const Vec& drive, Vec& x, Vec& low,
                   const vector<bool>& separate = {}) {
    const int n = int(x.size());
    vector<int> ref(n);
    std::map<std::pair<double,double>,int> groups;
    size_t columns = 0;
    for (int i=0; i<n; i+=parts) {
        auto key = std::pair{x[i],parts == 1 ? 0. : x[i+1]};
        bool zero = true;
        for (int k=0; k<parts; ++k) {
            if (!std::isfinite(x[i+k]) || !std::isfinite(low[i+k]) || !std::isfinite(drive[i+k])) return false;
            zero &= !x[i+k] && !low[i+k];
        }
        int j = i;
        if (!zero && (separate.empty() || !separate[i/parts]))
            j = groups.try_emplace(key,i).first->second;
        if (!zero && j == i) columns += parts;
        for (int k=0; k<parts; ++k) ref[i+k] = zero ? -1 : j+k;
    }
    // Count equal raw stamps and cancel exact opposites. Comparing a
    // rounded coefficient sum could silently discard an asymmetric load.
    using Row = std::map<std::pair<int,double>,int>;
    vector<Row> rows(n);
    for (auto [r,j,g] : matrix) if (g) {
        if (!std::isfinite(g)) return false;
        if (ref[j] < 0) continue;
        auto key = std::pair{ref[j],std::abs(g)};
        auto& count = rows[r][key];
        count += g > 0 ? 1 : -1;
        if (!count) rows[r].erase(key);
    }
    // A loaded divider can have a real drop below one ulp. If a
    // proposed tie leaves only a shunt on a nonzero node, keep both
    // ends independent to preserve their refined voltage difference.
    if (separate.empty()) {
        vector<bool> loaded(n), skip(n/parts);
        for (int i=0; i<n; ++i) if (x[i] && !drive[i] && !rows[i].empty())
            loaded[i] = std::all_of(rows[i].begin(),rows[i].end(),
                                    [&](const auto& t) { return t.first.first == ref[i]; });
        bool split = false;
        for (auto [r,j,g] : matrix) if (g && loaded[r] && j != r && ref[r] == ref[j]) {
            skip[j/parts] = skip[r/parts] = true;
            split = true;
        }
        if (split) {
            rows.clear();
            return tie_responses<parts>(matrix,drive,x,low,skip);
        }
    }
    // Equal voltages across a bridge can leave just one branch current
    // in each terminal equation. Propose these coordinates as zeros too,
    // before counting rows. Otherwise the two currents distinguish the
    // output rows even though both must vanish under the proposed ties.
    vector<bool> omit(n);
    for (int i=0; i<n; ++i) if (!drive[i] && rows[i].size() == 1) {
        int j = rows[i].begin()->first.first;
        if (!omit[j]) --columns;
        omit[j] = true;
    }
    std::set<Row> distinct;
    for (int i=0; i<n; ++i) {
        std::erase_if(rows[i], [&](const auto& item) { return omit[item.first.first]; });
        if (drive[i]) {
            if (rows[i].empty()) return false;
            rows[i][{-1,drive[i]}] = 1;
        }
        // Equal responses can leave a weighted sum of taps, e.g.
        // v - v/2 = w and v/2 = w. Merge only exact binary64
        // coefficients. Two opposing rows give the same constraint.
        Row merged;
        for (auto j = rows[i].begin(); j != rows[i].end();) {
            int index = j->first.first;
            double sum = 0;
            auto start = j;
            bool exact = true;
            do {
                auto [key,count] = *j++;
                double value = key.second*count, next = sum+value;
                exact &= std::isfinite(next) && !std::fma(key.second,count,-value) &&
                         !detail::add_tail(sum,value,next);
                sum = next;
            } while (j != rows[i].end() && j->first.first == index);
            if (!exact) merged.insert(start,j);
            else if (sum) merged[{index,std::abs(sum)}] = sum > 0 ? 1 : -1;
        }
        if (merged.empty()) continue;
        if (merged.begin()->second < 0) for (auto& entry : merged) entry.second = -entry.second;
        distinct.insert(std::move(merged));
    }
    if (distinct.size() != columns) return false;
    for (int i=0; i<n; ++i) if (ref[i] >= 0) {
        x[i] = omit[ref[i]] ? 0 : x[ref[i]];
        low[i] = omit[ref[i]] ? 0 : low[ref[i]];
    }
    return true;
}

// Verify the original, unassembled device equations including nonlinear and
// private terminal rows. For terms at nearly the same voltage, subtract
// voltages before multiplying. Summing the coefficient of the common
// voltage separately retains a weak shunt among large opposing terms.
template<int parts>
int defect(const Circuit& c, const Entries& matrix, const Vec& x, const Vec& tail,
           const Vec& drive, Vec& rhs, bool refine, bool* cancelled = nullptr,
           const vector<int>* contacts = nullptr) {
    struct Anchor {
        Sum coefficient;
        double product = 0;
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
    // Choose the largest voltage product in each row. A controlled
    // source may sense two remote voltages, both far from its output.
    for (auto [r,j,g] : matrix) if ((contacts || r/parts < c.nodes) && j/parts < c.nodes) {
        auto& a = rows[r].common[j%parts];
        double product = g*x[j];
        if (a.index < 0 || std::abs(product) > std::abs(a.product)) {
            a.product = product;
            a.index = j;
        }
    }
    bool sensor = false;
    for (auto [r,j,g] : matrix) {
        auto& row = rows[r];
        auto& a = row.common[j%parts];
        int ref = r/parts < c.nodes ? a.index : -1;
        // A branch equation can sense an almost balanced bridge while
        // every KCL row has order-one terms. Refine opposing voltage
        // products unless a common coordinate already carries their
        // difference. Keep the original branch residual and scale.
        if (ref < 0 && contacts && a.product && j/parts < c.nodes && !drive[r] &&
            std::abs(g*x[j]+a.product) <= 1e-10*std::abs(a.product) &&
            (contacts->empty() || (*contacts)[j/parts] != (*contacts)[a.index/parts]))
            sensor = true;
        if (j/parts < c.nodes && ref >= 0 && std::abs(x[j]-x[ref]) <= .25*std::abs(x[ref])) {
            a.coefficient.add(g);
            row.add(g*((x[j]-x[ref]) + (low(j)-low(ref))));
        } else {
            // A driven row can cancel through a scaled copy as well.
            // Equal significands make the change of scale exact. Retain
            // any difference of the low parts as a separate term.
            if (drive[r] && ref >= 0 && j/parts < c.nodes && x[ref] && x[j]) {
                int ej, er;
                if (std::frexp(std::abs(x[j]),&ej) == std::frexp(std::abs(x[ref]),&er)) {
                    bool same = std::signbit(x[j]) == std::signbit(x[ref]);
                    long double factor = std::ldexp(same ? 1.L : -1.L, ej-er);
                    if (std::isnormal(factor) && std::isnormal(g*factor)) {
                        a.coefficient.add(g*factor);
                        row.add(g*(low(j)-factor*low(ref)));
                        continue;
                    }
                }
            }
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
        bool failed = !(error <= 1e-10L*scale) || !std::isfinite(scale);
        if (bad < 0 && failed) bad = r/parts;
        // A bridge can appear idle when a small asymmetry was rounded
        // out on another row. Only widen corrections for cancellation:
        // the current scale after differencing is smaller than a single
        // original product. A tiny undriven network can instead have
        // uniformly small terms and needs the local correction.
        if (cancelled && (failed || !scale))
            for (int k=0; k<parts; ++k)
                for (const auto& a : rows[r+k].common)
                    if (std::abs(a.product) > scale) *cancelled = true;
    }
    if (cancelled && sensor && bad < 0) *cancelled = true;
    if (bad >= 0 || refine) {
        rhs.resize(x.size());
        for (size_t i=0; i<x.size(); ++i) rhs[i] = -rows[i].residual.value();
    }
    return bad;
}

// Retain product tails on *all* rows for a correction. In a nearly
// symmetric circuit a load below one ulp on a well-balanced output can
// determine the entire bridge current. Outside the product exponent
// range keep the original correction from defect().
Vec expanded_residual(const Entries& matrix, const Vec& drive, const Vec& x, const Vec& tail) {
    vector<detail::Expansion> sums(drive.size());
    for (size_t i=0; i<drive.size(); ++i) if (drive[i]) sums[i].add(drive[i]);
    for (auto [r,j,g] : matrix) if (g) {
        if (x[j] && !sums[r].product(-g,x[j])) return {};
        if (!tail.empty() && tail[j] && !sums[r].product(-g,tail[j])) return {};
    }
    Vec rhs(drive.size());
    for (size_t i=0; i<rhs.size(); ++i) {
        rhs[i] = sums[i].value();
        if (!std::isfinite(rhs[i])) return {};
    }
    return rhs;
}

// In a differential circuit the entire response to a series injection
// can sit on the sensing terminals. The same is true of branch seeds in
// the transpose. A roundoff remnant elsewhere can have unit relative
// error even after refinement. Try lifting the drive onto one end of
// each voltage source. A single noncancelling stamp rejects the lift.
bool exact_source_response(const Circuit& c, const Entries& matrix, const Vec& drive, Vec& x) {
    if (drive.size() < 2*static_cast<size_t>(c.size()) ||
        std::any_of(drive.begin(),drive.begin()+2*c.nodes,[](double b) { return b != 0; })) return false;
    for (int end : {1,0}) {
        Vec trial(drive.size());
        for (const auto& d : c.devices) if (d.kind == Kind::V && d.branch >= 0 && d.pin[end] >= 0) {
            for (int k : {0,1}) {
                double b = drive[2*d.branch+k];
                if (b) trial[2*d.pin[end]+k] = end ? -b : b;
            }
        }
        auto rhs = expanded_residual(matrix,drive,trial,{});
        if (!rhs.empty() && std::all_of(rhs.begin(),rhs.end(),[](double r) { return r == 0; })) {
            x.swap(trial);
            return true;
        }
    }
    return false;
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
        bool cancelled = false;
        int bad = defect<parts>(c,matrix,x,tail,drive,rhs,refine,&cancelled,pass ? nullptr : &group);
        if (bad >= 0 && !pass && tie_idle<parts>(c,drive,x,tail))
            bad = defect<parts>(c,matrix,x,tail,drive,rhs,refine);
        if (pass < 4 && cancelled && (bad >= 0 || !pass)) {
            auto correction = expanded_residual(matrix,drive,x,tail);
            if (!correction.empty()) {
                rhs.swap(correction);
                refine = true;
            }
        }
        if (bad < 0 && (!refine || std::all_of(rhs.begin(),rhs.end(),[](double v){return v == 0;})))
            return tail;
        refine = false;
        if (pass == 4 && ((project && project(bad,x,tail)) || tie_idle<parts>(c,drive,x,tail))) {
            bad = defect<parts>(c,matrix,x,tail,drive,rhs,false);
            if (bad < 0) return tail;
        }
        if (pass == 4 && tie_islands<parts>(c,matrix,drive,x,tail)) {
            bad = defect<parts>(c,matrix,x,tail,drive,rhs,false);
            if (bad < 0) return tail;
        }
        // An idle clamp behind a stiff contact can differ from its only
        // boundary by one rounded bit even after refinement (OPA1611).
        // Propose the wider group only on failure, and require the same
        // unmodified branch residual test on every equation.
        if (pass == 4 &&
            tie_islands<parts>(c,matrix,drive,x,tail,16*std::numeric_limits<double>::epsilon())) {
            bad = defect<parts>(c,matrix,x,tail,drive,rhs,false);
            if (bad < 0) return tail;
        }
        if (pass == 4 && tie_responses<parts>(matrix,drive,x,tail)) {
            bad = defect<parts>(c,matrix,x,tail,drive,rhs,false);
            if (bad < 0) return tail;
        }
        if (pass == 4)
            throw Error("E_RESIDUAL", string(parts == 1 ? "DC" : "AC") + " small-signal balance unresolved at " +
                        (bad < c.size() ? c.names[bad] : "port") +
                        ". Check extreme admittance ratios.");
        correct_net<parts>(group,matrix,drive,x,tail,rhs);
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

AcDrives::AcDrives(const Circuit& c, const Entries& a, Linear& solver, bool dc_mode)
    : circuit(c), matrix(a), factor(solver),
      group(dc_mode ? select_contacts<1>(c,a) : select_contacts<2>(c,a)),
      dc(dc_mode) {}

Vec AcDrives::solve(Vec& x, Stats& stats, bool refine, const AcProjection& project) {
    const Vec drive = x;
    const bool reuse = std::exchange(ready, false);
    auto solve = [&](bool previous) {
        if (dc) return solve_component<1>(circuit,matrix,factor,x,stats,drive,group,previous,refine,project);
        return solve_component<2>(circuit,matrix,factor,x,stats,drive,group,previous,refine,project);
    };
    Vec tail;
    try {
        tail = solve(reuse);
    } catch (const Error& e) {
        // A verified particular solution cannot establish uniqueness.
        // Require a successful factorization, even for an exact null.
        if (!dc && (e.code == "E_BACKWARD" || e.code == "E_RESIDUAL") &&
            exact_source_response(circuit,matrix,drive,x)) return {};
        // A coupling capacitor can mask a much smaller shunt. At DC,
        // two stiff contacts may instead be separated by a weak bridge.
        // Retain the new coordinates with their matching factor.
        if (e.code != "E_SINGULAR" && e.code != "E_BACKWARD" && e.code != "E_RESIDUAL") throw;
        auto retry = dc ? select_contacts<1>(circuit,matrix,ContactMode::DCCut)
                        : select_contacts<2>(circuit,matrix,ContactMode::ACWithCapacitors);
        if (retry.empty() || retry == group) throw;
        group = std::move(retry);
        x = drive;
        tail = solve(false);
    }
    ready = true;
    return tail;
}

// The reduced solves check every retained equation. Check the omitted
// KCL rows against the original stamps and source cards after superposition.
// The correction to a rounded sum of drives need not balance by itself.
void check_ac_returns(const Circuit& c, const Entries& original, const vector<int>& reference,
                      std::initializer_list<const Vec*> parts) {
    struct Balance {
        Sum residual[2];
        long double scale = 0;
        void add(int k, long double term) {
            residual[k].add(term);
            scale += std::abs(term);
        }
    };
    std::map<int,Balance> balances;
    auto origin = [&](int i) { return i >= 0 && i < c.nodes && reference[i] == i; };
    for (auto [r,j,g] : original) if (origin(r/2)) {
        auto& row = balances[r/2];
        for (auto v : parts) if (!v->empty()) row.add(r%2,static_cast<long double>(g)*(*v)[j]);
    }
    for (const auto& d : c.devices) if (d.kind == Kind::I) {
        if (origin(d.pin[0])) balances[d.pin[0]].add(0,d.source.ac);
        if (origin(d.pin[1])) balances[d.pin[1]].add(0,-d.source.ac);
    }
    for (const auto& [i,row] : balances) {
        long double error = std::abs(row.residual[0].value()) + std::abs(row.residual[1].value());
        if (!(error <= 1e-10L*row.scale) || !std::isfinite(row.scale))
            throw Error("E_RESIDUAL", "Floating AC solve failed original balance at " +
                        c.names[i] + ". Check source returns and admittance ratios.");
    }
}
} // namespace mirch
