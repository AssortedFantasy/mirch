#include "stack_charge.hpp"
#include "diagnose.hpp"
#include "level1_bias.hpp"
#include "linear.hpp"
#include "stamp.hpp"

#include <cmath>

namespace mirch {

vector<int> stack_candidates(const Circuit& c, const Vec& x) {
    // A loaded output or finite supply resistance can defeat rail
    // propagation. Inspect the last continuation point only as a hint.
    vector<int> count(c.nodes);
    vector<bool> blocked(c.nodes);
    auto exclude = [&](int i) { if (i>=0) blocked[i]=true; };
    for (const auto& d : c.devices) {
        auto [a,b,s,body] = d.pin;
        if (d.kind==Kind::C) continue;
        if (d.kind==Kind::V || d.kind==Kind::I || d.kind==Kind::R) {
            exclude(a);
            exclude(b);
            continue;
        }
        if ((d.kind!=Kind::NMOS && d.kind!=Kind::PMOS) || d.model.level!=1) return {};
        exclude(b);
        if (d.model.gamma) exclude(body);
        int sign=d.kind==Kind::NMOS ? 1 : -1;
        bool off=a!=s && level1_bias(d,x).over < 0;
        for (int i : {a,s}) if (i>=0) {
            if (!off || sign*count[i]<0) exclude(i);
            count[i]+=sign;
        }
    }
    vector<int> free;
    for (int i=0; i<c.nodes; ++i)
        if (!blocked[i] && std::abs(count[i])>=2) free.push_back(i);
    return free;
}

const Device* outside_cutoff(const Circuit& c, const Vec& x, const vector<int>& free) {
    vector<bool> member(c.nodes+1);
    for (int i : free) member[i+1]=true;
    for (const auto& d : c.devices) if (d.kind==Kind::NMOS || d.kind==Kind::PMOS) {
        if ((member[d.pin[0]+1] || member[d.pin[2]+1]) && !(level1_bias(d,x).over < 0))
            return &d;
    }
    return nullptr;
}

void neutral_stack_start(const Circuit& c, Vec& x, const vector<int>& free,
                         const System& system, Stats& stats) {
    // The DC proof determines every voltage outside F. On the remaining
    // conductors assume zero *net* initial charge, not zero voltage on
    // individual capacitors. Include mutual capacitances between stacks.
    // For linear Q this is C_FF v_F = -C_FK v_K. Reuse the physical
    // stamp so reversed devices retain their actual overlap terminals.
    vector<int> index(c.size(),-1);
    for (int i=0; i<int(free.size()); ++i) index[free[i]]=i;
    Vec volts(free.size()), diagonal(free.size());
    vector<int> terms(free.size());
    Entries matrix;
    for (auto [r,k,g] : system.dq) if (int i=index[r]; i>=0) {
        ++terms[i];
        if (r==k) diagonal[i] += g;
        if (index[k] < 0) volts[i] -= g*x[k];
        else matrix.push_back({i,index[k],g});
    }
    auto missing = [&](int i) {
        return Error("E_SINGULAR","Off-state stack at " + c.names[free[i]] +
            " has no resolved capacitive path to a known voltage. Supply physical storage "
            "or a DC path.");
    };
    for (int i=0; i<int(free.size()); ++i)
        if (!(diagonal[i] > 0)) throw missing(i);

    // A small linear residual alone can hide a completely undetermined
    // common voltage. Find a positive barrier w with C_FF w > 0, using
    // the same factorization. A capacitance Laplacian then has a reference
    // in every component and a nonnegative inverse. If |Q| <= a C_FF w
    // the voltage error is bounded by a w, even across weakly tied groups.
    Vec w=diagonal;
    Linear linear;
    try {
        linear.solve(matrix,volts,stats);
        linear.resolve(w,stats);
    } catch (const LinearFailure& e) {
        if (e.code == "E_SINGULAR" && e.index >= 0 && e.index < int(free.size()))
            throw missing(e.index);
        throw;
    }
    for (size_t i=0; i<free.size(); ++i) x[free[i]]=volts[i];
    if (const auto* d=outside_cutoff(c,x,free))
        throw Error("E_IC","Zero initial net charge leaves " + d->name +
                    " outside strict cutoff. Specify the actual prebias or a physical DC path.");
    System check;
    stamp(c,x,0,check);
    if (check.f != system.f)
        throw Error("E_RESIDUAL","Floating stack charge initialization changed DC balance.");
    Vec margin(free.size()), scale(free.size()), motion(free.size());
    for (auto [r,k,g] : check.dq) if (int i=index[r]; i>=0) {
        scale[i] += std::abs(g*x[k]);
        if (index[k]>=0) {
            double a=g*w[index[k]];
            motion[i] += std::abs(a);
            margin[i] += a;
        }
    }
    double error=0, largest=0;
    for (size_t i=0; i<free.size(); ++i) {
        // Include a rounding allowance on both sides of the comparison.
        double roundoff=(8.+4.*terms[i])*std::numeric_limits<double>::epsilon();
        double lower=margin[i]-roundoff*motion[i];
        if (!(w[i]>0 && lower>0) || !std::isfinite(lower)) throw missing(i);
        double ratio=(std::abs(check.q[free[i]])+roundoff*scale[i])/lower;
        if (!std::isfinite(ratio)) throw missing(i);
        error=std::max(error,ratio);
        largest=std::max(largest,w[i]);
    }
    if (!(error*largest <= c.opt.atol))
        throw Error("E_RESIDUAL","Initial charge balance cannot resolve " + c.names[free.front()] +
                    " and its floating stack to the requested voltage tolerance. Supply a prebias.");
    for (int node : free) stats.neutral_stack.emplace_back(c.names[node],x[node]);
}
} // namespace mirch
