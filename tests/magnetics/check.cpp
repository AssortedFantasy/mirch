#include "analysis.hpp"
#include "device_plan.hpp"
#include "compiled_plan.hpp"

#include <cmath>
#include <iostream>

using namespace mirch;

namespace {
void close(const string& what, double actual, double expected) {
    if (std::abs(actual-expected) <= 2e-14*std::abs(expected)) return;
    std::cerr.precision(17);
    std::cerr << what << " expected " << expected << ", got " << actual << '\n';
    throw std::runtime_error("replay out/check-magnetics");
}

// Compute linkage, the full Jacobian and energy independently from
// known currents. All entries of the physical matrix here are in mH.
void check(const System& s, const Vec& x) {
    constexpr double L[3][3] = {{1,1,-.75}, {1,4,1.5}, {-.75,1.5,9}};
    double energy = 0;
    for (int i=0; i<3; ++i) {
        double flux = 0;
        for (int j=0; j<3; ++j) {
            double partial = 0;
            if (s.csc) {
                int slot = s.csc->pattern->find_slot(3+i,3+j);
                if (slot >= 0) partial = s.csc->dq_val[slot];
            } else {
                for (auto e : s.dq)
                    if (e.row == 3+i && e.col == 3+j) partial += e.value;
            }
            close("dQ (" + std::to_string(i) + "," + std::to_string(j) + ")",
                  partial,-L[i][j]*1e-3);
            flux += L[i][j]*x[3+j]*1e-3;
        }
        close("linkage " + std::to_string(i),-s.q[3+i],flux);
        energy -= .5*x[3+i]*s.q[3+i];
    }
    close("energy",energy,.001625*x[3]*x[3]/4);
}
} // namespace

int main() {
    Circuit c = parse("tests/magnetics/three.cir");
    Stats stats;
    auto x = op(c,stats);
    close("primary",x[3],2);
    close("secondary",x[4],-1);
    close("tertiary",x[5],.5);
    close("DC short",x[1],0);
    DevicePlan plan(c);
    System generic, first, second, direct;
    for (auto* out : {&first,&second,&first}) {
        stamp(c,x,0,generic);
        check(generic,x);
        plan.evaluate(x,0,*out);
        check(*out,x);
        plan.evaluate_direct(x,0,0,direct);
        check(direct,x);
        // Reciprocity means Jq^T x must equal the ordinary flux stamp.
        Vec adjoint;
        plan.compiled().evaluate_vjp_x(x,0,Vec(c.size()),x,adjoint);
        for (int j=0; j<c.size(); ++j) close("transpose",adjoint[j],generic.q[j]);
        for (double& v : x) v *= -.25;
    }
}
