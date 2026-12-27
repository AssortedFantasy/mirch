// Independently integrate instantaneous switching-node KCL in the gate
// coordinate, with no tank evolution. This isolates the edge approximation.
#include "reference.hpp"

#include <iomanip>
#include <iostream>

namespace {
using namespace buck;

Drive integrate(double i, bool high, int cells) {
    constexpr double x[]={.1834346424956498,.5255324099163290,.7966664774136267,.9602898564975363};
    constexpr double w[]={.3626837833783620,.3137066458778873,.2223810344533745,.1012285362903763};
    Drive sum{};
    auto add=[&](double u, double weight) {
        auto z=reference::node(i,high?u:0,high?0:u);
        sum.sw+=weight*z.sw/rail;
        sum.high+=weight*z.high/rail;
    };
    // In the zero-lambda limit the high-side solution changes branches at
    // a known gate voltage. A cubic substitution clusters nodes near it.
    double boundary=vto+std::sqrt(2*i/beta);
    for (int j=0;j<cells;++j) {
        for (int k=0;k<4;++k) for (double sign : {-1.,1.}) {
            double t=(j+.5*(1+sign*x[k]))/cells, weight=.5*w[k]/cells;
            if (high) {
                add(boundary*(1-t*t*t),weight*boundary*3*t*t);
                add(boundary+(rail-boundary)*t*t*t,weight*(rail-boundary)*3*t*t);
            } else {
                add(t*rail,weight*rail);
            }
        }
    }
    return sum;
}

double error(Drive a, Drive b) {
    return std::max(std::abs(a.high-b.high),std::abs(a.sw-b.sw));
}
} // namespace

int main() {
    double delta=0, refinement=0;
    for (int k=0;k<=100;++k) {
        double i=(100+69*k)/1000.;
        for (bool high : {false,true}) {
            Drive analytic=high?high_edge(i):low_edge(i);
            Drive coarse=integrate(i,high,256), fine=integrate(i,high,512);
            double d=error(analytic,fine), r=error(coarse,fine);
            if (!(d<1e-6 && r<5e-7)) {
                std::cerr << std::setprecision(17) << "i=" << i << " A high=" << high
                          << " edge average V or A error=" << d << " refinement=" << r << '\n';
                return 1;
            }
            delta=std::max(delta,d);
            refinement=std::max(refinement,r);
        }
    }
    std::cout << std::setprecision(17) << "{\"max_error\":" << delta
              << ",\"max_refinement\":" << refinement << "}\n";
}
