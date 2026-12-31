#pragma once
#include "response.hpp"

namespace mirch::skew {

// Enclose exp(-x) and 1-exp(-x) without assuming libm rounds outwards.
// Adjacent partial sums of the alternating series bracket the complement.
// Keep both forms through doubling to avoid cancellation near either end.
inline std::pair<Box,Box> decay(Box x) {
    int halves=0;
    while (x.hi>.125L) { x=x*.5L; ++halves; }
    Box term=x, lost=x;
    for (int i=2; i<=16; ++i) {
        term=-term*x/i;
        lost+=term;
    }
    lost=join(lost,lost-term*x/17);
    Box left=Box(1)-lost;
    while (halves--) {
        lost=lost*(Box(1)+left);
        left=left*left;
    }
    return {left,lost};
}

// Poles can span decades on extracted wiring. Use exact, dyadically
// aligned slabs. On each one h <= max(tau/8, start/8), so the first
// omitted Taylor coefficient is at most 8^(-19) in magnitude. The
// derivative remainder in the local variable costs at most 19 times
// that coefficient. Keep the actual tighter per-slab bound as well.
inline vector<Slab> decays(const vector<R>& tau,R stop) {
    R shortest=stop;
    for (R x:tau) {
        if (!(x>0 && std::isfinite(x))) throw Error("E_RANGE","Invalid RC pole in skew response.");
        shortest=std::min(shortest,x);
    }
    R width=std::ldexp(R(1),std::ilogb(shortest)-3);
    if (!(width>0 && std::isfinite(1/width)))
        throw Error("E_RANGE","RC pole spacing exceeds skew arithmetic range.");
    vector<Slab> result;
    // Cover the full final endpoint including outward time arithmetic.
    for (R start=0; start<=stop; start+=width) {
        if (result.size()>=8192 || (result.size()+1)*tau.size()*(order+1)>4000000)
            throw Error("E_SKEW","RC impulse exceeds the skew projection budget.");
        if (start>=16*width) width*=2;
        R tail=0;
        Row integral(tau.size());
        Matrix coefficients(order+1,Row(tau.size()));
        for (size_t i=0; i<tau.size(); ++i) {
            Box age=Box(start)/tau[i];
            if (age.lo>=128) {
                // For x>=128 both exp(-x) and (x/8) exp(-x) < 2^-130.
                integral[i]=tau[i]*Box(down(1),1);
                tail=up(tail+0x1p-130L);
                continue;
            }
            auto [initial,lost]=decay(age);
            integral[i]=lost*tau[i];
            coefficients[0][i]=initial;
            Box ratio=Box(-width)/tau[i];
            for (int j=1;j<=order;++j)
                coefficients[j][i]=coefficients[j-1][i]*ratio/j;
            tail=up(tail+(coefficients[order][i]*ratio/(order+1)).mag());
        }
        result.push_back({std::move(integral),std::move(coefficients),tail,start,width});
    }
    return result;
}
} // namespace mirch::skew
