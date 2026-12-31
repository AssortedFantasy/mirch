#pragma once
#include "extraction/spectrum.hpp"

namespace mirch::extraction::rc {

// One ramp beginning at zero is the difference of two unbounded ramps,
// separated by its width. In each eigenmode of the *original* PSD matrix
// M, (I+M d/dt)^-1 is a positive, unit-gain filter (or feedthrough).
// Consequently for a fixed spatial vector z and bounded scalar b(t),
// ||e(t)|| <= ||z|| sup |b| for M e' + e = z b, e(0-)=0.
// For t>0 split the convolution at t/2. The older contribution to e'
// is exp(-t/2M) M^-1 (z b(t/2) - e(t/2)), interpreted as zero on
// the kernel. The more recent one filters b'. Thus
//   t ||e'|| <= ||z|| (4/e sup |b| + 2 sup |t b'|).
// Triangle inequalities across *poles* lose the cancellations that make
// projection useful. Keep signed sums along the dominant residual axis.
struct Bound {
    Real value=0, slope=0;
    // If E is the error on an unbounded ramp, a finite ramp leaves
    // E(t) - E(t-width). After the falling slope corner, integrate
    // |E'(s)| <= slope/s over that interval. The ordinary uniform
    // estimate is still necessary on and near the ramp. A zero slope
    // field means no derivative estimate was computed (direct modes).
    Real after(Real width, Real age) const {
        if (!(age>0 && slope>0)) return value;
        return std::min(value,slope*std::log1p(width/age));
    }

    void add(Real amplitude,Real scaled_derivative=0) {
        value+=amplitude;
        slope+=2*(amplitude+scaled_derivative);
    }
};

// Bound b=sum beta_k (1-exp(-t/tau_k)) and t b'(t) over all t>0.
// Expand at each interval midpoint in units of the half-width. For
// [a,1.5a], degree 23 leaves <= exp(-x)(x/4)^24/24! <= 4^-24,
// x=a/tau. The scaled derivative costs at most a further 1.5*25.
// On [0,min tau] the Taylor argument is <= 1/2. Beyond x=48 count
// the exponential tails in the same remainder. A zero tau is algebraic.
inline bool envelope(const Row& tau,const Row& beta,Bound& out) {
    Real lo=infinity, hi=0, norm=0, dc=0;
    for (size_t i=0; i<tau.size(); ++i) {
        if (tau[i]>0) lo=std::min(lo,tau[i]);
        hi=std::max(hi,tau[i]);
        dc+=beta[i];
        norm+=std::abs(beta[i]);
    }
    Real peak=std::abs(dc), derivative=0;
    Real a=0, b=lo;
    for (int step=0; a<48*hi; ++step) {
        if (step>=256 || !(b>a) || !std::isfinite(b)) return false;
        Real center=(a+b)/2, radius=(b-a)/2;
        std::array<Real,24> v{},d{};
        v[0]=dc;
        for (size_t i=0; i<tau.size(); ++i) {
            if (!tau[i] || a>=48*tau[i]) continue;
            Real x=-radius/tau[i], y=beta[i]*std::exp(-center/tau[i]);
            for (size_t j=0; j<v.size(); ++j) {
                v[j]-=y;
                d[j]+=y*(b/tau[i]);
                y*=x/(j+1);
            }
        }
        Real max_v=0, max_d=0;
        for (Real x:v) max_v+=std::abs(x);
        for (Real x:d) max_d+=std::abs(x);
        peak=std::max(peak,max_v);
        derivative=std::max(derivative,max_d);
        a=b;
        b*=1.5L;
    }
    Real tail=norm*(0x1p-42L+1024*std::numeric_limits<Real>::epsilon());
    out.add(peak+tail,derivative+tail);
    return std::isfinite(out.slope);
}
} // namespace mirch::extraction::rc
