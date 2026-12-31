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
    // Total variation of the residual forcing on an unbounded ramp.
    // Includes the jump from zero for static and algebraic terms.
    Real variation=0;
    // A projection and the physical response have the same DC limit.
    // Bound the sum of their dynamic amplitudes and slowest time.
    Real lag=0, slow=0;
    // One residual column z*(1-exp(-t/tau)) on an unbounded
    // ramp becomes a pulse peaking at the end of a finite ramp.
    // Its scalar multiplier is at most min(1,width/tau). Charge
    // the full variation and derivative, and defer the value
    // estimate until we know the width of this particular ramp.
    vector<std::pair<Real,Real>> columns;
    void column(Real magnitude,Real tau) {
        variation+=magnitude;
        slope+=4*magnitude;
        columns.emplace_back(magnitude,tau);
    }

    // If E is the error on an unbounded ramp, a finite ramp leaves
    // E(t) - E(t-width). After the falling slope corner, integrate
    // |E'(s)| <= slope/s over that interval. The ordinary uniform
    // estimate is still necessary on and near the ramp. A zero slope
    // field means no derivative estimate was computed (direct modes).
    Real after(Real width, Real age) const {
        Real result=value;
        for (auto [cost,tau]:columns) result+=cost*(width>=tau ? 1 : width/tau);
        if (!(age>0)) return result;
        if (slope>0) result=std::min(result,slope*std::log1p(width/age));
        if (slow>0 && lag>0) {
            // Cap the exponent before underflow even on binary64.
            Real tail=lag*std::exp(-std::min(age/slow,Real(500)));
            if (tail>0) result=std::min(result,tail);
        }
        return result;
    }

    void add(Real amplitude,Real scaled_derivative=0) {
        variation+=amplitude;
        value+=amplitude;
        slope+=2*(amplitude+scaled_derivative);
    }
};

// Bound b=sum beta_k (1-exp(-t/tau_k)) and t b'(t) over all t>0.
// Expand at each interval midpoint in units of the half-width. For
// [a,1.5a], degree 31 leaves <= exp(-x)(x/4)^32/32! <= 4^-32,
// x=a/tau. The scaled derivative costs at most a further 1.5*33.
// On [0,min tau] the Taylor argument is <= 1/2. Beyond x=48 count
// the exponential tails in the same remainder. A zero tau is algebraic.
inline bool envelope(const Row& tau,const Row& beta,Bound& out) {
    Real lo=infinity, hi=0, norm=0, dc=0, variation=0;
    for (size_t i=0; i<tau.size(); ++i) {
        if (tau[i]>0) lo=std::min(lo,tau[i]);
        else variation+=std::abs(beta[i]);
        hi=std::max(hi,tau[i]);
        dc+=beta[i];
        norm+=std::abs(beta[i]);
    }
    Real peak=std::abs(dc), derivative=0;
    Real a=0, b=lo;
    for (int step=0; a<48*hi; ++step) {
        if (step>=256 || !(b>a) || !std::isfinite(b)) return false;
        Real center=(a+b)/2, radius=(b-a)/2;
        std::array<Real,32> v{},d{};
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
        // d is b times the derivative in physical time. Integrate
        // |d0+d1*x| exactly on [-1,1], then bound higher monomials.
        // This retains cancellation even near an extremum of b(t).
        Real intercept=std::abs(d[0]), tilt=std::abs(d[1]);
        Real area=tilt<=intercept ? intercept : (tilt+intercept*(intercept/tilt))/2;
        for (size_t j=2; j<d.size(); ++j) area+=std::abs(d[j])/(j+1);
        variation+=area*((b-a)/b);
        peak=std::max(peak,max_v);
        derivative=std::max(derivative,max_d);
        a=b;
        b*=1.5L;
    }
    Real tail=norm*(0x1p-42L+1024*std::numeric_limits<Real>::epsilon());
    // Each integration interval loses <= 0.5*33*4^-32 per unit
    // mass, at most 256 intervals. Include the discarded e^-48 tails.
    out.variation+=variation+norm*(0x1p-49L+4096*std::numeric_limits<Real>::epsilon());
    out.value+=peak+tail;
    out.slope+=2*(peak+derivative+2*tail);
    return std::isfinite(out.slope);
}
} // namespace mirch::extraction::rc
