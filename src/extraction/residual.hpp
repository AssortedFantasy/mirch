#pragma once
#include "extraction/spectrum.hpp"
#include <cmath>

namespace mirch::extraction {

// Measure the full residual r = sum_j c_j exp(-lambda_j t) in a diagonal
// upper bound on the inverse capacitance metric. The time integral of the
// norm controls propagation in a passive network. Triangle inequalities
// over individual modes discard cancellations and can lose many decades.
//
// Cauchy-Schwarz with weight 1+(t/tau)^2 and optimized tau gives
//   integral ||r|| dt <= sqrt(pi) (A B)^(1/4)
// for A=integral ||r||² dt and B=integral ||t r||² dt. Computing A from
// sum c_i c_j/(lambda_i+lambda_j) is ill conditioned. Instead transform
// into orthonormal functions in time before squaring.
class Residual {
    struct Term {
        int offset;
        Row value, moment;
    };
    vector<Term> basis;
    Real a=0, b=0, sum=0, roundoff=0;
public:
    explicit Residual(const Row& rates) {
        const int k = rates.size();
        Row p(k,1), dp(k);
        // In Laplace space the next function is sqrt(2*r)/(s+r)
        // multiplied by (s-u)/(s+u) for each preceding pole u. Each
        // factor preserves L2 and adds an orthogonality zero. Sampling
        // this function at lambda_j gives its inner product with
        // exp(-lambda_j t), its negative derivative that with t exp(...).
        // Repeat the poles twice so both functions are in the span.
        for (int i=0; i<k; ++i) {
            Real r = rates[i];
            sum += r;
            for (int repeat=0; repeat<2; ++repeat) {
                auto& row = basis.emplace_back(Term{i,{},{}});
                for (int j=i; j<k; ++j) {
                    Real alpha=1/(rates[j]+r), scale=std::sqrt(2*r)*alpha;
                    row.value.push_back(scale*p[j]);
                    row.moment.push_back(scale*(p[j]*alpha-dp[j]));
                    Real factor=(rates[j]-r)*alpha;
                    dp[j]=dp[j]*factor+p[j]*(2*r*alpha*alpha);
                    p[j]*=factor;
                }
            }
        }
    }

    void add(const Row& coeff, const Row& rates, Real shunt) {
        Real aa=0, bb=0;
        for (const auto& row : basis) {
            auto first=coeff.begin()+row.offset;
            Real x=std::inner_product(row.value.begin(),row.value.end(),first,0.L);
            Real y=std::inner_product(row.moment.begin(),row.moment.end(),first,0.L);
            aa += x*x;
            bb += y*y;
        }
        a += aa/shunt;
        b += bb/shunt;
        Real scale = 0;
        for (size_t i=0; i<coeff.size(); ++i) scale += std::abs(coeff[i])/rates[i];
        roundoff += scale*scale/shunt;
    }

    Real integral() const {
        return std::sqrt(pi*std::sqrt(a*b))+1e-14L*std::sqrt(roundoff);
    }

    // r(t+.) lies in the same exponential span for any t>=0 and has
    // squared L2 norm <= A. Each basis function with a single copy of
    // the poles has value sqrt(2*r) at zero by the initial value theorem.
    Real peak() const { return std::sqrt(2*sum*a); }
};
} // namespace mirch::extraction
