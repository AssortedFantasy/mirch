#pragma once
#include "extraction/jacobi.hpp"
#include "extraction/spectrum.hpp"
#include <algorithm>
#include <cmath>

namespace mirch::extraction {

// Original modal C=I, G=diag(rate), steady deficit U, output L.
// A single changed capacitor makes C=I + sign v v'. For each rate band,
// only the action of exp(-G t) on v affects the edit. Project that vector
// by Lanczos and check the three transfer kernels against the actual modes.
class RankOne {
    static constexpr int N=24;
    struct Block {
        Row rate,v,u;
        vector<Row> taps;
        explicit Block(int p) : taps(p) {}
        void push(Real r, Real w, Real h, const Row& out) {
            rate.push_back(r);
            v.push_back(w);
            u.push_back(h);
            for (size_t j=0; j<taps.size(); ++j) taps[j].push_back(out[j]);
        }

        bool project(Block& reduced) const {
            if (rate.size()<=N) {
                reduced=*this;
                return true;
            }
            auto dot=[](const Row& a, const Row& b) {
                return std::inner_product(a.begin(),a.end(),b.begin(),0.L);
            };
            Real norm=std::sqrt(dot(v,v));
            if (!(norm>0)) return false;
            vector<Row> h(N,Row(N)), l(taps.size(),Row(N));
            Row x=v, prev(v.size()), y(v.size()), input(N);
            for (auto& z:x) z/=norm;
            int count=0;
            for (int k=0; k<N; ++k) {
                ++count;
                input[k]=dot(x,u);
                for (size_t j=0; j<taps.size(); ++j) l[j][k]=dot(x,taps[j]);
                for (size_t i=0; i<v.size(); ++i)
                    y[i]=rate[i]*x[i]-(k ? h[k][k-1]*prev[i] : 0);
                Real a=h[k][k]=dot(x,y);
                if (k+1==N) break;
                for (size_t i=0; i<v.size(); ++i) y[i]-=a*x[i];
                Real beta=std::sqrt(dot(y,y));
                if (!(beta>1e-16L*a)) break;
                h[k+1][k]=h[k][k+1]=beta;
                prev.swap(x);
                for (size_t i=0; i<v.size(); ++i) x[i]=y[i]/beta;
            }
            h.resize(count);
            vector<Row> eigen(count,Row(count));
            if (!diagonalize(h,eigen)) return false;
            Row output(taps.size());
            for (int k=0; k<count; ++k) {
                for (size_t j=0; j<taps.size(); ++j) output[j]=dot(eigen[k],l[j]);
                reduced.push(h[k][k],norm*eigen[k][0],dot(eigen[k],input),output);
            }
            return true;
        }
    };

    struct Loss {
        // Use the difference of moments through degree N-1, including
        // any Lanczos orthogonality loss. For exp(-rt) the uniform tail
        // is <= 2*4^-N, for the time integral of the absolute derivative
        // error <= 6*4^-N. Each interpolant coefficient has magnitude or
        // integrated derivative <= 2. Include a roundoff margin.
        Real norm=0,error=0;
        bool compare(const Block& a, const Row& wa, const Block& b, const Row& wb, Real lo) {
            // Small octaves are copied exactly, with no interpolation
            // before the final complete output spectrum is compressed.
            if (a.rate.size()<=N) {
                for (size_t i=0; i<wa.size(); ++i) norm+=std::abs(a.v[i]*wa[i]);
                return true;
            }
            std::array<Real,N> m{};
            Real total=0;
            auto add=[&](const Block& block,const Row& w,Real sign) {
                for (size_t i=0; i<w.size(); ++i) {
                    Real r=block.rate[i];
                    if (!(r>=lo && r<=2*lo)) return false;
                    Real x=2*r/lo-3, u=sign*block.v[i]*w[i], v=x*u;
                    total+=std::abs(u);
                    m[0]+=u;
                    m[1]+=v;
                    for (int j=2; j<N; ++j) {
                        Real next=2*x*v-u;
                        m[j]+=next;
                        u=v;
                        v=next;
                    }
                }
                return true;
            };
            if (!add(a,wa,1)) return false;
            Real original=total;
            if (!add(b,wb,-1)) return false;
            norm+=std::max(original,total-original);
            error+=5e-14L*total;
            for (Real x:m) error+=2*std::abs(x);
            return true;
        }
    };

    struct Pole {
        Real rate,v,u;
        Row l;
    };
    vector<Pole> poles;
    std::map<int,Block> bands;
    int sign, ports;
    vector<Loss> losses;
    Loss kernel, drive;

    bool compress() {
        for (auto& [exponent,b] : bands) {
            Real lo=std::ldexp(1.L,exponent-1);
            Block small(ports);
            if (!b.project(small)) return false;
            if (!kernel.compare(b,b.v,small,small.v,lo) ||
                !drive.compare(b,b.u,small,small.u,lo)) return false;
            for (int j=0; j<ports; ++j)
                if (!losses[j].compare(b,b.taps[j],small,small.taps[j],lo)) return false;
            for (size_t i=0; i<small.rate.size(); ++i) {
                if (small.v[i]==0) continue;
                auto& p=poles.emplace_back(Pole{small.rate[i],small.v[i],small.u[i],Row(ports)});
                for (int j=0; j<ports; ++j) p.l[j]=small.taps[j][i];
            }
        }
        bands.clear();
        std::sort(poles.begin(),poles.end(),[](const Pole& a,const Pole& b){
            return a.rate<b.rate;
        });
        // Equal rates only couple through the projection parallel to v.
        size_t n=0;
        for (auto& p:poles) {
            if (n && p.rate==poles[n-1].rate) {
                auto& q=poles[n-1];
                Real w=std::hypot(q.v,p.v);
                q.u=(q.u*q.v+p.u*p.v)/w;
                for (int j=0; j<ports; ++j) q.l[j]=(q.l[j]*q.v+p.l[j]*p.v)/w;
                q.v=w;
            } else {
                if (&p!=&poles[n]) poles[n]=std::move(p);
                ++n;
            }
        }
        poles.resize(n);
        return n>0;
    }

    // Roots interlace the original poles. Work in offsets from the
    // nearer pole so even a tiny eigenvalue shift has a useful direction.
    bool root(Real left, Real right, vector<Spectrum>& out) const {
        if (!(left>=0 && right>left)) return false;
        auto secular=[&](Real base,Real delta) {
            Real sum=0;
            for (const auto& p:poles) sum+=p.v*p.v/((p.rate-base)-delta);
            return sign-(base+delta)*sum;
        };
        bool near_left=secular(left,(right-left)/2)<0;
        Real base=near_left ? left:right;
        int dir=near_left ? 1:-1;
        Real lo=0,hi=(right-left)/2;
        for (int i=0; i<192; ++i) {
            Real mid=std::midpoint(lo,hi);
            if (mid==lo || mid==hi) break;
            if (dir*secular(base,dir*mid)>0) lo=mid;
            else hi=mid;
        }
        Real delta=dir*std::midpoint(lo,hi), rate=base+delta;
        if (!(rate>0 && delta!=0)) return false;
        // Generalized eigenvector z_i = v_i/(lambda_i-rate).
        // Its normalization and dual projection use the G metric.
        Real norm=0, rhs=0, residual=sign, scale=1;
        Row taps(ports);
        for (const auto& p:poles) {
            Real z=p.v/((p.rate-base)-delta);
            norm+=p.rate*z*z;
            rhs+=p.rate*z*p.u;
            Real term=rate*z*p.v;
            residual-=term;
            scale+=std::abs(term);
            for (int j=0; j<ports; ++j) taps[j]+=z*p.l[j];
        }
        if (!(std::abs(residual)<=1e-12L*scale && norm>0)) return false;
        for (int j=0; j<ports; ++j) out[j].add(rate,-rhs*taps[j]/norm);
        return true;
    }

public:
    RankOne(Real delta,int p) : sign(delta>0 ? 1:-1), ports(p), losses(p) {}

    void add(Real rate,Real v,Real u,const Row& l) {
        if (!v) return;
        int e;
        std::frexp(rate,&e);
        bands.try_emplace(e,ports).first->second.push(rate,v,u,l);
    }

    bool correct(vector<Spectrum>& out,Row& errors,Row& slopes) {
        if (!compress()) return false;
        Real energy=0;
        for (const auto& p:poles) {
            energy+=p.v*p.v;
            for (int j=0; j<ports; ++j) out[j].add(p.rate,p.u*p.l[j]);
        }
        Real limit=energy+kernel.error;
        if (sign<0 && !(limit<1)) return false;
        Real highest=poles.back().rate;
        if (sign>0 && !root(0,poles.front().rate,out)) return false;
        for (size_t i=1; i<poles.size(); ++i)
            if (!root(poles[i-1].rate,poles[i].rate,out)) return false;
        if (sign<0) {
            Real bound=2*highest/(1-limit);
            if (!root(highest,bound,out)) return false;
            highest=bound;
        }
        // With K=v'(sI+G)^-1 v, P=v'G(sI+G)^-1 U, D=L'(sI+G)^-1 v,
        // the correction is -sign D*P*T for T=(1+sign sK)^-1.
        // T has total variation 1 for a positive addition. For removal,
        // its impulse has mass 1/(1-energy) and its tail is negative.
        Real tv=sign>0 ? 1:(1+limit)/(1-limit);
        for (int j=0; j<ports; ++j) {
            const auto& d=losses[j];
            Real e=tv*(d.error*drive.norm+d.norm*drive.error+
                       tv*2*kernel.error*d.norm*drive.norm);
            if (!(e<=1e-9L*(1+d.norm*drive.norm))) return false;
            errors[j]=e;
            slopes[j]=64*highest*e;
        }
        return true;
    }
};

} // namespace mirch::extraction
