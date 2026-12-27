#pragma once
#include "plant.hpp"
#include <cstdint>

namespace buck::jump {

using Vec = std::array<double,3>;
using Matrix = std::array<Vec,3>;
constexpr Matrix identity{{{1,0,0},{0,1,0},{0,0,1}}};
inline Vec pack(State x) { return {x.i,x.v,rail*x.d}; }
inline State unpack(Vec y) { return {y[0],y[1],y[2]/rail}; }
inline Vec operator+(Vec a, Vec b) { return {a[0]+b[0],a[1]+b[1],a[2]+b[2]}; }
inline Vec operator-(Vec a, Vec b) { return {a[0]-b[0],a[1]-b[1],a[2]-b[2]}; }
inline Vec operator*(Vec a, double s) { return {a[0]*s,a[1]*s,a[2]*s}; }
inline double norm(Vec x) { return std::max({std::abs(x[0]),std::abs(x[1]),std::abs(x[2])}); }
inline double norm(Matrix a) {
    double n=0;
    for (auto r : a) n=std::max(n,std::abs(r[0])+std::abs(r[1])+std::abs(r[2]));
    return n;
}
inline Vec mul(Matrix a, Vec b) {
    Vec out{};
    for (int i=0;i<3;++i)
        for (int j=0;j<3;++j) out[i]+=a[i][j]*b[j];
    return out;
}
inline Matrix mul(Matrix a, Matrix b) {
    Matrix out{};
    for (int i=0;i<3;++i)
        for (int j=0;j<3;++j) out[i]=out[i]+b[j]*a[i][j];
    return out;
}

struct Unsupported {};
// (s I - J) y = b
inline Vec solve(double s, Matrix J, Vec b) {
    for (int k=0;k<3;++k) J[k]=identity[k]*s-J[k];
    for (int k=0;k<3;++k) {
        for (int i=k+1;i<3;++i) {
            if (std::abs(J[i][k])>std::abs(J[k][k])) {
                std::swap(J[i],J[k]);
                std::swap(b[i],b[k]);
            }
        }
        if (!(std::abs(J[k][k])>1e-10)) throw Unsupported{};
        double scale=1/J[k][k];
        b[k]*=scale;
        J[k]=J[k]*scale;
        for (int i=0;i<3;++i) if (i!=k) {
            b[i]-=J[i][k]*b[k];
            J[i]=J[i]-J[k]*J[i][k];
        }
    }
    return b;
}

struct Sample {
    Vec destination;
    Energy e;
    double low, high, ripple;
};

struct Tail {
    const double g, gain;
    std::int64_t& count;
    double kick = 0;
    bool prepared = false, unavailable = false;
    Vec root{}, w{}, z{};
    Matrix J{};
    double q = 0, amplification = 0, transient = 0;

    Sample pair(Vec y) {
        State x=unpack(y);
        if (!(x.d>.1 && x.d<.8)) throw Unsupported{};
        ++count;
        auto a=cycle(x,g,gain,kick);
        if (!(a.x.d>.1 && a.x.d<.8)) throw Unsupported{};
        ++count;
        auto b=cycle(a.x,g,gain,-kick);
        if (!(b.x.d>.1 && b.x.d<.8)) throw Unsupported{};
        Energy e=a.e;
        e+=b.e;
        return {pack(b.x),e,std::min(a.lo,b.lo),std::max(a.hi,b.hi),
                std::max(a.hi-a.lo,b.hi-b.lo)};
    }

    Matrix derivative(Vec x) {
        constexpr double h=.0001;
        Matrix m;
        for (int j=0;j<3;++j) {
            Vec d=identity[j]*h;
            Vec v=(pair(x+d).destination-pair(x-d).destination)*(.5/h);
            for (int i=0;i<3;++i) m[i][j]=v[i];
        }
        return m;
    }

    void prepare() {
        // Newton shooting on two consecutive periods. The slow servo
        // coordinate is scaled in volts to match the LC states.
        root={target*g-.29,target-.001,target+.045*target*g+.02};
        for (int k=0;;++k) {
            Vec error=pair(root).destination-root;
            J=derivative(root);
            if (norm(error)<2e-13) break;
            if (k>=5) throw Unsupported{};
            root=root+solve(1,J,error);
        }

        // A stable, isolated, positive dominant real multiplier is required.
        // Estimate transient error amplification and the geometric sum of
        // injected state defects from powers of the linearized pair map.
        w={0,0,1};
        Matrix P=identity;
        for (int j=0;j<512;++j) {
            w=mul(J,w);
            if (!(std::abs(w[2])>.1)) throw Unsupported{};
            w=w*(1/w[2]);
            double p=norm(P);
            transient=std::max(transient,p);
            amplification+=p;
            P=mul(P,J);
        }
        if (!(norm(P)<.9)) throw Unsupported{};
        amplification/=1-norm(P);
        q=mul(J,w)[2];
        if (!(q>0 && q<1 && norm(mul(J,w)-w*q)<1e-8)) throw Unsupported{};

        // Match coefficients in F(X(a)) = X(q a) through second order.
        // The discarded coordinate is the fast, damped LC oscillation.
        constexpr double h=.002;
        Vec h2=(pair(root+w*h).destination+pair(root-w*h).destination
                -pair(root).destination*2)*(.5/(h*h));
        z=solve(q*q,J,h2);
        prepared=true;
    }

    struct Result {
        State final;
        Energy energy;
        double low, high, ripple, estimated_error, amplitude;
    };

    // Sparse random access to a requested pair, even if its absolute
    // cycle index exceeds the dynamic range of an ordinary transient grid.
    Vec curve(double a) const { return root + w*a + z*(a*a); }

    State sample(const Result& r, std::int64_t offset) {
        auto x=unpack(curve(r.amplitude*std::pow(q,offset/2)));
        if (offset%2) {
            ++count;
            x=cycle(x,g,gain,kick).x;
        }
        return x;
    }

    bool project(State x, std::int64_t n, Result& result) {
        if (!prepared) prepare();
        double a=pack(x)[2]-root[2];
        double det=1+4*a*z[2];
        if (!(det>.2)) return false;
        a=2*a/(1+std::sqrt(det));
        auto at=[&](double t) { return curve(t*a); };
        constexpr double tolerance=3e-5;
        double entry=norm(pack(x)-at(1));
        if (!(entry*transient<tolerance)) return false;

        std::array<Sample,5> checks;
        double defect=0, variation=0;
        for (int k=0;k<=4;++k) {
            double t=k*.25;
            checks[k]=pair(at(t));
            defect=std::max(defect,norm(checks[k].destination-at(q*t)));
            if (k==2 || k==4) {
                Matrix m=derivative(at(t));
                for (int i=0;i<3;++i) m[i]=m[i]-J[i];
                variation=std::max(variation,norm(m));
            }
        }
        // This is a sampled trust check, not an interval bound. A missing
        // mode or unobserved kink is challenged against the no-jump run.
        double loop=amplification*variation;
        if (!(loop < .8)) return false;
        double error=(entry*transient + amplification*defect)/(1-loop);
        if (!(error<tolerance)) return false;

        // Fit each response to its values at amplitude fractions 0, 1/2, 1.
        // Check both remaining fractions. Accumulate energy as two geometric
        // sums. An interior extremum needs only the two nearest pair indices.
        double qn=std::pow(q,n);
        double s1=(1-qn)/(1-q), s2=(1-qn*qn)/(1-q*q);
        auto response = [&](auto get, int sign) {
            double c0=get(checks[0]), d1=get(checks[4])-c0;
            double c2=2*d1-4*(get(checks[2])-c0), c1=d1-c2;
            auto fit=[&](double t) { return c0+t*(c1+t*c2); };
            for (int k : {1,3})
                if (!(std::abs(get(checks[k])-fit(.25*k))<1e-6)) throw Unsupported{};
            if (!sign) return c0*n+c1*s1+c2*s2;
            auto extremum=[&](double t) { return sign*fit(t); };
            double best=std::max(extremum(1),extremum(qn/q));
            if (sign*c2<0) {
                double t=-c1/(2*c2);
                if (t>qn/q && t<1) {
                    double k=std::floor(std::log(t)/std::log(q));
                    double u=std::pow(q,k);
                    best=std::max({best, extremum(u), extremum(u*q)});
                }
            }
            return sign*best;
        };
        auto energy = [&](double Energy::*field) {
            return response([&](const Sample& s) { return s.e.*field; },0);
        };
        result = {unpack(at(qn)),
                  {energy(&Energy::input),energy(&Energy::load),energy(&Energy::winding),
                   energy(&Energy::switches)},
                  response([](const Sample& s){return s.low;},-1),
                  response([](const Sample& s){return s.high;},1),
                  response([](const Sample& s){return s.ripple;},1),error,a};
        return true;
    }

    bool attempt(State x, std::int64_t n, Result& result) {
        try {
            return project(x,n,result);
        } catch (const Unsupported&) {
            unavailable=true;
        } catch (const std::runtime_error&) {
            // A trial trajectory may leave continuous conduction. Restore
            // the last state and let the direct solver report any real exit.
            unavailable=true;
        }
        return false;
    }
};

} // namespace buck::jump
