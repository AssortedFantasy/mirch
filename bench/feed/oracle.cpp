// Independent reference for examples/cell/chain.cir, in V, ps, mA and fF.
// A fixed 3/8 Runge-Kutta rule refines the whole prefix and final load.
// The supply integral comes from capacitor charge plus through-current.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

namespace {
constexpr double vdd=1.8;

// Explicit saturation and triode regions for the synthetic cards.
double mos(double over, double v, double beta, double lambda) {
    if (over<=0) return 0;
    double core = v>=over ? over*over/2 : v*(over-v/2);
    return beta*(1+lambda*v)*core;
}

double down(double vin,double v) { return mos(vin-.45,v,.2/.18,.04); }
double up(double vin,double v) { return mos(1.3-vin,vdd-v,.17/.18,.025); }

using State=std::array<double,6>;
using Drive=std::array<double,4>;

State derivative(double t,const State& y) {
    State f{};
    double u=vdd*std::min(1.,t/100);
    for (int i=0; i<5; ++i) {
        double ip=up(u,y[i]), in=down(u,y[i]);
        f[i]=(ip-in)/10;
        // Measure opposed-channel current. A rising node draws its net
        // capacitive charge too, accounted for after integration.
        f[5]+=(i%2==0 ? ip : in);
        u=y[i];
    }
    return f;
}

struct Prefix {
    std::vector<Drive> input;
    double charge;
    int skip=0;
    Prefix(int steps) {
        double h=1./steps;
        State y{vdd,0,vdd,0,vdd,0};
        for (int k=0; k<500*steps; ++k) {
            double t=k*h;
            auto a=derivative(t,y);
            State z;
            for (int i=0; i<6; ++i) z[i]=y[i]+h/3*a[i];
            auto b=derivative(t+h/3,z);
            Drive wave{y[4],z[4],0,0};
            for (int i=0; i<6; ++i) z[i]=y[i]+h*(b[i]-a[i]/3);
            auto c=derivative(t+2*h/3,z);
            wave[2]=z[4];
            for (int i=0; i<6; ++i) z[i]=y[i]+h*(a[i]-b[i]+c[i]);
            auto d=derivative(t+h,z);
            wave[3]=z[4];
            for (int i=0; i<6; ++i)
                y[i]+=h/8*(a[i]+3*(b[i]+c[i])+d[i]);
            if (input.empty() && *std::min_element(wave.begin(),wave.end())>=1.3)
                ++skip; // both final-stage currents vanish before PMOS turn-on
            else input.push_back(wave);
        }
        for (int i=0; i<5; ++i) assert(std::abs(y[i]-(i%2 ? vdd : 0))<1e-10);
        charge=20*vdd+y[5];
    }
};

std::array<double,10> sample(const Prefix& prefix,int steps,double scale,double load) {
    const double h=1./steps;
    std::array<double,10> row{};
    int count=0, k=prefix.skip;
    double opposed=0, y=0;
    for (const auto& u : prefix.input) {
        double old=y;
        auto rate=[&](double v,int j) {
            double sink=down(u[j],v);
            return std::pair{scale*(up(u[j],v)-sink)/load,scale*sink};
        };
        auto [a,na]=rate(y,0);
        auto [b,nb]=rate(y+h/3*a,1);
        auto [c,nc]=rate(y+h*(b-a/3),2);
        auto [d,nd]=rate(y+h*(a-b+c),3);
        y+=h/8*(a+3*(b+c)+d);
        opposed+=h/8*(na+3*(nb+nc)+nd);
        assert(y>=old-1e-12);
        for (; count<3 && y>=.36+.54*count; ++count) {
            double level=.36+.54*count;
            row[count]=1e-12*(1000+h*(k+(level-old)/(y-old)));
        }
        ++k;
        if (count==3 && u[3]<.1) break;
    }
    assert(count==3);
    // Beyond 500 ps the last NMOS is off and dI/d(drop) is bounded in
    // the integrated sense I/drop >= .85*1.2^2/(2*1.8) = .34 mA/V.
    // Even at 40 fF, the remaining 8.5 ns spans >72 time constants.
    row[3]=-1e-15*(prefix.charge+load*vdd+opposed);
    for (int i=0; i<6; ++i) row[4+i]=i%2 ? vdd : 0;
    return row;
}
} // namespace

int main(int argc,char** argv) {
    if (argc!=4) return 2;
    int count=std::atoi(argv[1]), steps=std::atoi(argv[3]);
    bool loaded=std::string(argv[2])=="load";
    if (count<2 || steps<5) return 2;
    Prefix prefix(steps);
    for (int i=0; i<count; ++i) {
        double load=loaded && i%3 ? (i%3==1 ? 3. : 40.) : 10.;
        auto row=sample(prefix,steps,.9+.2*i/(count-1),load);
        if (std::fwrite(row.data(),sizeof(double),row.size(),stdout)!=row.size()) return 1;
    }
    return std::fflush(stdout)==0 ? 0 : 1;
}
