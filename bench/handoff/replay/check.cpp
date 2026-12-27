// Independent scalar KCL integration for the baseline and series diode bypass.
// Units: V, A, ohm, nF, us. Positive rail current is delivered to the circuit.
#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <iomanip>
#include <stdexcept>
using namespace std;

constexpr double Is = 1e-7, Vn = 1.1*300.15*(1.380649e-23/1.602176634e-19);
double bypass(double v, double rb) {
    if (rb==0) return 0;  // baseline, no bypass
    // Solve for junction voltage j. Starting above the root guarantees
    // downhill Newton steps for the convex function. No voltage clipping.
    double j = v>0 ? min(v, Vn*log1p(v/(rb*Is))) : 0;
    for (int k=0;k<18;k++) {
        double d=Is*expm1(j/Vn);
        double step=(rb*d+j-v)/(1+rb*(d+Is)/Vn);
        if (abs(step)<1e-15) return d;
        j-=step;
    }
    throw runtime_error("diode root did not converge");
}
int main() {
    cout<<setprecision(17);
    double h,rin,r,c,rb,dt;
    while(cin>>h>>rin>>r>>c>>rb>>dt) {
        auto rail=[=](double v,double u) {return (u-v)/r-bypass(v-u,rb);};
        auto slope=[=](double v,double u) {return (rail(v,u)-v/rin)*1e3/c;};
        auto step=[=](double v,double u,double w,double t) {
            double a=slope(v,u);
            double b=slope(v+t*a/2,(u+w)/2);
            double d=slope(v+t*b/2,(u+w)/2);
            double e=slope(v+t*d,w);
            return v+t*(a+2*b+2*d+e)/6;
        };
        double now=0,u=0,v=0,imax=0,imin=0,tmax=0,tmin=0,cross=-1;
        auto segment=[&](double end,double U) {
            // Resolve the three ramps at least 40x finer than the plateaus.
            int n=ceil((end-now)/(u==U ? dt : dt/40));
            double t=(end-now)/n;
            for (int i=0;i<n;i++) {
                double a=u+(U-u)*i/n, b=u+(U-u)*(i+1)/n;
                double y=step(v,a,b,t);
                if (v>=0.3*h && y<0.3*h && now>=401) {
                    double l=0,g=t;
                    for (int j=0;j<48;j++) {
                        double m=(l+g)/2;
                        (step(v,0,0,m)<.3*h ? g : l)=m;
                    }
                    cross=now+t*i+g;
                }
                double I=rail(y,b);
                if (I>imax) {imax=I;tmax=now+t*(i+1);}
                if (I<imin) {imin=I;tmin=now+t*(i+1);}
                v=y;
            }
            u=U; now=end;
            return v;
        };
        segment(2,h);
        double start=segment(40,h),run=segment(240,h);
        segment(400,h); segment(401,0);
        double low=segment(455,0);
        segment(461,0); segment(463,h);
        double reboot=segment(700,h);
        segment(800,h);
        cout<<start<<" "<<run<<" "<<low<<" "<<reboot<<" "<<imax<<" "<<imin
            <<" "<<tmax<<" "<<tmin<<" "<<cross<<"\n";
    }
}
