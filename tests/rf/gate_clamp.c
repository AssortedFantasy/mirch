// Independent gate-current fundamental of the clamped Quecto 08 pair.
// Only the BSIM4 adapter is linked. The source current is -(I+j omega Q).
#include "../../models/bsim4/bsim4.h"
#include <complex.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

static MirchBsim4 *device;
static const double pi = 3.14159265358979323846;

// I and Q are even in phase, so integrate the cosine term over half a turn.
static double complex sample(double phase) {
    double x = cos(phase);
    double v[] = {.7, .6+.15*x, .075, 0};
    const MirchBsim4Eval *e = mirch_bsim4_load(device,v);
    if (!e) exit(3);
    return -2*x*(e->i[1] + I*(2*pi*1e9)*e->q[1])/pi;
}

static double complex simpson(double lo, double hi, double complex left,
                              double complex mid, double complex right, int depth) {
    double center = .5*(lo+hi);
    double complex a = sample(.5*(lo+center)), b = sample(.5*(hi+center));
    double complex coarse = (hi-lo)*(left+4*mid+right)/6;
    double complex fine = (hi-lo)*(left+4*a+2*mid+4*b+right)/12;
    if (cabs(coarse-fine) < 1e-19) return fine+(fine-coarse)/15;
    if (!depth) exit(4);
    return simpson(lo,center,left,a,mid,depth-1) + simpson(center,hi,mid,b,right,depth-1);
}

int main(void) {
    const char *names[] = {"vth0","u0","toxm","igcmod"};
    double values[] = {.35,.045,2.5e-9,1};
    MirchBsim4Param model[4];
    for (int i = 0; i < 4; ++i)
        if (mirch_bsim4_param(483,1,names[i],values[i],model+i)) return 1;
    device = mirch_bsim4_build(483,0,40e-6,180e-9,27,model,4,NULL,0);
    if (!device) return 2;
    for (int n = 256; n <= 16384; n *= 8) {
        double complex sum = 0;
        for (int k = 0; k < n; ++k) {
            double lo = pi*k/n, hi = pi*(k+1)/n;
            sum += simpson(lo,hi,sample(lo),sample((lo+hi)/2),sample(hi),48);
        }
        printf("%d intervals, i(Vinp) peak %.17g %+.17gj A\n", n, creal(sum), cimag(sum));
    }
    mirch_bsim4_destroy(device);
}
