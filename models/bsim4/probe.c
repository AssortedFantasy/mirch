// Test driver. Reuse one device across an arbitrary sequence of biases.
#include "bsim4.h"
#include <math.h>
#include <stdio.h>

int main(void) {
    int p;
    double w, l, temp, vt, u;
    if (scanf("%d%lf%lf%lf%lf%lf", &p, &w, &l, &temp, &vt, &u) != 6) return 1;
    MirchBsim4 *device = mirch_bsim4_create(p, w, l, temp, vt, u);
    if (!device) return 2;
    double v[4] = {NAN}, i[4], q[4], g[4][4], c[4][4];
    if (!mirch_bsim4_eval(device, v, i, q, g, c)) return 3;
    int n;
    while ((n = scanf("%lf%lf%lf%lf", v, v+1, v+2, v+3)) == 4) {
        if (mirch_bsim4_eval(device, v, i, q, g, c)) return 4;
        for (int r = 0; r < 4; ++r) printf("%.17g %.17g ", i[r], q[r]);
        for (int r = 0; r < 4; ++r)
            for (int k = 0; k < 4; ++k) printf("%.17g %.17g ", g[r][k], c[r][k]);
        puts("");
    }
    mirch_bsim4_destroy(device);
    return n != EOF;
}
