// A real compact model with a charge slope change inside the proposed
// Taylor radius. The guard tests the static currents at all four pins.
#include "bsim4.h"

#include <math.h>
#include <stdio.h>

int main(void) {
    MirchBsim4Param model[3];
    if (mirch_bsim4_param(483, 1, "capmod", 0, model) ||
        mirch_bsim4_param(483, 1, "vth0", 0.45, model+1) ||
        mirch_bsim4_param(483, 1, "u0", 0.05, model+2)) return 2;
    MirchBsim4 *d = mirch_bsim4_build(483, 0, 1e-6, 180e-9, 27, model, 3, NULL, 0);
    if (!d || mirch_bsim4_nodes(d) != 4) return 2;
    const double a[4] = {0.7, 0.16670025, 0, 0};
    const double b[4] = {0.7, 0.16670075, 0, 0};
    const MirchBsim4Eval *first = mirch_bsim4_load(d, a);
    if (!first) return 2;
    const MirchBsim4Eval anchor = *first;
    const MirchBsim4Eval *trial = mirch_bsim4_load(d, b);
    if (!trial) return 2;

    // Only the gate moves, so sum_k |G[j,k] dv[k]| has just one term.
    const double rtol = 1e-4, atol = 1e-7;
    const double dv = b[1]-a[1];
    const double curvature = 0.5 * 1.602176634e-19 / (1.380649e-23 * 300.15) * dv;
    double worst = 0;
    for (int j = 0; j < 4; ++j) {
        const double change = fabs(anchor.g[j][1] * dv);
        const double guard = 1e-3 * (1e-3*atol + rtol*(fabs(anchor.i[j]) + change));
        worst = fmax(worst, curvature * change / guard);
    }
    const double predicted = anchor.c[1][1] * dv;
    const double exact = trial->q[1] - anchor.q[1];
    printf("max_current_ratio=%.17g predicted_C=%.17g evaluated_C=%.17g "
           "anchor_Cgg_F=%.17g trial_Cgg_F=%.17g\n",
           worst, predicted, exact, anchor.c[1][1], trial->c[1][1]);
    mirch_bsim4_destroy(d);
    return !(dv <= fmin(1e-6, 1e-2*rtol) && curvature <= 1e-4 && worst <= 1 &&
             fabs(exact-predicted) > 0.25*fabs(exact));
}
