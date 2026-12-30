// Stream D/G/S/B voltages through one of the Quetta gate-current models.
// Both pipes carry native double precision. No HB or transient code is linked.
#include "../../models/bsim4/bsim4.h"
#include <stdio.h>
#include <string.h>

int main(int argc, char **argv) {
    if (argc != 2) return 1;
    int mixer = !strcmp(argv[1],"mixer"), p = !strcmp(argv[1],"pmos");
    if (!mixer && !p && strcmp(argv[1],"nmos")) return 1;

    const char *names[] = {"toxm", "vth0", "u0", "vsat", "igcmod", "igbmod"};
    double values[] = {2.5e-9, p ? -.4 : .4, p ? .012 : .035, p ? 1e5 : 1.2e5, 1, !mixer};
    MirchBsim4Param model[6], nf;
    for (int i = 0; i < 6; ++i)
        if (mirch_bsim4_param(483,1,names[i],values[i],model+i)) return 2;
    if (mirch_bsim4_param(483,0,"nf",mixer ? 1 : 4,&nf)) return 2;
    MirchBsim4 *d = mirch_bsim4_build(483,p,mixer || p ? 20e-6 : 10e-6,1e-7,27,model,6,&nf,1);
    if (!d) return 3;

    double v[4];
    while (fread(v,sizeof v,1,stdin)) {
        const MirchBsim4Eval *e = mirch_bsim4_load(d,v);
        if (!e) return 4;
        double row[] = {e->i[0],e->i[1],e->q[0],e->q[1]};
        if (!fwrite(row,sizeof row,1,stdout)) return 5;
    }
    mirch_bsim4_destroy(d);
    return ferror(stdin) || fflush(stdout);
}
