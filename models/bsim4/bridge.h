// Private ABI between the ngspice host and each separately compiled model revision.
#ifndef MIRCH_BSIM4_BRIDGE_H
#define MIRCH_BSIM4_BRIDGE_H

#include "bsim4.h"
#include "ngspice/jobdefs.h"
#include "ngspice/ftedefs.h"
#include "ngspice/smpdefs.h"
#include "ngspice/cktdefs.h"
#include "ngspice/const.h"
#include "ngspice/sperror.h"
#include "ngspice/devdefs.h"
#include "ngspice/cpextern.h"
#include "ngspice/noisedef.h"

struct Revision {
    const char *version;
    size_t size;
    IFparm *model, *instance;
    int *nmodel, *ninstance;
    int (*setup)(MirchBsim4 *, int, double, double,
                 const MirchBsim4Param *, int, const MirchBsim4Param *, int);
    int (*load)(MirchBsim4 *, MirchBsim4Eval *, MirchBsim4Point *);
    int (*ac)(GENmodel *, CKTcircuit *);
    int (*destroy)(GENmodel *);
    int (*noise)(int, int, GENmodel *, CKTcircuit *, Ndata *, double *);
    int sources;
};
extern const struct Revision mirch_bsim45, mirch_bsim46, mirch_bsim47, mirch_bsim483;

// Private to one ngspice 47 model load on this thread.
extern _Thread_local double mirch_bsim4_direct_vds;

enum { HISTORY = 4, LIMIT = MIRCH_BSIM_MAX + 1 };
struct Cache {
    unsigned count, sequence;
    MirchBsim4Eval recent[HISTORY];
    MirchBsim4Point points[HISTORY];
};
struct MirchBsim4 {
    CKTcircuit circuit; // first for CKTmkVolt
    const struct Revision *rev;
    GENmodel *model;
    int nodes, gate_current, needs_contacts;
    unsigned direct; // rows with a direct branch sum from the latest load
    MirchBsim4Source *capture;
    double *first_density;
    const char *suffix[LIMIT];
    CKTnode internal[LIMIT - 5];
    char name[40];
    double v[LIMIT], rhs[LIMIT], matrix[LIMIT][LIMIT][2];
    struct Cache first, *extra;
    unsigned mask;
};

#endif
