// Compiled independently for each layout. Model generations differ in
// both the physics and the identities of several numeric input parameters.
#include "bridge.h"

#if MIRCH_BSIM_REV == 5
#include "bsim4v5def.h"
#include "bsim4v5ext.h"
#define B(token) BSIM4v5 ## token
#define REV mirch_bsim45
#define MODEL_VERSION "4.5.0"
#elif MIRCH_BSIM_REV == 6
#include "bsim4v6def.h"
#include "bsim4v6ext.h"
#define B(token) BSIM4v6 ## token
#define REV mirch_bsim46
#define MODEL_VERSION "4.6.5"
#elif MIRCH_BSIM_REV == 7
#include "bsim4v7def.h"
#include "bsim4v7ext.h"
#define B(token) BSIM4v7 ## token
#define REV mirch_bsim47
#define MODEL_VERSION "4.7.0"
#elif MIRCH_BSIM_REV == 8
#include "bsim4def.h"
#include "bsim4ext.h"
#define B(token) BSIM4 ## token
#define REV mirch_bsim483
#define MODEL_VERSION "4.8.3"
#endif

extern IFparm B(pTable)[], B(mPTable)[];
extern int B(pTSize), B(mPTSize);

typedef struct {
    MirchBsim4 d;
    B(model) model;
    B(instance) instance;
    double state[B(numStates)];
} Unit;

static int setup(MirchBsim4 *d, int pmos, double w, double l,
                 const MirchBsim4Param *model, int nmodel,
                 const MirchBsim4Param *instance, int ninstance) {
    Unit *u = (Unit *)d;
    B(model) *m = &u->model;
    const B(instance) init = {
        .B(dNode) = 1, .B(gNodeExt) = 2, .B(sNode) = 3, .B(bNode) = 4,
        .gen = {.GENmodPtr = &m->gen, .GENname = "M1"},
        .B(w) = w, .B(l) = l, .B(wGiven) = 1, .B(lGiven) = 1
    };
    memcpy(&u->instance, &init, sizeof init);
    m->gen.GENinstances = &u->instance.gen;
    m->B(type) = pmos ? PMOS : NMOS;
    m->B(typeGiven) = 1;
    m->B(modName) = d->name;
    m->B(version) = strdup(MODEL_VERSION);
    if (!m->B(version)) return 1;
    m->B(versionGiven) = 1;
    d->model = &m->gen;
    d->circuit.CKTstate0 = u->state;
    for (int j = 0; j < nmodel + ninstance; ++j) {
        const MirchBsim4Param *p = j < nmodel ? model + j : instance + (j - nmodel);
        IFvalue v = {0};
        if (p->integer) v.iValue = (int)p->value;
        else v.rValue = p->value;
        if (j < nmodel ? B(mParam)(p->id, &v, d->model)
                       : B(param)(p->id, &v, &u->instance.gen, NULL)) return 1;
    }
    int count = 0;
    if (B(setup)((SMPmatrix *)d, d->model, &d->circuit, &count) ||
        count != B(numStates) || B(temp)(d->model, &d->circuit)) return 1;
    // The external evaluator divides a geometry-corrected U0 above 1 by
    // 10,000, assuming cm^2/Vs. Mirch accepts SI only. Reconstruct the
    // pre-conversion fit at the evaluator's effective per-finger dimensions.
    double leff = u->instance.pParam->B(leff), weff = u->instance.pParam->B(weff);
    int um = m->B(binUnit) == 1;
    double inv_l = (um ? 1e-6 : 1.) / leff;
    double inv_w = (um ? 1e-6 : 1.) / weff;
    double inv_lw = (um ? 1e-12 : 1.) / (leff * weff);
    double u0 = m->B(u0) + m->B(lu0) * inv_l + m->B(wu0) * inv_w + m->B(pu0) * inv_lw;
    if (!(u0 > 0 && u0 <= 1)) {
        fprintf(stderr, "BSIM4 geometry-corrected u0 = %.17g must be in (0, 1] m^2/Vs.\n", u0);
        return 1;
    }
    // Capture effective options after revision defaults. An insulated
    // gate still carries dynamic charge and keeps its full Jacobian.
    d->needs_contacts = m->B(tnoiMod) == 1 &&
        (u->instance.B(dNodePrime) == u->instance.B(dNode) ||
         u->instance.B(sNodePrime) == u->instance.B(sNode));
    d->gate_current = m->B(igcMod) || m->B(igbMod);
    return 0;
}

// Integrate C(v)=C0*(1-v/phi)^(-m) from zero, preserving relative
// precision as a junction approaches equilibrium. The direct difference
// of two powers near one can lose the entire charge at femtovolt biases.
struct Junction { double q, c; };

static void depletion(struct Junction *j, double v, double c0, double phi, double m) {
    if (v >= 0) {
        // The forward continuation uses the tangent to C at zero.
        double dc = c0 * m * v / phi;
        j->q += v * (c0 + 0.5 * dc);
        j->c += c0 + dc;
    } else if (c0 > 0) {
        // Only the reverse branch omits negative sidewalls in 4.5.
        double a = log1p(-v/phi);
        j->q -= phi * c0 * expm1((1-m)*a) / (1-m);
        j->c += c0 * exp(-m*a);
    }
}

static void junction(Unit *u, MirchBsim4Eval *e, int drain, double scale) {
    const B(model) *m = &u->model;
    B(instance) *x = &u->instance;
    int body = x->B(rbodyMod) ? (drain ? x->B(dbNode) : x->B(sbNode)) : x->B(bNodePrime);
    int contact = drain ? x->B(dNodePrime) : x->B(sNodePrime);
    double q = u->state[drain ? x->B(qbd) : x->B(qbs)];
    // Vdbd = Vdbs - Vds and its reverse-channel counterpart can
    // lose either sign of the drop. Use the direct voltage for both
    // the junction charge and the derivative read by acLoad.
    double v = m->B(type) * (u->d.v[body] - u->d.v[contact]);
    if (fabs(v) < 1e-3 && isfinite(q)) {
        double gate = x->pParam->B(weffCJ) * x->B(nf);
        struct Junction j = {0};
        if (drain) {
            depletion(&j, v, m->B(DunitAreaTempJctCap) * x->B(Adeff),
                      m->B(PhiBD), m->B(DbulkJctBotGradingCoeff));
            depletion(&j, v, m->B(DunitLengthSidewallTempJctCap) * x->B(Pdeff),
                      m->B(PhiBSWD), m->B(DbulkJctSideGradingCoeff));
            depletion(&j, v, m->B(DunitLengthGateSidewallTempJctCap) * gate,
                      m->B(PhiBSWGD), m->B(DbulkJctGateSideGradingCoeff));
        } else {
            depletion(&j, v, m->B(SunitAreaTempJctCap) * x->B(Aseff),
                      m->B(PhiBS), m->B(SbulkJctBotGradingCoeff));
            depletion(&j, v, m->B(SunitLengthSidewallTempJctCap) * x->B(Pseff),
                      m->B(PhiBSWS), m->B(SbulkJctSideGradingCoeff));
            depletion(&j, v, m->B(SunitLengthGateSidewallTempJctCap) * gate,
                      m->B(PhiBSWGS), m->B(SbulkJctGateSideGradingCoeff));
        }
        if (drain) x->B(capbd) = j.c;
        else x->B(capbs) = j.c;
        // qd and qs each contain -Qjunction. With a common bulk,
        // qb includes both junctions and the intrinsic channel term.
        // Correct only the corresponding contribution to that sum.
        double correction = scale * (q - j.q);
        e->q[contact-1] += correction;
        if (!x->B(rbodyMod)) e->q[body-1] -= correction;
        q = j.q;
    }
    if (x->B(rbodyMod)) e->q[body-1] = scale * q;
}

#if MIRCH_BSIM_REV == 8
// In subthreshold the gate-current partition can produce derivatives
// of hundreds of megasiemens. G*v - rhs then loses nanoamps. Form
// the same D/G/S currents directly from the evaluator's branch values.
static void steep_gate(Unit *u, MirchBsim4Eval *e) {
    const B(instance) *x = &u->instance;
    const B(model) *m = &u->model;
    // A 1 kS slope at a volt already costs about 0.2 pA per ulp.
    if (!m->B(igcMod) || (fabs(x->B(gIgcdd)) < 1e3 && fabs(x->B(gIgcsd)) < 1e3)) return;
    const double *v = u->d.v;
    int d = x->B(dNodePrime), g = x->B(gNodePrime), s = x->B(sNodePrime);
    int ge = x->B(rgateMod) == 3 ? x->B(gNodeMid) : x->B(gNodeExt);
    double gd = m->B(rdsMod) ? x->B(gdtot) : x->B(drainConductance);
    double gs = m->B(rdsMod) ? x->B(gstot) : x->B(sourceConductance);
    double gg = x->B(rgateMod) == 1 ? x->B(grgeltd) : x->B(gcrg);
    int forward = x->B(mode) >= 0;
    double igd = x->B(Igd) + (forward ? x->B(Igcd) : x->B(Igcs));
    double igs = x->B(Igs) + (forward ? x->B(Igcs) : x->B(Igcd));
    double id = (forward ? x->B(cd)+x->B(csub) : -x->B(cd)) + x->B(Igidl) - x->B(cbd) - igd;
    double is = (forward ? -x->B(cd) : x->B(cd)+x->B(csub)) + x->B(Igisl) - x->B(cbs) - igs;
    double scale = x->B(mult_i) * x->B(m);
    e->i[d-1] = scale * (m->B(type)*id + gd*(v[d]-v[x->B(dNode)]));
    e->i[s-1] = scale * (m->B(type)*is + gs*(v[s]-v[x->B(sNode)]));
    e->i[g-1] = scale * (m->B(type)*(igd+igs+x->B(Igb)) + gg*(v[g]-v[ge]));
    u->d.direct = (1u << (d-1)) | (1u << (s-1)) | (1u << (g-1));
}
#endif

static int load(MirchBsim4 *d, MirchBsim4Eval *e, MirchBsim4Point *point) {
    Unit *u = (Unit *)d;
    // The sign of the previous Vds selects a different subtraction order.
    memset(u->state, 0, sizeof u->state);
    // ngspice 47 forms Vgd = Vgs - Vds, limits Vgs, then reconstructs
    // Vds = Vgs - Vgd. Mirch's gate limiter is the identity. Preserve
    // the original drop even when this subtraction only loses some
    // of its bits. Losing its sign also selects the wrong dQ/dV.
    const B(instance) *dev = &u->instance;
    const double source = d->v[dev->B(sNodePrime)];
    const double vds = u->model.B(type) * (d->v[dev->B(dNodePrime)] - source);
    mirch_bsim4_direct_vds = vds;
    int status = B(load)(d->model, &d->circuit);
    mirch_bsim4_direct_vds = 0;
    if (status || u->state[dev->B(vds)] != vds) return 1;
#if MIRCH_BSIM_REV == 6
    // 4.6 alone omits charge during a DC sweep. Its small-signal
    // initialization reads the just-computed bias state and stores Q
    // without touching the Norton stamp or requesting time integration.
    int mode = d->circuit.CKTmode;
    d->circuit.CKTmode = MODEINITSMSIG;
    int error = B(load)(d->model, &d->circuit);
    d->circuit.CKTmode = mode;
    if (error) return 1;
#endif
    B(instance) *x = &u->instance;
    *point = (MirchBsim4Point){x->B(von), x->B(vdsat), u->state[x->B(vds)]};
    double s = u->model.B(type) * x->B(m);
    memset(e->q, 0, sizeof e->q);
    e->q[x->B(dNodePrime)-1] = s * u->state[x->B(qd)];
    e->q[x->B(gNodePrime)-1] = s * u->state[x->B(qg)];
    e->q[x->B(sNodePrime)-1] = s * u->state[x->B(qs)];
    e->q[x->B(bNodePrime)-1] = s * u->state[x->B(qb)];
    if (x->B(rgateMod) == 3) e->q[x->B(gNodeMid)-1] = s * u->state[x->B(qgmid)];
    junction(u, e, 1, s);
    junction(u, e, 0, s);
#if MIRCH_BSIM_REV == 8
    steep_gate(u,e);
#endif
    return 0;
}

// All four ngspice 47 noise evaluators request RD first, then pass
// pointers into the same density array, indexed by these slot numbers.
_Static_assert(B(RDNOIZ) == 0 && B(RSNOIZ) == 1 && B(RGNOIZ) == 2 &&
               B(RBPSNOIZ) == 3 && B(RBPDNOIZ) == 4 && B(RBPBNOIZ) == 5 &&
               B(RBSBNOIZ) == 6 && B(RBDBNOIZ) == 7 && B(IDNOIZ) == 8 &&
               B(FLNOIZ) == 9 && B(IGSNOIZ) == 10 && B(IGDNOIZ) == 11 &&
               B(IGBNOIZ) == 12 && B(TOTNOIZ) == B(NSRCS) - 1 &&
               B(TOTNOIZ) <= MIRCH_BSIM_NOISE_MAX, "Unexpected BSIM4 noise slots");
#if MIRCH_BSIM_REV >= 7
_Static_assert(B(CORLNOIZ) == 13, "Unexpected correlated noise slot");
#endif

const struct Revision REV = {
    MODEL_VERSION, sizeof(Unit), B(mPTable), B(pTable), &B(mPTSize), &B(pTSize),
    setup, load, B(acLoad), B(mDelete), B(noise), B(TOTNOIZ)
};
