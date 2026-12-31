// Minimal serial host services for the ngspice 47 BSIM4 models.
#include "bridge.h"
#include <stdarg.h>
#include <stdatomic.h>
#include <limits.h>
#include <stdint.h>

double CONSTroot2 = CONSTsqrt2;
double CONSTvt0 = CONSTboltz * REFTEMP / CHARGE;
static TSKtask no_jobs;
static struct circ frontend = {.ci_curTask = &no_jobs};
struct circ *ft_curckt = &frontend;

static void report(int level, const char *fmt, ...) {
    va_list args;
    va_start(args, fmt);
    vfprintf(stderr, fmt, args);
    va_end(args);
}
static IFfrontEnd diagnostics = {.IFerrorf = report};
IFfrontEnd *SPfrontEnd = &diagnostics;

// BSIM4setup treats the matrix as opaque, requesting element pointers.
double *SMPmakeElt(SMPmatrix *matrix, int row, int col) {
    MirchBsim4 *d = (MirchBsim4 *)matrix;
    if ((unsigned)row >= LIMIT || (unsigned)col >= LIMIT) return NULL;
    // Both real and imaginary stamps use only the addresses requested
    // here. Capture that support once, including slots that are zero now.
    if (row && col)
        for (int i = 0; i < HISTORY; ++i)
            d->first.recent[i].columns[row-1] |= 1u << (col-1);
    return d->matrix[row][col];
}

// Give the external routine local terminal indices. Mirch maps these to
// distinct unknowns per instance even when setup and scratch space are shared.
int CKTmkVolt(CKTcircuit *ckt, CKTnode **node, IFuid name, char *suffix) {
    MirchBsim4 *d = (MirchBsim4 *)ckt;
    if (d->nodes >= MIRCH_BSIM_MAX || !strcmp(suffix, "charge")) return E_BADPARM;
    *node = &d->internal[d->nodes - 4];
    (*node)->number = ++d->nodes;
    d->suffix[d->nodes] = suffix;
    return OK;
}
int CKTinst2Node(CKTcircuit *ckt, void *inst, int n, CKTnode **node, IFuid *name) { return E_BADPARM; }
int CKTdltNNum(CKTcircuit *ckt, int n) { return E_BADPARM; }
int NIintegrate(CKTcircuit *ckt, double *g, double *i, double c, int q) { return E_BADPARM; }

// Limiting a Newton update is the caller's decision. The model must
// always evaluate at v, independent of rejected steps or previous biases.
double DEVfetlim(double v, double old, double threshold) { return v; }
// In ngspice 47 all four revisions call this first for intrinsic Vds,
// then possibly for extrinsic contact drops. Consume the correction once.
// revision.c checks that the model actually retained the promised drop.
_Thread_local double mirch_bsim4_direct_vds;
double DEVlimvds(double v, double old) {
    if (mirch_bsim4_direct_vds == 0) return v;
    double direct = mirch_bsim4_direct_vds;
    mirch_bsim4_direct_vds = 0;
    return direct;
}
double DEVpnjlim(double v, double old, double vt, double crit, int *check) {
    *check = 0;
    return v;
}

// Minimal setup services used by the external parameter checker.
bool cp_getvar(char *name, enum cp_types type, void *value, size_t size) { return false; }
void *tmalloc(size_t n) { return calloc(1, n); }
void txfree(const void *p) { free((void *)p); }
char *dup_string(const char *s, size_t n) {
    size_t len = strnlen(s, n);
    char *copy = malloc(len + 1);
    if (copy) {
        memcpy(copy, s, len);
        copy[len] = 0;
    }
    return copy;
}
char *tprintf(const char *fmt, ...) {
    va_list args;
    char *s;
    va_start(args, fmt);
    int n = vasprintf(&s, fmt, args);
    va_end(args);
    return n < 0 ? NULL : s;
}

// b4check advances its local head to NULL before wl_free on warnings.
static _Thread_local wordlist *warnings;
void wl_append_word(wordlist **first, wordlist **last, char *message) {
    if (!warnings) warnings = *first;
    wordlist *next = tmalloc(sizeof *next);
    next->wl_word = message;
    next->wl_prev = *last;
    (*last)->wl_next = next;
    *last = next;
}
void wl_free(wordlist *head) {
    if (!head) head = warnings;
    while (head) {
        wordlist *next = head->wl_next;
        free(head->wl_word);
        free(head);
        head = next;
    }
    warnings = NULL;
}

static const struct Revision *revision(int v) {
    switch (v) {
        case 45: return &mirch_bsim45;
        case 46: return &mirch_bsim46;
        case 47: return &mirch_bsim47;
        case 483: return &mirch_bsim483;
        default: return NULL;
    }
}

// Large process cards otherwise scan hundreds of revision-specific entries
// for every coefficient on every elaboration. Keep the first matching
// writable entry, including aliases, exactly as in a linear table walk.
enum { SLOTS = 2048 };
static unsigned hash(const char *s) {
    unsigned h = 2166136261u;
    while (*s) h = (h ^ (unsigned char)*s++) * 16777619u;
    return h & (SLOTS - 1);
}

static const IFparm *lookup(int v, int model, const struct Revision *r, const char *key) {
    const IFparm *table = model ? r->model : r->instance;
    int n = model ? *r->nmodel : *r->ninstance;
    if (!model || n >= SLOTS) {
        for (int k = 0; k < n; ++k)
            if ((table[k].dataType & IF_SET) && !strcmp(key, table[k].keyword)) return table+k;
        return NULL;
    }
    static _Thread_local struct Index {
        bool ready;
        unsigned short slot[SLOTS]; // table index + 1, 0 denotes empty
    } index[4];
    struct Index *t = &index[v == 483 ? 3 : v-45];
    if (!t->ready) {
        for (int k = 0; k < n; ++k) {
            if (!(table[k].dataType & IF_SET)) continue;
            unsigned j = hash(table[k].keyword);
            while (t->slot[j]) j = (j+1) & (SLOTS-1);
            t->slot[j] = k+1;
        }
        t->ready = true;
    }
    for (unsigned j = hash(key); t->slot[j]; j = (j+1) & (SLOTS-1)) {
        const IFparm *p = &table[t->slot[j]-1];
        if (!strcmp(key, p->keyword)) return p;
    }
    return NULL;
}

const char *mirch_bsim4_param(int v, int is_model, const char *key, double x, MirchBsim4Param *out) {
    const struct Revision *r = revision(v);
    if (!r || !isfinite(x)) return "expected a finite value and supported BSIM4 revision";
    const IFparm *p = lookup(v, is_model, r, key);
    if (!p) return "unknown or read-only parameter in this BSIM4 revision";
    int type = p->dataType & IF_VARTYPES;
    if (type != IF_REAL && type != IF_INTEGER) return "only numeric parameters supported";
    if (type == IF_INTEGER && (x != trunc(x) || x > INT_MAX || x < INT_MIN))
        return "expected an integer selector";
    *out = (MirchBsim4Param){p->id, type == IF_INTEGER, x};
    return NULL;
}

void mirch_bsim4_destroy(MirchBsim4 *d) {
    if (!d) return;
    if (d->model) d->rev->destroy(d->model);
    free(d->extra);
    free(d);
}

static MirchBsim4 *build(int noise, int v, int pmos, double w, double l, double temp_c,
                              const MirchBsim4Param *model, int nmodel,
                              const MirchBsim4Param *instance, int ninstance) {
    const struct Revision *r = revision(v);
    if (!r || (pmos != 0 && pmos != 1) || !(w > 0 && l > 0) ||
        !isfinite(w) || !isfinite(l) || !isfinite(temp_c) || temp_c <= -CONSTCtoK) return NULL;
    MirchBsim4 *d = calloc(1, r->size);
    if (!d) return NULL;
    d->rev = r;
    d->nodes = 4;
    CKTcircuit *ckt = &d->circuit;
    ckt->CKTtemp = temp_c + CONSTCtoK;
    ckt->CKTnomTemp = REFTEMP;
    ckt->CKTgmin = 1e-12;
    ckt->CKTrhsOld = d->v;
    ckt->CKTrhs = d->rhs;
    ckt->CKTmode = MODEDCTRANCURVE | MODEINITFLOAT;
    ckt->CKTomega = 1.0;

    // The parameter checker caches the last name in a process-global buffer.
    static atomic_flag lock = ATOMIC_FLAG_INIT;
    static unsigned long serial;
    while (atomic_flag_test_and_set(&lock)) {}
    snprintf(d->name, sizeof d->name, "m%020lu", ++serial);
    // b4set checks the front end's job list inside this setup lock.
    JOB job = {.JOBname = "Noise Analysis"};
    if (noise) no_jobs.jobs = &job;
    int failed = r->setup(d, pmos, w, l, model, nmodel, instance, ninstance);
    no_jobs.jobs = NULL;
    atomic_flag_clear(&lock);
    if (failed) {
        mirch_bsim4_destroy(d);
        return NULL;
    }
    return d;
}

MirchBsim4 *mirch_bsim4_build(int v, int pmos, double w, double l, double temp_c,
                              const MirchBsim4Param *model, int nmodel,
                              const MirchBsim4Param *instance, int ninstance) {
    return build(0, v, pmos, w, l, temp_c, model, nmodel, instance, ninstance);
}

MirchBsim4 *mirch_bsim4_build_noise(int v, int pmos, double w, double l, double temp_c,
                                    const MirchBsim4Param *model, int nmodel,
                                    const MirchBsim4Param *instance, int ninstance) {
    return build(1, v, pmos, w, l, temp_c, model, nmodel, instance, ninstance);
}

int mirch_bsim4_needs_noise_contacts(const MirchBsim4 *d) { return d->needs_contacts; }

MirchBsim4 *mirch_bsim4_create(int pmos, double w, double l, double temp_c,
                               double vth0, double u0) {
    MirchBsim4Param m[2];
    int n = 0;
    if (!isnan(vth0) && mirch_bsim4_param(483, 1, "vth0", vth0, &m[n++])) return NULL;
    if (!isnan(u0) && (!(u0 > 0 && u0 <= 1) ||
                       mirch_bsim4_param(483, 1, "u0", u0, &m[n++]))) return NULL;
    return mirch_bsim4_build(483, pmos, w, l, temp_c, m, n, NULL, 0);
}

void mirch_bsim4_reserve(MirchBsim4 *d, unsigned instances) {
    if (!d || d->extra || instances < HISTORY) return;
    // Avoid thrashing across a chain of identical cells. Each probe still
    // compares at most HISTORY exact keys. Bound the per-card allocation.
    unsigned sets = 2;
    while (sets < instances && sets < 16) sets *= 2;
    d->extra = calloc(sets-1, sizeof *d->extra);
    if (!d->extra) return;
    d->mask = sets-1;
    for (unsigned j = 0; j < d->mask; ++j)
        for (int k = 0; k < HISTORY; ++k)
            memcpy(d->extra[j].recent[k].columns, d->first.recent[k].columns,
                   sizeof d->first.recent[k].columns);
}

const char *mirch_bsim4_version(const MirchBsim4 *d) { return d->rev->version; }
int mirch_bsim4_gate_current(const MirchBsim4 *d) { return d->gate_current; }
int mirch_bsim4_nodes(const MirchBsim4 *d) { return d->nodes; }
const char *mirch_bsim4_suffix(const MirchBsim4 *d, int index) {
    return index >= 4 && index < d->nodes ? d->suffix[index + 1] : NULL;
}

static const MirchBsim4Eval *load_cached(MirchBsim4 *d, const double *v, MirchBsim4Point *out) {
    if (!d) return NULL;
    const int n = d->nodes;
    // The handle fixes the entire card, geometry and temperature. Reuse
    // requires bitwise equality of every terminal including internal nodes.
    uint64_t hash = 0;
    for (int k = 0; k < n; ++k) {
        if (!isfinite(v[k])) return NULL;
        uint64_t bits;
        memcpy(&bits, v+k, sizeof bits);
        hash = (hash ^ bits) * UINT64_C(0x9e3779b97f4a7c15);
    }
    unsigned set = (hash >> 60) & d->mask;
    struct Cache *cache = set ? &d->extra[set-1] : &d->first;
    for (unsigned k = 0; k < cache->count; ++k)
        if (!memcmp(cache->recent[k].v, v, n * sizeof(double))) {
            if (out) *out = cache->points[k];
            return &cache->recent[k];
        }
    memcpy(d->v + 1, v, n * sizeof(double));
    unsigned slot = cache->count;
    if (slot == HISTORY) {
        // Round-robin thrashes on a cyclic HISTORY+1 sweep.
        cache->sequence = 1664525u * cache->sequence + 1013904223u;
        slot = (cache->sequence >> 16) % HISTORY;
    }
    MirchBsim4Eval *e = &cache->recent[slot];
    e->v[0] = NAN; // a failed trial must never leave a valid cache key
    memset(d->matrix, 0, sizeof d->matrix);
    memset(d->rhs, 0, sizeof d->rhs);
    // A shared handle can be left at a different bias on a cache hit.
    // Keep the model readout in the same slot as its terminal stamp.
    d->direct = 0;
    if (d->rev->load(d, e, &cache->points[slot])) return NULL;
    // Sweep mode stores the full charges and stamps a static Norton model.
    for (int j = 0; j < n; ++j) {
        double current = -d->rhs[j+1];
        for (int k = 0; k < n; ++k) {
            e->g[j][k] = d->matrix[j+1][k+1][0];
            if (!isfinite(e->g[j][k])) return NULL;
            // Each QS BSIM4 equation depends on voltage differences,
            // including the gmin junctions. Use the row voltage as the
            // reference. Otherwise a 0.1 ohm contact at 1.4 V subtracts
            // two rounded 14 A products to recover a much smaller current.
            current += e->g[j][k] * (v[k] - v[j]);
        }
        if (!isfinite(current)) return NULL;
        if (!(d->direct & (1u << j))) e->i[j] = current;
        if (!isfinite(e->i[j]) || !isfinite(e->q[j])) return NULL;
    }
    // For a QS device the imaginary admittance at 1 rad/s is exactly dQ/dV.
    memset(d->matrix, 0, sizeof d->matrix);
    if (d->rev->ac(d->model, &d->circuit)) return NULL;
    for (int j = 0; j < n; ++j)
        for (int k = 0; k < n; ++k) {
            e->c[j][k] = d->matrix[j+1][k+1][1];
            if (!isfinite(e->c[j][k])) return NULL;
        }
    memcpy(e->v, v, n * sizeof(double));
    if (cache->count < HISTORY) ++cache->count;
    if (out) *out = cache->points[slot];
    return e;
}

const MirchBsim4Eval *mirch_bsim4_load(MirchBsim4 *d, const double *v) {
    return load_cached(d, v, NULL);
}

int mirch_bsim4_point(MirchBsim4 *d, const double *v, MirchBsim4Point *out) {
    if (!out || !load_cached(d, v, out)) return 1;
    return !(isfinite(out->vth) && isfinite(out->vdsat) && isfinite(out->vds));
}

int mirch_bsim4_eval(MirchBsim4 *d, const double v[4], double i[4],
                     double q[4], double g[4][4], double c[4][4]) {
    if (!d || d->nodes != 4) return 1;
    const MirchBsim4Eval *e = mirch_bsim4_load(d, v);
    if (!e) return 1;
    for (int j = 0; j < 4; ++j) {
        i[j] = e->i[j];
        q[j] = e->q[j];
        memcpy(g[j], e->g[j], sizeof g[j]);
        memcpy(c[j], e->c[j], sizeof c[j]);
    }
    return 0;
}

// N_OPEN and integration are left to Mirch. The model is called only
// with N_CALC, N_DENS, delFreq=0 and a per-source summary buffer.
void *trealloc(const void *p, size_t n) { return realloc((void *)p, n); }
double Nintegrate(double density, double log_density, double previous, Ndata *data) { return NAN; }

static MirchBsim4Source *capture(CKTcircuit *ckt, double *density, int p, int n) {
    static const char *names[MIRCH_BSIM_NOISE_MAX] = {
        "rd", "rs", "rg", "rbps", "rbpd", "rbpb", "rbsb", "rbdb",
        "id", "1overf", "igs", "igd", "igb", "corl"
    };
    MirchBsim4 *d = (MirchBsim4 *)ckt;
    if (!d->first_density) d->first_density = density;
    int slot = (int)(density - d->first_density);
    MirchBsim4Source *source = &d->capture[slot];
    *source = (MirchBsim4Source){.name=names[slot], .p=p-1, .n=n-1};
    return source;
}

void NevalSrc(double *density, double *ln_density, CKTcircuit *ckt, int type,
              int p, int n, double param) {
    capture(ckt, density, p, n);
    // Set transfer gain to unity. For N_GAIN the model multiplies this
    // by its own flicker law before returning the density summary.
    switch (type) {
    case THERMNOISE: *density = 4 * CONSTboltz * ckt->CKTtemp * param; break;
    case SHOTNOISE: *density = 2 * CHARGE * fabs(param); break;
    case N_GAIN: *density = 1; break;
    default: *density = NAN;
    }
    if (ln_density) *ln_density = log(fmax(*density, N_MINLOG));
}

void NevalSrc2(double *density, double *ln_density, CKTcircuit *ckt, int type,
               int p, int n, double g1, int p2, int n2, double g2, double phase) {
    MirchBsim4Source *s = capture(ckt, density, p, n);
    s->pair = 1;
    s->p2 = p2-1;
    s->n2 = n2-1;
    s->g1 = g1;
    s->g2 = g2;
    s->phase = phase;
    *density = type == THERMNOISE ? 4 * CONSTboltz * ckt->CKTtemp : NAN;
    *ln_density = log(fmax(*density, N_MINLOG));
}

int mirch_bsim4_noise(MirchBsim4 *d, const double *v, double hz,
                      MirchBsim4Source sources[MIRCH_BSIM_NOISE_MAX]) {
    if (!d || !v || !sources || d->needs_contacts || !(hz > 0 && isfinite(hz))) return 1;
    // A cache hit would return the correct charges and slopes but leave
    // the evaluator's internal noise variables at a different bias.
    MirchBsim4Eval scratch;
    MirchBsim4Point point;
    for (int i = 0; i < d->nodes; ++i) if (!isfinite(v[i])) return 1;
    memcpy(d->v + 1, v, d->nodes * sizeof(double));
    memset(d->matrix, 0, sizeof d->matrix);
    memset(d->rhs, 0, sizeof d->rhs);
    if (d->rev->load(d, &scratch, &point)) return 1;

    memset(sources, 0, sizeof(*sources) * MIRCH_BSIM_NOISE_MAX);
    double result[MIRCH_BSIM_NOISE_MAX + 1], total = 0;
    Ndata data = {.freq=hz, .prtSummary=1, .outpVector=result};
    NOISEAN job = {.NstartFreq=hz};
    d->circuit.CKTcurJob = (JOB *)&job;
    d->capture = sources;
    d->first_density = NULL;
    int error = d->rev->noise(N_DENS, N_CALC, d->model, &d->circuit, &data, &total);
    d->capture = NULL;
    d->first_density = NULL;
    d->circuit.CKTcurJob = NULL;
    if (error || data.outNumber != d->rev->sources + 1) return 1;
    for (int i = 0; i < d->rev->sources; ++i) {
        MirchBsim4Source *s = sources + i;
        s->psd = result[i];
        if (!s->name && s->psd != 0) return 1;
        if (!(isfinite(s->psd) && s->psd >= 0 && isfinite(s->g1) && s->g1 >= 0 &&
              isfinite(s->g2) && s->g2 >= 0 && isfinite(s->phase))) return 1;
    }
    return 0;
}
