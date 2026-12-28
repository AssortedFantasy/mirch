#ifndef MIRCH_BSIM4_H
#define MIRCH_BSIM4_H

#ifdef __cplusplus
extern "C" {
#endif

typedef struct MirchBsim4 MirchBsim4;

// Node order is D, G, S, B followed by up to seven private voltage nodes.
enum { MIRCH_BSIM_MAX = 11 };
typedef struct {
    // Bit k is set if setup allocated row j, column k in the device matrix.
    unsigned columns[MIRCH_BSIM_MAX];
    double v[MIRCH_BSIM_MAX], i[MIRCH_BSIM_MAX], q[MIRCH_BSIM_MAX];
    double g[MIRCH_BSIM_MAX][MIRCH_BSIM_MAX], c[MIRCH_BSIM_MAX][MIRCH_BSIM_MAX];
} MirchBsim4Eval;
typedef struct { int id, integer; double value; } MirchBsim4Param;
// Intrinsic volts in the model's n-channel convention. Negative Vds
// indicates reversed operation. Vth and Vdsat use the active source end.
typedef struct { double vth, vdsat, vds; } MirchBsim4Point;

// Resolve a numeric key via the selected revision's own parameter table.
// The returned pointer is NULL on success, otherwise a diagnostic.
const char *mirch_bsim4_param(int revision, int is_model, const char *name,
                              double value, MirchBsim4Param *out);
MirchBsim4 *mirch_bsim4_build(int revision, int pmos, double w, double l, double temp_c,
                              const MirchBsim4Param *model, int nmodel,
                              const MirchBsim4Param *instance, int ninstance);
// tnoiMod=1 can add private contacts for noise analysis only. Rebuild
// with these contacts before solving the noise operating point.
int mirch_bsim4_needs_noise_contacts(const MirchBsim4 *device);
MirchBsim4 *mirch_bsim4_build_noise(int revision, int pmos, double w, double l, double temp_c,
                                    const MirchBsim4Param *model, int nmodel,
                                    const MirchBsim4Param *instance, int ninstance);

// One unit-transfer source per evaluator slot, excluding the reported
// total. A missing name indicates an inactive slot. Endpoints are zero
// based as in load(). For a correlated pair multiply the two transfers
// by sqrt(g1) and sqrt(g2)*exp(i*phase) before squaring their sum.
enum { MIRCH_BSIM_NOISE_MAX = 14 };
typedef struct {
    const char *name;
    int p, n, pair, p2, n2;
    double psd, g1, g2, phase;
} MirchBsim4Source;
int mirch_bsim4_noise(MirchBsim4 *device, const double *bias, double hz,
                      MirchBsim4Source sources[MIRCH_BSIM_NOISE_MAX]);

// Optional performance hint, called once after setup and before evaluation.
void mirch_bsim4_reserve(MirchBsim4 *device, unsigned instances);
const char *mirch_bsim4_version(const MirchBsim4 *device);
// True when the selected evaluator enables DC gate tunneling paths.
int mirch_bsim4_gate_current(const MirchBsim4 *device);
int mirch_bsim4_nodes(const MirchBsim4 *device);
const char *mirch_bsim4_suffix(const MirchBsim4 *device, int index);
const MirchBsim4Eval *mirch_bsim4_load(MirchBsim4 *device, const double *bias);

// Same bias vector as load, including private nodes. Zero on success.
int mirch_bsim4_point(MirchBsim4 *device, const double *bias, MirchBsim4Point *out);

// Convenience interface for four-terminal BSIM4 4.8.3, SI units except temperature in degrees Celsius.
// NAN requests the model default for either vth0 or u0. NULL indicates failure.
MirchBsim4 *mirch_bsim4_create(int pmos, double w, double l, double temp_c,
                               double vth0, double u0);
void mirch_bsim4_destroy(MirchBsim4 *device);

// Order D, G, S, B. Currents flow into terminals, q includes junction and
// overlap charges. g[r][k] = di_r/dv_k, c[r][k] = dq_r/dv_k. Zero on success.
// Each handle has scratch storage and must only be used by one thread at once.
int mirch_bsim4_eval(MirchBsim4 *device, const double v[4], double i[4],
                     double q[4], double g[4][4], double c[4][4]);

#ifdef __cplusplus
}
#endif
#endif
