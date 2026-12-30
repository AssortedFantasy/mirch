// Exercise every KCL row including each private body, gate and contact node.
#include "bsim4.h"
#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int rev, pmos, reverse, rg, rd, rb;
static MirchBsim4Param parameter(int model, const char *key, double x) {
    MirchBsim4Param p;
    const char *err = mirch_bsim4_param(rev, model, key, x, &p);
    if (err) {
        fprintf(stderr, "%d %s %s\n", rev, key, err);
        exit(1);
    }
    return p;
}

static void fail(const char *label, int j, int k, double got, double expected) {
    fprintf(stderr, "BSIM %d p=%d reverse=%d rg=%d rd=%d rb=%d %s[%d,%d] got %.17g expected %.17g\n",
            rev, pmos, reverse, rg, rd, rb, label, j, k, got, expected);
    exit(1);
}

static MirchBsim4Eval eval(MirchBsim4 *model, double *v) {
    const MirchBsim4Eval *e = mirch_bsim4_load(model, v);
    if (!e) fail("invalid bias", 0, 0, v[0], v[1]);
    return *e;
}

// Exact binary biases let us shift every node without perturbing any
// difference. Every row, including the private contact rows, is floating.
static void shift_test(MirchBsim4 *model, const double *v, int n) {
    double a[MIRCH_BSIM_MAX], b[MIRCH_BSIM_MAX];
    for (int j = 0; j < n; ++j) {
        a[j] = round(v[j]*4096)/4096;
        b[j] = 1024 + a[j];
    }
    MirchBsim4Eval lo = eval(model, a), hi = eval(model, b);
    for (int j = 0; j < n; ++j) {
        if (hi.i[j] != lo.i[j]) fail("common-mode current", j, 0, hi.i[j], lo.i[j]);
        if (hi.q[j] != lo.q[j]) fail("common-mode charge", j, 0, hi.q[j], lo.q[j]);
        double g = 0, gs = 0, c = 0, cs = 0;
        for (int k = 0; k < n; ++k) {
            g += lo.g[j][k];
            gs += fabs(lo.g[j][k]);
            c += lo.c[j][k];
            cs += fabs(lo.c[j][k]);
        }
        if (fabs(g) > 16*DBL_EPSILON*gs) fail("common-mode dI", j, 0, g, 0);
        if (fabs(c) > 16*DBL_EPSILON*cs) fail("common-mode dQ", j, 0, c, 0);
    }
}

static void check(MirchBsim4 *model, double *v, int n, int body, int source) {
    const MirchBsim4Eval base = eval(model, v);
    double i = 0, q = 0, scale = 0;
    for (int j = 0; j < n; ++j) {
        i += base.i[j];
        q += base.q[j];
        // The rb=2 network can have 1 kS edges between nearby voltages.
        for (int k = 0; k < n; ++k) scale += fabs(base.g[j][k] * v[k]);
    }
    if (fabs(i) > 1e-15 + 4*DBL_EPSILON*scale) fail("KCL", 0, 0, i, 0);
    if (fabs(q) > 1e-28) fail("charge", 0, 0, q, 0);
    for (int k = 0; k < n; ++k) {
        const double old = v[k], h = 1e-5;
        v[k] = old+h;
        const MirchBsim4Eval plus = eval(model, v);
        v[k] = old-h;
        const MirchBsim4Eval minus = eval(model, v);
        v[k] = old;
        // 4.5's body-bias linearization differs from its centered slope,
        // including the source column by conservation. Replay body-slope.cir.
        int legacy = rev == 45 && (k == body || k == source);
        for (int j = 0; j < n; ++j) {
            if (!(base.columns[j] & (1u << k)) && (base.g[j][k] || base.c[j][k]))
                fail("missing structural entry", j, k, 0, 1);
            double g = (plus.i[j] - minus.i[j])/(2*h);
            double c = (plus.q[j] - minus.q[j])/(2*h);
            if (fabs(g-base.g[j][k]) > 3e-11 + (legacy ? 1.1e-4 : 1e-5)*fabs(g))
                fail("dI/dV", j, k, base.g[j][k], g);
            if (fabs(c-base.c[j][k]) > 1e-22 + (legacy ? 2.5e-3 : 1e-5)*fabs(c))
                fail("dQ/dV", j, k, base.c[j][k], c);
        }
    }
    const MirchBsim4Eval again = eval(model, v);
    if (memcmp(&base, &again, sizeof base)) fail("bias history", 0, 0, 0, 1);
}

static void tiny_drop(MirchBsim4 *d, double *v, int j, int k, double perimeter) {
    MirchBsim4Eval e = eval(d, v);
    // A distant electrode cannot alter this isolated junction.
    // At zero perimeter 4.5 has distinct one-sided capacitances.
    double saved = v[2-k];
    v[2-k] = v[k];
    MirchBsim4Eval local = eval(d, v);
    v[2-k] = saved;
    if (e.c[j][j] != local.c[j][j])
        fail("isolated junction slope", j, k, e.c[j][j], local.c[j][j]);
    // C(0) = area * 0.5 mF/m² + perimeter * 0.5 nF/m for these
    // cards. At zero perimeter the 4.5 reverse branch keeps just
    // the 1 µm gate sidewall. Predict Q independently of acLoad.
    double drop = v[j] - v[k];
    if (perimeter == 0 && (pmos ? drop > 0 : drop < 0)) perimeter = 1e-6;
    double c0 = 5e-4 * (k == 0 ? 1e-13 : 2e-13) + 5e-10 * perimeter;
    if (fabs(e.c[j][j] - c0) > 1e-12*c0)
        fail("zero-bias capacitance", j, k, e.c[j][j], c0);
    double limit = c0 * drop;
    if (!limit || fabs(e.q[j] - limit) > 1e-12*fabs(limit))
        fail("zero-bias charge", j, k, e.q[j], limit);
}

// At each junction keep its contact at zero while the opposite end
// is far away. Reconstructing Vdbd as Vdbs - Vds (or Vsbs after
// reversal) can erase a forward drop, even with a precise C(V) law.
static void tiny_junctions(int zero_perimeter) {
    MirchBsim4Param model[] = {parameter(1, "rbodymod", 1), parameter(1, "permod", 1)};
    MirchBsim4Param inst[] = {
        parameter(0, "ad", 1e-13), parameter(0, "as", 2e-13),
        parameter(0, "pd", zero_perimeter ? 0 : 2.4e-6),
        parameter(0, "ps", zero_perimeter ? 0 : 2.8e-6),
    };
    MirchBsim4 *d = mirch_bsim4_build(rev, pmos, 1e-6, 180e-9, 25, model, 2, inst, 4);
    if (!d || mirch_bsim4_nodes(d) != 7) fail("junction setup", 0, 0, 0, 1);
    int sign = pmos ? -1 : 1;
    for (int j = 4; j < 7; ++j) {
        const char *suffix = mirch_bsim4_suffix(d, j);
        int k = !strcmp(suffix, "dbody") ? 0 : !strcmp(suffix, "sbody") ? 2 : -1;
        if (k == -1) continue;
        double v[MIRCH_BSIM_MAX] = {0, sign, 0.1, 0};
        double perimeter = k == 0 ? inst[2].value : inst[3].value;
        v[j] = v[k] - sign * 1e-14;
        tiny_drop(d, v, j, k, perimeter);
        v[k] = 0;
        v[2-k] = sign * (k == 0 ? 0.5 : -0.5);
        const double drops[] = {-1e-14, 1e-14, -0x1p-57, 0x1p-57};
        for (unsigned t = 0; t < sizeof drops/sizeof *drops; ++t) {
            v[j] = sign * drops[t];
            tiny_drop(d, v, j, k, perimeter);
        }
    }
    mirch_bsim4_destroy(d);
}

// With no body network, both junctions share the bulk charge with the
// channel. Vary only one area to isolate the corresponding increment.
// At 10 fV, Q = Cj(0) * V to 14 digits, but Qbulk can be much larger.
static void shared_junctions(void) {
    MirchBsim4Param inst[] = {parameter(0, "ad", 0), parameter(0, "as", 0)};
    MirchBsim4 *base = mirch_bsim4_build(rev, pmos, 1e-6, 180e-9, 25, NULL, 0, inst, 2);
    if (!base || mirch_bsim4_nodes(base) != 4) fail("shared setup", 0, 0, 0, 1);
    for (int k = 0; k <= 2; k += 2) {
        inst[k/2].value = 1e-12;
        MirchBsim4 *extra = mirch_bsim4_build(rev, pmos, 1e-6, 180e-9, 25, NULL, 0, inst, 2);
        inst[k/2].value = 0;
        if (!extra || mirch_bsim4_nodes(extra) != 4) fail("extra setup", 0, k, 0, 1);
        for (int s = -1; s <= 1; s += 2) {
            double v[4] = {0};
            v[k] = s * 1e-14;
            MirchBsim4Eval a = eval(base, v), b = eval(extra, v);
            double expected = 5e-4 * 1e-12 * v[k];
            for (int j = 0; j < 4; ++j) {
                double dq = b.q[j] - a.q[j];
                double goal = j == k ? expected : j == 3 ? -expected : 0;
                double tol = 1e-12*fabs(expected) + 8*DBL_EPSILON*fabs(a.q[j]);
                if (fabs(dq-goal) > tol) fail("shared junction", j, k, dq, goal);
            }
        }
        mirch_bsim4_destroy(extra);
    }
    mirch_bsim4_destroy(base);
}

// Keep the external drain at zero. Only the internal contact moves.
// A gate at 1 V erases this difference in Vgs - (Vgs - Vds).
// Compare both orientations at 7 aV with the same side at 58 pV.
static void tiny_vds(MirchBsim4 *d, int n, int drain) {
    double v[MIRCH_BSIM_MAX] = {0};
    int sign = pmos ? -1 : 1;
    v[1] = sign;
    for (int k = 4; k < n; ++k)
        if (strstr(mirch_bsim4_suffix(d,k), "gate")) v[k] = sign;
    int side = reverse ? -1 : 1;
    v[drain] = side * sign * 0x1p-57;
    const MirchBsim4Eval tiny = eval(d, v);
    MirchBsim4Point point = {0};
    if (mirch_bsim4_point(d, v, &point) || point.vds != side * 0x1p-57)
        fail("tiny intrinsic Vds", drain, 0, point.vds, side * 0x1p-57);
    // Also test a Vds only partly lost in the subtraction.
    v[drain] = side * sign * 0x1.8p-53;
    if (mirch_bsim4_point(d, v, &point) || point.vds != side * 0x1.8p-53)
        fail("rounded intrinsic Vds", drain, 0, point.vds, side * 0x1.8p-53);
    v[drain] = side * sign * 0x1p-34;
    const MirchBsim4Eval resolved = eval(d, v);
    for (int j = 0; j < n; ++j) {
        if (fabs(tiny.c[j][drain]-resolved.c[j][drain]) > 1e-23)
            fail("one-sided dQ/dV", j, drain, tiny.c[j][drain], resolved.c[j][drain]);
    }
    // A subsequent zero must retain the exact equilibrium convention.
    v[drain] = 0;
    if (mirch_bsim4_point(d,v,&point) || point.vds != 0)
        fail("zero after reversal", drain, 0, point.vds, 0);
}

static void exercise(void) {
    MirchBsim4Param model[] = {
        parameter(1, "rgatemod", rg), parameter(1, "rbodymod", rb),
        parameter(1, "rdsmod", rd), parameter(1, "rsh", 17),
        parameter(1, "rshg", 8), parameter(1, "vth0", pmos ? -0.44 : 0.44),
        parameter(1, "tnom", 30), parameter(1, "u0", 0.06),
    };
    MirchBsim4Param inst[] = {
        parameter(0, "nrd", 2), parameter(0, "nrs", 1),
        parameter(0, "ad", 1e-13), parameter(0, "as", 2e-13),
        parameter(0, "pd", 2.4e-6), parameter(0, "ps", 2.8e-6),
        parameter(0, "nf", 2), parameter(0, "m", 2.5),
    };
    MirchBsim4 *d = mirch_bsim4_build(rev, pmos, 2e-6, 180e-9, pmos ? 125 : 25,
                                      model, sizeof model/sizeof *model,
                                      inst, sizeof inst/sizeof *inst);
    if (!d) fail("setup", 0, 0, 0, 1);
    if (reverse) mirch_bsim4_reserve(d, 8);
    int n = mirch_bsim4_nodes(d), want = 6 + (rg > 0) + (rg == 3) + 3*(rb > 0);
    if (n != want) fail("terminal count", 0, 0, n, want);
    double v[MIRCH_BSIM_MAX] = {reverse ? 0.1 : 0.8, 1.0, reverse ? 0.8 : 0.1, -0.05};
    int body = 3, source = -1;
    for (int k = 4; k < n; ++k) {
        const char *s = mirch_bsim4_suffix(d, k);
        if (!strcmp(s, "body")) body = k;
        if (!strcmp(s, reverse ? "drain" : "source")) source = k;
        if (!strcmp(s, "drain")) v[k] = v[0] - 0.01;
        else if (!strcmp(s, "source")) v[k] = v[2] + 0.02;
        else if (!strcmp(s, "gate")) v[k] = v[1] - 0.004;
        else if (!strcmp(s, "midgate")) v[k] = v[1] - 0.001;
        else if (strstr(s, "body")) v[k] = v[3] + k*0.001;
        else fail("unexpected node", 0, k, 0, 1);
    }
    if (pmos)
        for (int k = 0; k < n; ++k) v[k] = 1.2 - v[k];
    // Interleave two drain biases on a shared handle. The intrinsic
    // readout must track the exact cached stamp, including on reversal.
    int drain = 0;
    for (int k = 4; k < n; ++k)
        if (!strcmp(mirch_bsim4_suffix(d,k), "drain")) drain = k;
    double save = v[drain];
    MirchBsim4Point one, two, again;
    if (mirch_bsim4_point(d,v,&one) || !(one.vth > 0 && one.vdsat > 0))
        fail("intrinsic point", 0, 0, 0, 1);
    double expected = reverse ? -0.73 : 0.67;
    if (fabs(one.vds-expected) > 1e-14) fail("intrinsic Vds", 0, 0, one.vds, expected);
    v[drain] += 0.05;
    if (mirch_bsim4_point(d,v,&two) || one.vds == two.vds)
        fail("second point", 0, 0, 0, 1);
    v[drain] = save;
    if (mirch_bsim4_point(d,v,&again) || one.vth != again.vth ||
        one.vdsat != again.vdsat || one.vds != again.vds)
        fail("cached point", 0, 0, 0, 1);
    shift_test(d, v, n);
    check(d, v, n, body, source);
    tiny_vds(d, n, drain);
    mirch_bsim4_destroy(d);
}

// Frozen points around the final body voltage in body-fold.cir. Perturb
// Vbody by 1 mV and solve for Vdrain and Vsource at constant charge,
// translating each junction's second electrode with its first. Verify
// the resulting minimum directly from Q without the transient solver.
static void body_fold(void) {
    rev = 483;
    pmos = 1;
    MirchBsim4Param model[] = {
        parameter(1, "vth0", -.391), parameter(1, "u0", .0258),
        parameter(1, "rbodymod", 1), parameter(1, "rdsmod", 1),
        parameter(1, "rsh", 5), parameter(1, "rshg", 2),
    };
    MirchBsim4Param inst[] = {parameter(0, "nrd", 1), parameter(0, "nrs", 1)};
    MirchBsim4 *d = mirch_bsim4_build(rev, pmos, 1e-6, 5e-7, 27, model, 6, inst, 2);
    if (!d || mirch_bsim4_nodes(d) != 9) fail("fold setup", 0, 0, 0, 1);
    // Private order in 4.8.3 is drain, source, dbody, body, sbody.
    double v[9] = {3.94, 3.875047822803587e-5, 4.18, 3.3,
                   3.9408311238605194, 4.185615049830056, 3.30042367420002,
                   3.4176919304206157, 3.3135865104416027};
    MirchBsim4Eval base = eval(d, v);
    // Eliminate the other four private rates. The local left-null
    // direction still sees a resolved positive KCL current.
    const double w[9] = {0, 0, 0, 0, .9680225204131622, -.9704690460722573,
                         .9680225204131622, 1, -.9704690460722574};
    double flow = 0;
    for (int j = 4; j < 9; ++j) flow += w[j]*(base.i[j] + base.c[j][1]*2e9);
    if (!(flow > .005 && flow < .006)) fail("fold current", 7, 0, flow, .00573);
    for (int k = 4; k < 9; ++k) {
        double c = 0;
        for (int j = 4; j < 9; ++j) c += w[j]*base.c[j][k];
        if (fabs(c) > 1e-21) fail("fold slope", 7, k, c, 0);
    }
    double vd[] = {3.9408745426170793, 3.940788657286998};
    double vs[] = {4.185449870324873, 4.185781569494132};
    for (int k = 0; k < 2; ++k) {
        v[6] += vd[k] - v[4];
        v[8] += vs[k] - v[5];
        v[4] = vd[k];
        v[5] = vs[k];
        v[7] = base.v[7] + (k ? .001 : -.001);
        MirchBsim4Eval point = eval(d, v);
        for (int j = 4; j < 9; ++j) {
            double dq = point.q[j] - base.q[j];
            if (j == 7 ? !(dq > 3e-21 && dq < 4e-21) : fabs(dq) > 1e-27)
                fail("fold charge", j, k, dq, j == 7 ? 3.4e-21 : 0);
        }
    }
    mirch_bsim4_destroy(d);
}

// In weak inversion one voltage bit can change gate current by nA.
// Hold every terminal fixed and sum all independent currents. KCL
// should scale with those currents, even at an enormous dI/dV.
static void gate_partition(int loaded) {
    double sign = pmos ? -1 : 1;
    double raw[] = {.7296563676294574, 1.1396058860485445, .72967156574937519};
    if (loaded) {
        // Scan log(|Vds|) at |Vg|=1.2 V. The peak shifts slightly with
        // rdsmod. Hold intrinsic biases while moving the outer contacts.
        raw[0] = sign*.73;
        raw[1] = sign*1.2;
        raw[2] = sign*(rd ? .73011892353469832 : .73011891235641146);
    }
    for (rg = 0; rg <= 3; ++rg) for (reverse = 0; reverse <= 1; ++reverse) {
        MirchBsim4Param card[] = {
            parameter(1, "vth0", sign*.35), parameter(1, "u0", .045),
            parameter(1, "toxm", 2.5e-9), parameter(1, "igcmod", 1),
            parameter(1, "rgatemod", rg), parameter(1, "rshg", 10),
            parameter(1, "rsh", loaded || rg ? 17 : 0), parameter(1, "igbmod", loaded),
            parameter(1, "rbodymod", rb), parameter(1, "rdsmod", rd),
        };
        MirchBsim4Param pins[] = {parameter(0, "nrd", 1), parameter(0, "nrs", 1),
                                 parameter(0, "m", 3), parameter(0, "nf", 2)};
        MirchBsim4 *d = mirch_bsim4_build(rev, pmos, 120e-6, 180e-9, 27,
                                         card, sizeof card/sizeof *card, pins, loaded ? 4 : rg ? 2 : 0);
        if (!d) fail("partition setup", 0, 0, 0, 1);
        double v[MIRCH_BSIM_MAX] = {raw[reverse ? 0 : 2], raw[1], raw[reverse ? 2 : 0]};
        int n = mirch_bsim4_nodes(d), gate = 1, low = reverse ? 0 : 2;
        for (int k = 4; k < n; ++k) {
            const char *s = mirch_bsim4_suffix(d,k);
            if (strstr(s,"body")) continue;
            int pin = !strcmp(s,"drain") ? 0 : !strcmp(s,"source") ? 2 : 1;
            v[k] = v[pin];
            if (loaded && !strcmp(s,"midgate")) v[k] -= .01;
            if (!strcmp(s,"gate")) gate = k;
            if (pin == (reverse ? 0 : 2)) low = k;
        }
        if (loaded) {
            v[0] += .004;
            if (rg) v[1] += .005;
            v[2] -= .001;
        } else if (rg) {
            v[0] += .001;
            v[1] -= .001;
            v[2] -= .002;
        }
        for (int step = 0; step < 2; ++step) {
            MirchBsim4Eval a = eval(d,v);
            double limit = loaded ? 1e6 : 1e8;
            if (fabs(a.g[gate][low]) < limit) fail("partition slope", gate, low, a.g[gate][low], limit);
            double sum = 0, norm = 0;
            for (int j = 0; j < n; ++j) {
                sum += a.i[j];
                norm += fabs(a.i[j]);
            }
            if (fabs(sum) > 1e-15 + 32*DBL_EPSILON*norm) fail("partition KCL", gate, low, sum, 0);
            v[low] = nextafter(v[low],1.);
        }
        mirch_bsim4_destroy(d);
    }
}

int main(void) {
    rev = 483;
    for (int loaded = 0; loaded <= 1; ++loaded)
        for (pmos = 0; pmos <= loaded; ++pmos)
            for (rd = 0; rd <= loaded; ++rd)
                for (rb = 0; rb <= loaded; ++rb) gate_partition(loaded);
    body_fold();
    const int revisions[] = {45, 46, 47, 483};
    for (size_t r = 0; r < sizeof revisions/sizeof *revisions; ++r) {
        rev = revisions[r];
        for (int i = 0; i < 4; ++i) {
            MirchBsim4Param model[] = {parameter(1, "igcmod", i & 1),
                                       parameter(1, "igbmod", i >> 1)};
            MirchBsim4 *d = mirch_bsim4_build(rev, 0, 1e-6, 180e-9, 25,
                                              model, 2, NULL, 0);
            if (!d || mirch_bsim4_gate_current(d) != (i != 0))
                fail("gate path", 0, 0, -1, i != 0);
            shift_test(d, (double[]){0.8, 1.0, 0.1, -0.05}, 4);
            mirch_bsim4_destroy(d);
        }
        for (pmos = 0; pmos <= 1; ++pmos) {
            shared_junctions();
            tiny_junctions(0);
            if (rev == 45) tiny_junctions(1);
            for (reverse = 0; reverse <= 1; ++reverse)
                for (rg = 0; rg <= 3; ++rg)
                    for (rb = 0; rb <= 2; ++rb)
                        for (rd = 0; rd <= 1; ++rd) exercise();
        }
    }
    return 0;
}
