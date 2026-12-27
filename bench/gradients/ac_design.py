"""End-to-end AC adjoint benchmarks for analog CAD scripts.

1. --size: Moving-crossover UGF and phase-margin implicit differentiation,
   fixed-frequency vs moving-crossover sign-reversal check, edge-case checks
   (disappearance, multiple crossings, near-grazing unity), closed-loop
   two-stage CMOS op-amp sizing directly on moving UGF >= 25 MHz,
   PM(UGF) >= 70 deg, A0(1 kHz) >= 70 dB, Isup <= 320 uA, followed by an
   unseen-change robustness challenge (load, extracted parasitics, corners)
   and a bounded search with tighter specifications.
2. --sweep: 101-point nonlinear Bode sensitivity sweep comparing cold
   per-frequency solves against --stream --reuse (reusing DC bias and DC
   adjoint factorization), including bias-edit, undo, and topology-change
   invalidation checks.
3. --race: End-to-end wall-time, memory and accuracy comparison of AC adjoint
   sensitivity against streaming centered differences on scalable nonlinear
   biased CMOS amplifier chains (5, 20, 80 stages; 30, 120, 480 parameters).
"""
import argparse
import json
import math
from pathlib import Path
import random
import resource
import statistics
import subprocess
import sys
import tempfile
import time

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_MIRCH = str(ROOT / "out/mirch")


# Open-loop two-stage Miller-compensated CMOS op-amp using ideal large L/C
# DC feedback loop so DC biases the output near 0.9 V while AC above 10 Hz
# is purely open-loop.
OPAMP_CIR = """* Two-stage Miller-compensated CMOS op-amp with DC-only feedback loop.
Vdd rail 0 1.8
Vref ref 0 0.9
Vin in ref 0 ac 1
* DC-only bias loop (breaks cleanly below 10 Hz):
Lfb out fb 1000
Cfb fb ref 10u
Rbias rail bias 90k
Mref bias bias 0 0 n w=4u l=500n
Mtail tail bias 0 0 n w=8u l=500n
Mminus left fb tail 0 n w=10u l=500n
Mplus right in tail 0 n w=10u l=500n
Mcopy left left rail rail p w=12u l=500n
Mload right left rail rail p w=12u l=500n
Mdrive out right rail rail p w=32u l=500n
Msink out bias 0 0 n w=14u l=500n
Rzero right zero 200
Cmiller zero out 250f
Cload out 0 10p
.model n nmos (level=1 vto=0.42 kp=220u lambda=0.04 gamma=0.35 phi=0.7 cgs=20f cgd=8f)
.model p pmos (level=1 vto=-0.44 kp=110u lambda=0.05 gamma=0.3 phi=0.7 cgs=25f cgd=10f)
.ac freq=25Meg
.measure gain v(out) mag
.measure ph v(out) phase
.end
"""

DESIGN_VARS = [
    # (logical_name, [(device_field, scale), ...], lo, hi, init)
    ("Rbias",   [("Rbias.r", 1.0)],                           15e3,    150e3,  90e3),
    ("Rzero",   [("Rzero.r", 1.0)],                           100.0,   20e3,   200.0),
    ("Cmiller", [("Cmiller.c", 1.0)],                         150e-15, 8e-12,  250e-15),
    ("Wref",    [("Mref.w", 1.0)],                            2e-6,    20e-6,  4e-6),
    ("Wtail",   [("Mtail.w", 1.0)],                           4e-6,    40e-6,  8e-6),
    ("Wdiff",   [("Mminus.w", 1.0), ("Mplus.w", 1.0)],        4e-6,    60e-6,  10e-6),
    ("Wload",   [("Mcopy.w", 1.0), ("Mload.w", 1.0)],         4e-6,    60e-6,  12e-6),
    ("Wdrive",  [("Mdrive.w", 1.0)],                          10e-6,   160e-6, 32e-6),
    ("Wsink",   [("Msink.w", 1.0)],                           4e-6,    80e-6,  14e-6),
]


def edits_for(values):
    parts = []
    for (_, fields, _, _, _), val in zip(DESIGN_VARS, values):
        for field, scale in fields:
            parts.append(f"{field}={val * scale:.17g}")
    return parts


def unwrap_phases(phases_deg):
    """Unwrap a Bode phase sequence continuously across +/-180 deg."""
    if not phases_deg:
        return []
    out = [phases_deg[0]]
    for ph in phases_deg[1:]:
        delta = ph - out[-1]
        while delta > 180.0:
            delta -= 360.0
        while delta < -180.0:
            delta += 360.0
        out.append(out[-1] + delta)
    return out


def unwrap_near(raw_deg, ref_deg):
    val = raw_deg
    while val - ref_deg > 180.0:
        val -= 360.0
    while val - ref_deg < -180.0:
        val += 360.0
    return val


def map_log_grad(derivs, vals):
    return [
        sum(derivs.get(f, 0.0) * scale * val for f, scale in fields)
        for (_, fields, _, _, _), val in zip(DESIGN_VARS, vals)
    ]


def analyze_unity_crossings(mirch, deck_path, extra_edits=(), f_lo=1e3, f_hi=1e9, points=97, max_steps=12):
    """Bracket unity-gain crossings across a finite Bode grid, unwrap phase
    continuously, refine the active downward crossing with Newton-secant using
    frequency_derivative from the adjoint, and compute exact implicit moving-crossover
    derivatives d(log UGF)/d(log p) and d(PM(UGF))/d(log p).

    Explicitly distinguishes:
      - status="no_sampled_bracket": no sampled interval crossed unity on this grid
        (does NOT prove absence of an off-grid peak)
      - status="multiple_crossings": >1 sampled crossing (branch ambiguous; not marked ok)
      - status="grazing": |d|H|/d(log f)| < 1e-3 at the refined crossing
      - status="refinement_unconverged": Newton-secant budget exhausted before |gain-1| <= 1e-12
      - status="ok": single unambiguous downward crossing refined to <= 1e-12
    """
    ed = " ".join(extra_edits)
    freqs = [f_lo * ((f_hi / f_lo) ** (i / (points - 1))) for i in range(points)]
    sweep_in = "\n".join(
        f'f{i} "{deck_path if i == 0 else "-"}" ac.freq={f:.17g} {ed}'.strip()
        for i, f in enumerate(freqs)
    ) + "\n"
    bode = [json.loads(line) for line in subprocess.check_output(
        [mirch, "--generic", "--stream", "--reuse"], input=sweep_in, text=True, timeout=30
    ).splitlines()]
    gains = [row["results"]["gain"]["value"] for row in bode]
    raw_ph = [row["results"]["ph"]["value"] for row in bode]
    unwrapped = unwrap_phases(raw_ph)
    # Normalize DC phase reference to 0 deg (open-loop non-inverting starts near 0 deg).
    dc_shift = round(unwrapped[0] / 360.0) * 360.0
    unwrapped = [p - dc_shift for p in unwrapped]

    # Use half-open brackets so an exact-grid root (gains[i] == 1.0) is counted once.
    brackets = []
    if gains[0] == 1.0:
        direction = "down" if len(gains) > 1 and gains[1] < 1.0 else "up"
        brackets.append((direction, 0, 0))
    for i in range(1, len(freqs)):
        g0, g1 = gains[i - 1], gains[i]
        if g0 > 1.0 and g1 <= 1.0:
            brackets.append(("down", i - 1, i))
        elif g0 < 1.0 and g1 >= 1.0:
            brackets.append(("up", i - 1, i))

    peak_gain = max(gains)
    if not brackets:
        return {
            "status": "no_sampled_bracket",
            "sampled_peak": peak_gain,
            "crossing_count": 0,
            "crossings": [],
        }

    down_brackets = [b for b in brackets if b[0] == "down"]
    if not down_brackets:
        return {
            "status": "no_downward_crossing",
            "sampled_peak": peak_gain,
            "crossing_count": len(brackets),
            "crossings": brackets,
        }

    # Refine the highest-frequency downward crossing for diagnostics, while
    # refusing to return status="ok" whenever multiple crossings exist.
    _, i0, i1 = down_brackets[-1]
    lo_f, hi_f = freqs[i0], freqs[i1]
    g_lo, g_hi = gains[i0], gains[i1]
    ph_ref = 0.5 * (unwrapped[i0] + unwrapped[i1])
    if i0 == i1 or g_lo == 1.0:
        f_cur = lo_f
    elif g_hi == 1.0:
        f_cur = hi_f
    else:
        u = (0.0 - math.log(g_lo)) / (math.log(g_hi) - math.log(g_lo))
        f_cur = lo_f * ((hi_f / lo_f) ** max(0.0, min(1.0, u)))

    # Stream sensitivity refinement on fixed bias (DC bias solved once!).
    proc = subprocess.Popen(
        [mirch, "sensitivity", "--stream", "--reuse", "--json"],
        stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True
    )
    first = True
    sens = None
    f_eval = f_cur
    err = float("inf")
    converged = False
    try:
        for step in range(max_steps):
            p_arg = f'"{deck_path}"' if first else "-"
            first = False
            f_eval = f_cur
            proc.stdin.write(f"s{step} {p_arg} ac.freq={f_eval:.17g} {ed}\n".strip() + "\n")
            proc.stdin.flush()
            sens = json.loads(proc.stdout.readline())
            g_cur = sens["results"]["gain"]["value"]
            dg_df = sens["results"]["gain"]["frequency_derivative"]
            err = g_cur - 1.0
            if abs(err) <= 1e-12:
                converged = True
                break
            if step + 1 == max_steps:
                break
            if g_cur > 1.0:
                lo_f = f_eval
            else:
                hi_f = f_eval
            # Safeguarded Newton step using exact frequency_derivative
            if dg_df < 0.0 and abs(dg_df * f_eval) > 1e-9:
                f_next = f_eval - err / dg_df
                if lo_f < f_next < hi_f:
                    f_cur = f_next
                    continue
            f_cur = math.sqrt(lo_f * hi_f)
    finally:
        proc.stdin.close()
        proc.wait(timeout=10)

    if not converged:
        return {
            "status": "refinement_unconverged",
            "ugf_hz": f_eval,
            "residual": err,
            "sampled_peak": peak_gain,
            "crossing_count": len(brackets),
            "multiple_crossings": len(brackets) > 1,
        }

    g_res = sens["results"]["gain"]
    p_res = sens["results"]["ph"]
    dg_df = g_res["frequency_derivative"]
    dph_df = p_res["frequency_derivative"]
    log_slope = dg_df * f_eval
    ph_unwrapped = unwrap_near(p_res["value"], ph_ref)
    pm_deg = 180.0 + ph_unwrapped

    if abs(log_slope) < 1e-3:
        return {
            "status": "grazing",
            "ugf_hz": f_eval,
            "pm_deg": pm_deg,
            "log_gain_slope": log_slope,
            "sampled_peak": peak_gain,
            "crossing_count": len(brackets),
            "multiple_crossings": len(brackets) > 1,
        }

    if len(brackets) > 1:
        return {
            "status": "multiple_crossings",
            "ugf_hz": f_eval,
            "pm_deg": pm_deg,
            "log_gain_slope": log_slope,
            "sampled_peak": peak_gain,
            "crossing_count": len(brackets),
            "multiple_crossings": True,
            "bracket_freqs": [(freqs[a], freqs[b]) for _, a, b in brackets],
        }

    # Exact implicit moving-crossover derivatives for EVERY physical parameter p:
    #   d(f_u)/dp  = -(d|H|/dp) / (d|H|/df)
    #   d(PM)/dp   =  d(phi)/dp + (d(phi)/df) * d(f_u)/dp
    ugf_derivs = {}
    pm_derivs = {}
    fixed_pm_derivs = {}
    for pname in sens["parameters"]:
        dg_dp = g_res["derivatives"][pname]
        dph_dp = p_res["derivatives"][pname]
        dfu_dp = -dg_dp / dg_df
        ugf_derivs[pname] = dfu_dp
        pm_derivs[pname] = dph_dp + dph_df * dfu_dp
        fixed_pm_derivs[pname] = dph_dp

    return {
        "status": "ok",
        "ugf_hz": f_eval,
        "pm_deg": pm_deg,
        "log_gain_slope": log_slope,
        "sampled_peak": peak_gain,
        "crossing_count": 1,
        "multiple_crossings": False,
        "parameters": sens["parameters"],
        "ugf_derivatives": ugf_derivs,
        "pm_derivatives": pm_derivs,
        "fixed_pm_derivatives": fixed_pm_derivs,
        "dg_df": dg_df,
        "dph_df": dph_df,
    }


def check_crossover_edge_cases(mirch, tmp_dir):
    """Explicitly exercise no_sampled_bracket (including off-grid narrow peak),
    exact-grid root single-counting, multiple crossings, grazing, and budget exhaustion."""
    # 1. Attenuator: peak |H| = 0.5 < 1 -> no_sampled_bracket
    atten = Path(tmp_dir) / "atten.cir"
    atten.write_text(
        "V1 in 0 0 ac 1\nR1 in out 1k\nR2 out 0 1k\nC1 out 0 1n\n"
        ".ac freq=1k\n.measure gain v(out) mag\n.measure ph v(out) phase\n"
    )
    res_none = analyze_unity_crossings(mirch, atten, f_lo=1e2, f_hi=1e7, points=41)
    assert res_none["status"] == "no_sampled_bracket", res_none

    # 2. Off-grid narrow resonator (E1 = 2.01, true peak = 1.005 at 503.292 kHz):
    #    Default 97-point 1 kHz-1 GHz grid misses the narrow peak -> reports
    #    no_sampled_bracket (not proven absence!), while a local grid catches both crossings!
    offgrid = Path(tmp_dir) / "offgrid.cir"
    offgrid.write_text(
        "V1 in 0 0 ac 1\n"
        "E1 src 0 in 0 2.01\n"
        "R1 src a 10\nL1 a b 10u\nC1 b out 10n\nR2 out 0 10\n"
        ".ac freq=503.292121k\n.measure gain v(out) mag\n.measure ph v(out) phase\n"
    )
    res_offgrid_coarse = analyze_unity_crossings(mirch, offgrid)  # default 97-pt 1 kHz - 1 GHz
    assert res_offgrid_coarse["status"] == "no_sampled_bracket", res_offgrid_coarse
    assert res_offgrid_coarse["sampled_peak"] < 1.0, res_offgrid_coarse
    res_offgrid_fine = analyze_unity_crossings(mirch, offgrid, f_lo=4.5e5, f_hi=5.6e5, points=121)
    assert res_offgrid_fine["status"] == "multiple_crossings" and res_offgrid_fine["crossing_count"] == 2, res_offgrid_fine

    # 3. Exact-grid root counted ONCE (|H(f0)| == 1.0 on midpoint of grid)
    f_rc = 1.0 / (2.0 * math.pi * 1e3 * 1e-9)
    exact_grid = Path(tmp_dir) / "exact_grid.cir"
    exact_grid.write_text(
        f"V1 in 0 0 ac 1\nE1 src 0 in 0 {math.sqrt(2.0):.17g}\n"
        "R1 src out 1k\nC1 out 0 1n\n"
        f".ac freq={f_rc:.17g}\n.measure gain v(out) mag\n.measure ph v(out) phase\n"
    )
    res_exact = analyze_unity_crossings(mirch, exact_grid, f_lo=f_rc / 4.0, f_hi=f_rc * 4.0, points=5)
    assert res_exact["status"] == "ok" and res_exact["crossing_count"] == 1, res_exact

    # 4. Near-grazing peak: |H| peaks at 1.00000004 -> |d|H|/d(log f)| < 1e-3 -> grazing guard!
    grazing = Path(tmp_dir) / "graze.cir"
    grazing.write_text(
        "V1 in 0 0 ac 1\n"
        "E1 src 0 in 0 2.00000008\n"
        "R1 src a 10\nL1 a b 10u\nC1 b out 10n\nR2 out 0 10\n"
        ".ac freq=503.292121k\n.measure gain v(out) mag\n.measure ph v(out) phase\n"
    )
    f0 = 1.0 / (2.0 * math.pi * math.sqrt(10e-6 * 10e-9))
    res_gr = analyze_unity_crossings(mirch, grazing, f_lo=f0 * 0.9995, f_hi=f0 * 1.0005, points=81)
    assert res_gr["status"] == "grazing", res_gr

    # 5. Refinement budget exhaustion fails visibly rather than pairing stale results
    res_budget = analyze_unity_crossings(mirch, exact_grid, f_lo=f_rc / 10.0, f_hi=f_rc * 5.0,
                                         points=4, max_steps=1)
    assert res_budget["status"] == "refinement_unconverged", res_budget

    return {
        "attenuator": res_none["status"],
        "offgrid_coarse_status": res_offgrid_coarse["status"],
        "offgrid_coarse_peak": res_offgrid_coarse["sampled_peak"],
        "offgrid_fine_status": res_offgrid_fine["status"],
        "offgrid_fine_crossings": res_offgrid_fine["crossing_count"],
        "exact_grid_crossings": res_exact["crossing_count"],
        "grazing_status": res_gr["status"],
        "grazing_log_slope": res_gr["log_gain_slope"],
        "budget_exhausted_status": res_budget["status"],
    }


def run_size(mirch):
    print("=== Experiment 1: Moving-Crossover UGF/PM Implicit Differentiation & Op-Amp Sizing ===")
    with tempfile.TemporaryDirectory() as tmp:
        ac_path = Path(tmp) / "opamp.cir"
        ac_path.write_text(OPAMP_CIR)
        op_path = Path(tmp) / "opamp_op.cir"
        op_path.write_text(
            OPAMP_CIR.replace(".ac freq=25Meg", ".op")
                     .replace(".measure gain v(out) mag", ".measure isup i(Vdd)")
                     .replace(".measure ph v(out) phase", ".measure vout v(out)")
        )

        # 1a. Verify edge-case guards (off-grid peak, exact-grid root, multi-crossing, grazing, budget)
        edge_info = check_crossover_edge_cases(mirch, tmp)
        print(f"Edge-case guards verified: atten={edge_info['attenuator']}, "
              f"off-grid RLC coarse={edge_info['offgrid_coarse_status']} (sampled_peak={edge_info['offgrid_coarse_peak']:.6f}) "
              f"vs fine={edge_info['offgrid_fine_status']} ({edge_info['offgrid_fine_crossings']} crossings), "
              f"exact_grid_crossings={edge_info['exact_grid_crossings']}, "
              f"grazing={edge_info['grazing_status']} (log_slope={edge_info['grazing_log_slope']:.2e}), "
              f"budget={edge_info['budget_exhausted_status']}")

        # 1b. Compare moving-crossover implicit derivatives vs fixed-frequency
        #     partials AND independent bracketed/refined fresh FD at initial design!
        vals = [v[4] for v in DESIGN_VARS]
        init_x = analyze_unity_crossings(mirch, ac_path, edits_for(vals))
        assert init_x["status"] == "ok", init_x
        init_ugf = init_x["ugf_hz"]
        init_pm = init_x["pm_deg"]

        log_d_ugf = [g / init_ugf for g in map_log_grad(init_x["ugf_derivatives"], vals)]
        log_d_pm = map_log_grad(init_x["pm_derivatives"], vals)
        log_d_pm_fixed = map_log_grad(init_x["fixed_pm_derivatives"], vals)

        print(f"\nInitial design: UGF={init_ugf/1e6:.2f} MHz, PM(UGF)={init_pm:.2f} deg "
              f"({init_x['crossing_count']} unity crossing)")
        print("Fixed-frequency vs moving-crossover PM sensitivity (deg per +100% log change):")
        print(f"  {'Var':8s} {'Fixed-f dPM':>13} {'Moving dPM':>13} {'Fresh-FD dPM':>14} {'d(log UGF)':>12} {'Sign flip?':>11}")
        max_pm_err = 0.0
        max_ugf_err = 0.0
        sign_flips = []
        for idx, (vname, _, _, _, nom) in enumerate(DESIGN_VARS):
            eps = 1e-4
            v_hi = list(vals)
            v_lo = list(vals)
            v_hi[idx] = nom * (1.0 + eps)
            v_lo[idx] = nom * (1.0 - eps)
            x_hi = analyze_unity_crossings(mirch, ac_path, edits_for(v_hi))
            x_lo = analyze_unity_crossings(mirch, ac_path, edits_for(v_lo))
            fd_pm = (x_hi["pm_deg"] - x_lo["pm_deg"]) / (2.0 * eps)
            fd_ugf = (math.log(x_hi["ugf_hz"]) - math.log(x_lo["ugf_hz"])) / (2.0 * eps)
            pm_err = abs(log_d_pm[idx] - fd_pm) / max(1e-6, abs(fd_pm))
            ugf_err = abs(log_d_ugf[idx] - fd_ugf) / max(1e-6, abs(fd_ugf))
            max_pm_err = max(max_pm_err, pm_err)
            max_ugf_err = max(max_ugf_err, ugf_err)
            flipped = (log_d_pm_fixed[idx] * log_d_pm[idx] < 0.0) and abs(log_d_pm[idx]) > 1.0
            if flipped:
                sign_flips.append(vname)
            print(f"  {vname:8s} {log_d_pm_fixed[idx]:+13.3f} {log_d_pm[idx]:+13.3f} "
                  f"{fd_pm:+14.3f} {log_d_ugf[idx]:+12.4f} {'YES <--' if flipped else 'no':>11}")
        assert max_pm_err < 2e-3 and max_ugf_err < 2e-3, (max_pm_err, max_ugf_err)
        assert len(sign_flips) >= 1, "Expected fixed-frequency vs moving-crossover sign reversal!"
        print(f"Moving-crossover implicit derivative max rel error vs fresh bracketed FD: "
              f"PM={max_pm_err:.2e}, UGF={max_ugf_err:.2e}; sign reversals on {sign_flips}")

        # 1c. Closed-loop sizing directly on moving UGF and PM(UGF)
        def run_optimizer(target_a0_db, target_ugf_hz, target_pm_deg, max_isup, max_iters=40):
            cur = [v[4] for v in DESIGN_VARS]
            ac_proc = subprocess.Popen(
                [mirch, "sensitivity", "--stream", "--reuse", "--json"],
                stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True
            )
            op_proc = subprocess.Popen(
                [mirch, "sensitivity", "--stream", "--reuse", "--json"],
                stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True
            )
            ac_first = True
            op_first = True

            def eval_dc_and_op(candidate):
                nonlocal ac_first, op_first
                ed = " ".join(edits_for(candidate))
                p_ac = f'"{ac_path}"' if ac_first else "-"
                ac_first = False
                ac_proc.stdin.write(f"dc {p_ac} ac.freq=1k {ed}\n")
                ac_proc.stdin.flush()
                low = json.loads(ac_proc.stdout.readline())

                p_op = f'"{op_path}"' if op_first else "-"
                op_first = False
                op_proc.stdin.write(f"op {p_op} {ed}\n")
                op_proc.stdin.flush()
                op = json.loads(op_proc.stdout.readline())
                return low, op

            def eval_full(candidate):
                low, op = eval_dc_and_op(candidate)
                cx = analyze_unity_crossings(mirch, ac_path, edits_for(candidate))
                return low, op, cx

            def compute_loss(low, op, cx):
                a0_db = 20.0 * math.log10(low["results"]["gain"]["value"])
                isup = -op["results"]["isup"]["value"]
                if cx["status"] != "ok":
                    return 1e6 + (1.0 - cx.get("sampled_peak", 0.0)) ** 2
                ugf = cx["ugf_hz"]
                pm = cx["pm_deg"]
                return (
                    0.5 * 2.0 * (max(0.0, target_a0_db - a0_db) / 5.0) ** 2 +
                    0.5 * 6.0 * (max(0.0, math.log(target_ugf_hz / ugf)) / 0.15) ** 2 +
                    0.5 * 8.0 * (max(0.0, target_pm_deg - pm) / 10.0) ** 2 +
                    0.5 * 5.0 * (max(0.0, isup - max_isup) / 30e-6) ** 2
                )

            m_vec = [0.0] * len(cur)
            v_vec = [0.0] * len(cur)
            steps_taken = 0
            try:
                low, op, cx = eval_full(cur)
                for it in range(max_iters):
                    loss = compute_loss(low, op, cx)
                    steps_taken = it
                    if loss == 0.0:
                        break
                    if cx["status"] != "ok":
                        break
                    a0 = low["results"]["gain"]["value"]
                    a0_db = 20.0 * math.log10(a0)
                    isup = -op["results"]["isup"]["value"]
                    ugf = cx["ugf_hz"]
                    pm = cx["pm_deg"]

                    grad = [0.0] * len(cur)

                    def add_hinge(violation, scale, weight, d_viol):
                        if violation > 0:
                            coeff = weight * (violation / scale) / scale
                            for i in range(len(cur)):
                                grad[i] += coeff * d_viol[i]

                    g_a0 = map_log_grad(low["results"]["gain"]["derivatives"], cur)
                    g_a0_db = [(20.0 / (a0 * math.log(10.0))) * x for x in g_a0]
                    g_log_ugf = [x / ugf for x in map_log_grad(cx["ugf_derivatives"], cur)]
                    g_pm = map_log_grad(cx["pm_derivatives"], cur)
                    g_isup = [-x for x in map_log_grad(op["results"]["isup"]["derivatives"], cur)]

                    add_hinge(target_a0_db - a0_db, 5.0, 2.0, [-x for x in g_a0_db])
                    add_hinge(math.log(target_ugf_hz / ugf), 0.15, 6.0, [-x for x in g_log_ugf])
                    add_hinge(target_pm_deg - pm, 10.0, 8.0, [-x for x in g_pm])
                    add_hinge(isup - max_isup, 30e-6, 5.0, g_isup)

                    for i, (_, _, lo, hi, _) in enumerate(DESIGN_VARS):
                        if (cur[i] <= lo * (1.0 + 1e-12) and grad[i] > 0.0) or \
                           (cur[i] >= hi * (1.0 - 1e-12) and grad[i] < 0.0):
                            grad[i] = 0.0

                    b1, b2 = 0.7, 0.95
                    t_step = it + 1
                    direction = []
                    for i, g in enumerate(grad):
                        m_vec[i] = b1 * m_vec[i] + (1.0 - b1) * g
                        v_vec[i] = b2 * v_vec[i] + (1.0 - b2) * g * g
                        mh = m_vec[i] / (1.0 - b1 ** t_step)
                        vh = v_vec[i] / (1.0 - b2 ** t_step)
                        direction.append(mh / (math.sqrt(vh) + 1e-8))
                    if sum(d * g for d, g in zip(direction, grad)) <= 0.0:
                        direction = [g / (math.sqrt(v) + 1e-8) for g, v in zip(grad, v_vec)]
                    dmax = max(abs(d) for d in direction)
                    if dmax == 0.0:
                        break

                    best = None
                    for lr in (0.35, 0.18, 0.08, 0.03, 0.01):
                        cand = []
                        for (_, _, lo, hi, _), v, d in zip(DESIGN_VARS, cur, direction):
                            cand.append(min(hi, max(lo, v * math.exp(-lr * d / max(1.0, dmax)))))
                        cl, co, ccx = eval_full(cand)
                        if compute_loss(cl, co, ccx) < loss:
                            best = (cand, cl, co, ccx)
                            break
                    if best is None:
                        break
                    cur, low, op, cx = best
            finally:
                ac_proc.stdin.close()
                op_proc.stdin.close()
                ac_proc.wait(timeout=10)
                op_proc.wait(timeout=10)

            return cur, low, op, cx, steps_taken

        t0 = time.perf_counter()
        vals, _, _, _, steps_taken = run_optimizer(
            target_a0_db=70.0, target_ugf_hz=25e6, target_pm_deg=70.0, max_isup=320e-6
        )
        elapsed = time.perf_counter() - t0

        # Independent verification via fresh mirch --generic runs + full Bode crossover
        ed = edits_for(vals)
        fresh_low = json.loads(subprocess.check_output(
            [mirch, "--generic", str(ac_path), "ac.freq=1k", *ed], text=True, timeout=15
        ))["results"]
        fresh_op = json.loads(subprocess.check_output(
            [mirch, "--generic", str(op_path), *ed], text=True, timeout=15
        ))["results"]
        final_x = analyze_unity_crossings(mirch, ac_path, ed)
        assert final_x["status"] == "ok", final_x

        fa0_db = 20.0 * math.log10(fresh_low["gain"]["value"])
        fugf = final_x["ugf_hz"]
        fpm = final_x["pm_deg"]
        fisup = -fresh_op["isup"]["value"]

        print(f"\nFinal verified design ({steps_taken} moving-crossover gradient steps, {elapsed*1e3:.1f} ms wall):")
        print(f"  A0(1kHz)    = {fa0_db:.2f} dB   (spec >= 70.0 dB)")
        print(f"  Actual UGF  = {fugf/1e6:.2f} MHz  (spec >= 25.0 MHz)")
        print(f"  PM at UGF   = {fpm:.2f} deg  (spec >= 70.0 deg)")
        print(f"  Isup (DC)   = {fisup*1e6:.1f} uA  (spec <= 320.0 uA)")
        for (name, _, _, _, init), val in zip(DESIGN_VARS, vals):
            print(f"    {name:8s}: {init:.4g} -> {val:.4g}")

        assert fa0_db >= 70.0 and fugf >= 25e6 and fpm >= 70.0 and fisup <= 320e-6

        # 1d. Unseen-change robustness challenge (loads, extracted parasitics, corners)
        print("\nUnseen-change robustness challenge (perturbations never seen during sizing):")
        print(f"  {'Scenario':26s} {'A0 (dB)':>9} {'UGF (MHz)':>10} {'PM (deg)':>10} {'Isup (uA)':>10} {'Status':>10}")
        scenarios = [
            ("Nominal (verified)",        OPAMP_CIR, []),
            ("Half load (Cload=5pF)",     OPAMP_CIR, ["Cload.c=5p"]),
            ("Double load (Cload=20pF)",  OPAMP_CIR, ["Cload.c=20p"]),
            ("Extracted parasitics",
             OPAMP_CIR.replace(".ac freq=25Meg",
                               "Cpar_right right 0 120f\nRpar_out out out_pad 45\nCpar_pad out_pad 0 1.5p\n.ac freq=25Meg"),
             []),
            ("Slow corner (+Vth, -Kp)",
             OPAMP_CIR.replace("vto=0.42 kp=220u", "vto=0.48 kp=185u")
                      .replace("vto=-0.44 kp=110u", "vto=-0.50 kp=92u"),
             []),
            ("Fast corner (-Vth, +Kp)",
             OPAMP_CIR.replace("vto=0.42 kp=220u", "vto=0.36 kp=255u")
                      .replace("vto=-0.44 kp=110u", "vto=-0.38 kp=128u"),
             []),
        ]
        robust_rows = []
        for sname, sdeck, sex_edits in scenarios:
            sc_ac = Path(tmp) / f"sc_{len(robust_rows)}.cir"
            sc_op = Path(tmp) / f"sc_{len(robust_rows)}_op.cir"
            sc_ac.write_text(sdeck)
            sc_op.write_text(
                sdeck.replace(".ac freq=25Meg", ".op")
                     .replace(".measure gain v(out) mag", ".measure isup i(Vdd)")
                     .replace(".measure ph v(out) phase", ".measure vout v(out)")
            )
            all_ed = ed + sex_edits
            sl = json.loads(subprocess.check_output(
                [mirch, "--generic", str(sc_ac), "ac.freq=1k", *all_ed], text=True, timeout=15
            ))["results"]
            so = json.loads(subprocess.check_output(
                [mirch, "--generic", str(sc_op), *all_ed], text=True, timeout=15
            ))["results"]
            sx = analyze_unity_crossings(mirch, sc_ac, all_ed)
            sa0 = 20.0 * math.log10(sl["gain"]["value"])
            sisup = -so["isup"]["value"]
            resolved = sx["status"] == "ok"
            sugf = sx["ugf_hz"] / 1e6 if resolved else None
            spm = sx["pm_deg"] if resolved else None
            passed = (sa0 >= 70.0 and sugf >= 25 and spm >= 70.0 and sisup <= 320e-6) if resolved else None
            tag = ("PASS" if passed else "BREACH") if resolved else sx["status"]
            margins = f"{sugf:10.2f} {spm:10.2f}" if resolved else f"{'-':>10} {'-':>10}"
            print(f"  {sname:26s} {sa0:9.2f} {margins} {sisup*1e6:10.1f} {tag:>10}")
            robust_rows.append({"scenario": sname, "a0_db": sa0, "ugf_mhz": sugf,
                                "pm_deg": spm, "isup_ua": sisup * 1e6,
                                "crossover_status": sx["status"], "passed": passed})

        # 1e. Tight-target bounded search check: demand UGF >= 200 MHz at Isup <= 100 uA
        inf_vals, inf_low, inf_op, inf_cx, inf_steps = run_optimizer(
            target_a0_db=70.0, target_ugf_hz=200e6, target_pm_deg=75.0, max_isup=100e-6, max_iters=20
        )
        inf_a0_db = 20.0 * math.log10(inf_low["results"]["gain"]["value"])
        inf_ugf = inf_cx["ugf_hz"] if inf_cx["status"] == "ok" else 0.0
        inf_pm = inf_cx["pm_deg"] if inf_cx["status"] == "ok" else float("nan")
        inf_isup = -inf_op["results"]["isup"]["value"]
        saturated = [
            name for (name, _, lo, hi, _), v in zip(DESIGN_VARS, inf_vals)
            if v <= lo * 1.001 or v >= hi * 0.999
        ]
        found_feasible = (
            inf_cx["status"] == "ok" and inf_a0_db >= 70.0 and
            inf_ugf >= 200e6 and inf_pm >= 75.0 and inf_isup <= 100e-6
        )
        outcome = "feasible point found" if found_feasible else "no feasible point found in this run"
        margins = (f"UGF={inf_ugf/1e6:.2f} MHz, PM={inf_pm:.2f} deg"
                   if inf_cx["status"] == "ok" else inf_cx["status"])
        print(f"\nTight-target search check (A0>=70 dB, UGF>=200 MHz, PM>=75 deg, Isup<=100 uA):")
        print(f"  Status: {outcome} ({inf_steps} local steps; "
              f"A0={inf_a0_db:.2f} dB, {margins}, "
              f"Isup={inf_isup*1e6:.1f} uA; saturated bounds: {saturated})")

        return {
            "edge_cases": edge_info,
            "sign_reversals": sign_flips,
            "moving_deriv_max_rel_err": {"pm": max_pm_err, "ugf": max_ugf_err},
            "steps": steps_taken,
            "wall_ms": elapsed * 1e3,
            "initial": {"ugf_mhz": init_ugf / 1e6, "pm_deg": init_pm},
            "final": {"a0_db": fa0_db, "ugf_mhz": fugf / 1e6, "pm_deg": fpm, "isup_ua": fisup * 1e6},
            "robustness": robust_rows,
            "tight_target_run": {
                "status": "feasible_point_found" if found_feasible else "no_feasible_point_found",
                "crossover_status": inf_cx["status"],
                "found_feasible": found_feasible,
                "best_a0_db": inf_a0_db,
                "best_ugf_mhz": inf_ugf / 1e6 if inf_cx["status"] == "ok" else None,
                "best_pm_deg": inf_pm if inf_cx["status"] == "ok" else None,
                "best_isup_ua": inf_isup * 1e6,
                "saturated_bounds": saturated,
            },
        }


def run_sweep_reuse(mirch, points=101, trials=5):
    print(f"\n=== Experiment 2: {points}-Point Nonlinear Bode Sensitivity Sweep (Cold vs --stream --reuse) ===")
    freqs = [1e3 * ((1e8 / 1e3) ** (i / (points - 1))) for i in range(points)]
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "opamp.cir"
        path.write_text(OPAMP_CIR)
        path_topo = Path(tmp) / "opamp_topo.cir"
        path_topo.write_text(OPAMP_CIR.replace(".ac freq=25Meg", "Cextra out 0 3p\n.ac freq=25Meg"))

        reuse_in = "\n".join(
            f'f{i} "{path if i == 0 else "-"}" ac.freq={f:.17g}'
            for i, f in enumerate(freqs)
        ) + "\n"
        cold_in = "\n".join(
            f'f{i} "{path}" ac.freq={f:.17g}'
            for i, f in enumerate(freqs)
        ) + "\n"

        def run_stream(cmd, payload):
            t0 = time.perf_counter()
            raw = subprocess.check_output(cmd, input=payload, text=True, timeout=60)
            dt = time.perf_counter() - t0
            return dt, [json.loads(line) for line in raw.splitlines()]

        reuse_times, cold_times = [], []
        reuse_rows = cold_rows = None
        for k in range(trials):
            if k % 2 == 0:
                dt_r, reuse_rows = run_stream([mirch, "sensitivity", "--stream", "--reuse", "--json"], reuse_in)
                dt_c, cold_rows = run_stream([mirch, "sensitivity", "--stream", "--json"], cold_in)
            else:
                dt_c, cold_rows = run_stream([mirch, "sensitivity", "--stream", "--json"], cold_in)
                dt_r, reuse_rows = run_stream([mirch, "sensitivity", "--stream", "--reuse", "--json"], reuse_in)
            reuse_times.append(dt_r)
            cold_times.append(dt_c)

        assert len(reuse_rows) == points and len(cold_rows) == points
        assert reuse_rows[0]["forward_newton"] > 0 and reuse_rows[0]["reverse_factors"] >= 2
        assert all(r["elaboration"] == "frequency" and r["forward_newton"] == 0 for r in reuse_rows[1:])
        assert all(r["forward_newton"] > 0 and r["reverse_factors"] >= 2 for r in cold_rows)
        assert sum(r["reverse_factors"] for r in reuse_rows) <= sum(r["reverse_factors"] for r in cold_rows) - (points - 10)

        max_rel = 0.0
        for rr, cr in zip(reuse_rows, cold_rows):
            for q in ("gain", "ph"):
                val = abs(cr["results"][q]["value"])
                for key in ("value", "frequency_derivative"):
                    a, b = rr["results"][q][key], cr["results"][q][key]
                    max_rel = max(max_rel, abs(a - b) / max(1e-30, abs(b)))
                for p, nom in cr["parameters"].items():
                    a = rr["results"][q]["derivatives"][p] * nom
                    b = cr["results"][q]["derivatives"][p] * nom
                    max_rel = max(max_rel, abs(a - b) / max(abs(b), 1e-3 * val, 1e-12))
        assert max_rel < 1e-11, f"Reuse discrepancy {max_rel}"

        # Invalidation checks: bias edit -> undo -> topology change
        inv_in = "\n".join([
            f'base "{path}" ac.freq=25Meg',
            "bias_edit - ac.freq=25Meg Rbias.r=50k",
            "undo - ac.freq=25Meg",
            f'topo "{path_topo}" ac.freq=25Meg',
        ]) + "\n"
        inv_rows = [json.loads(l) for l in subprocess.check_output(
            [mirch, "sensitivity", "--stream", "--reuse", "--json"], input=inv_in, text=True, timeout=30
        ).splitlines()]
        cold_topo = json.loads(subprocess.check_output(
            [mirch, "sensitivity", "--json", str(path_topo), "ac.freq=25Meg"], text=True, timeout=30
        ))
        for q in ("gain", "ph"):
            assert abs(inv_rows[0]["results"][q]["value"] - inv_rows[2]["results"][q]["value"]) < 1e-12
            assert abs(inv_rows[1]["results"][q]["value"] - inv_rows[0]["results"][q]["value"]) > 1e-3
            assert abs(inv_rows[3]["results"][q]["value"] - cold_topo["results"][q]["value"]) < 1e-12

        med_c = statistics.median(cold_times) * 1e3
        med_r = statistics.median(reuse_times) * 1e3
        speedup = med_c / med_r
        print(f"  Cold stream ({points} pts):    {med_c:7.2f} ms (newton={sum(r['forward_newton'] for r in cold_rows)}, "
              f"rev_factors={sum(r['reverse_factors'] for r in cold_rows)})")
        print(f"  Reuse stream ({points} pts):   {med_r:7.2f} ms (newton={sum(r['forward_newton'] for r in reuse_rows)}, "
              f"rev_factors={sum(r['reverse_factors'] for r in reuse_rows)})")
        print(f"  Speedup: {speedup:.2f}x, max rel discrepancy vs cold: {max_rel:.2e} "
              "(bias-edit, undo & topology-edit invalidations verified)")
        return {
            "points": points,
            "cold_ms": med_c,
            "reuse_ms": med_r,
            "speedup": speedup,
            "cold_newton": sum(r["forward_newton"] for r in cold_rows),
            "reuse_newton": sum(r["forward_newton"] for r in reuse_rows),
            "cold_reverse_factors": sum(r["reverse_factors"] for r in cold_rows),
            "reuse_reverse_factors": sum(r["reverse_factors"] for r in reuse_rows),
            "max_rel_err": max_rel,
        }


def make_amp_chain(stages):
    """Build an N-stage DC-biased nonlinear CMOS amplifier chain (6*N parameters)."""
    lines = [
        f"* {stages}-stage biased nonlinear CMOS amplifier chain ({6*stages} parameters).",
        "Vdd vdd 0 1.8",
        "Vg0 n0 0 0.72 ac 1",
        ".model n nmos (level=1 vto=0.4 kp=220u lambda=0.04 gamma=0.3 phi=0.7 cgs=12f cgd=5f)",
    ]
    for i in range(1, stages + 1):
        lines.extend([
            f"Cin{i} n{i-1} g{i} 1p",
            f"Rb{i} n{i} g{i} 120k",
            f"Rd{i} vdd n{i} 3.2k",
            f"M{i} n{i} g{i} 0 0 n w=6u l=500n",
            f"Cl{i} n{i} 0 150f",
        ])
    lines.extend([
        ".ac freq=10Meg",
        f".measure gain v(n{stages}) mag",
        f".measure ph v(n{stages}) phase",
        ".end",
    ])
    return "\n".join(lines) + "\n"


def run_race(mirch, stage_counts=(5, 20, 80), trials=5):
    print("\n=== Experiment 3: End-to-End AC Adjoint vs Streaming Centered Differences ===")
    print(f"{'Stages':>6} {'Params':>6} {'Adjoint ms':>12} {'Stream-FD ms':>14} {'Speedup':>9} {'Max proj err':>14}")
    rows = []
    with tempfile.TemporaryDirectory() as tmp:
        for stages in stage_counts:
            deck = Path(tmp) / f"chain_{stages}.cir"
            deck.write_text(make_amp_chain(stages))

            def time_adjoint():
                t0 = time.perf_counter()
                out = json.loads(subprocess.check_output(
                    [mirch, "sensitivity", "--json", str(deck)], text=True, timeout=60
                ))
                return time.perf_counter() - t0, out

            def time_stream_fd(params):
                t0 = time.perf_counter()
                eps = 1e-5
                lines = []
                first = True
                for name, nom in params.items():
                    for tag, sgn in (("p", 1.0), ("m", -1.0)):
                        path_arg = f'"{deck}"' if first else "-"
                        first = False
                        lines.append(f"{name}_{tag} {path_arg} {name}={nom*(1.0 + sgn*eps):.17g}")
                raw = subprocess.check_output(
                    [mirch, "--generic", "--stream", "--reuse"],
                    input="\n".join(lines) + "\n", text=True, timeout=180
                )
                parsed = [json.loads(line) for line in raw.splitlines()]
                assert len(parsed) == 2 * len(params)
                fd = {"gain": {}, "ph": {}}
                for idx, (name, nom) in enumerate(params.items()):
                    rp, rm = parsed[2 * idx]["results"], parsed[2 * idx + 1]["results"]
                    for q in ("gain", "ph"):
                        fd[q][name] = (rp[q]["value"] - rm[q]["value"]) / (2.0 * eps * nom)
                return time.perf_counter() - t0, fd

            _, adj_out = time_adjoint()
            params = adj_out["parameters"]
            adj_times, fd_times = [], []
            fd_out = None
            for k in range(trials):
                if k % 2 == 0:
                    dt_a, adj_out = time_adjoint()
                    dt_f, fd_out = time_stream_fd(params)
                else:
                    dt_f, fd_out = time_stream_fd(params)
                    dt_a, adj_out = time_adjoint()
                adj_times.append(dt_a)
                fd_times.append(dt_f)

            rnd = random.Random(492 + stages)
            names = list(params.keys())
            max_rel = 0.0
            for q in ("gain", "ph"):
                for name in names:
                    a = adj_out["results"][q]["derivatives"][name] * params[name]
                    f = fd_out[q][name] * params[name]
                    max_rel = max(max_rel, abs(a - f) / max(1e-9, abs(f)))
            eps_dir = 1e-5
            proj_lines = []
            vecs = []
            for d_i in range(8):
                raw_v = [rnd.gauss(0.0, 1.0) for _ in names]
                norm = math.hypot(*raw_v)
                u = [x / norm for x in raw_v]
                vecs.append(u)
                for tag, sgn in (("p", 1.0), ("m", -1.0)):
                    ed = " ".join(f"{n}={params[n]*(1.0 + sgn*eps_dir*ui):.17g}" for n, ui in zip(names, u))
                    parg = f'"{deck}"' if (d_i == 0 and tag == "p") else "-"
                    proj_lines.append(f"d{d_i}_{tag} {parg} {ed}")
            proj_rows = [json.loads(l) for l in subprocess.check_output(
                [mirch, "--generic", "--stream", "--reuse"],
                input="\n".join(proj_lines) + "\n", text=True, timeout=60
            ).splitlines()]
            for d_i, u in enumerate(vecs):
                rp, rm = proj_rows[2 * d_i]["results"], proj_rows[2 * d_i + 1]["results"]
                for q in ("gain", "ph"):
                    ref_proj = (rp[q]["value"] - rm[q]["value"]) / (2.0 * eps_dir)
                    got_proj = math.fsum(
                        adj_out["results"][q]["derivatives"][n] * params[n] * ui
                        for n, ui in zip(names, u)
                    )
                    max_rel = max(max_rel, abs(got_proj - ref_proj) / max(1e-9, abs(ref_proj)))

            assert max_rel < 5e-4, f"Projection mismatch {max_rel}"
            med_a = statistics.median(adj_times) * 1e3
            med_f = statistics.median(fd_times) * 1e3
            speedup = med_f / med_a
            print(f"{stages:6d} {len(params):6d} {med_a:10.2f} ms {med_f:12.2f} ms {speedup:8.1f}x {max_rel:14.2e}")
            rows.append({
                "stages": stages, "params": len(params),
                "adjoint_ms": med_a, "stream_fd_ms": med_f,
                "speedup": speedup, "max_rel_err": max_rel,
            })
    peak_kib = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
    print(f"Peak child RSS across race: {peak_kib} KiB")
    return {"rows": rows, "peak_child_kib": peak_kib}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--mirch", default=DEFAULT_MIRCH)
    parser.add_argument("--size", action="store_true")
    parser.add_argument("--sweep", action="store_true")
    parser.add_argument("--race", action="store_true")
    parser.add_argument("--trials", type=int, default=5)
    parser.add_argument("--report")
    args = parser.parse_args()
    all_runs = not args.size and not args.sweep and not args.race
    report = {}
    if all_runs or args.size:
        report["size"] = run_size(args.mirch)
    if all_runs or args.sweep:
        report["sweep"] = run_sweep_reuse(args.mirch, trials=args.trials)
    if all_runs or args.race:
        report["race"] = run_race(args.mirch, trials=args.trials)
    if args.report:
        out_path = Path(args.report)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
