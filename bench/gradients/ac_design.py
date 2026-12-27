"""End-to-end AC adjoint sizing and scaling benchmarks for analog CAD scripts.

1. --size: Closed-loop sizing of a two-stage Miller-compensated CMOS op-amp
   to meet open-loop gain (>= 40 dB), unity-gain bandwidth (>= 10 MHz),
   phase margin (>= 65 deg), and DC supply current (<= 350 uA) using coupled
   DC+AC adjoint sensitivities, verified with fresh solves.
2. --race: End-to-end wall-time and accuracy comparison of AC adjoint sensitivity
   against streaming centered differences (mirch --generic --stream --reuse) on
   scalable nonlinear biased CMOS amplifier chains.
"""
import argparse
import json
import math
from pathlib import Path
import random
import statistics
import subprocess
import sys
import tempfile
import time

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_MIRCH = str(ROOT / "out/mirch")


# Clean native open-loop two-stage op-amp using ideal large L/C loop break so
# DC feedback biases the output at 0.9 V while AC above 10 Hz is purely open-loop.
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
    ("Rbias",   [("Rbias.r", 1.0)],                           15e3,   150e3, 90e3),
    ("Rzero",   [("Rzero.r", 1.0)],                           100.0,  20e3,  200.0),
    ("Cmiller", [("Cmiller.c", 1.0)],                         150e-15, 8e-12, 250e-15),
    ("Wref",    [("Mref.w", 1.0)],                            2e-6,   20e-6, 4e-6),
    ("Wtail",   [("Mtail.w", 1.0)],                           4e-6,   40e-6, 8e-6),
    ("Wdiff",   [("Mminus.w", 1.0), ("Mplus.w", 1.0)],        4e-6,   60e-6, 10e-6),
    ("Wload",   [("Mcopy.w", 1.0), ("Mload.w", 1.0)],         4e-6,   60e-6, 12e-6),
    ("Wdrive",  [("Mdrive.w", 1.0)],                          10e-6,  160e-6, 32e-6),
    ("Wsink",   [("Msink.w", 1.0)],                           4e-6,   80e-6, 14e-6),
]


def edits_for(values):
    parts = []
    for (_, fields, _, _, _), val in zip(DESIGN_VARS, values):
        for field, scale in fields:
            parts.append(f"{field}={val * scale:.17g}")
    return parts


def phase_margin(deg):
    # Open-loop non-inverting response starts near 0 deg at DC and lags toward -180 deg.
    return 180.0 + deg if deg <= 0 else deg - 180.0


def measure_bode_ugf(mirch, ac_path, vals):
    ed = " ".join(edits_for(vals))
    freqs = [1e6 * (200.0 ** (i / 80.0)) for i in range(81)]
    sweep_in = "\n".join(
        f'f{i} "{ac_path if i == 0 else "-"}" ac.freq={f:.12g} {ed}'
        for i, f in enumerate(freqs)
    ) + "\n"
    bode = [json.loads(line) for line in subprocess.check_output(
        [mirch, "--generic", "--stream", "--reuse"], input=sweep_in, text=True, timeout=30
    ).splitlines()]
    for i in range(1, len(bode)):
        g0 = bode[i - 1]["results"]["gain"]["value"]
        g1 = bode[i]["results"]["gain"]["value"]
        if g0 >= 1.0 >= g1:
            u = (math.log(1.0) - math.log(g0)) / (math.log(g1) - math.log(g0))
            ugf_hz = freqs[i - 1] * ((freqs[i] / freqs[i - 1]) ** u)
            p0 = phase_margin(bode[i - 1]["results"]["ph"]["value"])
            p1 = phase_margin(bode[i]["results"]["ph"]["value"])
            return ugf_hz, p0 + u * (p1 - p0)
    return None, None


def run_size(mirch):
    print("=== Experiment 1: Closed-Loop Analog Op-Amp Sizing via Coupled DC+AC Adjoint ===")
    with tempfile.TemporaryDirectory() as tmp:
        ac_path = Path(tmp) / "opamp.cir"
        ac_path.write_text(OPAMP_CIR)
        op_path = Path(tmp) / "opamp_op.cir"
        op_path.write_text(
            OPAMP_CIR.replace(".ac freq=25Meg", ".op")
                     .replace(".measure gain v(out) mag", ".measure isup i(Vdd)")
                     .replace(".measure ph v(out) phase", ".measure vout v(out)")
        )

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

        def eval_point(vals):
            nonlocal ac_first, op_first
            ed = " ".join(edits_for(vals))
            p_ac = f'"{ac_path}"' if ac_first else "-"
            ac_first = False
            ac_proc.stdin.write(f"dc {p_ac} ac.freq=1k {ed}\nugf - ac.freq=25Meg {ed}\n")
            ac_proc.stdin.flush()
            low = json.loads(ac_proc.stdout.readline())
            high = json.loads(ac_proc.stdout.readline())

            p_op = f'"{op_path}"' if op_first else "-"
            op_first = False
            op_proc.stdin.write(f"op {p_op} {ed}\n")
            op_proc.stdin.flush()
            op = json.loads(op_proc.stdout.readline())
            return low, high, op

        def map_log_grad(derivs, vals):
            return [
                sum(derivs.get(f, 0.0) * scale * val for f, scale in fields)
                for (_, fields, _, _, _), val in zip(DESIGN_VARS, vals)
            ]

        vals = [v[4] for v in DESIGN_VARS]
        init_ugf, init_ugf_pm = measure_bode_ugf(mirch, ac_path, vals)
        t0 = time.perf_counter()

        # Targets: A0 >= 70 dB, |A(25 MHz)| in [1.05, 1.30], PM(25 MHz) >= 70 deg, Isup <= 320 uA
        target_a0_db = 70.0
        target_g_lo = 1.05
        target_g_hi = 1.30
        target_pm = 70.0
        max_isup = 320e-6

        def compute_loss(a0_db, g25, pm25, isup):
            return (
                0.5 * 2.0 * (max(0.0, target_a0_db - a0_db) / 5.0) ** 2 +
                0.5 * 5.0 * (max(0.0, target_g_lo - g25) / 0.15) ** 2 +
                0.5 * 2.0 * (max(0.0, g25 - target_g_hi) / 0.30) ** 2 +
                0.5 * 6.0 * (max(0.0, target_pm - pm25) / 10.0) ** 2 +
                0.5 * 5.0 * (max(0.0, isup - max_isup) / 30e-6) ** 2
            )

        history = []
        m_vec = [0.0] * len(vals)
        v_vec = [0.0] * len(vals)
        try:
            low, high, op = eval_point(vals)
            for it in range(45):
                a0 = low["results"]["gain"]["value"]
                a0_db = 20.0 * math.log10(a0)
                g25 = high["results"]["gain"]["value"]
                pm25 = phase_margin(high["results"]["ph"]["value"])
                isup = -op["results"]["isup"]["value"]

                if it == 0:
                    rbias_dg = high["results"]["gain"]["derivatives"]["Rbias.r"] * vals[0]
                    rbias_dpm = high["results"]["ph"]["derivatives"]["Rbias.r"] * vals[0]
                    wtail_dpm = high["results"]["ph"]["derivatives"]["Mtail.w"] * vals[4]
                    print(f"Initial design: A0={a0_db:.2f} dB, |A(25MHz)|={g25:.3f}, "
                          f"PM(25MHz)={pm25:.2f} deg, UGF={init_ugf/1e6:.2f} MHz "
                          f"(true PM={init_ugf_pm:.2f} deg -- UNSTABLE), Isup={isup*1e6:.1f} uA")
                    print(f"  DC-bias-shift coupling (zero direct AC signal path!):")
                    print(f"    d|A(25MHz)|/d(log Rbias) = {rbias_dg:+.4f}, "
                          f"dPM/d(log Rbias) = {rbias_dpm:+.2f} deg, "
                          f"dPM/d(log Wtail) = {wtail_dpm:+.2f} deg")

                loss = compute_loss(a0_db, g25, pm25, isup)
                grad = [0.0] * len(vals)

                def add_hinge(violation, scale, weight, d_viol):
                    if violation > 0:
                        coeff = weight * (violation / scale) / scale
                        for i in range(len(vals)):
                            grad[i] += coeff * d_viol[i]

                g_a0 = map_log_grad(low["results"]["gain"]["derivatives"], vals)
                g_a0_db = [(20.0 / (a0 * math.log(10.0))) * x for x in g_a0]
                g_g25 = map_log_grad(high["results"]["gain"]["derivatives"], vals)
                g_pm25 = map_log_grad(high["results"]["ph"]["derivatives"], vals)
                g_isup = [-x for x in map_log_grad(op["results"]["isup"]["derivatives"], vals)]

                add_hinge(target_a0_db - a0_db, 5.0, 2.0, [-x for x in g_a0_db])
                add_hinge(target_g_lo - g25, 0.15, 5.0, [-x for x in g_g25])
                add_hinge(g25 - target_g_hi, 0.30, 2.0, g_g25)
                add_hinge(target_pm - pm25, 10.0, 6.0, [-x for x in g_pm25])
                add_hinge(isup - max_isup, 30e-6, 5.0, g_isup)

                history.append((it, a0_db, g25, pm25, isup, loss))
                if loss == 0.0:
                    break

                # Project gradient onto active box bounds, then diagonal Adam direction.
                for i, (_, _, lo, hi, _) in enumerate(DESIGN_VARS):
                    if (vals[i] <= lo * (1.0 + 1e-12) and grad[i] > 0.0) or \
                       (vals[i] >= hi * (1.0 - 1e-12) and grad[i] < 0.0):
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
                # Ensure descent direction; fall back to raw preconditioned gradient if needed.
                if sum(d * g for d, g in zip(direction, grad)) <= 0.0:
                    direction = [g / (math.sqrt(v) + 1e-8) for g, v in zip(grad, v_vec)]
                dmax = max(abs(d) for d in direction)
                if dmax == 0.0:
                    break

                best = None
                for lr in (0.35, 0.18, 0.08, 0.03, 0.01):
                    cand = []
                    for (_, _, lo, hi, _), v, d in zip(DESIGN_VARS, vals, direction):
                        nv = v * math.exp(-lr * d / max(1.0, dmax))
                        cand.append(min(hi, max(lo, nv)))
                    cl, ch, co = eval_point(cand)
                    closs = compute_loss(
                        20.0 * math.log10(cl["results"]["gain"]["value"]),
                        ch["results"]["gain"]["value"],
                        phase_margin(ch["results"]["ph"]["value"]),
                        -co["results"]["isup"]["value"],
                    )
                    if closs < loss:
                        best = (cand, cl, ch, co)
                        break
                if best is None:
                    break
                vals, low, high, op = best
        finally:
            ac_proc.stdin.close()
            op_proc.stdin.close()
            ac_proc.wait(timeout=10)
            op_proc.wait(timeout=10)

        elapsed = time.perf_counter() - t0

        # Independent verification via fresh mirch --generic runs + full Bode sweep
        ed = edits_for(vals)
        fresh_low = json.loads(subprocess.check_output(
            [mirch, "--generic", str(ac_path), "ac.freq=1k", *ed], text=True, timeout=15
        ))["results"]
        fresh_hi = json.loads(subprocess.check_output(
            [mirch, "--generic", str(ac_path), "ac.freq=25Meg", *ed], text=True, timeout=15
        ))["results"]
        fresh_op = json.loads(subprocess.check_output(
            [mirch, "--generic", str(op_path), *ed], text=True, timeout=15
        ))["results"]
        ugf_hz, ugf_pm = measure_bode_ugf(mirch, ac_path, vals)

        fa0_db = 20.0 * math.log10(fresh_low["gain"]["value"])
        fg25 = fresh_hi["gain"]["value"]
        fpm25 = phase_margin(fresh_hi["ph"]["value"])
        fisup = -fresh_op["isup"]["value"]

        print(f"Final verified design ({len(history)-1} gradient steps, {elapsed*1e3:.1f} ms wall):")
        print(f"  A0(1kHz)    = {fa0_db:.2f} dB   (spec >= 70.0 dB)")
        print(f"  |A(25MHz)|  = {fg25:.3f} V/V (spec >= 1.05 V/V)")
        print(f"  PM(25MHz)   = {fpm25:.2f} deg  (spec >= 70.0 deg)")
        print(f"  Actual UGF  = {ugf_hz/1e6:.2f} MHz, true PM at UGF = {ugf_pm:.2f} deg")
        print(f"  Isup (DC)   = {fisup*1e6:.1f} uA  (spec <= 320.0 uA)")
        for (name, _, _, _, init), val in zip(DESIGN_VARS, vals):
            print(f"    {name:8s}: {init:.4g} -> {val:.4g}")

        assert fa0_db >= 70.0 and fg25 >= 1.05 and fpm25 >= 70.0 and fisup <= 320e-6
        assert ugf_hz is not None and ugf_hz >= 25e6 and ugf_pm >= 65.0
        return {
            "steps": len(history) - 1,
            "wall_ms": elapsed * 1e3,
            "initial": {"a0_db": history[0][1], "g25": history[0][2],
                        "pm25": history[0][3], "ugf_mhz": init_ugf / 1e6,
                        "ugf_pm": init_ugf_pm, "isup_ua": history[0][4] * 1e6},
            "final": {"a0_db": fa0_db, "g25": fg25, "pm25": fpm25,
                      "ugf_mhz": ugf_hz / 1e6, "ugf_pm": ugf_pm, "isup_ua": fisup * 1e6},
        }


def make_amp_chain(stages):
    """Build an N-stage DC-biased nonlinear CMOS amplifier chain (5*N parameters)."""
    lines = [
        f"* {stages}-stage biased nonlinear CMOS amplifier chain ({5*stages} parameters).",
        "Vdd vdd 0 1.8",
        "Vg0 n0 0 0.72 ac 1",
        ".model n nmos (level=1 vto=0.4 kp=220u lambda=0.04 gamma=0.3 phi=0.7 cgs=12f cgd=5f)",
    ]
    for i in range(1, stages + 1):
        # Self-biased / AC-coupled stage so bias stays centered even at 80+ stages!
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
    print("\n=== Experiment 2: End-to-End AC Adjoint vs Streaming Centered Differences ===")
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

            # Warmup & capture parameters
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

            # Independent 8-direction seeded random projection check against fresh solves
            rnd = random.Random(492 + stages)
            names = list(params.keys())
            max_rel = 0.0
            for q in ("gain", "ph"):
                for name in names:
                    a = adj_out["results"][q]["derivatives"][name] * params[name]
                    f = fd_out[q][name] * params[name]
                    denom = max(1e-9, abs(f))
                    max_rel = max(max_rel, abs(a - f) / denom)
            # Also check 8 full-vector random directional perturbations via fresh solves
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
    return rows


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--mirch", default=DEFAULT_MIRCH)
    parser.add_argument("--size", action="store_true")
    parser.add_argument("--race", action="store_true")
    parser.add_argument("--trials", type=int, default=5)
    parser.add_argument("--report")
    args = parser.parse_args()
    both = not args.size and not args.race
    report = {}
    if both or args.size:
        report["size"] = run_size(args.mirch)
    if both or args.race:
        report["race"] = run_race(args.mirch, trials=args.trials)
    if args.report:
        Path(args.report).write_text(json.dumps(report, indent=2) + "\n")


if __name__ == "__main__":
    main()
