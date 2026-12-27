"""Check a Mirch CLI using repeatable scripts, physical invariants and optional references."""
from __future__ import annotations

import argparse
import csv
import json
import math
import os
import platform
import shlex
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any

import benchmark
import inductor
import moving_cap_oracle as oracles
import storage
from runner import (ENV, ROOT, checked_wave, digest, mirch_to_ngspice_cmg, parse_rows, run_command,
                    run_mirch_json, run_wave, values, wave_crossing, wave_integral)


def falsify_f1_distinct_bias_stress(
    candidate: Path,
    osdi: Path | None,
    ngspice: Path | None,
    timeout: float,
) -> dict[str, Any]:
    """F1. Compare simultaneous and staggered inputs, loads and pulse heights."""
    n_dev = 16

    def build_bank(family: str, distinct: bool) -> str:
        lines = [f"* F1 {family} {'distinct' if distinct else 'identical'} N={n_dev}"]
        vdd = 0.8 if family == "cmg" else 1.2
        lines.append(f"Vdd vdd 0 {vdd}")
        if family == "cmg":
            lines.append(".model nf nmos (level=111 rdsmod=2)")
            lines.append(".model pf pmos (level=111 rdsmod=2)")
        else:
            lines.append(".model nb nmos (level=54 version=4.8.3 vth0=0.40 u0=0.05)")
            lines.append(".model pb pmos (level=54 version=4.8.3 vth0=-0.40 u0=0.025)")
        for i in range(n_dev):
            delay_p = 50.0 + (i * 12.0 if distinct else 0.0)
            rise_p = 20.0 + (i * 1.5 if distinct else 0.0)
            v_hi = vdd - (i * 0.004 if distinct else 0.0)
            c_f = 2.0 + (i * 0.1 if distinct else 0.0)
            lines.append(f"Vin{i} in_s{i} 0 pulse(0 {v_hi:.6f} {delay_p:.3f}p {rise_p:.3f}p {rise_p:.3f}p 250p 1n)")
            lines.append(f"Rdrv{i} in_s{i} in{i} 100")
            if family == "cmg":
                lines.append(f"Mn{i} out{i} in{i} 0 0 nf l=30n nfin=3")
                lines.append(f"Mp{i} out{i} in{i} vdd vdd pf l=30n nfin=5")
            else:
                lines.append(f"Mn{i} out{i} in{i} 0 0 nb w=1u l=180n")
                lines.append(f"Mp{i} out{i} in{i} vdd vdd pb w=2u l=180n")
            lines.append(f"Cl{i} out{i} 0 {c_f:.4f}f")
        lines.append(".tran to=600p maxstep=2p rtol=1e-4 atol=1e-6")
        lines.append(f".measure first_fall v(out0) fall=1 level={vdd/2}")
        lines.append(f".measure mid_fall v(out{n_dev//2}) fall=1 level={vdd/2}")
        lines.append(f".measure last_fall v(out{n_dev-1}) fall=1 level={vdd/2}")
        lines.append(".measure charge i(Vdd) integral")
        lines.append(".end")
        return "\n".join(lines) + "\n"

    families = ["bsim4"] + (["cmg"] if osdi else [])
    results: dict[str, Any] = {}
    overall_pass = True

    for fam in families:
        fam_out: dict[str, Any] = {}
        for mode, distinct in [("identical", False), ("distinct", True)]:
            deck = build_bank(fam, distinct)
            use_osdi = osdi if fam == "cmg" else None
            try:
                rc, rows, err, ws = run_mirch_json(
                    candidate, ["--generic", "-"], osdi=use_osdi, stdin_text=deck, timeout=timeout,
                )
            except TimeoutError as exc:
                overall_pass = False
                fam_out[mode] = dict(passed=False, status="timeout", error=str(exc))
                continue
            if rc != 0 or not rows or rows[0]["status"] != "ok":
                overall_pass = False
                fam_out[mode] = {"passed": False, "error": err[:300] or rows}
                continue
            cand_vals = values(rows[0], dict(first_fall="s", mid_fall="s", last_fall="s", charge="C"))
            entry: dict[str, Any] = {
                "candidate_wall_ms": ws * 1e3,
                "candidate_sim_ms": rows[0]["stats"]["seconds"] * 1e3,
                "candidate_steps": rows[0]["stats"]["steps"],
                "values": cand_vals,
            }
            if distinct:
                ok = 0 < cand_vals["first_fall"] < cand_vals["mid_fall"] < cand_vals["last_fall"] < 600e-12
            else:
                ok = max(abs(cand_vals[k] - cand_vals["first_fall"]) for k in ("mid_fall", "last_fall")) < 1e-15
            entry["passed"] = ok and 0 < cand_vals["first_fall"] < 600e-12 and cand_vals["charge"] < 0
            overall_pass &= entry["passed"]
            if ngspice:
                ng_body = deck.partition(".tran")[0]
                if fam == "cmg":
                    ng_body = mirch_to_ngspice_cmg(ng_body)
                vdd = 0.8 if fam == "cmg" else 1.2
                probes = ["v(out0)", f"v(out{n_dev//2})", f"v(out{n_dev-1})", "i(vdd)"]
                ts, wdata, ng_ws, _ = run_wave(
                    ngspice, ng_body, probes, stop=600e-12, step="0.5p", reltol="1e-5",
                    chgtol="1e-18", method="trap", osdi=use_osdi,
                )
                ref = {
                    "first_fall": wave_crossing(ts, wdata["v(out0)"], vdd / 2, "fall"),
                    "mid_fall": wave_crossing(ts, wdata[f"v(out{n_dev//2})"], vdd / 2, "fall"),
                    "last_fall": wave_crossing(ts, wdata[f"v(out{n_dev-1})"], vdd / 2, "fall"),
                    "charge": wave_integral(ts, wdata["i(vdd)"]),
                }
                t_err = max(abs(cand_vals[k] - ref[k]) for k in ("first_fall", "mid_fall", "last_fall"))
                q_rel = abs(cand_vals["charge"] - ref["charge"]) / max(1e-18, abs(ref["charge"]))
                ok = (t_err < 1e-12) and (q_rel < 5e-3)
                entry["ngspice_ref_ms"] = ng_ws * 1e3
                entry["max_timing_err_s"] = t_err
                entry["charge_rel_err"] = q_rel
                entry["passed"] &= ok
                overall_pass &= ok
            fam_out[mode] = entry
        if "identical" in fam_out and "distinct" in fam_out:
            id_ms = fam_out["identical"].get("candidate_sim_ms", 0.0)
            di_ms = fam_out["distinct"].get("candidate_sim_ms", 0.0)
            fam_out["distinct_to_identical_sim_ratio"] = di_ms / id_ms if id_ms > 0 and di_ms > 0 else None
        results[fam] = fam_out

    return {"id": "F1_distinct_bias_stress", "passed": overall_pass, "details": results}


def falsify_f2_sd_reversal_symmetry(
    candidate: Path,
    osdi: Path | None,
    ngspice: Path | None,
    bsim4: bool,
) -> dict[str, Any]:
    """F2. Compare extrema, crossings and charge after a D/S swap for symmetric cards."""
    cases = [
        ("level1_mos", ".model nm nmos (level=1 vto=0.35 kp=200u lambda=0.05)", "w=2u l=180n", False, True),
    ]
    if bsim4:
        cases.append(("bsim4_54", ".model nm nmos (level=54 version=4.8.3 vth0=0.35 u0=0.05)", "w=2u l=180n", False, False))
    if osdi:
        cases.append(("cmg_111", ".model nm nmos (level=111 rdsmod=1)", "l=30n nfin=4", True, False))

    details: dict[str, Any] = {}
    overall_pass = True
    for name, model_card, geom, is_cmg, ext_caps in cases:
        def make_free_deck(swapped: bool) -> str:
            d_pin, s_pin = ("out", "src") if swapped else ("src", "out")
            ov = "Cgd g src 1f\nCgs g out 1f\n" if ext_caps else ""
            return (
                f"* F2 S/D reversal {name} swapped={swapped}\n"
                f"Vg g 0 1.2\n"
                f"Vsrc src 0 pwl(0 0.0 100p 0.8 250p 0.8 350p 0.0 500p 0.0)\n"
                f"M1 {d_pin} g {s_pin} 0 nm {geom}\n"
                f"{ov}"
                f"Cout out 0 10f\n"
                f"Rleak out 0 100k\n"
                f"{model_card}\n"
                f".tran to=500p maxstep=1p rtol=1e-5 atol=1e-8\n"
                f".measure v_rise v(out) rise=1 level=0.4\n"
                f".measure v_fall v(out) fall=1 level=0.4\n"
                f".measure v_peak v(out) max\n"
                f".measure v_end v(out) at=500p\n"
                f".measure q_src i(Vsrc) integral\n"
                f".end\n"
            )

        use_osdi = osdi if is_cmg else None
        rc1, r1, e1, _ = run_mirch_json(candidate, ["--generic", "-"], osdi=use_osdi, stdin_text=make_free_deck(False))
        rc2, r2, e2, _ = run_mirch_json(candidate, ["--generic", "-"], osdi=use_osdi, stdin_text=make_free_deck(True))
        if rc1 != 0 or rc2 != 0 or r1[0]["status"] != "ok" or r2[0]["status"] != "ok":
            overall_pass = False
            details[name] = {"passed": False, "err1": e1[:200], "err2": e2[:200]}
            continue
        units = dict(v_rise="s", v_fall="s", v_peak="V", v_end="V", q_src="C")
        v1, v2 = values(r1[0], units), values(r2[0], units)
        swap_v_diff = max(abs(v1[k] - v2[k]) for k in ("v_peak", "v_end"))
        swap_t_diff = max(abs(v1[k] - v2[k]) for k in ("v_rise", "v_fall"))
        swap_q_diff = abs(v1["q_src"] - v2["q_src"])
        ok = (swap_v_diff < 1e-11 and swap_t_diff < 1e-14 and swap_q_diff < 1e-18
              and 0 < v1["v_rise"] < v1["v_fall"] < 500e-12
              and v1["v_peak"] > 0.4 and v1["v_end"] < 0.4)

        entry: dict[str, Any] = {
            "swap_v_diff": swap_v_diff,
            "swap_t_diff": swap_t_diff,
            "swap_q_diff": swap_q_diff,
            "values": v1,
        }
        if ngspice:
            ng_body = make_free_deck(False).partition(".tran")[0]
            if is_cmg:
                ng_body = mirch_to_ngspice_cmg(ng_body)
            ts, wdata, _, _ = run_wave(
                ngspice, ng_body, ["v(out)", "i(vsrc)"], stop=500e-12, step="0.2p", reltol="1e-7", osdi=use_osdi,
            )
            ref_rise = wave_crossing(ts, wdata["v(out)"], 0.4, "rise")
            ref_fall = wave_crossing(ts, wdata["v(out)"], 0.4, "fall")
            ref_end = wdata["v(out)"][-1]
            ref_q = wave_integral(ts, wdata["i(vsrc)"])
            ng_t_err = max(abs(v1["v_rise"] - ref_rise), abs(v1["v_fall"] - ref_fall))
            ng_v_err = abs(v1["v_end"] - ref_end)
            ng_q_err = abs(v1["q_src"] - ref_q)
            entry["ngspice_t_err"] = ng_t_err
            entry["ngspice_v_err"] = ng_v_err
            entry["ngspice_q_err"] = ng_q_err
            ok = ok and (ng_t_err < 2e-13) and (ng_v_err < 5e-5) and (ng_q_err < 5e-17)
        entry["passed"] = ok
        overall_pass &= ok
        details[name] = entry

    return {"id": "F2_sd_reversal_symmetry", "passed": overall_pass, "details": details}


def falsify_f3_inactive_vs_active_coupling(
    candidate: Path,
    ngspice: Path | None,
) -> dict[str, Any]:
    """F3: Inactive vs active switching ratio + weakly coupled victim trap.

    A 0.5 fF capacitor couples the active output to the last cell.
    """
    n_total = 64

    def build_bank(k_active: int) -> str:
        lines = [
            f"* F3 activity bank N={n_total} active={k_active}",
            "Vdd vdd 0 1.8",
            "Vin_act act 0 pulse(0 1.8 100p 30p 30p 300p 1n)",
            "Vin_quiet quiet 0 0",
            ".model nm nmos (level=1 vto=0.45 kp=200u lambda=0.04)",
            ".model pm pmos (level=1 vto=-0.45 kp=100u lambda=0.04)",
        ]
        for i in range(n_total):
            inp = "act" if i < k_active else "quiet"
            lines.append(f"Mn{i} out{i} {inp} 0 0 nm w=1u l=180n")
            lines.append(f"Mp{i} out{i} {inp} vdd vdd pm w=2u l=180n")
            lines.append(f"Cl{i} out{i} 0 10f")
        # Weak coupling capacitor from active cell 0 to quiet victim cell (N-1)!
        lines.append(f"Cxtalk out0 out{n_total-1} 0.5f")
        lines.append(".tran to=700p maxstep=2p rtol=1e-5 atol=1e-8")
        lines.append(".measure act_fall v(out0) fall=1 level=0.9")
        lines.append(f".measure victim_min v(out{n_total-1}) min")
        lines.append(f".measure victim_max v(out{n_total-1}) max")
        lines.append(".measure charge i(Vdd) integral")
        lines.append(".end")
        return "\n".join(lines) + "\n"

    # Ground truth on k=1 from ngspice
    deck1 = build_bank(1)
    deck64 = build_bank(64)
    ref_victim_min = None
    if ngspice:
        ts, wd, _, _ = run_wave(
            ngspice, deck1.partition(".tran")[0], ["v(out0)", f"v(out{n_total-1})"],
            stop=700e-12, step="0.5p", reltol="1e-7",
        )
        ref_victim_min = min(wd[f"v(out{n_total-1})"])

    out: dict[str, Any] = {"ngspice_victim_min_k1": ref_victim_min}
    overall_pass = True
    for mode_name, extra in [("auto", []), ("generic", ["--generic"])]:
        m_out: dict[str, Any] = {}
        for k, dk in [(1, deck1), (64, deck64)]:
            rc, rows, err, ws = run_mirch_json(candidate, [*extra, "-"], stdin_text=dk)
            if rc != 0 or not rows or rows[0]["status"] != "ok":
                overall_pass = False
                m_out[f"k{k}"] = {"passed": False, "error": err[:200]}
                continue
            vals = values(rows[0], dict(act_fall="s", victim_min="V", victim_max="V", charge="C"))
            glitch_depth = 1.8 - vals["victim_min"]
            ok = vals["victim_min"] < 1e-3 and vals["charge"] < -1e-13
            err_v = None
            if k == 1:
                ok = 0.01 < glitch_depth < 0.05 and vals["charge"] < 0
                if ref_victim_min is not None:
                    err_v = abs(vals["victim_min"] - ref_victim_min)
                    ok = ok and (err_v < 2e-4)
            ok &= 100e-12 < vals["act_fall"] < 200e-12 and vals["victim_max"] >= 1.799
            overall_pass &= ok
            m_out[f"k{k}"] = {
                "act_fall": vals["act_fall"], "victim_max": vals["victim_max"],
                "passed": ok,
                "wall_ms": ws * 1e3,
                "sim_ms": rows[0]["stats"]["seconds"] * 1e3,
                "method": rows[0]["stats"]["method"],
                "steps": rows[0]["stats"].get("steps"),
                "victim_min": vals["victim_min"],
                "victim_glitch_v": glitch_depth,
                "victim_err_vs_ngspice": err_v,
                "charge": vals["charge"],
            }
        if m_out["k1"].get("sim_ms", 0) > 0 and "sim_ms" in m_out["k64"]:
            m_out["k64_to_k1_sim_ratio"] = m_out["k64"]["sim_ms"] / m_out["k1"]["sim_ms"]
        out[mode_name] = m_out

    for group in ("k1", "k64"):
        auto, generic = out["auto"][group], out["generic"][group]
        if auto["passed"] and generic["passed"]:
            limits = dict(act_fall=1e-13, victim_min=2e-4, victim_max=2e-4, charge=5e-17)
            score = benchmark.score(auto, generic, limits)
            auto["score_vs_generic"] = score
            auto["passed"] &= score <= 1
            overall_pass &= auto["passed"]
    return {"id": "F3_inactive_vs_active_coupling", "passed": overall_pass, "details": out}


def falsify_f4_private_nodes_and_rebind(
    candidate: Path,
    osdi: Path | None,
) -> dict[str, Any]:
    """F4: Private internal node mutation, branch index preservation, and E_OSDI recovery."""
    base_wave = (ROOT / "models/mixed/buffer.cir").read_text()
    circuit = base_wave.partition(".tran")[0]
    ac_deck = (
        ".param sheet=10 series=1\n"
        + "\n".join("Vin in 0 0.41 ac 1" if l.startswith("Vin ") else l for l in circuit.splitlines())
        .replace("rsh=10", "rsh={sheet}")
        .replace("rdsmod=1", "rdsmod={series}")
        + "\n.ac freq=1G\n"
        + ".measure mid_r v(mid) real\n.measure out_r v(out) real\n"
        + ".measure bulk_r i(Vbulk) real\n.measure fin_r i(Vfin) real\n.end\n"
    )
    with tempfile.TemporaryDirectory() as tmp:
        p = Path(tmp)
        (p / "ac.cir").write_text(ac_deck)
        # Inspect private node allocation
        irc, irows, ierr, _ = run_mirch_json(candidate, ["--inspect", str(p / "ac.cir")], osdi=osdi)
        if irc != 0 or not irows:
            return {"id": "F4_private_nodes_and_rebind", "passed": False, "error": ierr[:300]}
        pins = {d["name"]: d.get("internal_nodes", []) for d in irows[0]["devices"] if "level" in d}
        node_counts = [len(pins.get(d, [])) for d in ("Mfn", "Mbp", "Mfp", "Mbn")]
        unique_priv = len({n for grp in pins.values() for n in grp})

        edits = [
            "", "Vin.dc=0.4", "sheet=0", "series=2", "Mfp.nfin=7 Mbp.w=3u",
            "Mfn.l=0.1n", "", "Cload.c=3f", "",
        ]
        script = "".join(f"r{i} {'-' if i else 'ac.cir'} {e}\n" for i, e in enumerate(edits))
        brc, brows, berr, bws = run_mirch_json(
            candidate, ["--batch", "--reuse"], osdi=osdi, stdin_text=script, cwd=p,
        )
        ok = (node_counts == [3, 2, 3, 2]) and (unique_priv == 10) and (brc == 1) and (len(brows) == len(edits))
        mismatches = []
        for idx, (row, edit) in enumerate(zip(brows, edits)):
            if row.get("case") != f"r{idx}":
                raise ValueError(f"Unexpected batch case at index {idx}")
            if edit == "Mfn.l=0.1n":
                if (row.get("status") != "invalid" or row.get("solve") != "not_run"
                        or row.get("error", {}).get("code") != "E_OSDI"):
                    ok = False
                    mismatches.append({"edit": edit, "got": row})
                continue
            frc, frows, _, _ = run_mirch_json(
                candidate, [str(p / "ac.cir"), *edit.split()], osdi=osdi, cwd=p,
            )
            if frc != 0 or not frows or frows[0]["status"] != "ok":
                ok = False
                mismatches.append({"edit": edit, "fresh_failed": True})
                continue
            fresh = values(frows[0])
            replay = values(row)
            if replay != fresh or (edit and replay == values(brows[0])):
                ok = False
                mismatches.append({"edit": edit, "fresh": fresh, "replay": replay})
        return {
            "id": "F4_private_nodes_and_rebind",
            "passed": ok,
            "details": {
                "private_node_counts": node_counts,
                "unique_private_nodes": unique_priv,
                "batch_wall_ms": bws * 1e3,
                "mismatches": mismatches,
            },
        }


def falsify_f5_tiny_residuals_and_kcl(candidate: Path) -> dict[str, Any]:
    """F5: 400V common-mode invariance (hidden-pulse alias test) + post-hoc trace KCL/Q audit."""
    # Part 1: 400V common-mode invariance on tests/cases/alias-small.cir
    alias_deck = ROOT / "tests/cases/alias-small.cir"
    rc0, r0, _, _ = run_mirch_json(candidate, ["--generic", str(alias_deck), "Vbase.dc=0"])
    rc4, r4, _, _ = run_mirch_json(candidate, ["--generic", str(alias_deck)])
    cm_ok = False
    cm_diff = {}
    cm_scores = {}
    if rc0 == 0 and rc4 == 0 and r0[0]["status"] == "ok" and r4[0]["status"] == "ok":
        units = dict(peak="A", enter="s", exit="s", charge="C")
        v0, v4 = values(r0[0], units), values(r4[0], units)
        cm_diff = {k: abs(v0[k] - v4[k]) for k in v0}
        # Exact theoretical peak is 16.66667 uA, crossing times must match regardless of 400V offset!
        # u=t/1ns. Before u=3/4, -I=0.0002*(u-1/2)^2 for u>1/2.
        # Then -I=0.0004*(v/2-3*v*v/2) with v=1-u. Integrate both pieces.
        expected = dict(peak=-1e-4/6, enter=.7e-9, exit=(1-(.5-math.sqrt(.13))/3)*1e-9,
                        charge=-1e-13/24)
        limits = dict(peak=1e-8, enter=1e-12, exit=1e-12, charge=1e-17)
        cm_scores = dict(offset0=benchmark.score(v0, expected, limits),
                         offset400=benchmark.score(v4, expected, limits),
                         difference=benchmark.score(v0, v4, limits))
        cm_ok = max(cm_scores.values()) <= 1

    # Part 2: Independent post-hoc trace KCL & charge conservation check on a nonlinear diode-RC circuit
    nl_deck = (
        "* F5 post-hoc KCL & charge conservation\n"
        "Vin in 0 pulse(0 1.2 10n 5n 5n 50n 200n)\n"
        "R1 in mid 500\n"
        "D1 mid out dmod\n"
        "C1 mid 0 2p\n"
        "C2 out 0 5p\n"
        "R2 out 0 2k\n"
        ".model dmod d (is=1e-14 n=1.0)\n"
        ".tran to=150n maxstep=0.5n rtol=1e-6 atol=1e-9\n"
        ".measure q_in i(Vin) integral\n"
        ".measure v_mid_end v(mid) at=150n\n"
        ".measure v_out_end v(out) at=150n\n"
        ".end\n"
    )
    kcl_ok = False
    q_balance_err = math.inf
    with tempfile.TemporaryDirectory() as tmp:
        tr = Path(tmp) / "f5.csv"
        rc, rows, err, _ = run_mirch_json(candidate, ["--trace", str(tr), "-"], stdin_text=nl_deck)
        if rc == 0 and rows and rows[0]["status"] == "ok" and tr.exists():
            obs = values(rows[0], dict(q_in="C", v_mid_end="V", v_out_end="V"))
            with tr.open(newline="") as f:
                rdr = csv.reader(f)
                hdr = next(rdr)
                data = [[float(x) for x in r] for r in rdr if r]
            ts, _ = checked_wave(hdr, data, [h.lower() for h in hdr[1:]], 150e-9)
            v_mid = [r[hdr.index("v(mid)")] for r in data]
            v_out = [r[hdr.index("v(out)")] for r in data]
            i_vin = [r[hdr.index("i(Vin)")] for r in data]
            # Global conservation: -int i(Vin) dt == C1*(vmid(T)-vmid(0)) + C2*(vout(T)-vout(0)) + int v_out/R2 dt!
            q_delivered = -wave_integral(ts, i_vin)
            q_c1 = 2e-12 * (v_mid[-1] - v_mid[0])
            q_c2 = 5e-12 * (v_out[-1] - v_out[0])
            q_r2 = wave_integral(ts, [v / 2000.0 for v in v_out])
            q_balance_err = abs(q_delivered - (q_c1 + q_c2 + q_r2))
            q_rel = q_balance_err / max(1e-18, abs(q_delivered))
            # Also check Mirch's reported integral matches trace trapezoidal integral!
            meter_diff = abs(obs["q_in"] + q_delivered)
            if obs["v_mid_end"] != v_mid[-1] or obs["v_out_end"] != v_out[-1]:
                raise ValueError("End voltage meters do not match the last trace sample")
            kcl_ok = q_delivered > 1e-12 and q_rel < 1e-4 and meter_diff < 1e-17
        else:
            q_rel = math.inf
            meter_diff = math.inf

    return {
        "id": "F5_tiny_residuals_and_kcl_audit",
        "passed": cm_ok and kcl_ok,
        "details": {
            "common_mode_400v_ok": cm_ok,
            "common_mode_scores": cm_scores,
            "common_mode_400v_diffs": cm_diff,
            "posthoc_charge_balance_ok": kcl_ok,
            "posthoc_charge_balance_err_C": q_balance_err,
            "posthoc_charge_balance_rel": q_rel,
            "meter_vs_trace_integral_diff_C": meter_diff,
        },
    }


def falsify_f6_decision_preservation(
    candidate: Path,
    osdi: Path | None,
    ngspice: Path | None,
    xyce: Path | None,
) -> dict[str, Any]:
    """F6: Decision preservation across 4 adversarial circuits (including held-out kickback latch)."""
    details: dict[str, Any] = {}
    overall_pass = True

    def decision(path, flags, winner):
        res = run_command([str(candidate), "compare", str(path), *flags, "--json"])
        rows = parse_rows(res["stdout"])
        row = rows[0] if len(rows) == 1 else {}
        ok = (res["rc"] == 0 and row.get("status") == "preferred" and row.get("winner") == winner
              and row.get("remaining") == [winner] and row.get("failures") == {})
        return dict(passed=ok, rc=res["rc"], status=row.get("status"), winner=row.get("winner"),
                    expected=winner, wall_ms=res["wall_s"]*1e3,
                    error=res["stderr"][:320] or row.get("failures"))

    chain = ROOT / "examples/cell/chain.cir"
    energy = ["--energy", "charge", "Vdd", "1aJ", "--generic"]
    details["chain_sign_reversal"] = decision(
        chain, ["--vary", "C6.c", "10.185f", "10.186f", "--minimize", "t50", "0.2fs", *energy],
        "C6.c=10.185f")
    details["attosecond_deadline"] = decision(
        chain, ["--vary", "Mp6.w", "3u", "4u", "--at-most", "t50", "1.16892894ns", *energy],
        "Mp6.w=3u")
    if osdi:
        details["mixed_buffer_compare"] = decision(
            benchmark.MIXED, ["--osdi", str(osdi), "--vary", "Cload.c", "2f", "3f",
                              "--minimize", "output_rise", "1ps"], "Cload.c=2f")

    # 4. HELD-OUT UNFAMILIAR CIRCUIT: Clocked regenerative latch with capacitive kickback
    # onto a high-impedance differential sensor (Rsrc=5kOhm). Compare +5mV vs +15mV input
    # overdrive: must resolve to positive differential (qb > q) cleanly, and +15mV resolves
    # strictly faster than +5mV. Cross-check the two inputs separately.
    latch_deck = (
        "* Held-out F6 clocked regenerative comparator with sensor kickback\n"
        "Vdd vdd 0 1.8\n"
        "Vclk clk 0 pulse(0 1.8 100p 20p 20p 800p 2n)\n"
        "Vinp inp_s 0 0.9025\n"
        "Vinn inn_s 0 0.8975\n"
        "Rsrcp inp_s inp 5k\n"
        "Rsrcn inn_s inn 5k\n"
        "Mtail tail clk 0 0 nm w=4u l=180n\n"
        "Mdp dp inp tail 0 nm w=2u l=180n\n"
        "Mdn dn inn tail 0 nm w=2u l=180n\n"
        "Mln q qb dp 0 nm w=2u l=180n\n"
        "Mrn qb q dn 0 nm w=2u l=180n\n"
        "Mlp q qb vdd vdd pm w=3u l=180n\n"
        "Mrp qb q vdd vdd pm w=3u l=180n\n"
        "Mpr1 q clk vdd vdd pm w=2u l=180n\n"
        "Mpr2 qb clk vdd vdd pm w=2u l=180n\n"
        "Ckbp inp dp 1.5f\n"
        "Ckbn inn dn 1.5f\n"
        "Ctail tail 0 2f\n"
        "Cdp dp 0 1f\n"
        "Cdn dn 0 1f\n"
        "Rtail tail 0 10Meg\n"
        "Cq q 0 5f\n"
        "Cqb qb 0 5f\n"
        ".model nm nmos (level=1 vto=0.45 kp=200u lambda=0.04)\n"
        ".model pm pmos (level=1 vto=-0.45 kp=100u lambda=0.04)\n"
        ".tran to=900p maxstep=1p rtol=1e-5 atol=1e-8\n"
        ".measure t_resolve v(qb,q) rise=1 level=0.9\n"
        ".measure kickback_min v(inp) min\n"
        ".measure final_diff v(qb,q) at=900p\n"
        ".end\n"
    )
    with tempfile.TemporaryDirectory() as tmp:
        lp = Path(tmp) / "latch.cir"
        lp.write_text(latch_deck)
        result = decision(lp, ["--b", "Vinp.dc=0.9075", "Vinn.dc=0.8925",
                               "--minimize", "t_resolve", "1ps", "--generic"], "B")
        ok4 = result["passed"]
        points = {}
        for bias, pos, neg in (("5mV", "0.9025", "0.8975"), ("15mV", "0.9075", "0.8925")):
            deck = latch_deck.replace("0.9025", pos).replace("0.8975", neg)
            rc, m_rows, err, _ = run_mirch_json(candidate, ["--generic", "-"], stdin_text=deck)
            if rc:
                raise ValueError(f"Comparator {bias} failed {err[:240]}")
            obs = values(m_rows[0], dict(t_resolve="s", kickback_min="V", final_diff="V"))
            point = {"candidate": obs}
            ok4 &= obs["final_diff"] > 1.7 and obs["kickback_min"] < 0.85
            for name, exe in (("ngspice", ngspice), ("Xyce", xyce)):
                if not exe:
                    continue
                ts, wd, _, _ = run_wave(exe, deck.partition(".tran")[0], ["v(q)", "v(qb)", "v(inp)"],
                                         stop=900e-12, step="0.2p", reltol="1e-6",
                                         method="trap" if name == "ngspice" else "gear", xyce=name == "Xyce")
                diff = [b - a for a, b in zip(wd["v(q)"], wd["v(qb)"])]
                point[name] = dict(t_resolve=wave_crossing(ts, diff, 0.9, "rise"),
                                   kickback_min=min(wd["v(inp)"]), final_diff=diff[-1])
                limits = dict(t_resolve=2e-12, kickback_min=2e-3, final_diff=1e-3)
                ok4 &= benchmark.score(obs, point[name], limits) <= 1
            points[bias] = point
        for name in points["5mV"]:
            ok4 &= points["5mV"][name]["t_resolve"] - points["15mV"][name]["t_resolve"] > 1e-12
        details["kickback_comparator"] = dict(result, passed=ok4, points=points)

    overall_pass = all(item["passed"] for item in details.values())

    return {"id": "F6_decision_preservation", "passed": overall_pass, "details": details}


def falsify_f7_honest_failure_classification(candidate: Path) -> dict[str, Any]:
    """F7: Verify strict separation of invalid input, missing crossing, and solver failure."""
    tests = [
        (
            "unsupported_model_level99",
            ["-"],
            "V1 d 0 1\nV2 g 0 1\nM1 d g 0 0 bad w=1u l=1u\n.model bad nmos (level=99)\n.op\n.measure i i(V1)\n.end\n",
            lambda rc, row: rc == 1 and row.get("status") == "invalid" and row.get("solve") == "not_run"
            and row["error"]["code"] == "E_MODEL",
        ),
        (
            "missing_crossing_incomplete",
            ["-"],
            "V1 in 0 1\nR1 in out 1k\nC1 out 0 1n ic=0\n.tran to=1u init=given\n"
            ".measure miss v(out) rise=1 level=5.0\n.measure endv v(out) at=1u\n.end\n",
            lambda rc, row: (
                rc == 1 and row.get("solve") == "ok" and row.get("status") == "incomplete"
                and row["results"]["miss"]["status"] == "no_crossing_in_window"
                and row["results"]["endv"]["status"] == "ok"
                and abs(row["results"]["endv"]["value"] - (1.0 - math.exp(-1.0))) < 1e-3
            ),
        ),
        (
            "step_limit_solver_failure",
            ["--generic", "-"],
            "V1 in 0 pulse(0 1 0 1n 1n 10n 20n)\nR1 in out 1k\nC1 out 0 1n\n"
            ".tran to=1u maxstep=1n maxsteps=5\n.measure v v(out) at=1u\n.end\n",
            lambda rc, row: (
                rc == 1 and row.get("solve") == "failed" and row.get("status") == "failed"
                and row.get("error", {}).get("code") == "E_STEPS"
            ),
        ),
        (
            "singular_vsource_loop",
            ["-"],
            "V1 a 0 1\nV2 a 0 2\n.op\n.measure va v(a)\n.end\n",
            lambda rc, row: rc == 1 and row.get("status") == "failed" and row.get("solve") == "failed"
            and row["error"]["code"] in ("E_CONFLICT", "E_SINGULAR"),
        ),
        (
            "mi_dimension_mismatch",
            ["--mi", "-"],
            "net out\nc1 = C(out, 0, 1V)\nop1 = op()\nx = op1.v(out)\n",
            lambda rc, row: rc == 1 and row.get("status") == "invalid" and row.get("solve") == "not_run"
            and row["error"]["code"] == "E_UNIT",
        ),
    ]
    details: dict[str, Any] = {}
    overall_pass = True
    for name, flags, deck, predicate in tests:
        rc, rows, err, _ = run_mirch_json(candidate, flags, stdin_text=deck)
        row = rows[0] if rows else {}
        ok = predicate(rc, row)
        overall_pass &= ok
        details[name] = {
            "passed": ok, "rc": rc, "status": row.get("status"),
            "solve": row.get("solve"), "error_code": row.get("error", {}).get("code"),
        }
    return {"id": "F7_honest_failure_classification", "passed": overall_pass, "details": details}


def falsify_f8_rejected_step_and_return(candidate: Path, osdi: Path | None, bsim4: bool) -> dict[str, Any]:
    """F8: Forced step rejection invariance + exact return-to-baseline across formats."""
    # Forced step rejection: steep diode-capacitor PWL where huge maxstep forces multiple rejections
    diode_deck = (
        "* F8 forced step rejection invariance\n"
        "Vin in 0 pwl(0 0 10n 0 10.1n 2.0 30n 2.0 30.1n -1.0 50n -1.0)\n"
        "R1 in mid 100\n"
        "D1 mid out dmod\n"
        "C1 out 0 10p\n"
        "R2 out 0 10k\n"
        ".model dmod d (is=1e-14 n=1)\n"
        ".tran to=50n maxstep=10n rtol=1e-6 atol=1e-9\n"
        ".measure v_rise v(out) rise=1 level=0.5\n"
        ".measure v_end v(out) at=50n\n"
        ".measure q_in i(Vin) integral\n"
        ".end\n"
    )
    rc_rej, r_rej, _, _ = run_mirch_json(candidate, ["--generic", "-"], stdin_text=diode_deck)
    tight_deck = diode_deck.replace("maxstep=10n", "maxstep=0.05n")
    rc_ref, r_ref, _, _ = run_mirch_json(candidate, ["--generic", "-"], stdin_text=tight_deck)
    rej_ok = False
    rej_info: dict[str, Any] = {}
    if rc_rej == 0 and rc_ref == 0 and r_rej[0]["status"] == "ok" and r_ref[0]["status"] == "ok":
        n_rej = r_rej[0]["stats"]["rejected"]
        units = dict(v_rise="s", v_end="V", q_in="C")
        v1, v2 = values(r_rej[0], units), values(r_ref[0], units)
        t_diff = abs(v1["v_rise"] - v2["v_rise"])
        v_diff = abs(v1["v_end"] - v2["v_end"])
        q_diff = abs(v1["q_in"] - v2["q_in"])
        rej_ok = (n_rej >= 3) and (t_diff < 5e-12) and (v_diff < 1e-4) and (q_diff < 1e-14)
        rej_info = {
            "forced_rejections": n_rej, "t_diff_s": t_diff,
            "v_diff_V": v_diff, "q_diff_C": q_diff, "passed": rej_ok,
        }

    ret_details = {}
    if bsim4:
        path = ROOT / "models/bsim4/inverter.cir"
        ret_details["bsim4"] = benchmark.lifecycle(
            candidate, [], [(path, e) for e in ("", "Mp.w=4u", "Cload.c=5f", "")])
    if osdi:
        path = ROOT / "models/osdi/inverter.cir"
        ret_details["cmg"] = benchmark.lifecycle(
            candidate, ["--osdi", str(osdi)], [(path, e) for e in ("", "Mp.nfin=9", "Cload.c=3f", "")])
    return dict(id="F8_rejected_step_and_return", passed=rej_ok,
                details=dict(forced_rejection_invariance=rej_info, return_to_baseline=ret_details))


def references():
    data = oracles.self_test()
    info = {name: len(cases) for name, cases in data.items()}
    info["candidate_exercised"] = False
    return dict(id="F9_reference_self_test", passed=True, details=info)


def run_check(name, func, *args):
    # A malformed reply, timeout or truncated reference invalidates the case.
    # Retain the first error and continue running unrelated checks.
    try:
        result = func(*args)
        json.dumps(result, allow_nan=False)
        return result
    except (ArithmeticError, AssertionError, OSError, RuntimeError, ValueError, KeyError,
            TypeError, IndexError, AttributeError, csv.Error) as exc:
        return dict(id=name, passed=False, error=f"{type(exc).__name__} {exc}"[:480])


def describe_failure(item):
    if isinstance(item, dict):
        if item.get("passed") is True:
            return ""
        if item.get("engine") and item["engine"] != "candidate" and "score" in item:
            return ""
        if item.get("error"):
            return str(item["error"])[:320]
        if "discrepancy" in item:
            return str(item["discrepancy"])
        for k, child in item.items():
            message = describe_failure(child)
            if message:
                return f"{k} {message}"
        if item.get("passed") is False:
            return str(item)[:320]
    elif isinstance(item, list):
        for i, child in enumerate(item):
            message = describe_failure(child)
            if message:
                return f"{i} {message}"
    return ""


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("audit", "falsify", "all"))
    parser.add_argument("--candidate", type=Path, default=ROOT/"out/mirch")
    parser.add_argument("--baseline", type=Path, help="Optional second Mirch binary for timed sweeps")
    parser.add_argument("--bsim4", action="store_true", help="Include BSIM4 cases")
    parser.add_argument("--osdi", type=Path, help="Include both compact families with the given BSIM-CMG module")
    parser.add_argument("--ngspice", type=Path)
    parser.add_argument("--xyce", type=Path)
    parser.add_argument("--moving-cap", action="store_true", help="Check moving storage and sensitivities")
    parser.add_argument("--sat-inductor", action="store_true", help="Include the experimental saturating winding")
    parser.add_argument("--stress-timeout", type=float, default=120, help="Seconds per F1 subprocess")
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--report", type=Path, help="Write a JSON report")
    parser.add_argument("--show", action="store_true", help="Summarize completed checks")
    args = parser.parse_args()
    if args.repeats < 1 or not 0 < args.stress_timeout < math.inf:
        parser.error("Expected positive repeats and finite positive timeout")
    if args.osdi:
        args.bsim4 = True
    if args.baseline and args.mode == "falsify":
        parser.error("--baseline requires audit or all")
    if (args.sat_inductor or args.moving_cap or (args.bsim4 and not args.osdi)) and args.mode == "audit":
        parser.error("--moving-cap, --sat-inductor and standalone --bsim4 require falsify or all")
    binaries = {}
    for name in ("candidate", "baseline", "osdi", "ngspice", "xyce"):
        path = getattr(args, name)
        if not path:
            continue
        path = path.absolute()
        if not path.is_file() or not os.access(path, os.R_OK if name == "osdi" else os.X_OK):
            parser.error(f"Missing or inaccessible {name} file {path}")
        if args.report and args.report.resolve() == path.resolve():
            parser.error(f"Report path would overwrite {name}")
        setattr(args, name, path)
        binaries[name] = {"path": str(path), "sha256": digest(path)}
    if args.baseline and args.baseline.samefile(args.candidate):
        parser.error("Baseline and candidate must be different files")
    try:
        rev = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT,
                                      text=True, stderr=subprocess.DEVNULL).strip()
    except (OSError, subprocess.CalledProcessError):
        rev = None
    skipped = []
    report = dict(metadata=dict(verifier_git_head=rev, argv=sys.argv, platform=platform.platform(),
                                python=platform.python_version(), env=ENV, binaries=binaries),
                  skipped=skipped)
    checks = []
    if not args.ngspice:
        skipped.append("ngspice comparisons")
    if not args.xyce:
        skipped.append("Xyce comparisons")
    if args.mode in ("audit", "all"):
        audit = {"rc_filter": run_check("rc_filter", benchmark.audit_rc_filter, args)}
        if args.osdi and args.ngspice:
            audit["mixed_buffer"] = run_check("mixed_buffer", benchmark.audit_mixed_buffer, args)
        else:
            skipped.append("mixed-buffer error sweep (requires --osdi and --ngspice)")
        audit["linear"] = run_check("linear", benchmark.audit_linear, args)
        audit["edits"] = run_check("edits", benchmark.audit_edits, args)
        report["audit"] = audit
        checks.extend(audit.items())
    if args.mode in ("falsify", "all"):
        tests = []
        exe, osdi, ng = args.candidate, args.osdi, args.ngspice
        if args.bsim4:
            tests.append(run_check("F1", falsify_f1_distinct_bias_stress, exe, osdi, ng, args.stress_timeout))
        else:
            skipped.append("F1 and BSIM4 cases (requires --bsim4 or --osdi)")
        tests.append(run_check("F2", falsify_f2_sd_reversal_symmetry, exe, osdi, ng, args.bsim4))
        tests.append(run_check("F3", falsify_f3_inactive_vs_active_coupling, exe, ng))
        if osdi:
            tests.append(run_check("F4", falsify_f4_private_nodes_and_rebind, exe, osdi))
        else:
            skipped.append("F4 and CMG cases (requires --osdi)")
        tests.append(run_check("F5", falsify_f5_tiny_residuals_and_kcl, exe))
        tests.append(run_check("F6", falsify_f6_decision_preservation, exe, osdi, ng, args.xyce))
        tests.append(run_check("F7", falsify_f7_honest_failure_classification, exe))
        tests.append(run_check("F8", falsify_f8_rejected_step_and_return, exe, osdi, args.bsim4))
        tests.append(run_check("F9", references))
        if args.moving_cap:
            tests.append(run_check("moving_capacitor", storage.evaluate, exe))
        else:
            skipped.append("moving capacitor and derivatives (requires --moving-cap)")
        if args.sat_inductor:
            for name, drive, opts in [("sat_voltage", False, ()),
                                      ("sat_current", True, ("tran.rtol=1e-6", "tran.atol=1e-9"))]:
                trial = run_check(name, inductor.evaluate, exe, drive, opts)
                tests.append(dict(trial, id=name))
        else:
            skipped.append("experimental saturating inductor (requires --sat-inductor)")
        report["falsify"] = tests
        checks.extend((test["id"], test) for test in tests)
    for name, info in binaries.items():
        path = Path(info["path"])
        if not path.exists() or digest(path) != info["sha256"]:
            error = dict(error=f"{name} changed during evaluation", passed=False)
            report.setdefault("integrity_errors", []).append(error)
            checks.append((name, error))
    report["unmet"] = [{"case": name, "reason": describe_failure(check)}
                       for name, check in checks if not check["passed"]]
    report["passed"] = not report["unmet"]
    if args.report:
        args.report.parent.mkdir(parents=True, exist_ok=True)
        args.report.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    if args.show or not args.report:
        for skip in skipped:
            print("Skipped", skip)
        for name, result in checks:
            if result["passed"]:
                print("Pass", name)
            for p in result.get("pareto_frontier", []):
                print(f"  {p['engine']} {p['setting']} {p['wall_ms']:.3f} ms, score {p['score']:.4g}")
    for failure in report["unmet"]:
        print("Failed", failure["case"], failure["reason"], file=sys.stderr)
    if not report["passed"]:
        print("Replay", shlex.join([sys.executable, *sys.argv]), file=sys.stderr)
    return int(not report["passed"])


if __name__ == "__main__":
    raise SystemExit(main())
