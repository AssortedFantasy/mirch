"""Replay Ronna V3 with electrical controls and separate diagnostics."""
import math
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from gauntlet import main, near, require
from quetta.replay import check as quetta

CASES = Path(__file__).resolve().parent / "cases"
# Deck, port count, sampling overrides and requested fit limit.
CHANNELS = {
    9: (8, "--band 10Meg 2G 41", ".03"), 10: (2, "--linear 9.99Meg 10.03Meg 161", ".03"),
    21: (2, "", ".02"), 22: (4, "", ".02"), 23: (2, "", ".02"), 29: (6, "", ".03"),
}
# Absolute tolerances on native observations. See README for controls.
TARGETS = {
    1: [("vd3", 0, 1e-8)], 3: [("vo", 5.625421, .0006)],
    4: [("vd1_max", 157.752, .04), ("vd1_min", 6.319, .001)],
    5: [("vo", 214.87990, .0005)],
    6: [("vp_max", .70058056, 1e-6), ("vp_min", .69942896, 1e-6)],
    14: [], 15: [("vctrl_end", .394984597, 1e-6)],
    16: [("ia_rms", 1922.85749, .002), ("vfa_pk", 100.52865, .001)],
    17: [("vout", 29.6287676, .0001)], 18: [("vout", 209.73943, .001)],
    19: [("vo_buck", 5.383859, 2e-5), ("vo_boost", 7.957193, 2e-5)],
    24: [], 25: [("il_avg", 9.23179828, 1e-6)],
    26: [("vout", 21.2714714, 2e-5)], 27: [("vout", 10.820837, 1e-5)],
}


def channel(i, path, replay):
    n, band, limit = CHANNELS[i]
    pins = ["in", "out"] if i == 10 else [f"p{j+1}" for j in range(n)]
    fit = replay.fit(path, pins, band, limit)
    first = fit["dc_s"][0]
    if i in (10, 21):
        # Series crystals open at DC. The BPF has a 10 Mohm shunt.
        near("S11", first[0], 1 if i == 10 else (1e7-50)/(1e7+50), 1e-10)
        near("S21", first[1], 0, 1e-10)
    elif i == 23:
        # Propagate a 1 V output backwards through twelve DC sections.
        v, current = 1, 1/50
        r = .4 + 1/(1/1.2 + 1/.4 + 1/3)
        for _ in range(12):
            current += v/1e5
            v += current*r
        near("S21", first[1], 2/(v+50*current), 1e-10)
    else:
        near("S21", first[1], 100/(100+{9: 2, 22: 12, 29: 10}[i]), 1e-10)
        for other in first[2:]:
            near("DC crosstalk", other, 0, 1e-10)
    return "fit"


def check(i, replay):
    if i in (11, 12, 13):
        return quetta({11: 9, 12: 10, 13: 12}[i], replay)
    path, = CASES.glob(f"{i:02d}_*.cir")
    if i in CHANNELS:
        return channel(i, path, replay)
    measure, invoke = replay.measure, replay.invoke
    control = replay.work / "control.cir"

    def edited(old, new, *flags):
        text = path.read_text()
        require(text.count(old) == 1, old)
        control.write_text(text.replace(old, new))
        return measure(control, *flags)

    if i == 2:
        row = invoke("sensitivity", path, "--wrt", "wn")
        require(row["status"] == "ok" and row["solve"] == "ok", row)
        output = row["results"]["vo"]
        near("vo", output["value"], .74026748, 1e-6)
        lo, hi = [edited("wn=2u", f"wn={w}n", "--generic", "tran.maxstep=.125p")["vo"]
                  for w in (1999, 2001)]
        near("V/m", output["derivatives"]["wn"], (hi-lo)/2e-9, 2)
    elif i == 8:
        code = invoke("pss", path, "--warmup", "200u", "--period", "10u", "--probe", "out",
                      "--pac", "Vin", "1e3", "2", refusal=("E_STEPS", "Shooting trial"))
        drift = edited(".tran to=300u", ".tran to=210u\n.measure a v(out) at=200u\n"
                       ".measure b v(out) at=210u")
        near("output charge change (µC)", 22*(drift["b"]-drift["a"]), -3.96, .03)
        return code
    elif i == 28:
        code = invoke("pss", path, "--warmup", "500n", "--period", "100n", "--probe", "out",
                      refusal=("E_PSS", "v(out) changed by"))
        transient = edited(".tran to=1u", ".tran to=4u\n.measure a v(out) at=500n\n"
                           ".measure b v(out) at=600n\n.measure c v(out) at=3u\n.measure d v(out) at=4u")
        near("cycle drift", transient["b"]-transient["a"], -.00265, .00003)
        near("change over ten later cycles", transient["d"]-transient["c"], .148, .001)
        return code
    elif i in (7, 20):
        options = ("--warmup 15u --rise c 5.0 --probe c" if i == 7 else
                   "--warmup 500n --period 100n --probe c --pnoise @all 1meg 2")
        row = invoke("pss", path, *options.split())
        for key in ("scaled_residual", "scaled_correction"):
            require(0 <= row[key] <= 1, (key, row[key]))
        if i == 7:
            near("period (ns)", row["period_s"]*1e9, 52.04652, .0001)
            near("collector mean", row["mean_v"], 5, 1e-7)
            near("swing", row["ripple_pp_v"], 8.26556, .001)
        else:
            near("V²/Hz", row["pnoise"]["contribution_v2_per_hz"], 1.03893064036e-15, 1e-21)
        return "periodic"
    else:
        observations = measure(*replay.with_tt(path)) if i == 6 else measure(path)
        for name, expected, tolerance in TARGETS[i]:
            near(name, observations[name], expected, tolerance)
        if i == 1:
            peak = edited("to=3u\n.measure vd3 v(d3) at=2.25u", "to=2u\n.measure vd3 v(d3) at=2u")
            near("third derivative", peak["vd3"], -(.2*math.pi)**3, 1e-7)
        if i == 14:
            edges = edited(".end", ".measure a v(n1) rise=5 level=.6\n"
                           ".measure b v(n1) rise=6 level=.6\n.end")
            near("edge (ns)", edges["a"]*1e9, 3.758917, 1e-5)
            near("period (ps)", (edges["b"]-edges["a"])*1e12, 931.344, .01)
            # A width and load change exposes the same BSIM4 charge
            # cancellation at clamp release on other CPUs.
            ring = control.read_text().replace("w=2u", "w=1.95u").replace("0 10f", "0 8f")
            control.write_text(ring)
            edges = measure(control)
            near("lighter ring edge (ns)", edges["a"]*1e9, 3.625894, 1e-5)
            near("lighter ring period (ps)", (edges["b"]-edges["a"])*1e12, 898.617, .01)
        if i == 24:
            orders = [(1, 0), (0, 1), (2, -1), (-1, 2)]
            spectra = edited(".end", "".join(f".measure a{j} v(d2) mag k={k} l={l}\n"
                                             for j, (k, l) in enumerate(orders)) + ".end")
            for j, target in enumerate((.034431942, .034096966, 4.724558e-6, 4.959885e-6)):
                near(f"tone {orders[j]}", spectra[f"a{j}"], target, target*.001)
    return "solved"


if __name__ == "__main__":
    raise SystemExit(main(__doc__, check, 29, cmg=6))
