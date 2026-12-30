"""Replay the 23 Quetta V2 reports. Count refusals separately from solves."""
import math
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from gauntlet import main, near, require

CASES = Path(__file__).resolve().parent / "cases"
BANDS = {13: (6, "--band 1Meg 2G 31"), 14: (2, "--band 1Meg 1G 61"),
         15: (2, "--band 9.95Meg 10.05Meg 61"), 22: (4, "--band 10Meg 5G 80"),
         23: (2, "--linear 900Meg 1.1G 161")}
# Measurement, target and absolute error budget in SI units. See README.
EXPECTED = {
    3: ("vo", (.2*math.pi)**2, 5e-6), 4: ("vo", .647235770146, 1e-5),
    5: ("io", .209421335922, 3e-6), 6: ("vo", 1.29297173, 2e-5),
    7: ("vo", 11.29594, .0001), 8: ("vo", 18.30747, 2e-5),
    16: ("vy1", .2*math.pi, 1e-12), 17: ("vy1", .748083094674, 3e-7),
    20: ("vo", 12.0899356, 5e-5), 21: ("vo", 10.6849, .0015),
}


def check(i, replay):
    path, = CASES.glob(f"{i:02d}_*.cir")
    measure, invoke = replay.measure, replay.invoke
    if i in BANDS:
        n, band = BANDS[i]
        pins = ["in", "out"] if i in (14, 15) else [f"p{j+1}" for j in range(n)]
        fit = replay.fit(path, pins, band, ".03" if i < 20 else ".02")
        if i == 22:
            # At DC each lane contains eight 0.5 ohm resistors in series.
            near("S21(0)", fit["dc_s"][0][1], 100/104, 1e-9)
            near("cross coupling at DC", fit["dc_s"][0][2], 0, 1e-9)
        return "fit"

    control = replay.work / "control.cir"
    if i in (9, 10):
        code = "E_HB_NEWTON" if i == 9 else "E_HB_ORDER"
        invoke("run", path, refusal=(code, "sampled mean-square gate current"))
        # Intentionally different current partition. Never change the reported deck.
        control.write_text(path.read_text().replace("igcmod=1", "igcmod=1 pigcd=1"))
        key, target = ("vif", .05027779325) if i == 9 else ("v1", .02874322795)
        near(key, measure(control)[key], target, 1e-6)
        return code
    if i == 18:
        code = invoke("run", path, refusal=("E_ANALYSIS", "integration constant"))
        control.write_text(path.read_text().replace("idt(V(in),", "idt(V(in)-V(y),"))
        near("closed integral", measure(control)["vy1"], 1/math.hypot(1, 2*math.pi), 1e-12)
        return code
    if i == 12:
        code = invoke("pss", path, "--warmup", "10n", "--rise", "ip", "1.2", "--probe", "ip",
                      refusal=("E_PSS", "last rising crossing"))
        control.write_text(path.read_text().replace("to=30n", "to=80n").replace("from=10n", "from=60n"))
        late = measure(control)
        for v in ("vmax", "vmin"):
            near(v, late[v], 1.2, .001)
        return code
    if i in (11, 19):
        if i == 11:
            # Use only the local public TT section. Keep the original deck verbatim.
            row = invoke("pss", *replay.with_tt(path),
                         "--warmup", "10n", "--rise", "ip", ".7", "--probe", "ip")
            period, swing, bias, pins = 1.2465474, .651025, .7, ("ip", "in", "qp", "qn")
            near("quadrature at rising edge", row["states"]["qp"]["start"], .334139, .001)
        else:
            row = invoke("pss", path, "--warmup", "40n", "--period", "1n", "--probe", "vp")
            period, swing, bias, pins = 1, 1.259385, 1.8, ("vp", "vn")
            for name, phase in (("vp", 2.169004), ("vn", 1.323700)):
                near(name, row["states"][name]["start"], phase, .0001)
        for key in ("scaled_residual", "scaled_correction"):
            require(0 <= row[key] <= 1, (key, row[key]))
        near("period (ns)", row["period_s"]*1e9, period, .00005)
        near("swing", row["ripple_pp_v"], swing, .001)
        for pin in pins:
            near(pin, row["states"][pin]["mean"], bias, 2e-5)
        return "periodic"

    if i in (1, 2):
        values = measure(path)
        x, y = values["vx"], values["vy"]
        a, b, offset = (.3, .3, 0) if i == 1 else (.2, .4, .05)
        near("x", x, -a*math.sqrt(max(-y, 1e-6))-offset, 1e-10)
        near("y", y, -b*math.sqrt(max(-x, 1e-6)), 1e-10)
    else:
        key, target, budget = EXPECTED[i]
        near(key, measure(path)[key], target, budget)
        if i in (3, 4, 5):
            for method in ("bdf", "trap", "sdirk2"):
                near(method, measure(path, "tran.method="+method)[key], target, budget)
        if i == 6:
            # On the second gate ramp, correcting the rounded Dd2
            # voltage drop could fail even at a single tick.
            fine = measure(path, "tran.rtol=1e-7", "tran.atol=1e-10", "tran.maxsteps=3000000")
            near("refined forward output", fine[key], 1.292971732, 1e-6)
    return "solved"


if __name__ == "__main__":
    raise SystemExit(main(__doc__, check, 23, cmg=11))
