"""Check coupled startup, periodic measurements and compact-model limits."""
import json
from pathlib import Path
import subprocess
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from gauntlet import main, near, require

CASES = Path(__file__).resolve().parent / "cases"


def check(i, test):
    if i == 1:
        path = CASES / "buck.cir"
        near("startup mean", test.measure(path)["vout_avg"], 4.695984, 2e-5)
        orbit = test.invoke("pss", path, "--warmup", "400u", "--period", "5u", "--probe", "out")
        near("closed mean", orbit["mean_v"], 4.956484, 1e-5)
        near("ripple", orbit["ripple_pp_v"], .0093514, 1e-6)
        means = {key: value["mean"] for key, value in orbit["states"].items()}
        near("volt seconds", means["sw"], means["out"], 1e-7)
        near("compensation current", means["comp"], means["err_i"], 1e-7)
        near("gate current", means["i(Bgate)"], 0, 1e-10)
    elif i in (2, 3):
        path = CASES / ("vco.cir" if i == 2 else "sampler.cir")
        flags = ["tran.method=bdf"] if i == 2 else []
        code = test.invoke("run", path, *flags, refusal=("E_NEWTON", "computed PIGCD"))
        # Different physics. This control isolates the partition law.
        control = test.work / path.name
        control.write_text(path.read_text().replace("igcmod=1", "igcmod=1 pigcd=1"))
        key = "vpp" if i == 2 else "vout_end"
        for method in ("bdf", "trap"):
            value = test.measure(control, "tran.method="+method)[key]
            near("explicit partition", value, 0 if i == 2 else .71033, 1e-6 if i == 2 else 5e-5)
        return code
    elif i in (4, 5):
        path = CASES / ("llc.cir" if i == 4 else "llc_winding.cir")
        baseline = test.measure(path)["vout_avg"]
        refined = test.measure(path, "tran.atol=1e-9", "tran.rtol=1e-6")["vout_avg"]
        near("winding losses", refined, 24.098 if i == 4 else 3.584, .002)
        near("refinement", baseline, refined, .006)
    elif i == 6:
        drive = ("pss", CASES / "wien.cir", "--warmup", "1.2m", "--rise", "out", "0",
                 "--probe", "out", "--phase-noise", "@all", "1k")
        a = test.invoke(*drive, "3")
        b = test.invoke(*drive, "16", "tran.maxstep=50n")
        near("carrier", a["frequency_hz"], 14638.44, 1)
        p = b["phase_noise"]["phase_rad2_per_hz"]
        near("phase PSD", p, 1.744e-12, 2e-15)
        near("sideband refinement", a["phase_noise"]["phase_rad2_per_hz"], p, .015*p)
    elif i == 7:
        drive = ("pss", CASES / "amplifier.cir", "--warmup", "1.5u", "--probe", "out", "--period")
        test.invoke(*drive, "73.7463127n", refusal=("E_PSS",format(1/13.56e6, ".17g")))
        orbit = test.invoke(*drive, str(1/13.56e6))
        near("peak to peak", orbit["ripple_pp_v"], .087524, 5e-5)
    else:
        source = CASES / "ambient.cir"
        data = f"base {source}\nhot - temp=125\nbad - temp=-300\nundo -\n"
        p = subprocess.run([test.args.mirch, "--stream", "--reuse"], input=data,
                           text=True, capture_output=True, timeout=test.args.timeout)
        base, hot, bad, undo = map(json.loads, p.stdout.splitlines())
        require(bad["error"]["code"] == "E_RANGE", bad)
        require(base["results"] == undo["results"], undo)
        direct = test.work / source.name
        direct.write_text(".temp 125\n" + source.read_text())
        near("ambient", hot["results"]["v_end"]["value"], test.measure(direct)["v_end"], 1e-10)
        near("hot output", hot["results"]["v_end"]["value"], .098859, 1e-5)
    return "solved"


if __name__ == "__main__":
    raise SystemExit(main(__doc__, check, 8))
