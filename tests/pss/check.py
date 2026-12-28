"""Exercise the public shooting command and distinguish closure from settling."""
import json
import math
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[2]


def run(*args, deck=None, error=None):
    command = [str(Path(sys.argv[1]).resolve()), "pss", *args]
    result = subprocess.run(command, cwd=ROOT, input=deck, capture_output=True,
                            text=True, timeout=30)
    row = json.loads(result.stdout)
    if error:
        assert result.returncode and row["error"]["code"] == error, (command, row)
        assert "states" not in row
        return
    assert result.returncode == 0 and row["solve"] == "ok", (command, row)
    assert max(row["scaled_residual"], row["scaled_correction"]) <= 1
    return row


def near(value, target, tolerance):
    assert abs(value-target) < tolerance, (value, target, tolerance)


def main():
    # Independent balance: integral L di = 0 and integral C dv = 0.
    # Ripple comes from the two analytic LC arcs in lab/periodic.
    pwm = ("examples/pss/pwm.cir", "--period", "2u", "--probe", "out")
    result = run(*pwm, "--wave", "tran.maxstep=1n")
    near(result["mean_v"], 4.8, 1e-7)
    near(result["states"]["i(Lfilter)"]["mean"], 2, 1e-7)
    near(result["ripple_pp_v"], 6.548431e-3, 20e-9)
    wave = result["wave_s_v"]
    assert len(wave) == result["stats"]["orbit_steps"] + 1
    assert wave[0][0] == 0 and wave[-1][0] == result["period_s"]
    assert all(a[0] < b[0] for a, b in zip(wave, wave[1:]))
    # 1 GOhm x 1 uF. The first cycle changes V by less than atol.
    # Direct endpoint subtraction also loses digits near the true orbit.
    rc = """V1 in 0 pulse(0 1 0 10n 10n 490n 1u)
R1 in out 1G
C1 out 0 1u
.tran to=10u rtol=1e-8 atol=1e-9
.measure val v(out) at=1u
.end
"""
    clock = ("-", "--period", "1u", "--probe", "out")
    slow = run(*clock, deck=rc)
    near(slow["mean_v"], 0.5, 6e-9)
    assert slow["iterations"] > 1

    # A 10,000-Q series resonator has unit complex gain at resonance.
    # Orbit closure alone does not bound the phase error.
    resonator = run("examples/pss/resonance.cir", "--period", "62.83185307179586n",
                    "--probe", "out", "--pac", "Vdrive", "15915494.309189534", "0",
                    "tran.maxstep=1.9p")
    h = resonator["pac"]["sidebands"][0]
    near(complex(h["re"], h["im"]), 1, 1e-4)

    # Checked quantities, native circuit API and a second PAC frequency.
    checked = """net source, out
sig = V(source, 0, pulse(0V, 1V, 0s, 10ns, 10ns, 490ns, 1us))
rr = R(source, out, 1kOhm)
cc = C(out, 0, 1nF)
step = tran(stop=1ms, start=dc)
high = at(step.v(out), 1us)
"""
    response = run("--mi", "-", "--period", "1us", "--probe", "out",
                   "--pac", "sig", "100kHz", "1", deck=checked)
    for b in response["pac"]["sidebands"]:
        target = 0 if b["k"] else 1/(1+.1j*math.tau)
        near(complex(b["re"], b["im"]), target, 1e-6)
    # Nonlinear tank. mu=G sqrt(L/C)=0.1. The weak-damping period
    # correction is mu^2/16. Fundamental power balance gives A=2/sqrt(3).
    tank = run("examples/pss/tank.cir", "--rise", "tank", "0",
               "--warmup", "16n", "--probe", "tank")
    near(tank["period_s"], math.tau*1e-9*(1+.1**2/16), 3e-14)
    near(tank["ripple_pp_v"], 4/math.sqrt(3), .001)
    assert tank["states"]["tank"]["start"] == 0

    # LO = sin(wt). Its coefficients at +/- w have opposite signs.
    mixer = ("examples/pss/mixer.cir", "--period", "1u", "--probe", "out")
    ac = run(*mixer, "--pac", "Vsig", "100k", "2")["pac"]
    assert [b["k"] for b in ac["sidebands"]] == list(range(-2, 3))
    for band in ac["sidebands"]:
        k = band["k"]
        predicted = -.5j*k/(1+1j*(.1+k)) if abs(k) == 1 else 0j
        near(complex(band["re"], band["im"]), predicted, 2e-6)
    noise = (*mixer, "--pnoise", "Rn", "100k")
    carrier = run(*noise, "0")["pnoise"]
    folded = run(*noise, "2")["pnoise"]
    expected = 4*1.380649e-23*300.15*1e3*.5/1.01
    assert carrier["contribution_v2_per_hz"] < expected*1e-10
    near(folded["contribution_v2_per_hz"], expected, expected*1e-6)

    # A forced solution exists even when an autonomous mode grows.
    unstable = rc.replace("1G", "1k").replace("1u\n.tran", "1n\nG1 0 out out 0 2m\n.tran")
    assert run(*clock, deck=unstable)["contracting_power"] == 0
    run(*clock, "--pnoise", "R1", "100k", "1", deck=unstable, error="E_PSS")
    run(*clock, deck=rc.replace("490n 1u", "490n 3u"), error="E_PSS")
    run(*pwm, "--warmup", "1u", error="E_PSS")
    run(*pwm, "--rise", "out", "1", error="E_OPTION")
    run(*pwm, "--pac", "Rload", "100k", "1", error="E_PSS")
    run(*pwm, "--pnoise", "Rload", "10k", "-1", error="E_PSS")
    run(*pwm, "--probe", "sw", error="E_OPTION")
    run("tests/transient/ring.cir", "--rise", "a", "2", "--warmup", "1n", error="E_PSS")
    run("examples/power/buck.cir", "--period", "2u", "--warmup", "50u", error="E_PSS")
    run("examples/power/buck_switch.cir", "--period", "2u", "--warmup", "60u", error="E_PSS")


if __name__ == "__main__":
    main()
