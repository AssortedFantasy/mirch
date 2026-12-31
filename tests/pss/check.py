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
        return row
    assert result.returncode == 0 and row["solve"] == row["status"] == "ok", (command, row)
    assert row["analysis"] == "pss"
    assert max(row["scaled_residual"], row["scaled_correction"]) <= 1
    return row


def near(value, target, tolerance):
    assert abs(value-target) < tolerance, (value, target, tolerance)


def records_and_stream():
    deck = "examples/pss/mixer.cir"
    pac = "--period 1u --warmup 2u --probe out --pac Vsig 100k 1"
    noise = "--period 1u --probe out --pnoise Rn 100k 1"
    tank = "examples/pss/tank.cir"
    rise = "--rise tank 0 --warmup 16n --probe tank --wave"
    # Only analysis options belong in request.analysis. Keep literal units.
    cold = run(deck, "--period", "1u", "--record", "Rn.r=1.5k",
               "--json", *pac.split()[2:])
    record = cold["record"]
    assert record["schema"] == "mirch.record.v1"
    assert record["request"]["analysis"] == ["--pss", *pac.split()]
    assert record["request"]["overrides"] == ["Rn.r=1.5k"]
    inputs = run(deck, *pac.split(), "--record-inputs")["record"]
    assert inputs == {"schema": "mirch.inputs.v1", "inputs": record["inputs"]}
    assert inputs["inputs"][0]["path"] == deck
    run(deck, *pac.split(), "--record-inputs", "--record", error="E_OPTION")
    run(deck, "--period", "--probe", "out", error="E_OPTION")
    run(deck, "--period", "1u", "--wave", "--wave", "--probe", "out", error="E_OPTION")
    run(deck, "--period", "1u", "--pac", "Vsig", "100k", "1", error="E_OPTION")
    failed = run(tank, "--rise", "tank", "3", "--warmup", "16n", "--record", error="E_PSS")
    assert failed["status"] == failed["solve"] == "failed"
    assert failed["record"]["request"]["analysis"][0] == "--pss"

    # A rejected or failed row cannot alter a retained circuit. Check both
    # ordinary measurements and a new analysis on the following rows.
    requests = f"""ac {deck} Rn.r=1.5k --pss {pac}
edit - Rn.r=1.5k --pss {noise}
module - --pss --period 1u --osdi ignored
missing - --pss --period 1u --probe out --pac Vsig 100k
late - --pss --period 1u Rn.r=2k
duplicate - --pss --period 1u --period 2u
restore - --pss {noise}
ordinary -
osc {tank} --pss {rise}
lost - --pss --rise tank 3 --warmup 16n
repeat - --pss {rise}
"""
    result = subprocess.run([str(Path(sys.argv[1]).resolve()), "--stream", "--reuse", "--record"],
                            cwd=ROOT, input=requests, capture_output=True, text=True, timeout=30)
    assert result.returncode == 1, result
    rows = [json.loads(line) for line in result.stdout.splitlines()]
    assert [r["case"] for r in rows] == [line.split()[0] for line in requests.splitlines()]
    by_id = {r["case"]: r for r in rows}
    for name in ("module", "missing", "late", "duplicate"):
        row = by_id[name]
        assert (row["status"], row["solve"], row["error"]["code"]) == ("invalid", "not_run", "E_OPTION")
    for name in ("ac", "edit", "restore", "osc", "repeat"):
        row = by_id[name]
        assert (row["analysis"], row["solve"], row["status"]) == ("pss", "ok", "ok")
    assert by_id["ac"]["pac"] == cold["pac"]
    assert by_id["ac"]["record"]["request"]["analysis"] == record["request"]["analysis"]
    assert by_id["ac"]["record"]["inputs"] == by_id["restore"]["record"]["inputs"] == record["inputs"]
    assert [b["k"] for b in by_id["edit"]["pnoise"]["sidebands"]] == [-1, 0, 1]
    near(by_id["edit"]["pnoise"]["contribution_v2_per_hz"] /
         by_id["restore"]["pnoise"]["contribution_v2_per_hz"], 1.5, 1e-8)
    assert by_id["ordinary"]["results"]["base"]["status"] == "ok"
    assert "analysis" not in by_id["ordinary"]["record"]["request"]
    assert by_id["lost"]["error"]["code"] == "E_PSS"
    assert by_id["lost"]["solve"] == "failed" and "states" not in by_id["lost"]
    assert by_id["osc"]["record"]["request"]["analysis"] == ["--pss", *rise.split()]
    assert by_id["osc"]["wave_s_v"] == by_id["repeat"]["wave_s_v"]
    assert by_id["osc"]["wave_s_v"][0] == [0, 0]


def delayed_pulse():
    # 5 V times the plateau and both half-ramps gives 245 V us.
    # The capacitor has zero net charge change, so both means are 2.45 V.
    deck = """V1 in 0 pulse(0 5 60u 1u 1u 48u 100u)
R1 in out 1k
C1 out 0 10n
.tran to=300u
"""
    args = ("-", "--period", "100u", "--probe", "out")
    for delay, initial in (("60u", 5), ("50.5u", 2.5), ("199.5u", 2.5), ("40u", 0)):
        row = run(*args, "--warmup", "200u", deck=deck.replace("60u", delay))
        for end in ("start", "end"):
            near(row["states"]["in"][end], initial, 1e-10)
        near(row["states"]["in"]["mean"], 2.45, 1e-10)
        near(row["mean_v"], 2.45, 1e-7)

    # Direct capacitive loading also tests the slope on the wrapped
    # falling edge. The drive absorbs C*5 V/us minus the load current.
    direct = deck.replace("R1 in out", "R1 in 0").replace("C1 out", "C1 in").replace("60u", "50.5u")
    row = run("-", "--period", "100u", "--warmup", "100u", deck=direct)
    near(row["states"]["i(V1)"]["start"], .05-.0025, 1e-9)

    # A cold start lacks the previous cycle's tail. A long initial
    # delay can also put the first pulse beyond a whole warmup period.
    bad = run(*args, deck=deck, error="E_PSS")
    assert "--warmup" in bad["error"]["message"]
    run(*args, "--warmup", "100u", deck=deck.replace("60u", "160u"), error="E_PSS")
    row = run("-", "--period", "200u", "--warmup", "200u",
              "--probe", "in", deck=deck.replace("60u", "160u"))
    near(row["mean_v"], 2.45, 1e-10)
    near(row["states"]["in"]["start"], 5, 1e-10)


def rounded_period():
    deck = """Vg in 0 sin(.6 .6 13.56Meg)
R1 in 0 1k
.tran to=3u
"""
    args = ("-", "--warmup", "1.5u", "--period")
    bad = run(*args, "73.7463127n", deck=deck, error="E_PSS")
    message = bad["error"]["message"]
    assert "SIN Vg" in message and "1.000000000212" in message
    period = message.rsplit("--period ", 1)[1].split()[0]
    row = run(*args, period, deck=deck)
    assert row["frequency_hz"] == 13.56e6
    # The hint applies to one source. A second, incompatible tone
    # must still prevent closure at this period.
    run(*args, period, deck="V2 b 0 sin(0 1 1Meg)\n"+deck, error="E_PSS")


def delayed_sine():
    # At the RC corner the sine response has gain 1/sqrt(2) and lags
    # 45 degrees. The orbit clock starts at the END of warmup.
    deck = """V1 in 0 sin(.1 1 1Meg 250n 0 30)
R1 in out 1k
C1 out 0 159.154943091895p
.tran to=10u maxstep=1n
"""
    cmd = ("-", "--period", "1u", "--probe", "out", "--warmup")
    for warmup in (250, 625, 2000):
        row = run(*cmd, f"{warmup}n", deck=deck)
        angle = math.radians(30) + math.tau*(warmup-250)/1000
        near(row["states"]["in"]["start"], .1+math.sin(angle), 1e-10)
        near(row["states"]["out"]["start"], .1+math.sin(angle-math.pi/4)/math.sqrt(2), 2e-6)
        near(row["ripple_pp_v"], math.sqrt(2), 1e-5)
    run(*cmd, "249n", deck=deck, error="E_PSS")
    run(*cmd, "2u", deck=deck.replace("250n 0", "250n 1k"), error="E_PSS")

    # A reversed ideal drive has known extrema even between samples.
    # The floating source fixes only a difference across the divider.
    split = """V1 0 ref sin(.1 .4 2Meg 250n 0 17)
V2 a b sin(.1 .4 2Meg 250n 0 17)
R1 ref 0 1k
R2 a 0 1k
R3 b 0 1k
.tran to=3u maxstep=7n
"""
    row = run("-", "--period", "1u", "--probe", "ref", "--warmup", "300n", deck=split)
    ref = row["states"]["ref"]
    near(ref["min"], -.5, 1e-14)
    near(ref["max"], .3, 1e-14)
    near(row["mean_v"], -.1, 1e-14)
    near(row["ripple_pp_v"], .8, 1e-14)
    near(row["states"]["a"]["max"], .25, 3e-4)
    near(row["states"]["b"]["max"], .15, 3e-4)


def capacitive_loop():
    # The source current is an instantaneous derivative. At each restart
    # it must include the sine slope exactly once, even after warmup.
    deck = """V1 in 0 sin(0 1 1Meg)
C1 in out 1n
C2 out 0 1n
R1 out 0 100
.tran to=2u maxstep=5n rtol=1e-5
"""
    s = 1j*math.tau*1e6
    out = s*1e-9/(.01+s*2e-9)
    current = -s*1e-9*(1-out)
    for delay in (0, 125, 750):
        row = run("-", "--period", "1u", "--probe", "out", "--warmup", f"{delay}n", deck=deck)
        theta = delay*math.tau/1000
        phase = complex(math.cos(theta), math.sin(theta))
        for signal, response in (("out", out), ("i(V1)", current)):
            state = row["states"][signal]
            for key in ("start", "end"):
                near(state[key], (phase*response).imag, 1e-5*abs(response))
            near(state["mean"], 0, 1e-5*abs(response))
        near(row["ripple_pp_v"], 2*abs(out), 1e-5)
        assert row["contracting_power"] > 0


def floating_pair():
    # The n node only sees the parallel RC and the sinusoidal current.
    # At steady state d = Vp - Vn has phasor 1/(1 + j*w*R*C) in sine convention.
    # Both MOSFETs saturate (|d| < Vto), and Ib through Rtail fixes Vtail.
    # Their square-law currents sum to 1 mA, so the common mode must obey
    # 2*(Vcm - 1.5)^2 + d^2/2 = 1. A linear Newton update misses that curve.
    deck = """Iac n p sin(0 1m 1Meg)
R1 p n 1k
C1 p n 500p
Ib 0 p 1m
Rtail tail 0 1k
.model pair nmos level=1 vto=.5 kp=200u
M1 p n tail 0 pair w=10u l=1u
M2 p p tail 0 pair w=10u l=1u
.tran to=1u rtol=1e-4
"""
    # On the old solver both accepted a step before stalling. Only the
    # smaller capacitor's first step rounded away at the cycle period.
    for cap, rc in (("500p", .5e-6), ("3n", 3e-6)):
        response = 1 / (1 + 1j*math.tau*1e6*rc)
        d = response.imag
        common = 1.5 + math.sqrt(.5 - d*d/4)
        row = run("-", "--period", "1u", "--probe", "p", "C1.c="+cap, deck=deck)
        states = row["states"]
        for side in ("start", "end"):
            near(states["p"][side], common + d/2, 5e-6)
            near(states["n"][side], common - d/2, 5e-6)
        for side in ("min", "max"):
            near(states["tail"][side], 1, 1e-9)
        near(row["ripple_pp_v"], abs(response), 3e-5)


def startup_clamps():
    # At the RC corner Vout lags by 45 degrees. The clamp supplies 0.9 mA
    # at DC and must be absent from the repeating circuit and its tangent.
    rc = """V1 in 0 sin(0 1 1Meg)
R1 in out 1k
C1 out 0 159.154943091895p
.ic v(out)=.9
.tran to=10u maxstep=1n
"""
    drive = ("-", "--period", "1u", "--probe", "out")
    run(*drive, deck=rc, error="E_PSS")
    row = run(*drive, "--warmup", "1u", deck=rc)
    near(row["stats"]["ic"]["clamps"][0]["amps_to_ground"], -.9e-3, 1e-15)
    near(row["states"]["out"]["start"], -.5, 2e-6)
    near(row["ripple_pp_v"], math.sqrt(2), 1e-5)
    # An inductor is a short at DC. Do not reinterpret .ic as UIC.
    run(*drive, "--warmup", "1u", deck=rc.replace("R1", "L1"), error="E_CONFLICT")

    # Same final load as the PWL-started three-stage ring. The 20 fs
    # ngspice reference gives 189.59872 ps between successive rises.
    ring = (ROOT / "tests/transient/ring.cir").read_text()
    kick = next(line for line in ring.splitlines() if line.startswith("Vk "))
    ic = ring.replace(kick, "Vk kick 0 0\n.ic v(a)=1.8")
    phase = ("-", "--rise", "a", ".9", "--probe", "a", "--warmup")
    row = run(*phase, "1n", deck=ic)
    assert row["stats"]["ic"]["clamps"][0]["node"] == "a"
    near(row["period_s"], 189.59872e-12, 2e-15)

    # With no period the falling edge is part of startup only. A
    # very long explicit period is still a repeating drive, and a
    # one-shot clipped high at the transient horizon has not ended.
    single = "Vk kick 0 pulse(0 1.8 20p 10p 10p 70p)"
    row = run(*phase, "1n", deck=ring.replace(kick, single))
    near(row["period_s"], 189.59872e-12, 2e-15)
    periodic = ring.replace(kick, single[:-1]+" 1)")
    msg = run(*phase, "1n", deck=periodic, error="E_PSS")["error"]["message"]
    assert all(word in msg for word in ("Vk", "PWL", "without a period", "--warmup")), msg
    clipped = ring.replace(kick, single.replace("70p)", "6n)"))
    msg = run(*phase, "1n", deck=clipped, error="E_PSS")["error"]["message"]
    assert "Vk" in msg and "returned low" in msg, msg

    # A second ramp outlasts the kick. Discard all earlier crossings,
    # even if the ramp is invisible at the selected phase node.
    ramp = ring.replace(".tran ", "Rbias z 0 1k\n.prebias v(z)=1 current_ramp=950p\n"
                        ".tran init=prebias ")
    run(*phase, "950p", deck=ramp, error="E_PSS")
    late = run(*phase, "1n", deck=ramp, error="E_PSS")
    assert "two rising" in late["error"]["message"]
    row = run(*phase, "1.4n", deck=ramp)
    near(row["stats"]["prebias"]["clamps"][0]["amps_to_ground"], -.001, 1e-15)
    near(row["period_s"], 189.59872e-12, 2e-15)


def phase_motion():
    # A DC hint cannot give this passive RC network stored energy.
    quiet = """R1 tank 0 1k
C1 tank 0 1n
.nodeset v(tank)=1
.tran to=1u
"""
    args = ("-", "--rise", "tank", "0", "--warmup", "1u")
    row = run(*args, deck=quiet, error="E_PSS")
    assert ".nodeset" in row["error"]["message"]

    # Many clean crossings, but dE/dt = -(Vtank - Vref)^2 / R.
    # Only equilibrium is periodic. Newton drives the swing into roundoff
    # at a nonzero DC bias, where the period becomes indeterminate.
    decay = """Vref ref 0 1.2
L1 tank ref 100n
C1 tank ref 10p ic=1
R1 tank ref 500
.tran to=100n init=given maxstep=100p rtol=1e-5 atol=1e-7
"""
    row = run("-", "--rise", "tank", "1.2", "--warmup", "100n", deck=decay, error="E_PSS")
    assert "collapsed" in row["error"]["message"], row

    # The first trial swings only 1.57 uV peak to peak at the phase tap,
    # below the 2 uV required for final acceptance. It can still grow.
    tank = (ROOT / "examples/pss/tank.cir").read_text().replace("8m", "5m")
    tap = tank.replace(".tran ", "Ephase phase 0 tank 0 1u\n.tran ")
    row = run("-", "--rise", "phase", "0", "--warmup", "16n", "--probe", "phase", deck=tap)
    near(row["period_s"], math.tau*1e-9*(1+.1**2/16), 3e-14)
    near(row["ripple_pp_v"], 4e-6/math.sqrt(3), 1e-9)

    # With a weaker kick the same Newton iteration heads toward DC.
    # The growing transient reaches the periodic branch before 100 ns.
    weak = tank.replace("5m", "500u")
    args = ("-", "--rise", "tank", "0", "--warmup", "16n", "--probe", "tank")
    row = run(*args, deck=weak)
    near(row["period_s"], math.tau*1e-9*(1+.1**2/16), 3e-14)
    near(row["ripple_pp_v"], 4/math.sqrt(3), 1e-3)
    near(row["stats"]["initial_warmup_s"], 16e-9, 1e-21)
    near(row["warmup_s"], 100e-9, 1e-21)
    limited = weak.replace("to=100n", "to=16n")
    run(*args, deck=limited, error="E_PSS")


def oscillator_continuation():
    # In microseconds theta' = 2*pi, r' = r(1-r^2). After one turn,
    # F(r) = e*r/sqrt(1 + (e^2-1)*r^2). Choose the initial radius so
    # the second crossing lands where F'(r) = 1. The ordinary shooting
    # correction divides by 1-F'(r) even though the orbit is healthy.
    r2 = math.expm1(2/3)/math.expm1(2)
    start = 1/math.sqrt(1 + (1/r2-1)*math.exp(4))
    # A one-ppm shift can turn an enormous Newton step into a stalled
    # unshifted GMRES solve. Both starts need the same continuation.
    for extra, solver, factor in ((0, "direct", 1), (128, "gmres", 1),
                                  (128, "gmres", 1-1e-6)):
        # Pad with independent algebraic rows for the matrix-free solve.
        padding = "".join(f"R{i} pad{i} 0 1k\n" for i in range(extra))
        deck = f"""Cx x 0 1n
Cy y 0 1n ic={-start*factor}
Bx 0 x I={{.001*(1-V(x)*V(x)-V(y)*V(y))*V(x)-.006283185307179586*V(y)}}
By 0 y I={{.001*(1-V(x)*V(x)-V(y)*V(y))*V(y)+.006283185307179586*V(x)}}
{padding}.tran to=2.25u init=given rtol=1e-5 atol=1e-7
"""
        row = run("-", "--rise", "x", "0", "--warmup", "2.25u", "--probe", "x", deck=deck)
        assert row["stats"]["cycle_solver"] == solver
        assert 0 < row["stats"]["continuation_steps"] < row["iterations"]
        near(row["period_s"], 1e-6, 5e-12)
        near(row["ripple_pp_v"], 2, 2e-5)
        near(row["states"]["y"]["start"], -1, 1e-5)


def continuation_warmup():
    # A 1 us start needs a later seed even after shifted updates.
    # At 1.55 us two setbacks are temporary. Replaying startup there
    # would exhaust a budget that suffices for ordinary continuation.
    deck = (ROOT / "tests/pss/colpitts.cir").read_text()
    args = ("-", "--rise", "c", "5", "--probe", "c", "--warmup")
    retry = run(*args, "1u", deck=deck)
    near(retry["stats"]["initial_warmup_s"], 1e-6, 1e-20)
    assert 4e-6 < retry["warmup_s"] < 4.1e-6
    assert 0 < retry["stats"]["continuation_steps"] < retry["iterations"] <= 12
    direct = run(*args, "1.55u", "tran.maxsteps=70000", deck=deck)
    assert "initial_warmup_s" not in direct["stats"]
    for row in (retry, direct):
        # Winding volt-second balance and a separate ngspice 42 transient.
        near(row["mean_v"], 5, 2e-6)
        near(row["period_s"], 96.1795e-9, 1e-12)
        near(row["ripple_pp_v"], 12.13526, 3e-4)

    # Both attempts share the step budget. Setting stop to warmup
    # disables the retry, leaving the original twelve-trial limit.
    run(*args, "1u", "tran.maxsteps=110000", deck=deck, error="E_STEPS")
    limited = run(*args, "1u", deck=deck.replace("to=10u", "to=1u"), error="E_PSS")
    assert "12 periods" in limited["error"]["message"]


def projected_phase():
    # In microseconds r' = r(1-r²), theta' = 2*pi. On the unit circle
    # tap = x, so its rising zero is (x,y) = (0,-1). Interpolating the
    # crossing or taking a Newton step can violate the nonlinear tap law.
    # Restoring it at fixed capacitor charge can shift the phase by mV.
    deck = """Cx x 0 1n ic=.97
Cy y 0 1n
Bx 0 x I={250u*(V(x)-V(tap))*V(x)-.006283185307179586*V(y)}
By 0 y I={250u*(V(x)-V(tap))*V(y)+.006283185307179586*V(x)}
Btap tap 0 V={V(x)+4*(V(x)*V(x)+V(y)*V(y)-1)}
.tran to=2u init=given rtol=1e-4 atol=1e-7
"""
    row = run("-", "--rise", "tap", "0", "--warmup", "2u", "--probe", "tap", deck=deck)
    assert row["stats"]["restart_projections"] > 0
    near(row["period_s"], 1e-6, 1e-11)
    near(row["ripple_pp_v"], 2, 1e-4)
    near(row["states"]["tap"]["start"], 0, 1e-7)
    near(row["states"]["x"]["start"], 0, 1e-4)
    near(row["states"]["y"]["start"], -1, 1e-4)


def slow_contraction():
    # A 10 ms RC feeds an ideal gain of 20. The only nonzero column
    # of the kth power has entries 1, 20 and 1/R times exp(-kT/RC).
    # This amplifier closes long before that column has norm < 0.99.
    deck = """V1 in 0 sin(0 1n 10Meg)
R1 in x 10k
C1 x 0 1u
Eout out 0 x 0 20
.tran to=1u
"""
    args = ("-", "--period", "100n", "--probe", "out", "--pnoise", "R1", "1k", "2")
    row = run(*args, deck=deck)
    threshold = 1e5*math.log(21.0001/.99)
    assert row["contracting_power"]/2 < threshold < row["contracting_power"]
    expected = 4*1.380649e-23*300.15*1e4*20**2/(1+(math.tau*1e3*.01)**2)
    near(row["pnoise"]["contribution_v2_per_hz"], expected, 1e-7*expected)

    # A quiet shunt has net conductance +/-10 nS. Its decay or growth
    # per cycle is invisible at both the probe and the noise port.
    hidden = "Rz z 0 100k\nCz z 0 1u\nGz 0 z z 0 9.99u\n"
    quiet = run(*args, deck=hidden+deck)
    assert quiet["contracting_power"] == 2**24  # exp(-k*1e-9) < 0.99
    near(quiet["pnoise"]["contribution_v2_per_hz"], expected, 1e-7*expected)
    bad = run(*args, deck=hidden.replace("9.99u", "10.01u")+deck, error="E_PSS")
    assert "contraction" in bad["error"]["message"]


def large_orbits():
    # All 150 state variables interact through a distributed RC filter.
    # Solve the ladder backwards from an open circuit with unit output.
    count = 150
    deck = "V1 x0 0 sin(.1 1 1Meg 250n 0 30)\n" + "".join(
        f"R{i} x{i-1} x{i} 5\nC{i} x{i} 0 5p\n" for i in range(1, count+1)
    ) + ".tran to=5u rtol=1e-4 atol=1e-6\n"

    def gain(hz):
        v, current = 1, 0
        for _ in range(count):
            current += 1j*math.tau*hz*5e-12*v
            v += 5*current
        return 1/v

    options = ("-", "--period", "1u", "--warmup", "250n", "--probe", f"x{count}")
    result = run(*options, "--pac", "V1", "100k", "1", deck=deck)
    assert result["stats"]["cycle_solver"] == "gmres"
    assert result["stats"]["krylov_max_relative_residual"] <= 1e-9
    assert 0 < result["stats"]["krylov_products"] < count
    near(result["ripple_pp_v"], 2*abs(gain(1e6)), 1e-5)
    for b in result["pac"]["sidebands"]:
        near(complex(b["re"], b["im"]), gain(1e5) if b["k"] == 0 else 0, 1e-7)
    # A passive ladder at one temperature has output noise 4 kT Re Z.
    # The test exercises every channel of the matrix-free adjoint.
    folded = run(*options, "--pnoise", "@all", "100k", "1", deck=deck)
    assert folded["contracting_power"] > 0
    assert len(folded["pnoise"]["contributors"]) == count
    z = 0
    for _ in range(count):
        z = 1/(1/(z+5) + 1j*math.tau*1e5*5e-12)
    equilibrium = 4*1.380649e-23*300.15*z.real
    near(folded["pnoise"]["contribution_v2_per_hz"], equilibrium, equilibrium*1e-7)

    sampled = run(*options, "--pnoise", "@all", "100k", "1", "--sample-at", "343n", deck=deck)
    total = 0
    for hz in (-9e5, 1e5, 1.1e6):
        z = 0
        for _ in range(count):
            z = 1/(1/(z+5) + 1j*math.tau*hz*5e-12)
        total += 4*1.380649e-23*300.15*z.real
    near(sampled["pnoise"]["contribution_v2_per_hz"], total, total*1e-4)

    # Keep an undriven unstable direction completely invisible to the
    # observed waveform and to the Newton RHS. The norm must still catch it.
    hidden = "Rz z 0 1k\nCz z 0 1n\nGz 0 z z 0 2m\n" + "".join(
        line+"\n" for line in deck.splitlines() if not line.startswith("C"))
    bad = run(*options, "--pnoise", "R1", "100k", "1", deck=hidden, error="E_PSS")
    assert "contraction" in bad["error"]["message"]

    # Keep all shunt capacitors while splitting each series resistor.
    # The active ring's unknown period must survive the exact refinement.
    ring = (ROOT / "tests/transient/ring.cir").read_text()
    def oscillator(split):
        nodes = ["kick", *(f"x{i}" for i in range(1,75*split)), "a"]
        chain = []
        for i, (a,b) in enumerate(zip(nodes,nodes[1:]), 1):
            chain.append(f"R{i} {a} {b} {20000/(75*split):.17g}")
            if i % split == 0:
                chain.append(f"C{i} {b} 0 .006f")
        return run("-", "--rise", "a", ".9", "--warmup", "400p", "--probe", "a",
                   deck=ring.replace("Rk kick a 20k", "\n".join(chain)))

    direct, iterative = oscillator(1), oscillator(2)
    assert direct["stats"]["cycle_solver"] == "direct"
    assert iterative["stats"]["cycle_solver"] == "gmres" and iterative["iterations"] > 1
    near(iterative["period_s"], direct["period_s"], 2e-15)
    near(iterative["ripple_pp_v"], direct["ripple_pp_v"], 3e-5)


def sampled_voltage():
    # The continuous RC output has no conversion gain. Sampling folds
    # every signed input band with an independently known phase.
    deck = """V1 in 0 sin(0 1 1Meg)
R1 in out 1k
C1 out 0 100p
.tran to=5u
"""
    base = "- --period 1u --probe out".split()
    args = base + "--pnoise R1 100k 2".split()
    continuous = run(*args, deck=deck)["pnoise"]
    assert "sample_at_s" not in continuous
    assert abs(continuous["sidebands"][1]["re"]) < .01
    for phase, time in [(0,"0"), (.325,"325n"), (1,"1u")]:
        row = run(*args, "--sample-at", time, "--wave", deck=deck)
        spec = row["pnoise"]
        near(spec["sample_at_s"], phase*1e-6, 1e-21)
        assert spec["sample_at_s"] in dict(row["wave_s_v"])
        for band in spec["sidebands"]:
            k = band["k"]
            angle = math.tau*k*phase
            transfer = 1e3/(1+1j*math.tau*(k+.1)*.1)
            target = transfer*complex(math.cos(angle), math.sin(angle))
            near(complex(band["re"],band["im"]), target, .015)
    run(*base, "--sample-at", "1n", deck=deck, error="E_OPTION")
    run(*args, "--sample-at", "1.1u", deck=deck, error="E_PSS")
    run(*base, "--pnoise", "R1", "500k", "1", "--sample-at", "0", deck=deck, error="E_PSS")


def wide_folding():
    # A 41-cycle control with reversed thresholds. With only one lossy
    # channel, its instantaneous noise voltage is -sqrt(4 kT R(t)).
    # Integrate directly over one fast cycle and check both signed bins.
    deck = """Vgate gate 0 sin(.5 .5 41Meg 0 0 30)
S1 x 0 gate 0 sw
.model sw vswitch(ron=1 roff=1Meg von=0 voff=1)
.temp 126.85
.tran to=2u
"""
    dc, first = 0, 0j
    for i in range(512):
        x = math.tau*(i+.5)/512
        u = .5+.5*math.sin(x+math.pi/6)
        v = -math.sqrt(4*1.380649e-23*400*1e6**(u*u*(3-2*u)))/512
        dc += v
        first += v*complex(math.cos(x),math.sin(x))
    args = "- --period 1u --probe x --pnoise @all 183k".split()
    noise = run(*args, "41", deck=deck)["pnoise"]
    expected = dc**2+2*abs(first)**2
    near(noise["contribution_v2_per_hz"], expected, expected*1e-5)
    bands = noise["contributors"][0]["sidebands"]
    for band, exact in [(bands[0], first.conjugate()), (bands[41], dc), (bands[82], first)]:
        near(complex(band["re"],band["im"]), exact, abs(exact)*1e-5)
    run(*args, "4097", deck=deck, error="E_PSS")
    run(*args, "41", "--frozen-compact-noise", deck=deck, error="E_PSS")

    # 49 ns of track time exceeds 200 time constants. Thermal equilibrium
    # gives variance kT/C, independent samples have one-sided PSD 2T kT/C.
    args = "examples/pss/track_hold.cir --period 100n --probe out --pnoise @all 10k".split()
    target = 2e-7*1.380649e-23*300.15/1e-12
    partial = run(*args, "120", "--sample-at", "90n")["pnoise"]["contribution_v2_per_hz"]
    folded = run(*args, "1024", "--sample-at", "90n")["pnoise"]["contribution_v2_per_hz"]
    assert .6*target < partial < .75*target
    assert .98*target < folded < target


def channel_transition():
    # No DC drop or charge motion anywhere on the orbit. Almost the
    # entire k=0 coefficient comes from two sub-intervals of the ramps.
    deck = """Vclk clk 0 pulse(0 1.8 0 1n 1n 48n 100n)
S1 x 0 clk 0 sw
Gload x 0 x 0 1u
.model sw vswitch(ron=1 roff=1e12 von=1 voff=.8)
.tran to=2u maxstep=100p
"""
    def amplitude(u):
        resistance = 1e12**(1-u*u*(3-2*u))
        return math.sqrt(resistance)/(1+resistance*1e-6)

    n = 2048
    transition = sum(amplitude((j+.5)/n) for j in range(n))/n
    mean = (898*amplitude(0) + 2*transition)/900  # equal on/off amplitudes
    target = 4*1.380649e-23*300.15*mean**2
    for h in ("99p", "100p"):
        args = "--period 100n --probe x --pnoise @all 1Meg 0".split()
        noise = run("-", *args, "tran.maxstep="+h, deck=deck)["pnoise"]
        assert noise["contributors"][0]["law"] == "vswitch_thermal"
        near(noise["contribution_v2_per_hz"], target, target*1e-5)


def white_noise():
    # At Vds = 0 the channel has conductance g(t) = (1 + .8 sin) mS.
    # The resistor adds 0.5 mS. Cycle averaging 4kT/G and 4kT*g/G^2
    # gives independent predictions for the total and the MOS alone.
    deck = "examples/pss/channel.cir"
    args = ("--period", "1u", "--probe", "out", "--pnoise")
    a, b = .0015, .0008
    d = a*a-b*b
    total = 4*1.380649e-23*300.15/math.sqrt(d)
    channel = total*(1-.0005*a/d)
    row = run(deck, *args, "@all", "100k", "10")["pnoise"]
    near(row["contribution_v2_per_hz"], total, total*1e-7)
    assert [s["name"] for s in row["contributors"]] == ["Msw.id", "Rload"]
    selected = run(deck, *args, "Msw", "100k", "10")["pnoise"]
    near(selected["contribution_v2_per_hz"], channel, total*1e-7)
    assert selected["contributors"] == row["contributors"][:1]
    coarse = run(deck, *args, "@all", "100k", "0")["pnoise"]
    assert coarse["contribution_v2_per_hz"] < total*.98
    flicker = (ROOT / deck).read_text().replace("kp=1m", "kp=1m kf=1e-25")
    off = run("-", *args, "@all", "100k", "1", deck=flicker)["pnoise"]
    assert off["contributors"][1]["name"] == "Msw.1overf"
    assert off["contributors"][1]["contribution_v2_per_hz"] == 0  # gm vanishes at Vds=0
    # Add memory to the modulated channel. A series string at one
    # temperature must preserve the load's terminal noise, even as it
    # moves the problem from a direct to an iterative adjoint.
    stored = (ROOT / deck).read_text().replace(".tran", "Cbank out 0 30p\n.tran")
    nodes = ["out", *(f"x{i}" for i in range(1,130)), "0"]
    string = "\n".join(f"R{i} {a} {b} {2000/130:.17g}"
                       for i, (a, b) in enumerate(zip(nodes, nodes[1:])))
    split = stored.replace("Rload out 0 2k", string)
    one = run("-", *args, "@all", "100k", "5", deck=stored)
    many = run("-", *args, "@all", "100k", "5", deck=split)
    assert many["stats"]["cycle_solver"] == "gmres" and many["contracting_power"] > 0
    near(many["pnoise"]["contribution_v2_per_hz"],
         one["pnoise"]["contribution_v2_per_hz"], total*1e-9)

    # With storage, the mixer adds the output resistor's filtered noise
    # to the two translated input bands.
    mixed = run("examples/pss/mixer.cir", *args, "@all", "100k", "2")["pnoise"]
    expected = 4*1.380649e-23*300.15*1e3*1.5/1.01
    near(mixed["contribution_v2_per_hz"], expected, expected*1e-6)


def periodic_devices():
    # The ideal clamp and 1 kOhm transresistance make all transfers flat.
    # JFET saturation gives gm = 2 mS * (1 + .5 sin) and the square root
    # of drain current has only DC and +/-1 harmonics.
    q = 1.602176634e-19
    kt = 1.380649e-23*300.15
    args = ("-", "--period", "1u", "--probe", "out", "--pnoise")
    readout = """Hsense out 0 Vd 1k
.tran to=2u maxstep=1n
"""
    for kind, sign in [("njf", 1), ("pjf", -1)]:
        amp = f"""Vd d 0 {3*sign}
Vg g 0 sin({-sign} .5 1Meg)
J1 d g 0 j
.model j {kind}(vto=-2 beta=1m cgd=1p kf=1e-17 af=1)
"""
        channel, flicker = run(*args, "J1", "100k", "5", deck=amp+readout)["pnoise"]["contributors"]
        thermal = 4*kt*(2/3)*.002*1e6
        expected = 1e-14*(1/1e5 + (1/9e5 + 1/1.1e6)/16)
        near(channel["contribution_v2_per_hz"], thermal, thermal*1e-7)
        near(flicker["contribution_v2_per_hz"], expected, expected*1e-7)
    # Reverse saturation carries 10 fA conduction under a 12.5 uA peak
    # displacement current. Neither shot nor flicker may see C*dV/dt.
    diode = """Vd in 0 sin(-1 .2 1Meg)
Rload in out 1k
D1 out 0 j
.model j d(is=1e-14 n=1.05 cjo=10p m=0 kf=1e-17 af=1)
.tran to=2u maxstep=1n
"""
    shot, excess = run(*args, "D1", "100k", "2", deck=diode)["pnoise"]["contributors"]
    gain2 = 1e6/(1+(math.tau*1e5*1e3*10e-12)**2)
    near(shot["contribution_v2_per_hz"], 2*q*1e-14*gain2, 1e-34)
    near(excess["contribution_v2_per_hz"], 1e-17*1e-14*gain2/1e5, 1e-37)
    # At -BV the opposing exponential fixes net conduction to -IBV.
    zener = """Vd d 0 -3
Vclk clk 0 sin(0 1 1Meg)
D1 d 0 j
.model j d(is=1e-14 bv=3 ibv=1m nbv=1.4 tt=1n cjo=2p)
"""
    shot, = run(*args, "D1", "100k", "2", deck=zener+readout)["pnoise"]["contributors"]
    assert "no_avalanche_excess" in shot["law"]
    near(shot["contribution_v2_per_hz"], 2*q*1e-3*1e6, 1e-24)
    # Hold the oscillator tuning port at 1 V with a zero-biased ideal
    # junction in series with a contact. Phase senses the DC impedance
    # Rs + 1/g, so the two thermal contributions are proportional to R.
    phase = (ROOT/"examples/pss/phase.cir").read_text()
    phase = phase[:phase.index("Ibias")] + f"""Vref ref 0 1
D1 tune ref j
.model j d(is={kt/q/1000:.17g} n=1 rs=100 cjo=1p)
""" + phase[phase.index("Bx"):]
    noise = run("-", "--rise", "x", "0", "--warmup", "7u", "--phase-noise",
                "D1", "1k", "2", deck=phase)["phase_noise"]
    for source, resistance in zip(noise["contributors"], (1000, 100), strict=True):
        target = 4*kt*resistance*(1e6/(math.tau*1e3))**2
        near(source["phase_rad2_per_hz"], target, target*1e-5)


def flicker_noise():
    # Saturation gm times the 1 kohm transimpedance is 1 + 0.5 sin(wt).
    # Its squared Fourier coefficients are 1, 1/16, 1/16. The power law
    # belongs to the incident frequency, even for a negative lower band.
    deck = "examples/pss/flicker.cir"
    args = ("--period", "1u", "--probe", "x", "--pnoise")
    for frequency in (125000, 999000, 1000001):
        report = run(deck, *args, "M1", str(frequency), "2", "tran.maxstep=.25n")["pnoise"]
        excess = report["contributors"][1]
        assert excess["frequency_exponent"] == 1.2 and excess["name"] == "M1.1overf"
        prediction = 0
        for k, factor in zip(range(-2, 3), [0, 1/16, 1, 1/16, 0]):
            power = 1e-6 * factor / abs(frequency + k*1e6)**1.2
            band = excess["sidebands"][k+2]
            near(band["re"]**2 + band["im"]**2, power, 2e-7*power + 1e-25)
            prediction += power
        near(excess["contribution_v2_per_hz"], prediction, prediction*2e-7)
    bad = run(deck, *args, "@all", "1Meg", "1", error="E_PSS")
    assert "DC" in bad["error"]["message"] and "M1.1overf" in bad["error"]["message"]

    # A second modulation cancels the nearest folded band exactly.
    # At a 1 Hz offset, even a 1e-8 spurious Fourier term dominates an
    # f^-2 spectrum. The only terms are 0.82 DC and 0.09 at +/-2.
    null = """Vsup supply 0 3
Vdrv g 0 sin(1.5 .6 1G)
M1 d g 0 0 N w=1u l=1u
.model N nmos(level=1 kp=1m vto=.5 lambda=0 nlev=3 kf=1e-25 noise_cox=.01 af=2)
Rload supply d 500
Bmixed out 0 V={V(d)*(2.5-V(g))}
.tran to=5n maxstep=1p rtol=1e-5 atol=1e-8
"""
    row = run("-", "--period", "1n", "--probe", "out", "--pnoise", "M1", "999999999", "3", deck=null)
    assert row["stats"]["noise_refinements"] > 0
    power = row["pnoise"]["contributors"][1]["contribution_v2_per_hz"]
    prediction = .25e-11*((.82/999999999)**2 + (.09/1000000001)**2 + (.09/2999999999)**2)
    near(power, prediction, prediction*1e-5)

    # A fictitious 1 Hz clamp would hide this resonance. Conversely a
    # stationary colored device must recover the ordinary 1/f prediction
    # regardless of the unrelated carrier or number of requested bands.
    film = """Vclock clk 0 sin(0 1 1Meg)
I1 0 x 1m
R1 x 0 film w=1u l=1u
.model film R (rsh=1k kf=1e-22 af=2)
.tran to=3u
"""
    for count in (0, 3):
        result = run("-", *args, "R1", "10k", str(count), deck=film)["pnoise"]
        near(result["contributors"][1]["contribution_v2_per_hz"], 1e-14, 1e-24)
        near(result["sidebands"][count]["re"], -1000, 1e-6)
    # Reverse the current. Excess fluctuations modulate the voltage
    # with its sign, so the k=0 term must vanish, unlike |sin|.
    film = film.replace("I1 0 x 1m", "I1 0 x sin(0 1m 1Meg)")
    report = run("-", *args, "R1", "999k", "2", deck=film)["pnoise"]
    excess = report["contributors"][1]
    prediction = 1e-10/4 * (1/1e3 + 1/1999e3)
    near(excess["contribution_v2_per_hz"], prediction, prediction*1e-7)
    assert abs(excess["sidebands"][2]["re"]) < 1e-17


def phase_noise():
    deck = "examples/pss/phase.cir"
    r = 1e3
    floor = 4*1.380649e-23*300.15*r
    # For a unit circle and frequency tuning gain of 1e6 rad/s/V,
    # phase integrates the tune voltage. Thermal noise from the other
    # resistor projects through a sinusoid with mean square 1/2.
    for level, offset in [(0, 1e3), (.4, 1e3), (0, 1e4)]:
        row = run(deck, "--rise", "x", str(level), "--warmup", "7u",
                  "--phase-noise", "@all", str(offset), "2")
        assert row["contracting_power"] > 0
        report = row["phase_noise"]
        assert report["method"] == "phase_projection" and not report["large_phase_warning"]
        near(row["frequency_hz"], 1e6, 5)
        transfer = (1e6/(math.tau*offset))**2
        expected = {"Rx": .5*floor, "Rt": floor, "Rt.1overf": 1e-12/offset}
        for source in report["contributors"]:
            power = transfer*expected.pop(source["name"])
            near(source["phase_rad2_per_hz"], power, power*1e-5)
        assert not expected
        total = transfer*(1.5*floor+1e-12/offset)
        near(report["phase_rad2_per_hz"], total, total*1e-5)
        near(report["ssb_dbc_per_hz"], 10*math.log10(total/2), .0001)
    # Changing offset or selecting sampled-edge phase must leave the
    # autonomous trajectory unchanged at fixed bandwidth. Check all
    # accepted times and voltages, including the final interval.
    orbit = ("--rise", "x", "0", "--warmup", "7u", "--probe", "x", "--wave")
    base = run(deck, *orbit, "--phase-noise", "Rx", "1k", "4")
    for option in ("--phase-noise", "--crossing-noise"):
        near_limit = run(deck, *orbit, option, "Rx", "490k", "4")
        assert near_limit["wave_s_v"] == base["wave_s_v"]
        assert near_limit["phase_noise"]["phase_rad2_per_hz"] > 0
    options = ("--rise", "x", "0", "--warmup", "7u", "--phase-noise", "Rt")
    for invalid in ("0", "600k"):
        run(deck, *options, invalid, "2", error="E_PSS")
    run(deck, "--period", "1u", "--phase-noise", "Rx", "1k", "2", error="E_OPTION")
    # The tune pole passes through the phase sensitivity at DC but
    # filters the measured crossing at each actual signed input band.
    # Include aliases from sampling exactly one crossing per cycle.
    slow = (ROOT/deck).read_text().replace(".end", "Ct tune 0 100n\n.end")
    offset = 50e3
    sample = run("-", "--rise", "x", ".2", "--warmup", "7u", "--crossing-noise",
                 "Rt", str(offset), "3", deck=slow)["phase_noise"]
    assert sample["method"] == "crossing_projection"
    near(sample["edge_slope_v_per_s"], math.sqrt(.96)*math.tau*1e6, 100)
    for source in sample["contributors"]:
        excess = source["name"] == "Rt.1overf"
        expected = 0
        for band in source["sidebands"]:
            hz = abs(offset+band["k"]*1e6)
            density = 1e-12/hz if excess else floor
            expected += density*(1e6/(math.tau*hz))**2/(1+(math.tau*hz*1e-4)**2)
        near(source["phase_rad2_per_hz"], expected, expected*1e-4)
    # Hiding a growing mode from the selected source must not let the
    # neutral-mode removal turn an unstable oscillator into a clean result.
    extra = "Cbad z 0 1n\nGbad 0 z z 0 .001\n.end"
    unstable = (ROOT/deck).read_text().replace(".end", extra)
    bad = run("-", *options, "1k", "2", deck=unstable, error="E_PSS")
    assert "transverse" in bad["error"]["message"]
    ring = (ROOT/"tests/transient/ring.cir").read_text().replace("kp=180u", "kp=180u kf=1e-26")
    results = []
    for level in (".6", ".9"):
        data = run("-", "--rise", "a", level, "--warmup", "1n",
                   "--phase-noise", "Ma", "1Meg", "8", deck=ring)["phase_noise"]
        assert all(item["phase_rad2_per_hz"]>0 for item in data["contributors"])
        results.append(data["phase_rad2_per_hz"])
    near(results[0], results[1], .002*results[0])


def automatic_warmup():
    # A grounded common-base Colpitts stage. At closure the mean winding
    # voltage vanishes. The capacitive divider predicts the tank frequency
    # to a few percent before transistor loading and junction charge.
    deck = """.model q npn bf=150 is=1e-15 vaf=80 rb=10 cje=1p cjc=.5p tf=20p
Vcc rail 0 5
Rtop rail b 15k
Rbase b 0 10k
Cb b 0 10n
Re e 0 1k
Lt rail c 1u
Cce c e 100p
Ce e 0 220p
Rloss rail c 2k
Qa c b e 0 q
Istart 0 c pwl(0 0 10n 2m 50n 0)
.tran to=2u
.measure later v(c) at=2u
"""
    args = ("-", "--warmup", "1u", "--rise", "c", "5", "--probe", "c")
    fast = run(*args, "tran.maxsteps=80000", deck=deck)
    assert fast["stats"]["warmup_method"] == "bdf"
    near(fast["mean_v"], 5, 1e-6)
    near(fast["period_s"], math.tau*math.sqrt(1e-6*100e-12*220/320), 2e-9)
    run(*args, "tran.maxsteps=16000", deck=deck, error="E_STEPS")
    forced = run(*args, "tran.method=sdirk2", deck=deck)
    assert forced["stats"]["warmup_method"] == "sdirk2"
    near(forced["period_s"], fast["period_s"], 1e-12)


def gate_feedback():
    # A saturated Newton correction can ask for a voltage jump across
    # Cgs. Compare the same orbit and complex sidebands when ordinary
    # warmup already gives an admissible starting point.
    args = ("tests/pss/feedback_gate.cir", "--period", "5u", "--probe", "y",
            "--pac", "Vin", "1k", "1", "--warmup")
    row = run(*args, "400u")
    near(row["stats"]["pulse_restart_s"], 25e-9, 1e-18)
    states = row["states"]
    near(states["ramp"]["start"], 0, 1e-12)
    near(states["ramp"]["mean"], 2.525, 1e-10)
    # Zero net flux, zero net charge on the compensator and insulated
    # gate. The dc output must supply the load through the winding.
    near(states["x"]["mean"], row["mean_v"], 1e-7)
    near(states["u"]["mean"], 250-50*row["mean_v"], 1e-7)
    near(states["i(Bg)"]["mean"], 0, 1e-10)
    near(states["i(L1)"]["mean"], row["mean_v"]/10, 1e-7)
    reference = run(*args, "20u")
    assert "pulse_restart_s" not in reference["stats"]
    near(row["mean_v"], reference["mean_v"], 2e-6)
    for actual, expected in zip(row["pac"]["sidebands"], reference["pac"]["sidebands"], strict=True):
        for component in ("re", "im"):
            near(actual[component], expected[component], 2e-8)


def main():
    gate_feedback()
    automatic_warmup()
    startup_clamps()
    phase_motion()
    oscillator_continuation()
    continuation_warmup()
    projected_phase()
    white_noise()
    channel_transition()
    sampled_voltage()
    wide_folding()
    periodic_devices()
    flicker_noise()
    phase_noise()
    slow_contraction()
    large_orbits()
    delayed_pulse()
    rounded_period()
    delayed_sine()
    capacitive_loop()
    floating_pair()
    records_and_stream()
    # Warmup projects the directly driven depletion current. Shooting
    # differentiates the raw stages, which must remain available to it.
    junction = """V1 p 0 sin(-.1 .05 100Meg)
D1 p 0 d
.model d d is=1p cj0=2p vj=.7 m=0
R1 p 0 1k
.tran to=40n maxstep=50p rtol=1e-3 atol=1e-4
"""
    forced = run("-", "--period", "10n", "--probe", "p", "--warmup", "20n", deck=junction)
    near(forced["mean_v"], -.1, 1e-7)
    near(forced["ripple_pp_v"], .1, 1e-6)
    # Junction charge vanishes when the input crosses the reservoir
    # voltage. Compare the periodic solution of its scalar ODE and
    # require the exact period-averaged KCL at the output.
    rectifier = """Vin in 0 sin(0 5 1Meg)
D1 in out rect
Rload out 0 1k
Cload out 0 10n
.model rect d is=1p cjo=2p
.tran to=20u maxstep=1n rtol=3e-8 atol=1e-11
"""
    orbit = run("-", "--period", "1u", "--probe", "out", "--warmup", "0", deck=rectifier)
    near(orbit["mean_v"], 4.208143214, 2e-7)
    near(orbit["states"]["i(Vin)"]["mean"], -orbit["mean_v"]/1000, 1e-9)
    # Near half a cycle the conduction and displacement currents almost
    # cancel. Reapplying the same sub-ulp stage correction used to drive
    # Newton down to a single clock tick. Period-average dQ/dt is zero.
    clamped = """Vin in 0 sin(.55 .01 100Meg)
D1 in 0 rect
.model rect d is=1p cjo=255p m=0
.tran to=10n maxstep=10p rtol=3e-8 atol=1e-11
"""
    driven = run("-", "--period", "10n", "--probe", "in", "--warmup", "0", deck=clamped)
    vt = 1.380649e-23*300.15/1.602176634e-19
    mean = 1e-12*math.fsum(math.expm1((.55+.01*math.sin(math.tau*k/64))/vt)
                           for k in range(64))/64
    near(driven["states"]["i(Vin)"]["mean"], -mean, 1e-11)
    floating = "Vbus rail 0 100\n"+clamped.replace("in 0 ", "in rail ")
    shifted = run("-", "--period", "10n", "--probe", "in", "--warmup", "0", deck=floating)
    near(shifted["states"]["i(Vin)"]["mean"], -mean, 1e-11)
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
    # A failed second trial should report the previous cycle's measured
    # drift (0.5 V * 1 us / 1000 s), distinct from its Newton correction.
    limited = run(*clock, "tran.maxsteps=180", deck=rc, error="E_STEPS")
    message = limited["error"]["message"]
    assert "Shooting trial 2" in message and "In trial 1" in message, message
    near(float(message.split("v(out) changed by ")[1].split()[0]), 5e-10, 1e-15)
    near(float(message.split("Full Newton correction ")[1].split()[0]), .5, 1e-4)
    early = run(*clock, "tran.maxsteps=80", deck=rc, error="E_STEPS")
    assert "Newton correction" not in early["error"]["message"]

    # A real breakpoint can round away on the next cycle. Driven shooting
    # must keep the local time and leave a successful trial unprojected.
    delayed = rc.replace("pulse(0 1 0 ", "pulse(0 1 1e-23 ")
    edge = run(*clock, "--wave", deck=delayed)
    assert edge["iterations"] > 1 and not edge["stats"].get("restart_projections")
    assert edge["wave_s_v"][1][0] == 1e-23
    near(edge["mean_v"], .5, 1e-7)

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
