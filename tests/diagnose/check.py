"""Check electrical evidence and failure classification from the CLI."""

import json
import math
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory


def check(binary, directory):
    path = directory / "board.cir"

    def call(text, *args):
        path.write_text(text)
        return subprocess.run([binary, *args], text=True, capture_output=True, timeout=10)

    def failure(text, code, *details):
        if ".tran" not in text:
            text += "\n.op\n"
        p = call(text, path, "--generic")
        row = json.loads(p.stdout)
        if p.returncode <= 0 or row["solve"] != "failed" or row["error"]["code"] != code:
            raise AssertionError(f"{text}\nexpected {code}, got {p.stdout}")
        msg = row["error"]["message"]
        for detail in details:
            if detail not in msg or detail not in p.stderr:
                raise AssertionError(f"{text}\nmissing {detail!r} in {msg!r}")
        return row["error"]

    def inspect(text, node, *details):
        p = call(text, "inspect", path, node)
        if p.returncode or any(detail not in p.stdout for detail in details):
            raise AssertionError(f"{text}\ninspect {node} expected {details}, got {p}")
        return p.stdout

    bias = """Vdd rail 0 1
Rbias rail n 10k
Cload n 0 2n
.op
.measure bias v(n)
"""
    inspect(bias, "N", "DC path  n -- Rbias -- rail -- Vdd -- 0",
            "10 kOhm", "board.cir:2", "2 nF", "open at DC", "board.cir:3")
    inspect(bias, "0", "ground reference", "rail to 0", "Cload")
    crowded = "".join(f"R{k} n 0 1k\n" for k in range(40)) + ".op\n"
    inspect(crowded, "n", "32 more connections")
    active = """Vg gate 0 1
M1 out gate 0 0 m
.model m nmos (vto=0.6)
.op
.measure result v(out)
"""
    msg = inspect(active, "out", "Other paths may depend on the model", "M1",
                  "drain", "gate=gate", "source=0", "body=0", "model=m")
    p = call(active, path, "--generic")
    if "no DC return" in msg or p.returncode or json.loads(p.stdout)["solve"] != "ok":
        raise AssertionError(f"valid transistor return misdiagnosed {msg}\n{p}")

    path = directory / "filters.mi"
    hierarchy = """component Stage(input, output, ref) {
    feed = R(input, output, 1kOhm)
    store = C(output, ref, 1nF)
}
net src, a
drive = V(src, 0, 1V)
left = Stage(input=src, output=a, ref=0)
step = tran(stop=5us, start=discharged)
final = at(step.v(a), 5us)
"""
    inspect(hierarchy, "left.ref", "ground reference", "left.store")
    inspect(hierarchy, "left.output", "Initial-state path  a -- left.store -- 0",
            "initial 0 V", "filters.mi:3")
    path = directory / "board.cir"

    (directory/"frontend.inc").write_text(
        ".subckt bias a b\nVshift a b 1\n.ends bias\n")
    failure("""Vbus rail 0 2
.include frontend.inc
Xleft rail sense bias
Vprobe sense 0 3""", "E_CONFLICT", "v(sense) = 3 V", "1 V", "Xleft.Vshift",
            "frontend.inc:2", "[-1 V]", "Vbus", "board.cir:1", "Vprobe", "board.cir:4")
    failure("V1 rail 0 2\nV2 0 rail -2", "E_SINGULAR", "V1", "V2", "currents")
    failure("V1 rail 0 2\nLshort rail 0 1u", "E_CONFLICT", "Lshort", "0 V", "2 V", "DC")
    failure("Vloop a a 1", "E_CONFLICT", "Vloop", "Both terminals", "a")
    failure("C1 0 out 1p ic=1\nV1 out 0 1\n.tran to=1n init=given\n",
            "E_IC", "C1", "V1", "v(0,out)", "-1 V")
    failure("L1 n 0 1m ic=1m\n.tran to=1n init=given\n",
            "E_SINGULAR", "L1", "initialization", "1 mA")
    failure("Iload s 0 2m\nRwire s t 1\nChold t 0 1p",
            "E_SINGULAR", "s, t", "Iload", "2 mA", "Chold", "open at DC")
    msg = failure("Iin 0 s 2m\nIout s 0 2m\nC1 s 0 1p",
                  "E_SINGULAR", "reference voltage")["message"]
    if "a net" in msg:
        raise AssertionError(f"balanced sources reported as a net current {msg}")
    failure("Vrail vdd 0 5\nM1 vdd drive 0 0 m\n.model m nmos (vto=0.6)",
            "E_SINGULAR", "drive", "M1", "insulated gate")
    failure("Qc c b 0 tap m\nVc c 0 1\nVb b 0 0.5\n.model m npn (bf=150)",
            "E_SINGULAR", "tap", "Qc", "substrate", "ISS = 0")
    cutoff = failure("Vg g 0 0\nM1 out g 0 0 m\n.model m nmos (vto=0.6)",
                     "E_SINGULAR", "v(out)", "M1", "v(g) = 0 V", "VTO = 600 mV")
    assert cutoff["dc"]["stage"] == "unshunted" and "failed_test" not in cutoff["dc"], cutoff
    assert cutoff["dc"]["pivot"] == "out" and "equation" not in cutoff["dc"], cutoff
    msg = cutoff["message"]
    if "no DC return" in msg:
        raise AssertionError(f"cutoff mistaken for proven disconnection {msg}")
    failure("Vin in 0 1\nE1 out 0 in 0 3\nV2 out 0 3",
            "E_SINGULAR", "ideal loop", "E1", "V2", "current")
    dc = failure("R2 out 0 1\nR1 in out 1e-35\nV1 in 0 1",
                 "E_CONVERGENCE", "out", "R1", "R2", "board.cir:2", "times the limit")["dc"]
    assert (dc["phase"], dc["stage"], dc["iterations"]) == ("bias", "direct", 2), dc
    assert dc["failed_test"] == "residual" and "update" not in dc, dc
    check_quantity(dc["residual"], "out", "A", 1, 1.00001e-10)

    # The last closing branch has 200 implied drops. Retain both ends.
    chain = "".join(f"V{k} {k} {k-1} 1\n" for k in range(1,201))
    msg = failure(chain + "Vlast 200 0 199", "E_CONFLICT", "Vlast", "200 V",
                  "V200", "V1 ", "more")["message"]
    if len(msg) > 1200:
        raise AssertionError("unbounded loop diagnostic")


def check_quantity(item, name, unit, value, limit):
    assert (item["name"], item["unit"]) == (name, unit), item
    assert math.isclose(item["value"], value, rel_tol=1e-5), item
    assert math.isclose(item["limit"], limit, rel_tol=1e-8), item
    assert math.isclose(item["ratio"], abs(item["value"]) / item["limit"], rel_tol=1e-14), item


def check_newton(binary):
    def run(*args, data=None):
        proc = subprocess.run([binary, *args], input=data, text=True, capture_output=True, timeout=10)
        assert proc.returncode == 1, proc
        return [json.loads(line) for line in proc.stdout.splitlines()]

    # With 2 V steps toward the gate's 500 V target, the last full
    # correction starts near 198 V. Sense sees the same damping on its
    # way toward 50 V. Its 1e17 ohm path carries the larger imbalance.
    update = Path(__file__).with_name("last_update.cir")
    row, = run("--generic", update)
    assert row["solve"] == "failed" and row["error"]["code"] == "E_CONVERGENCE", row
    assert "update test" in row["error"]["message"], row
    dc = row["error"]["dc"]
    assert dc["phase"] == "initialization" and dc["stage"] == "unshunted", dc
    assert dc["iterations"] == 100 and dc["shunt"] == 0 and "last_unshunted" not in dc, dc
    assert dc["failed_test"] == "update" and dc["residual"]["ratio"] < 1, dc
    check_quantity(dc["update"], "gate", "V", 302, 1e-11 + 198e-10)
    check_quantity(dc["residual"], "sense", "A", -30.2e-17, 1e-15)
    check_quantity(dc["endpoint_residual"], "sense", "A", -30e-17, 1e-15)

    # A 1 mS shunt changes the target. Keep the last failed physical
    # solve, including its different starting point and limiting current.
    shunt = Path(__file__).with_name("shunt.cir")
    # The single input path now converges via source stepping. Preserve
    # that success, then exercise the failure report on a shared rail.
    recovered = subprocess.run([binary, "--generic", shunt], text=True, capture_output=True,
                               check=True, timeout=10)
    assert json.loads(recovered.stdout)["results"]["result"]["value"] == 500
    shunt = shunt.with_name("shared_rail.cir")
    # The original shared rail now converges by ramping all supplies.
    # Preserve the failure test at 1 MV, beyond the bounded retry budget.
    extreme_rail = "Vrail.dc=1e6"
    recovered, failed, ok, invalid, again = run("--batch", "--reuse", "--generic", "--record",
        data=f'a "{shunt}"\nh - {extreme_rail}\nb - Vrail.dc=1\nc - --experiment\nd - {extreme_rail}\n')
    assert recovered["results"]["result"]["value"] == 500
    assert recovered["stats"]["dc_supply_steps"] > 1
    assert failed["solve"] == "failed" and failed["status"] == "failed", failed
    assert "record" in failed and "results" not in failed, failed
    assert ok["solve"] == "ok" and ok["results"]["result"]["value"] == 0.5, ok
    assert invalid["solve"] == "not_run" and "dc" not in invalid["error"], invalid
    assert again["error"] == failed["error"], again
    dc = failed["error"]["dc"]
    assert (dc["stage"], dc["shunt"], dc["failed_test"]) == ("shunt", 1e-3, "both"), dc
    check_quantity(dc["residual"], "gate", "A", (3*198-1e6)/1000, 1e-15 + 1000.198e-10)
    check_quantity(dc["update"], "gate", "V", 1e6/3-198, 1e-11 + 198e-10)
    prev = dc["last_unshunted"]
    assert (prev["stage"], prev["code"], prev["shunt"]) == ("contact", "E_CONVERGENCE", 0), prev
    assert "last_unshunted" not in prev and prev["update"]["kind"] == "current", prev
    check_quantity(prev["residual"], "gate", "A", 999.604, 1e-15 + 1000e-10)
    check_quantity(prev["update"], "i(Vrail)", "A", -1499.406, 1e-13 + 0.594e-10)
    bias, = run("bias", "--json", shunt, extreme_rail)
    assert bias["error"] == failed["error"], bias
    # A wrapper adding AC point context must retain the underlying DC failure.
    ac = shunt.read_text().split(".op")[0] + ".ac freq=10\n"
    ports, = run("ports", "--generic", "--port", "gate,0,50", "-", extreme_rail, data=ac)
    assert "AC point 1" in ports["error"]["message"], ports
    assert ports["error"]["dc"]["update"] == dc["update"], ports

    # A switched 1 MV divider drives the gate past the Newton budget.
    # SDIRK2 localizes the edge, BDF schedules it. Both frozen solves
    # must report the physical switching time, including the first try.
    switched = """Vrail vdd 0 1Meg
Vg g 0 pwl(0 0 2u 1)
S1 vdd gate g 0 relay
.model relay sw(vt=.5 vh=0 ron=1k roff=1e12)
R2 gate 0 1k
M1 0 gate 0 0 nn
.model nn nmos (vto=0.6)
.tran to=2u
"""
    for method in ("sdirk2", "bdf"):
        row, = run("-", f"tran.method={method}", data=switched)
        error = row["error"]
        assert error["code"] == "E_CONVERGENCE" and "Initialization" not in error["message"], row
        dc = error["dc"]
        assert f'{dc["time"]:.17g} s' in error["message"], row
        assert abs(dc["time"]-1e-6) <= math.ulp(1e-6), row
        for attempt in (dc, dc["last_unshunted"]):
            assert attempt["phase"] == "event_projection" and attempt["time"] == dc["time"], row

    # A finite correction divided by its tiny allowance can overflow.
    extreme = """Iin 0 gate 1e8
R1 gate 0 1e295
M1 0 gate 0 0 nn
.model nn nmos (vto=0.6)
.op
"""
    row, = run("--generic", "-", data=extreme)
    check = row["error"]["dc"]["last_unshunted"]["update"]
    assert math.isclose(check["value"], 1e303) and check["ratio"] is None, check


if __name__ == "__main__":
    with TemporaryDirectory() as tmp:
        check(Path(sys.argv[1]).resolve(), Path(tmp))
    check_newton(Path(sys.argv[1]).resolve())
