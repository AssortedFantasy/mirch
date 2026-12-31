"""Exercise the public host, replay and frozen stream against independent circuits."""

import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile

EXE = Path(sys.argv[1]).resolve()
DIVIDER = Path(__file__).with_name("divider.cir").resolve()


def invoke(*args, stdin="", code=0):
    p = subprocess.run([EXE, *args], text=True, input=stdin, capture_output=True, timeout=15)
    assert p.returncode == code, (args, p.returncode, p.stderr, p.stdout[:500])
    return p


def rows(*args, **kwargs):
    return [json.loads(line) for line in invoke(*args, **kwargs).stdout.splitlines()]


def check(row, key, volts, tol=1e-12):
    result = row["results"][key]
    assert result["status"] == "ok" and result["unit"] == "V", result
    assert math.isclose(result["value"], volts, rel_tol=tol, abs_tol=1e-14), (result, volts)


def temperature(deck):
    # A resistor's thermal noise changes even when its nominal value
    # has no thermal law. Record each ambient and keep the same DC gain.
    fixed = """.step temp list -40 27 125
V1 in 0 5
R1 in tap 1k
R2 tap 0 1k
.op
.measure out v(tap)
"""
    deck.write_text(fixed)
    batch = rows("step", deck, "--record")
    for row, t in zip(batch, [-40, 27, 125], strict=True):
        assert row["step"]["temp"] == row["record"]["experiment"]["temp"] == t
        check(row, "out", 2.5)
    assert invoke("step", "--help").stdout == invoke("--help", "step").stdout
    assert "tap=0.5 V" in invoke("step", DIVIDER).stdout
    migration, = rows("import", DIVIDER, "--json", code=1)
    assert "mirch step" in migration["statements"][0]["detail"]
    batch = rows("step", "--legacy", DIVIDER, "--record", "V1.dc=2.5", "--seed", "0",
                 "--ask", "rail v(in)")
    expected = [(r, t) for t in (-25, 25, 75) for r in (1000, 10000)]
    assert len(batch) == len(expected)
    digest = hashlib.sha256(DIVIDER.read_bytes()).hexdigest()
    for i, (row, (r, t)) in enumerate(zip(batch, expected), 1):
        assert row["case"] == str(i) and row["step"] == {"rload": r, "temp": t}
        record = row["record"]
        assert record["inputs"][0]["sha256"] == digest
        assert record["experiment"]["temp"] == t
        load = r * (1 + (t-25)*.001)
        check(row, "tap", 2.5*load/(1000+load))
        check(row, "rail", 2.5)
        replay, = rows("--legacy", DIVIDER, *record["request"]["overrides"])
        assert replay["results"]["tap"] == row["results"]["tap"]

    for edits in ([], ["temp=25"], ["rload=1k"]):
        invalid, = rows(DIVIDER, *edits, code=1)
        assert invalid["error"]["code"] == "E_STEP_PLAN" and "mirch step" in invalid["error"]["message"]
    conflict = invoke("step", DIVIDER, "RLOAD=1", code=1)
    assert not conflict.stdout and "duplicate" in conflict.stderr


DC = """V1 a 0 1
R1 a b {r}
R2 b 0 1k
.op
.measure y v(b)
"""


def diode(deck):
    # Invert the Shockley equation at a known current. The hot leakage
    # approaches the lowest drive, so a log(I/Is) approximation would fail.
    deck.write_text("""Diode drop
.step param bias list 1n 1u 1m
.step temp list -55 25 125 25
I1 0 pad {bias}
D1 pad 0 junction
.model junction d (is=10f n=1.2 eg=1.09 xti=2.8 tnom=25)
.op
.measure drop v(pad)
""")
    cases = rows("step", "--legacy", deck, "--record")
    assert len(cases) == 12
    kq = 1.380649e-23/1.602176634e-19
    for row in cases:
        kelvin = row["step"]["temp"] + 273.15
        sat = 1e-14*(kelvin/298.15)**(2.8/1.2)*math.exp(1.09/(1.2*kq)*(1/298.15-1/kelvin))
        check(row, "drop", 1.2*kq*kelvin*math.log1p(row["step"]["bias"]/sat), 1e-10)


def grids(deck):
    deck.write_text(".step lin param r 2k 1k -500\n" + DC.replace(".op", ".dc V1 0 1 .5"))
    cases = rows("step", deck, "--record")
    assert [c["step"]["r"] for c in cases] == [2000, 1500, 1000]
    assert cases[1]["stats"]["elaboration"] == "patch"
    for case in cases:
        for point in case["sweep"]["points"]:
            check(point, "y", point["value"] * 1000 / (1000 + case["step"]["r"]))

    deck.write_text(""".step param c LIST 1n
+ 2n
V1 a 0 ac 1
R1 a b 1k
C1 b 0 {c}
.ac lin 3 1k 3k
.measure gain v(b) mag
""")
    cases = rows("step", deck, "--record")
    assert [c["step"]["c"] for c in cases] == [1e-9, 2e-9]
    for case in cases:
        for point in case["sweep"]["points"]:
            wt = math.tau * point["value"] * 1e3 * case["step"]["c"]
            check(point, "gain", 1/math.hypot(1, wt))

    # A slow pole never reaches the threshold. It is still a valid solve.
    deck.write_text(""".step param r list 1k 10k 1k
V1 a 0 1
R1 a b {r}
C1 b 0 1n
.tran init=given to=1u maxstep=5n rtol=1e-7
.measure sample v(b) at=1u
.measure half v(b) rise=1 level=.5
""")
    cases = rows("step", deck, "--json", code=1)
    assert [c["status"] for c in cases] == ["ok", "incomplete", "ok"]
    assert cases[0]["results"] == cases[2]["results"]
    for case in cases:
        check(case, "sample", -math.expm1(-1000 / case["step"]["r"]), 2e-6)


def selectors(deck):
    # A programmable rail strap has three states. If the zero-skew
    # coordinate rounds positive, the cell silently draws twice the current.
    source = """.step param skew {}
.global VDD
V1 vdd 0 1
.subckt bank
.if (skew > 0)
R1 VDD 0 1k
.elseif (skew == 0)
R1 VDD 0 2k
.else
R1 VDD 0 3k
.endif
.ends
Xtest bank
.op
.measure bias i(V1)
"""
    def sweep(spec):
        deck.write_text(source.format(spec))
        return [(c["step"]["skew"], c["results"]["bias"]["value"])
                for c in rows("step", deck, "--json")]

    reference = sweep("list -.3 -.2 -.1 0 .1 .2 .3")
    assert reference[3] == (0, -.0005)
    assert sweep("-.3 .3 .1") == reference
    assert sweep("+300m -.3 -1e+2m") == reference[::-1]
    # Preserve a deliberately small negative skew. Snapping near zero
    # or parsing the starting coordinate into a double first loses it.
    assert sweep("-.30000000000000001 .2 .1")[3] == (-1e-17, reference[0][1])
    assert sweep(".1 .35 .1") == sweep("list .1 .2 .3 .35")
    assert sweep("9.95 10.15 .05") == sweep("list 9.95 10 10.05 10.1 10.15")
    # The binary64 span divided by 0.1 nV is 5.000018... . Using that
    # ratio to count steps used to produce a second copy of the stop.
    assert [x for x, _ in sweep("48 48.0000000005 .1n")] == [
        48, 48.0000000001, 48.0000000002, 48.0000000003, 48.0000000004, 48.0000000005]


def bandwidth(deck):
    fixture = Path(__file__).with_name("bandwidth.cir")
    summary = invoke("step", fixture, code=1).stdout
    assert "No measurements" not in summary and "frequency=" not in summary, summary
    assert summary.count("unity=no_crossing_in_window") == 2
    assert summary.count("phase=-87.") == 4 and "] Hz" in summary
    # With a point probe, report both reductions and samples.
    both = invoke("step", fixture, "--ask", "trace vm(out)", code=1).stdout
    assert both.count("frequency=") == both.count("trace=") == 6*401
    assert both.count("unity=") == 6 and both.count("phase=") == 6

    ac = rows("step", fixture, "--record", code=1)
    deck.write_text(fixture.read_text().split(".ac dec")[0]+".tf v(out) Vin\n")
    transfer = rows("step", deck, "--record")
    assert len(ac) == len(transfer) == 6
    for case, dc in zip(ac, transfer, strict=True):
        assert case["step"] == dc["step"]
        gain = case["step"]["gm"]*1e4
        assert math.isclose(dc["results"]["gain"]["value"], gain)
        # H(s) = gm R / (1 + s R C). The repeated strong point must
        # recover after the low-gm point without inheriting its status.
        unity = case["results"]["unity"]
        phase = case["results"]["phase"]
        if gain < 1:
            assert case["status"] == "incomplete" and case["solve"] == "ok"
            assert unity["status"] == phase["status"] == "no_crossing_in_window"
            continue
        assert case["status"] == "ok"
        expected = math.sqrt(gain**2-1)/(math.tau*1e4*case["step"]["cc"])
        lo, hi = unity["bracket_hz"]
        assert lo <= expected <= hi
        assert math.isclose(unity["value"], expected, rel_tol=1e-4)
        assert phase["at_hz"] == unity["value"]
        assert abs(phase["value"] + math.degrees(math.acos(1/gain))) < .001
    replay, = rows(fixture, *ac[-1]["record"]["request"]["overrides"])
    assert replay["results"] == ac[-1]["results"]


def recovery(deck):
    deck.write_text(".step param r list 1k -1 2k\n" + DC)
    first, bad, last = rows("step", deck, "--record", code=1)
    assert bad["step"] == {"r": -1} and bad["error"]["code"] == "E_RANGE"
    assert bad["solve"] == "not_run" and "results" not in bad
    check(first, "y", .5)
    check(last, "y", 1/3)

    deck.write_text(""".step param f list 1k 2k
V1 a 0 ac 1
R1 a b 1k
C1 b 0 1n
.ac freq={f}
.measure gain v(b) mag
""")
    # The frequency cache can normally substitute ac.freq for a direct
    # alias. A stepped alias still has to be bound explicitly on every row.
    a, b, missing, d = rows("--stream", "--reuse", code=1, stdin=f'''
a "{deck}" f=1k
b - f=2k
missing - ac.freq=1k
d - f=1k
''')
    assert b["stats"]["elaboration"] == "frequency"
    assert missing["error"]["code"] == "E_STEP_PLAN"
    check(d, "gain", 1/math.hypot(1, math.tau*.001))
    assert a["results"] == d["results"]


def frozen(deck):
    include = deck.with_name("load.inc")
    include.write_text(".param r=999\nR2 b 0 1k\n")
    deck.write_text(".step param r 1k 2k 1k\n" + DC.replace("R2 b 0 1k", '.include "load.inc"'))
    with subprocess.Popen([EXE, "--stream", "--reuse"], text=True, stdin=subprocess.PIPE,
                          stdout=subprocess.PIPE, stderr=subprocess.PIPE) as proc:
        def ask(command):
            print(command, file=proc.stdin, flush=True)
            return json.loads(proc.stdout.readline())

        plan = ask(f'plan "{deck}" --step-plan')
        assert plan["axes"] == [{"name": "r", "kind": "param", "values": [1000, 2000]}]
        assert plan["solve"] == "not_run"
        include.write_text("R2 b 0 9k\n")
        check(ask("one - r=1k"), "y", .5)
        check(ask("two - R=2k R1.r=1k"), "y", .5)
        assert ask("missing -")["error"]["code"] == "E_STEP_PLAN"
        check(ask("again - r=2k"), "y", 1/3)
        check(ask(f'live "{deck}" r=1k'), "y", .9)
        assert ask(f'bad "{deck}x" --step-plan')["error"]["code"] == "E_IO"
        assert ask("old - r=2k")["error"]["code"] == "E_SNAPSHOT"
        proc.stdin.close()
        assert proc.wait(timeout=5) == 1


def corners(deck):
    deck.write_text(""".step param mode list 0 1 0
.step param r list 1k 2k
.if (mode)
.param lower=3k
.else
.param lower=1k
.endif
""" + DC.replace("R2 b 0 1k", "R2 b 0 {lower}"))
    answers = rows("step", deck, "--json")
    assert len(answers) == 6
    for row, load in zip(answers, [1000, 3000, 1000]*2):
        check(row, "y", load / (row["step"]["r"] + load))


def closed_input():
    # Force the worker to finish *before* attempting the first write.
    # A queued startup rejection remains valid. An unsolicited plan cannot.
    sys.path.insert(0, str(DIVIDER.parents[2] / "python"))
    from mirch._worker import Worker, WorkerError, startup_error
    worker = Worker([EXE, "--stream", "--reuse", "--json", "--threads", "0"], None)
    try:
        assert worker.proc.wait(timeout=5) == 2
        row = worker.start("plan - --step-plan\n", 5)
        assert startup_error(row) and row["error"]["code"] == "E_OPTION", row
    finally:
        worker.close()
    # Force an incomplete write, with the queued error arriving before
    # stdin reports a broken pipe. The exit drain must be read-only.
    worker = Worker([EXE, "--stream", "--reuse", "--json", "--threads", "0"], None)
    try:
        assert worker.proc.wait(timeout=5) == 2
        worker._send = lambda data, startup: memoryview(data)[1:]
        assert worker.start("plan - --step-plan\n", 5) == row
        assert worker.proc.stdin not in worker.ready.get_map()
        worker.exit_code = 2
        worker.finish(5)
    finally:
        worker.close()
    plan = json.dumps(dict(case="plan", status="ok", solve="not_run"))
    worker = Worker([sys.executable, "-c", "print(" + repr(plan) + ")"], None)
    try:
        assert worker.proc.wait(timeout=5) == 0
        try:
            worker.start("plan - --step-plan\n", 5)
        except WorkerError as error:
            assert "unsolicited" in str(error), error
        else:
            raise AssertionError("accepted a plan before sending the request")
    finally:
        worker.close()


def startup(deck):
    bad_env = dict(os.environ, MIRCH_THREADS="0")
    for flags, env in ((["--threads", "1", "--threads", "2"], None),
                       (["--seed", "-1"], None), (["--seed", "1", "--seed", "2"], None),
                       (["--threads", "0"], None),
                       (["--threads", "4294967296"], None), ([], bad_env)):
        proc = subprocess.run([EXE, "step", *flags, DIVIDER, "--json"], env=env, text=True,
                              capture_output=True, timeout=15)
        assert proc.returncode == 2
        row = json.loads(proc.stdout)
        assert row["case"] == "default" and row["status"] == "invalid" and row["solve"] == "not_run"
        assert row["error"]["code"] == "E_OPTION" and row["error"]["message"] in proc.stderr
        assert "step" not in row
    explicit = subprocess.check_output([EXE, "--threads", "1", "step", DIVIDER, "--json"],
                                       env=bad_env, text=True, timeout=15)
    assert len(explicit.splitlines()) == 6
    assert not invoke("step", "--threads", "0", DIVIDER, code=2).stdout
    row, = rows("step", "--record", "--seed", "-1", DIVIDER, code=2)
    assert row["error"]["code"] == "E_OPTION"
    missing = deck.with_name("missing.osdi")
    row, = rows("step", "--osdi", missing, DIVIDER, "--json", code=2)
    assert row["case"] == "default" and row["solve"] == "not_run" and row["status"] == "invalid"
    assert row["error"]["code"] in ("E_OSDI", "E_OPTION") and "step" not in row
    text = invoke("step", "--osdi", missing, DIVIDER, code=2)
    assert not text.stdout and row["error"]["message"] in text.stderr


def malformed(deck):
    deck.with_name("bad.inc").write_text(".step param r list 1k\n")
    lines = [
        (".step temp list 25\n.temp 60", "E_DUPLICATE"),
        (".step temp list 25\n.param temp=2", "E_DUPLICATE"),
        (".step param r 1 3 -1", "E_RANGE"),
        (".step param r 1 3 0", "E_RANGE"),
        (".step param r 1 2 1e-19", "E_RANGE"),
        (".step param r 1." + "2"*1024 + " 3 1", "E_RANGE"),
        (".step param r list", "E_RANGE"),
        (".step param r 0 999 1\n.step temp 0 100 1", "E_RANGE"),
        (".step param r 0 1000000000 1", "E_RANGE"),
        (".step param r list 1 2\n.step param R list 1", "E_DUPLICATE"),
        (".step param r list 1 NaN", "E_NUMBER"),
        (".step param r list 1 {a}", "E_NUMBER"),
        (".step V1 list 1 2", "E_DIRECTIVE"),
        (".step param R1.r 1 2 1", "E_PARAM"),
        (".step param r list 1\n.control", "E_DIRECTIVE"),
        ('.include "bad.inc"', "E_DIRECTIVE"),
        (".subckt sub x\n.step param r list 1 2\n.ends", "E_SUBCKT"),
        (".if (1)\n.step param r list 1\n.endif", "E_CONDITIONAL"),
        (".param r=1", "E_STEP_PLAN"),
    ]
    commands = []
    for i, (declaration, _) in enumerate(lines):
        bad = deck.with_name(f"bad {i}.cir")
        bad.write_text(declaration+"\n"+DC)
        commands.append(f'{i} "{bad}" --step-plan\n')
    reports = rows("--stream", "--reuse", stdin="".join(commands), code=1)
    assert len(reports) == len(lines)
    for (declaration, code), report in zip(lines, reports):
        assert report["error"]["code"] == code and report["solve"] == "not_run", (declaration, report)
    for args, code in [((bad,), "E_STEP_PLAN"), ((DIVIDER, "RLOAD=1"), "E_STEP_PLAN"),
                       ((deck.with_name("missing file.cir"),), "E_IO")]:
        plain = invoke("step", *args, code=1)
        assert not plain.stdout and code in plain.stderr and "Traceback" not in plain.stderr
        for mode in ("--json", "--record"):
            p = invoke("step", mode, *args, code=1)
            row = json.loads(p.stdout)
            assert row["case"] == "plan" and row["solve"] == "not_run" and row["status"] == "invalid"
            assert row["error"]["code"] == code and row["error"]["message"] in p.stderr, p
            assert "step" not in row and "results" not in row, row


with tempfile.TemporaryDirectory() as root:
    deck = Path(root) / "a & b.cir"
    temperature(deck)
    grids(deck)
    selectors(deck)
    bandwidth(deck)
    diode(deck)
    recovery(deck)
    frozen(deck)
    corners(deck)
    closed_input()
    startup(deck)
    malformed(deck)
