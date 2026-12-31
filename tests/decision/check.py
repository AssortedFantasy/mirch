"""Exercise decision refinement, elimination and inconclusive outcomes."""

from contextlib import redirect_stdout, redirect_stderr
import hashlib
import io
import json
import math
import os
from pathlib import Path
import random
import subprocess
import sys
import tempfile
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "tools"))
import decision


def test_limit():
    keys = [("slow", 0), ("fast", 25)]
    samples = {keys[0]: (4, 1), keys[1]: (3, 4)}
    check = decision.worst_limit
    assert check(samples, keys, at_most=7)["status"] == "pass"
    assert check(samples, keys, at_most=7, reserve=.5)["status"] == "inconclusive"
    failed = check(samples, keys, at_most=2)
    assert failed["status"] == "fail" and failed["witness"] == keys[0]
    assert check(samples, keys + [("typical", 25)], at_most=10)["status"] == "unavailable"
    samples[keys[0]] = (float("nan"), 0)
    assert check(samples, keys, at_most=10)["status"] == "unavailable"


def test_frontier():
    # Compare witness search with the quadratic definition on dense overlapping
    # intervals, including equal boundaries, multiple winners and tradeoffs.
    rng = random.Random(7121)
    for width in 1, 2, 3, 5:
        for _ in range(20):
            goals = list(range(width))
            cases = {}
            for key in range(60):
                cases[key] = {}
                for g in goals:
                    lo = rng.randrange(12)
                    cases[key][g] = dict(lower=lo, upper=lo + rng.randrange(4))

            def beats(left, right):
                return all(cases[left][g]["upper"] < cases[right][g]["lower"] for g in goals)

            expected = {k for k in cases if any(beats(other, k) for other in cases)}
            actual = decision.dominated(cases, goals)
            assert actual.keys() == expected
            assert all(beats(left, right) for right, left in actual.items())


def test_reactivation(levels):
    # A and B appeared excellent until a pulse was resolved on a finer grid.
    # A previously excluded C must get back into play.
    series = {"a": [0, 0, 0, 9.02, 9.01, 9], "b": [1, 1, 1, 8.02, 8.01, 8], "c": [3] * 6}

    def simulate(command, selected, goals, cases, levels, history, read, inputs):
        for key in selected:
            index = len(history[key])
            history[key].append(dict(status="ok", method="mock", steps=index+1, values={"x": series[key][index]}))
        return len(selected)

    plan = dict(deck="mock.cir", levels=levels, goals={"x": dict(prefer="min", unit="V", margin=.1)},
                cases={key: {"deck": key + ".cir"} for key in series})
    with patch.object(decision, "run_batch", simulate):
        result = decision.decide(plan, Path.cwd(), [])
        assert result["winner"] == "c" and result["rounds"][:4] == [3, 3, 3, 2], result
        assert result["comparisons"]["a"]["goals"]["x"]["reversal"]
        series["c"][-1] = 10
        result = decision.decide(plan, Path.cwd(), [], exhaustive=True)
        assert result["winner"] is None and result["status"] == "inconclusive", result


def test_plateau(levels):
    # Loose tolerances select a shared grid. Rival a appears to fail its
    # limit until the first real refinement. A finer run reverses that.
    def simulate(command, selected, goals, cases, levels, history, read, inputs):
        for key in selected:
            i = len(history[key])
            grid = max(i-2, 0)
            t = (1.1 if grid == 0 else .9) if key == "a" else .8
            history[key].append(dict(status="ok", method="feed-replay", steps=9+i,
                                     feed_ramps=3, feed_step=.2/(grid+1),
                                     values={"delay": t, "energy": int(key == "b")}))
        return len(selected)

    plan = dict(levels=levels, goals={"delay": dict(unit="s", at_most=1),
                                      "energy": dict(prefer="min", unit="J", margin=.1)},
                cases={key: {"deck": key + ".cir"} for key in ("a", "b")})
    with patch.object(decision, "run_batch", simulate):
        result = decision.decide(plan, Path.cwd(), [], automatic=True)
        assert result["winner"] == "a" and result["effective_levels"]["a"] == [2, 3, 4, 5]
        assert result["checks"]["a"]["delay"]["crossed_limit"]
        assert not result["checks"]["b"]["delay"]["crossed_limit"]
        plan["levels"] = levels[:3]
        result = decision.decide(plan, Path.cwd(), [], automatic=True)
        assert result["status"] == "inconclusive" and result["insufficient"] == {"a": 1, "b": 1}


def test_local_plateau():
    # A frozen interpolation bracket falsely suggested a larger inductance
    # cut the voltage following a PWL launch. More steps occurred elsewhere.
    goals = {"v": decision.Goal.parse("v", dict(prefer="min", unit="V", margin=20e-6))}
    series = [dict(method="sdirk2", steps=n, values={"v": v * 1e-6})
              for n, v in zip([21, 22, 25, 29, 38], [2, 20, 200, 200, 200])]
    assert len(decision.effective_levels(series)) == 5
    assert decision.effective_levels(series, "v") == [0, 1, 4]
    assert decision.estimate(series, goals)["v"]["numerical"] >= 359e-6


def test_sampling(exe, root):
    deck = root / "edges.cir"
    deck.write_text("""V1 n 0 pwl(0 0 1u 1 2u 0)
R1 n 0 1k
.tran to=2u
.measure origin v(n) at=0
.measure rise v(n) rise=1 level=.5
.measure fall v(n) fall=1 level=.5
.measure charge i(V1) integral from=.4u to=1.2u
""")
    requests = (f'edge "{deck}"\n'
                'jump tests/decision/launch.cir --ask "jump v(rail) rise=1 level=500u"\n'
                'derived tests/mi_experiment/filter.mi --experiment charge '
                '--ask "end = crossings(step.v(out), rising=750mV).first" '
                '--ask "duration = elapsed(half, end)" --ask "work = delivered(drive, charge_in)"\n')
    rows = subprocess.check_output([exe, "--stream", "--generic"], cwd=ROOT, text=True,
                                   input=requests, timeout=10)
    edge, jump, derived = (json.loads(s)["stats"]["sampling"] for s in rows.splitlines())
    assert edge == dict(origin=[[0, 0]], rise=[[0, 1e-6]], fall=[[1e-6, 2e-6]], charge=[2]), edge
    assert jump["jump"] == [[1e-3, 1e-3]]
    assert derived["duration"] == derived["half"] + derived["end"]
    assert derived["work"] == derived["charge_in"]
    # A moving arrival cannot compensate for a fixed launch bracket.
    history = [dict(sampling=dict(delay=[[0, 1], [2, 2 + 1/n]])) for n in (1, 2, 3)]
    assert decision.effective_levels(history, "delay") == [2]

    # An analytic result has no interpolation on either input. A generic
    # result with missing metadata cannot make the same claim.
    for method in ("exact-rc", "pulse-rc"):
        prefix = [dict(method=method)] * 2
        assert decision.effective_levels(prefix + history, "delay") == [0, 1, 4]
        unknown = [dict(method="sdirk2")]
        assert decision.effective_levels(prefix + unknown + history, "delay") == [5]


def test_pulse_refinement(exe, root):
    # A 1 ps ramp adds half a ramp to both midpoints, up to O(rise²/RC).
    # Their difference is ln(2) us to within 0.1 as. Tight controls can
    # switch from analytic RC evaluation to sampled integration near the end.
    deck = root / "loads.cir"
    deck.write_text("""V1 in 0 pulse(0 1 0 1p 1p 10u 20u)
R1 in a 1k
C1 a 0 1n
R2 in b 1k
C2 b 0 2n
.tran to=3u maxstep=50n
.measure ta v(a) rise=1 level=0.5
.measure tb v(b) rise=1 level=0.5
""")
    for args, winner, other, goal in (
            (["--earlier", "ta", "tb", "100ns"], "ta", "tb", "arrival"),
            (["--vary", "C1.c", "1n", "2n", "--minimize", "ta", "100ns"], "C1.c=1n", "C1.c=2n", "ta")):
        row = json.loads(subprocess.check_output([exe, "compare", deck, *args, "--all", "--json"], timeout=15))
        assert row["winner"] == winner and row["solves"] == row["full_solves"], row
        result = row["comparisons"][other]["goals"][goal]
        assert abs(result["gain"] - math.log(2)*1e-6) < 1e-14, result
        assert abs(result["gain"] - result["initial_gain"]) <= result["numerical"], result


def test_monitor(exe):
    # The first half-ramp deposits 800 pA * 0.5 us / 2 = 0.2 fC.
    # Candidate A gains 200 nV. B gains 100 nV on a 40 nV head start.
    deck = Path(__file__).with_name("monitor.cir")
    args = [sys.executable, ROOT / "tools/decision.py", deck, "--mirch", exe, "--json",
            "--a", "C1.c=1n", "--b", "C1.c=2n", "bias=1.00000004", "--at-least", "tail", ".9V"]
    for name in ("target", "peak"):
        result = json.loads(subprocess.check_output([*args, "--maximize", name, "5nV"],
                                                    text=True, timeout=15))
        assert result["winner"] == "A", result
        gain = result["comparisons"]["B"]["goals"][name]["gain"]
        assert math.isclose(gain, 60e-9, abs_tol=3e-9), gain

    # Four levels resolve the tail but share one segment in the first us.
    # Hard plan limits must prevent both an early selection and extra solves.
    goals = dict(tail=dict(unit="V", at_least=.9), area=dict(unit="V*s", prefer="max", margin=0),
                 target=dict(unit="V", prefer="max", margin=5e-9))
    plan = dict(deck=str(deck), cases=result["cases"], goals=goals, levels=result["levels"][:4])
    short = decision.decide(plan, ROOT, [exe, "--stream", "--generic"])
    assert short["status"] == "inconclusive" and short["winner"] is None and short["solves"] == 8, short
    for case in ("A", "B"):
        local = short["goal_levels"][case]
        assert local["area"] == local["target"] == [3] and len(local["tail"]) >= 3, local
        assert short["insufficient"][case] == 1


def test_launch(exe):
    # During the constant current ramp, Vrail = Voff + L * (1 A / 100 us).
    cmd = [sys.executable, ROOT / "tools/decision.py", Path(__file__).with_name("launch.cir"),
           "--mirch", exe, "--a", "L1.l=50n", "Voff.dc=500u", "--b", "L1.l=200n", "Voff.dc=0",
           "--minimize", "launch", "20uV", "--json"]
    result = json.loads(subprocess.check_output(cmd, text=True, timeout=15))
    assert result["winner"] == "A"
    for k, voltage in (("A", 1e-3), ("B", 2e-3)):
        assert math.isclose(result["history"][k][-1]["values"]["launch"], voltage, abs_tol=1e-8)


def test_direct(exe, root):
    file = root / 'signed "supply" \\ λ.cir'
    deck = ("V1 0 in -1\nR1 in out 1k\nC1 out 0 1p ic=0\n.tran to=8n init=given\n"
            ".measure when v(out) rise=1 level=0.5\n.measure q i(V1) integral\n")
    file.write_text(deck)

    def run(*args, code=0):
        proc = subprocess.run([sys.executable, ROOT / "tools/decision.py", file, "--mirch", exe,
                               "--json", *args], text=True, capture_output=True, timeout=30)
        assert proc.returncode == code, (proc.stdout, proc.stderr)
        return json.loads(proc.stdout)

    assert "--vary" in run(code=2)["error"]["message"]
    edits = ("--vary", "C1.c", "1p", "2p")
    goals = ("--minimize", "when", "0.2fs", "--energy", "q", "V1", "1aJ")
    preferred = run(*edits, *goals)
    assert preferred["winner"] == "C1.c=1p" and preferred["solves"] == 6
    assert preferred["goals"]["V1.energy"]["unit"] == "C"
    assert preferred["goals"]["V1.energy"]["output_unit"] == "J"
    assert preferred["history"]["C1.c=1p"][0]["values"]["V1.energy"] > 0
    assert run(*edits, "--minimize", "WHEN", "0.2fs")["winner"] == "C1.c=1p"
    point = run(*edits, "--ask", "sample v(out) at=2n", "--maximize", "sample", "1mV")
    assert point["winner"] == "C1.c=1p" and point["queries"]["sample"]["at"] == 2e-9
    sample = ("--ask", "sample v(out) at=2n")
    constrained = (*edits, *sample, "--minimize", "sample", "1mV")
    limited = run(*constrained, "--at-most", "when", "1ns")
    assert limited["winner"] == "C1.c=1p" and limited["checks"]["C1.c=2p"]["when"]["status"] == "fail"
    assert run(*edits, *sample, "--at-least", "sample", "700mV",
               "--maximize", "when", "1ps")["winner"] == "C1.c=1p"
    assert run(*constrained, "--at-most", "when", "600ps", code=1)["status"] == "infeasible"
    borderline = ("--at-most", "when", "1.1ns", "--model", "when", "300ps")
    # The low-voltage design may compete, but it cannot eliminate a passing
    # rival until its own feasibility is established.
    maybe = run(*constrained, *borderline, code=1)
    assert maybe["remaining"] == ["C1.c=1p", "C1.c=2p"] and maybe["winner"] is None
    assert maybe["checks"]["C1.c=2p"]["when"]["status"] == "inconclusive"
    assert run(*edits, *sample, "--maximize", "sample", "1mV", *borderline)["winner"] == "C1.c=1p"
    last = run(*constrained, "--at-most", "when", "900ps", "--model", "when", "300ps", code=1)
    assert last["remaining"] == ["C1.c=1p"] and last["winner"] is None
    invalid = run("--b", "absent.dc=-2", *goals, code=2)
    assert "B inspection E_" in invalid["error"]["message"], invalid
    split = run("--b", "V1.dc=-2\nextra x.cir", *goals, code=2)
    assert "single line" in split["error"]["message"], split
    pair = run("--b", "V1.dc=-2", *goals, code=1)
    assert pair["comparisons"]["B"]["relation"] == "tradeoff"
    assert pair["goals"]["V1.energy"]["factor"] == {"A": 1, "B": 2}
    tie = run(*edits, *goals, "--model", "when", "500ps", code=1)
    assert tie["winner"] is None
    assert run(*edits, "--minimize", "when", "0.1V", code=2)["status"] == "invalid"
    assert run(*edits, "--minimize", "when", "1", code=2)["status"] == "invalid"
    assert run(*edits, "--energy", "when", "V1", "1aJ", code=2)["status"] == "invalid"
    file.write_text(deck.replace("V1 0 in -1", "V1 0 in pwl(0 -1 4n -2)"))
    assert run(*edits, *goals, code=2)["status"] == "invalid"


def test_library(exe, root):
    # Emulate a combined model executable so the portable build checks
    # forwarding without installing or loading any shared library.
    wrapper = root / "model runner"
    wrapper.write_text(f"""#!/usr/bin/env python3
import os
import sys
args = sys.argv[1:]
if "--quantity" not in args:
    with open({str(root / "invocations")!r}, "a") as log:
        print("inspect" if "--inspect" in args else "solve", file=log)
    assert args[args.index("--threads") + 1] == "1"
    i = args.index("--osdi")
    assert args[i+1] == "trusted library.osdi"
    del args[i:i+2]
os.execv({str(exe)!r}, [{str(exe)!r}, *args])
""")
    wrapper.chmod(0o755)
    cmd = [sys.executable, ROOT / "tools/decision.py", "--mirch", wrapper, root / "load.cir",
           "--vary", "C1.c", "1p", "2p", "--minimize", "when", "1ps", "--json",
           "--osdi", "trusted library.osdi", "--threads", "1"]
    row = json.loads(subprocess.check_output(cmd, text=True, timeout=15,
                                            env=dict(os.environ, MIRCH_THREADS="bad")))
    assert row["winner"] == "C1.c=1p" and row["osdi"] == "trusted library.osdi"
    assert (root / "invocations").read_text().splitlines() == ["inspect", "solve"]
    duplicate = subprocess.run([*cmd, "--osdi", "other"], text=True, capture_output=True, timeout=15)
    assert duplicate.returncode == 2 and "one --osdi" in json.loads(duplicate.stdout)["error"]["message"]


def test_rounds():
    # Input, output and diagnostics can all exceed a pipe buffer in one round.
    # Refuse stale replies and a worker that fails after its final answer.
    fake = """
import json, sys
mode = sys.argv[1]
for line in sys.stdin:
    case = line.split()[0]
    if mode == "short" and case == "d1":
        sys.exit(0)
    if mode == "stale":
        case = "d0"
    print("!" * len(line), file=sys.stderr)
    print(json.dumps(dict(case=case, status="ok", solve="ok", echo=line)), flush=True)
if mode == "extra":
    print("{}")
if mode == "failed":
    sys.exit(2)
"""
    def run(mode):
        count = 128 if mode == "normal" else 1
        groups = {"x" * 2048 + str(i): [i] for i in range(count)}
        with decision.batches([sys.executable, "-c", fake, mode], 10) as read:
            for start in (0, count):
                rows = list(read(groups))
                assert [row["case"] for row, _ in rows] == [f"d{i}" for i in range(start, start + count)]

    run("normal")
    for mode, expected in (("short", "stopped"), ("stale", "unexpected case"),
                           ("extra", "extra worker output"), ("failed", "worker exited 2")):
        try:
            run(mode)
        except ValueError as e:
            assert expected in str(e), e
        else:
            raise AssertionError(f"accepted {mode} worker")


def test_input_versions(exe, root, levels):
    # Mutate just one invocation and undo before the parent sees its output.
    # Every measurement comes from the actual solver.
    def replaced(args, path, data, stage, occurrence):
        old, stamp = path.read_bytes(), path.stat()
        actual_run = decision.Worker.batch
        count = 0

        def invoke(command, *a, **kw):
            nonlocal count
            if stage not in command.proc.args:
                return actual_run(command, *a, **kw)
            count += 1
            if count != occurrence:
                return actual_run(command, *a, **kw)
            path.write_bytes(data)
            try:
                os.utime(path, ns=(stamp.st_atime_ns, stamp.st_mtime_ns))
                return actual_run(command, *a, **kw)
            finally:
                path.write_bytes(old)
                os.utime(path, ns=(stamp.st_atime_ns, stamp.st_mtime_ns))

        output = io.StringIO()
        argv = ["compare", *map(str, args), "--json", "--reuse", "--mirch", str(exe)]
        with patch.object(decision.Worker, "batch", invoke), patch.object(sys, "argv", argv), \
                redirect_stdout(output), redirect_stderr(io.StringIO()):
            try:
                decision.main()
            except SystemExit as e:
                assert e.code == 2, output.getvalue()
        row = json.loads(output.getvalue())
        assert row["status"] == "invalid" and row["winner"] is None, row
        assert str(path) in row["error"]["message"] and "changed" in row["error"]["message"], row

    deck = root / "revision.mi"
    old = Path(__file__).with_name("revisions.mi").read_bytes()
    new = old.replace(b"1V", b"450mV").replace(b"1nF", b"3nF")
    args = [deck, "--b", "drive.value=.95V", "store.value=1.2nF", "--energy", "q", "drive", "1pJ"]
    for data, joules in ((old, 1e-9), (new, .45**2 * 3e-9 * (1 - math.exp(-50/3)))):
        deck.write_bytes(data)
        row = json.loads(subprocess.check_output([exe, "compare", *args, "--json"], timeout=10))
        assert row["winner"] == "A", row
        assert math.isclose(row["history"]["A"][0]["values"]["drive.energy"], joules)
    deck.write_bytes(old)
    replaced(args, deck, new, "--batch", 1)
    replaced(args, deck, new, "--inspect", 2)

    # Identical relative filenames under distinct roots are independent.
    # Catch a same-size change to a nested include between refinements.
    for name, load in (("left", "1k"), ("right", "2k")):
        folder = root / name
        (folder / "models").mkdir(parents=True)
        (folder / "cell.cir").write_text(
            'V1 a 0 1\n.include "models/rail.inc"\nC1 b 0 1p ic=0\n'
            '.tran to=8n init=given\n.measure t v(b) rise=1 level=.5\n')
        (folder / "models/rail.inc").write_text('.include "load.inc"\n')
        (folder / "models/load.inc").write_text(f"R1 a b {load}\n")
    plan = root / "different.json"
    plan.write_text(json.dumps(dict(cases={k: {"deck": f"{k}/cell.cir"} for k in ("left", "right")},
                                    goals={"t": dict(unit="s", prefer="min", margin=1e-12)}, levels=levels)))
    row = json.loads(subprocess.check_output([exe, "compare", plan, "--reuse"], timeout=10))
    assert row["winner"] == "left", row
    replaced([plan], root / "left/models/load.inc", b"R1 a b 3k\n", "--batch", 2)

    # A dot component never changes the selected file. A symlink
    # followed by ".." can change its enclosing directory.
    tree = root / "left"
    leaf = tree / "models/load.inc"
    (tree / "models/link").symlink_to(root / "right/models")
    inputs = decision.Inputs()

    def record(name, include):
        deck = tree / name
        deck.write_text((tree / "cell.cir").read_text().replace("models/rail.inc", include))
        row = json.loads(subprocess.check_output(
            [exe, "--inspect", "--record-inputs", deck], timeout=10))
        return row, deck, name

    inputs.check(*record("base.cir", "models/load.inc"))
    inputs.check(*record("via.cir", "models/link/../models/load.inc"))
    leaf.write_text("R1 a b 3k\n")
    alias = record("alias.cir", "models//./load.inc")
    leaf.unlink()
    try:
        inputs.check(*alias)
    except ValueError as error:
        assert "changed" in str(error) and str(leaf) in str(error), error
    else:
        raise AssertionError("accepted different bytes for a ./ alias")


def test_typed(exe):
    deck = ROOT / "tests/mi_experiment/filter.mi"
    edits = ("--vary", "dut.c", "1nF", "2nF")

    def run(*args, code=0):
        proc = subprocess.run([sys.executable, ROOT / "tools/decision.py", deck, "--mirch", exe,
                               "--json", "--experiment", "charge", *args],
                              text=True, capture_output=True, timeout=30)
        assert proc.returncode == code, (proc.stdout, proc.stderr)
        return json.loads(proc.stdout)

    missing = run(code=2)
    assert missing["status"] == "invalid" and missing["winner"] is None
    assert all(flag in missing["error"]["message"] for flag in ("--vary", "--b", "--earlier"))
    result = run(*edits, "--ask", "HALF = at(step.v(out), 2us)",
                 "--ask", "end = crossings(step.v(out), rising=750mV).first",
                 "--ask", "duration = elapsed(half, end)", "--ask", "joules = delivered(drive, charge_in)",
                 "--minimize", "half", "1ns", "--maximize", "HALF", "1mV",
                 "--minimize", "duration", "1ns", "--minimize", "joules", "1pJ",
                 "--energy", "charge_in", "drive", "1pJ")
    assert result["experiment"] == "charge" and len(result["asks"]) == 4
    assert result["winner"] == "dut.c=1nF" and result["solves"] == 6
    assert result["queries"]["half"]["metric"] == "rise"
    assert result["queries"]["HALF"]["metric"] == "value"
    assert result["queries"]["duration"]["metric"] == "derived"
    assert result["queries"]["duration"]["inputs"] == ["half", "end"]
    assert result["queries"]["joules"]["inputs"] == ["charge_in"]
    assert result["queries"]["joules"]["source"] == "drive"
    change = result["comparisons"]["dut.c=2nF"]["goals"]
    assert math.isclose(change["duration"]["gain"], math.log(2)*1e-6, rel_tol=1e-12)
    assert math.isclose(change["HALF"]["gain"], math.exp(-1)-math.exp(-2), rel_tol=1e-12)
    assert change["joules"]["gain"] == change["drive.energy"]["gain"]
    assert math.isclose(change["joules"]["gain"], (1-2*math.exp(-.5)+math.exp(-1))*1e-9, rel_tol=1e-12)
    assert run(*edits, "--minimize", "HALF", "1ns", code=2)["status"] == "invalid"
    assert run(*edits, "--energy", "charge_in", "DRIVE", "1pJ", code=2)["status"] == "invalid"
    assert run(*edits, "--minimize", "half", "1ns", "--reuse")["winner"] == "dut.c=1nF"
    assert run("--vary", "supply", "1V", "2V", "--minimize", "half", "1ns", code=2)["status"] == "invalid"


def test_event_limits(exe, root):
    # The node name alone cannot tell an ordinary voltage from a thermal rise.
    deck = root / "hot.cir"
    deck.write_text("""V1 @N[dt] 0 pulse(0 1 0 10n 1n 20n 50n)
R1 @N[dt] 0 10k rth=1k
.tran to=15n maxstep=100p
.measure hot v(@R1[dt]) rise=1 level=.05
.measure safe v(@R1[dt]) settled lower=.05
.measure voltage v(@N[dt]) settled upper=1.2
""")
    p = subprocess.run([exe, "compare", deck, "--vary", "R1.r", "10k", "12k",
                        "--minimize", "hot", "1ps", "--minimize", "safe", "1ps",
                        "--minimize", "voltage", "1ps"], capture_output=True, text=True, timeout=15)
    assert p.returncode == 1 and "crossing #1 at 50 mK" in p.stdout, p
    assert "50 mK ≤ v(@R1[dt])" in p.stdout and "v(@N[dt]) ≤ 1.2 V" in p.stdout, p


def test_sections(exe):
    deck = Path(__file__).with_name("corners").absolute() / "board.mi"
    cmd = [exe, "compare", deck, "--reuse", "--minimize", "ready", "1ps",
           "--b", "right.process.section=ss"]
    report = subprocess.check_output(cmd, text=True, timeout=15)
    assert "left.process=tt right.process=ss  (mixed sections" in report, report
    assert "-60 µA ≤ i(feed) ≤ -40 µA" in report and "through 15 ns" in report, report
    row = json.loads(subprocess.check_output([*cmd, "--json"], timeout=15))
    assert row["winner"] == "A" and row["queries"]["ready"]["signal_unit"] == "A"
    digest = hashlib.sha256(deck.with_name("models.lib").read_bytes()).hexdigest()
    for case, sections in (("A", ("tt", "tt")), ("B", ("tt", "ss"))):
        models = row["model_imports"][case]
        assert (models["left.process"]["section"], models["right.process"]["section"]) == sections
        assert all(model["sha256"] == digest for model in models.values())
        # Solve sum((V - Vth)^2) = 0.4 V². Each diode contributes 100 µA/V².
        threshold = .5 + math.sqrt(.2) if case == "A" else .55 + math.sqrt(.1975)
        t = row["history"][case][-1]["values"]["ready"]
        assert math.isclose(t, threshold * 10e-9, abs_tol=1e-14), t

    # Both slow devices draw only 32 µA together at the top of the ramp.
    p = subprocess.run([*cmd, "left.process.section=SS", "--json"],
                       capture_output=True, text=True, timeout=15)
    slow = json.loads(p.stdout)
    assert p.returncode == 2 and slow["winner"] is None, slow
    assert slow["failures"]["B"]["error"]["ready"] == "not_settled"
    assert all(item["section"] == "ss" for item in slow["model_imports"]["B"].values())


def test_nested_sections(exe, root):
    # The exact same .lib file, hardlinked into two process directories,
    # can load different cards through relative includes. A symlinked
    # component declaration must still resolve from each import path.
    fixture = Path(__file__).with_name("corners")
    board = root / "board.mi"
    board.write_text((fixture / "board.mi").read_text()
                     .replace('"pair.mi"', '"first/pair.mi"', 1)
                     .replace('"pair.mi"', '"second/pair.mi"', 1))
    a, b = root / "first", root / "second"
    for directory in (a, b):
        (directory / "cards").mkdir(parents=True)
        (directory / "pair.mi").symlink_to(fixture.resolve() / "pair.mi")
        (directory / "cards/select.inc").write_text('.include "../leaf.inc"\n')
    (a / "models.lib").write_text('.lib tt\n.include "cards/select.inc"\n.endl tt\n'
                                  '.lib ss\n.model switch nmos (vto=.6 kp=200u)\n.endl ss\n')
    os.link(a / "models.lib", b / "models.lib")
    (a / "leaf.inc").write_text(".model switch nmos (vto=.5 kp=200u)\n")
    (b / "leaf.inc").write_text(".model switch nmos (vto=.55 kp=200u)\n")
    args = [exe, "compare", board, "--reuse", "--minimize", "ready", "1ps",
            "--b", "right.process.section=ss"]

    def inspect(outlier, delta):
        text = subprocess.check_output(args, text=True, timeout=15)
        assert ("different included bytes for left.process, right.process" in text) == outlier, text
        row = json.loads(subprocess.check_output([*args, "--json"], timeout=15))
        models = row["model_imports"]["A"]
        assert models["left.process"]["sha256"] == models["right.process"]["sha256"]
        for alias, directory in (("left.process", a), ("right.process", b)):
            paths = (directory / "cards/select.inc", directory / "cards/../leaf.inc")
            assert models[alias]["includes"] == [
                dict(path=str(p), sha256=hashlib.sha256(p.read_bytes()).hexdigest()) for p in paths]
        assert "includes" not in row["model_imports"]["B"]["right.process"]
        t = row["history"]["A"][-1]["values"]["ready"]
        # (V - .5)^2 + (V - .5 - delta)^2 = .4 V²
        expected = (.5 + delta/2 + math.sqrt(.2 - (delta/2)**2)) * 10e-9
        assert math.isclose(t, expected, abs_tol=1e-14), t

    inspect(True, .05)
    (b / "leaf.inc").unlink()
    (b / "leaf.inc").symlink_to(a / "leaf.inc")
    inspect(False, 0)

    # Frozen inspection must preserve paths and original hashes even
    # after the include and its symlink target have disappeared.
    with subprocess.Popen([exe, "--stream", "--inspect", "--reuse", "--record-inputs",
                           "--experiment-only"], stdin=subprocess.PIPE,
                          stdout=subprocess.PIPE, text=True) as worker:
        print("first", board, file=worker.stdin, flush=True)
        live = json.loads(worker.stdout.readline())
        (a / "leaf.inc").unlink()
        print("again -", file=worker.stdin, flush=True)
        worker.stdin.close()
        frozen = json.loads(worker.stdout.readline())
        assert live["model_includes"] and frozen == dict(live, case="again")
        assert worker.wait(timeout=5) == 0


def test_cli(exe, root, levels):
    for flags in (["--threads", "0"], ["--threads", "1", "--threads", "2"],
                  ["--experiment", "a", "--experiment", "b"], ["--bogus"]):
        proc = subprocess.run([exe, "compare", "-", *flags, "--json"], input="{}",
                              capture_output=True, text=True, timeout=15)
        assert proc.returncode == 2
        row = json.loads(proc.stdout)
        assert row["status"] == "invalid" and row["winner"] is None and row["solve"] == "not_run"
        assert row["error"]["code"] == "E_OPTION" and row["error"]["message"] in proc.stderr
    broken = root / "broken.json"
    broken.write_text('{\n"cases": }')
    for source in (broken, "-"):
        proc = subprocess.run([exe, "compare", source, "--json"], input=broken.read_text(),
                              capture_output=True, text=True, timeout=15)
        assert proc.returncode == 2
        row = json.loads(proc.stdout)
        assert row["status"] == "invalid" and row["solve"] == "not_run" and row["winner"] is None
        assert row["error"]["code"] == "E_COMPARE"
        message = row["error"]["message"]
        assert "JSON plan" in message and "line 2" in message and message in proc.stderr

    (root / "load.cir").write_text(
        "V1 in 0 1\nR1 in out 1k\nC1 out 0 1p ic=0\n.tran to=8n init=given\n"
        ".measure when v(out) rise=1 level=0.5\n.measure volt v(out) at=1n\n")
    plan = dict(deck="load.cir", levels=levels,
                goals=dict(when=dict(unit="s", prefer="min", margin=1e-16),
                           volt=dict(unit="V", prefer="max", margin=1e-10)))

    def run(exit_code=0, extra=(), invalid=False):
        path = root / "plan.json"
        path.write_text(json.dumps(plan))
        cmd = [sys.executable, ROOT / "tools/decision.py", path, "--mirch", exe, *extra]
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=15)
        assert proc.returncode == exit_code, (proc.stderr, proc.stdout[:800], plan)
        if invalid:
            assert not proc.stdout and proc.stderr
            return
        return json.loads(proc.stdout)

    def load(r):
        return {"set": {"R1.r": r}}

    # Random order, exact analytical separation. Distinguish engineering
    # indifference from model uncertainty and a numerical decision.
    rng = random.Random(8172)
    for _ in range(4):
        r = rng.uniform(300, 1000)
        variants = [(f"c{i}", load(r + i * .1)) for i in range(40)]
        rng.shuffle(variants)
        plan["cases"] = dict(variants)
        result = run()
        full = run(extra=["--all"])
        assert result["winner"] == full["winner"] == "c0", result
        assert len(result["history"]["c1"]) == len(levels)
        assert result["solves"] < full["solves"] == result["full_solves"]
        delta = result["comparisons"]["c1"]["goals"]["when"]["gain"]
        assert math.isclose(delta, math.log(2) * .1e-12, rel_tol=1e-10), delta

        plan["cases"] = {"a": load(r), "b": load(r + rng.uniform(1e-6, 1e-4))}
        tie = run(1)
        assert tie["winner"] is None
        assert tie["comparisons"]["b"]["goals"]["when"]["verdict"] == "within_margin"
    plan["cases"] = {"a": load(1000), "b": load(1001)}
    plan["goals"]["when"]["model"] = 4e-13
    assert run(1)["comparisons"]["b"]["goals"]["when"]["verdict"] == "model_overlap"
    del plan["goals"]["when"]["model"]
    plan["goals"]["volt"]["prefer"] = "min"
    assert run(1)["comparisons"]["b"]["relation"] == "tradeoff"

    plan["cases"].update(missed=load(100000), invalid={"set": {"R3.r": 5}})
    fail = run(2)
    assert fail["winner"] is None and fail["failures"]["invalid"]["status"] == "invalid"
    assert fail["failures"]["missed"]["error"]["when"] == "no_crossing_in_window"
    assert fail["history"]["a"][0]["status"] == "ok"
    plan["goals"]["when"]["unit"] = "A"
    run(2, invalid=True)
    plan["goals"]["when"]["unit"] = "s"
    plan["goals"]["when"]["margin"] = -1
    run(2, invalid=True)
    plan["goals"]["when"]["margin"] = 0
    (root / "race.cir").write_text(
        "V1 in 0 1\nR1 in a 1k\nR2 in b 1001\nC1 a 0 1p ic=0\nC2 b 0 1p ic=0\n"
        ".tran to=8n init=given\n.measure tx v(a) rise=1 level=0.5\n"
        ".measure ty v(b) rise=1 level=0.5\n")
    probes = {"x": "tx", "y": "ty"}
    plan = dict(deck="race.cir", cases={"x": {}, "y": {}}, levels=levels,
                goals={"arrival": dict(unit="s", prefer="min", margin=1e-14, probe=probes)})
    result = run()
    assert result["winner"] == "x" and result["solves"] == len(levels)
    del probes["y"]
    run(2, invalid=True)
    probes["y"] = "ty"
    (root / "race.cir").rename(root / "two edges.cir")
    plan["deck"] = "two edges.cir"
    assert run(extra=["--reuse"])["winner"] == "x"
    plan["levels"] = [levels[0]] * 3
    run(2, invalid=True)


if __name__ == "__main__":
    levels = json.loads((ROOT / "bench/decision/chain.json").read_text())["levels"]
    test_limit()
    test_frontier()
    test_reactivation(levels)
    test_plateau(levels)
    test_local_plateau()
    test_rounds()
    test_launch(Path(sys.argv[1]).absolute())
    race = json.loads(subprocess.check_output([
        sys.executable, ROOT / "tools/decision.py", ROOT / "bench/decision/race.json",
        "--mirch", sys.argv[1], "--logic", "--race", "tx,ty"
    ], text=True, timeout=30))
    assert race["winner"] == "X" and race["rounds"] == [1] * 4, race
    gap = race["comparisons"]["Y"]["goals"]["arrival"]["gain"]
    assert abs(gap - 1e-15) < 1e-17, gap
    with tempfile.TemporaryDirectory() as tmp:
        test_sampling(Path(sys.argv[1]).absolute(), Path(tmp))
        test_pulse_refinement(Path(sys.argv[1]).absolute(), Path(tmp))
        test_monitor(Path(sys.argv[1]).absolute())
        test_cli(Path(sys.argv[1]).absolute(), Path(tmp), levels)
        test_direct(Path(sys.argv[1]).absolute(), Path(tmp))
        test_library(Path(sys.argv[1]).absolute(), Path(tmp))
        test_typed(Path(sys.argv[1]).absolute())
        test_event_limits(Path(sys.argv[1]).absolute(), Path(tmp))
        test_sections(Path(sys.argv[1]).absolute())
        test_nested_sections(Path(sys.argv[1]).absolute(), Path(tmp))
        test_input_versions(Path(sys.argv[1]).absolute(), Path(tmp), levels)
