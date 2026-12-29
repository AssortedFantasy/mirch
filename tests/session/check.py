"""Exercise frozen and live deck reuse against fresh CLI runs."""
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

import ports

sys.path.insert(0, str(Path(__file__).resolve().parents[2]/"bench/session"))
from study import study
import width


def compare(i, actual, expected):
    if actual["case"] != str(i):
        raise AssertionError(f"case {i} got {actual}")
    for key in ["status", "solve", "error", "results"]:
        if actual.get(key) != expected.get(key):
            raise AssertionError(f"case {i} {key} got {actual.get(key)} expected {expected.get(key)}")


class Sequence:
    def __init__(self, binary, *flags):
        self.binary = binary
        self.flags = flags
        self.count = 0
        self.failed = False

    def __enter__(self):
        self.proc = subprocess.Popen([self.binary, *self.flags, "--batch", "--reuse"],
                                     stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                                     stderr=subprocess.DEVNULL, text=True)
        return self

    def __exit__(self, kind, exc, tb):
        self.proc.stdin.close()
        code = self.proc.wait(timeout=5)
        extra = self.proc.stdout.read()
        self.proc.stdout.close()
        if not kind and (code != int(self.failed) or extra):
            raise AssertionError(f"batch exit {code}, extra output {extra}")

    def ask(self, path, *overrides, error=False):
        self.count += 1
        self.proc.stdin.write(" ".join([str(self.count), path, *overrides]) + "\n")
        self.proc.stdin.flush()
        raw = self.proc.stdout.readline()
        if not raw:
            raise AssertionError(f"no response to case {self.count} {path} {overrides}")
        result = json.loads(raw)
        self.failed |= result["status"] != "ok"
        if (result["status"] == "ok") == error:
            raise AssertionError(f"unexpected status case {self.count} {path} {overrides}: {raw}")
        return result

    def check(self, path, *overrides, error=False, frozen=False, action=None):
        actual = self.ask("-" if frozen else path, *overrides, error=error)
        fresh = subprocess.run([self.binary, *self.flags, path, *overrides],
                               capture_output=True, text=True, timeout=10)
        compare(self.count, actual, json.loads(fresh.stdout))
        if action and actual["stats"]["elaboration"] != action:
            raise AssertionError(f"expected {action} at case {self.count}, got {actual}")
        return actual


def test(binary):
    Path("top").write_text("Vsrc in 0 1\n.include mid\n.op\n"
                           ".measure out v(x)\n.measure i i(Vsrc)\n")
    Path("mid").write_text(".include sub/leaf\n")
    Path("sub").mkdir()
    leaf = Path("sub/leaf")
    leaf.write_text(".param a=1k b={a}\nR1 in x {b}\nR2 x 0 1k\n")
    with Sequence(binary, "--record-module") as seq:
        assert not seq.ask("-", "--snapshot")["record"]["inputs"]
        rejected = seq.ask("top", "--snapshot", "unknown=1")
        assert rejected["binding_error"]["code"] == "E_OVERRIDE"
        assert rejected["solve"] == "not_run" and "results" not in rejected
        capture = rejected["record"]
        assert capture["schema"] == "mirch.snapshot.v1"
        assert len(capture["inputs"]) == 3
        assert seq.ask("-", "--snapshot")["record"] == capture
        assert seq.ask("-")["results"]["out"]["value"] == .5
        missing = seq.ask("absent", "--snapshot")
        assert missing["binding_error"]["code"] == "E_IO"
        assert seq.ask("-", "--snapshot")["record"]["inputs"] == []
    with Sequence(binary, "--generic") as seq:
        if seq.ask("-", error=True)["error"]["code"] != "E_SNAPSHOT":
            raise AssertionError("missing snapshot must be distinct from solve failure")
        baseline = seq.check("top", action="read")
        seq.check("top", "R1.r=2k", "vSrc.dc=2", action="patch")
        seq.check("top", "R1.r=2k", "r1.R=1k", frozen=True, error=True)
        seq.check("top", "r1.r=-1", frozen=True, error=True)
        seq.check("top", frozen=True)
        seq.check("top", "a=2k", "R1.r=3k", frozen=True, action="rebind")
        seq.check("top", "a=2k", "R2.r=500", frozen=True, action="patch")
        seq.check("top", "a=2k", frozen=True, action="patch")
        seq.check("top", "unknown=2m", error=True)
        seq.check("top")
        before = leaf.stat()
        # Same inode, size and mtime. A stat-only shortcut would be stale.
        leaf.write_text(leaf.read_text().replace("a=1k", "a=9k"))
        os.utime(leaf, ns=(before.st_atime_ns, before.st_mtime_ns))
        compare(seq.count+1, seq.ask("-"), baseline)
        seq.check("top", action="read")
        leaf.write_text(leaf.read_text() + "R3 in x 4k\n")
        seq.check("top", action="read")
        leaf.write_text("R1 in x 1M\n")
        seq.check("top", error=True)
        leaf.write_text("R1 in x 10k\nR2 x 0 2k\n")
        seq.check("top", action="read")
        leaf.unlink()
        seq.check("top", error=True)
        seq.ask("-", error=True)
        leaf.write_text("R1 in x 1k\nR2 x 0 1k\n")
        seq.check("top")
        Path("top").write_text("Vsrc in 0 1\nR1 in 0 1k\n.op\n.measure i i(Vsrc)\n")
        seq.check("top", action="read")
        Path("rc").write_text("V1 in 0 1\nR1 in x 1k\nC1 x 0 1n\n.tran init=given to=1u\n"
                              ".measure edge v(x) rise=1 level=.5\n.measure i i(V1) at=.5u\n")
        seq.check("rc", "C1.c=2n", error=True)
        seq.check("rc", "C1.c=500p", frozen=True, action="patch")
        seq.check("rc", action="patch")
        seq.check("top", action="read")
        seq.check("rc", action="read")
        Path("nested").write_text(
            ".param width=800n\n.model n nmos (level=1 vto=.4 kp=200u)\n"
            ".subckt stage d g w=900n\nMn d g 0 0 n w={w} l=180n\n.ends\n"
            ".subckt block d g size=500n\nX2 d g stage w={size}\n.ends\n"
            "Va a 0 .2\nVb b 0 .2\nVg g 0 1.2\nX1 a g block size={width}\n"
            "X3 b g block\nMtop b g 0 0 n w={width} l=180n\n.op\n"
            ".measure a i(Va)\n.measure b i(Vb)\n")
        seq.check("nested")
        seq.check("nested", "X1.X2.Mn.w=1u", frozen=True, action="patch")
        seq.check("nested", "x3.X2.Mn.L=2u", frozen=True, action="patch")
        seq.check("nested", "X1.X2.w=2u", frozen=True, action="rebind")
        seq.check("nested", "X1.X2.Mn.w=1u", frozen=True)
        seq.check("nested", "X1.size=3u", "X1.X2.Mn.w=1u", frozen=True, action="rebind")
        seq.check("nested", "X1.X2.Mn.w=-1u", frozen=True, error=True)
        seq.check("nested", frozen=True)
        # One direct user does not make a global parameter safe to patch
        # when the same value also supplies a nested instance argument.
        seq.check("nested", "width=1.2u", frozen=True, action="rebind")
        seq.check("nested", "width=1.2u", "x3.x2.mn.w=1.1u", frozen=True, action="patch")
        seq.check("nested", frozen=True)
        Path("parallel").write_text("V1 in 0 1\n.parallel 100 in\nR1 in 0 1k\n"
                                    ".endparallel\n.op\n.measure i i(V1)\n")
        seq.check("parallel")
        seq.check("parallel", "R1.r=2k", frozen=True, action="rebind")
        seq.check("parallel", frozen=True)
        Path("direct").write_text(".param r=3k v=1\nVsrc in 0 {v}\nR1 in x {r}\n"
                                  "R2 x 0 {r}\n.op\n.measure i i(Vsrc)\n.measure x v(x)\n")
        seq.check("direct", "r=1k", "V=.7", action="read")
        seq.check("direct", action="patch")
        seq.check("direct", "r=2k", "r2.r=9k", frozen=True, action="patch")
        seq.check("direct", "R2.r=9k", "R=2k", frozen=True, action="patch")
        seq.check("direct", "R=-3k", "r1.r=1k", "r2.r=12k", action="patch")
        seq.check("direct", "r=2k", "R=3k", error=True)
        seq.check("direct", "r=-1k", "r1.r=1k", error=True)
        seq.check("direct")
        Path("indirect").write_text(".param r=3k v=1\nVsrc in 0 AC {v}\nR1 in x {r}\n"
                                    "C2 x 0 1n\n.ac freq={r}\n.measure x v(x) mag\n")
        seq.check("indirect", "r=1k", "v=2", action="read")
        seq.check("indirect", "r=2k", "v=2", action="rebind")
        seq.check("indirect", "r=2k", "v=3", action="rebind")
        Path("malformed").write_text("V1 in 0 1\nR1 in 0 -10\n.op\n.measure i i(V1)\n")
        seq.check("malformed", "R1.r=1k")
        seq.check("malformed", error=True)
        seq.check("malformed", "R1.r=2k", frozen=True)
        Path("voltage").write_text("V1 a 0 1\nV2 b 0 1\nC1 a b 1n ic=0\n"
                                   ".tran init=given to=1u\n.measure charge i(V1) integral\n")
        seq.check("voltage")
        seq.check("voltage", "V2.dc=2", frozen=True, error=True)
        seq.check("voltage", frozen=True)
        seq.check("voltage", "C1.ic=1", frozen=True, error=True)
        seq.check("voltage", frozen=True)
        Path("tank").write_text(
            ".param start=1\nC1 x 0 1n ic={start}\nL1 x 0 1m\n"
            ".tran to=1u init=given\n.measure v v(x) at=0\n.measure i i(L1) at=0\n")
        seq.check("tank")
        for edits, voltage, current in [
            (["start=2", "C1.ic=-.5", "L1.ic=-1m"], -.5, -.001),
            (["C1.ic=0", "start=-2"], 0, 0),
            (["start=-1", "L1.ic=2m"], -1, .002),
            ([], 1, 0),
        ]:
            values = seq.check("tank", *edits, frozen=True, action="patch")["results"]
            assert (values["v"]["value"], values["i"]["value"]) == (voltage, current)
    root = Path(__file__).resolve().parents[2]
    with Sequence(binary, "--generic") as seq:
        mirror = str(root/"examples/cell/mirror.cir")
        for changes in (["Mref.w=2u"], ["Mcopy.l=200n", "Vcopy.dc=5m"], [], ["Iref.dc=5u"], []):
            seq.check(mirror, *changes)
    Path("titled").write_text("Title\nV1 in 0 1\nR1 in 0 1k\n.op\n.measure i i(V1)\n")
    with Sequence(binary, "--legacy") as seq:
        seq.check("titled")
        seq.check("titled", "R1.r=1M", frozen=True, action="patch")


def test_controls(binary):
    # dt drives a component and a step limit. Overriding only the latter
    # must neither modify the former nor survive into a subsequent request.
    Path("adaptive").write_text(
        ".param dt=20n\nV1 in 0 1\nR1 in x 1k\nC1 x 0 {dt}\n"
        ".tran init=given to=1u maxstep={dt} rtol=1e-3 atol=5e-6\n"
        ".measure x v(x) at=750n\n")
    with Sequence(binary, "--generic") as seq:
        seq.check("adaptive", "tran.atol=1n", "tran.rtol=2e-6", "tran.maxstep=10n", action="read")
        seq.check("adaptive", "C1.c=1n", "Tran.MAXstep=2n", frozen=True, action="patch")
        failed = seq.check("adaptive", "TrAn.MaxSteps=2", frozen=True, error=True)
        assert failed["error"]["code"] == "E_STEPS", failed
        seq.check("adaptive", frozen=True, action="patch")
        seq.check("adaptive", "dt=5n", "tran.maxstep=100n", action="rebind")
        seq.check("adaptive", "dt=5n", "tran.RTOL=1e-5", action="patch")
        seq.check("adaptive", "dt=5n", action="patch")
        seq.check("adaptive", "tran.rtol=1e-4", "TrAn.RToL=1e-5", error=True)
        seq.check("adaptive", "tran.maxstep=0", frozen=True, error=True)
        for bad in ("0", "-1", "2.5", "2147483648"):
            row = seq.check("adaptive", f"tran.maxsteps={bad}", frozen=True, error=True)
            assert row["error"]["code"] == "E_RANGE", row
        seq.check("adaptive", "tran.atol=-1n", frozen=True, error=True)
        seq.check("adaptive", "tran.stop=200n", error=True)
        seq.check("adaptive")
        Path("dc").write_text("V1 in 0 1\nR1 in 0 1k\n.op\n.measure i i(V1)\n")
        seq.check("dc", "tran.rtol=1e-5", error=True)

    # Compare the actual overrides, too. Numerical results may agree
    # exactly even when a stale step limit was silently retained.
    rows = ("a adaptive tran.rtol=2e-8 tran.atol=1e-9 tran.maxstep=5n tran.maxsteps=3000\n"
            "b - tran.rtol=1e-5\nc -\n")
    args = [binary, "--inspect", "--stream", "--reuse"]
    output = subprocess.check_output(args, input=rows, text=True, timeout=10)
    reports = list(map(json.loads, output.splitlines()))
    assert [r["maxsteps"] for r in reports] == [3000, 1000000, 1000000], reports
    controls = [(r["rtol"], r["atol"], r["maxstep"]) for r in reports]
    assert controls == [(2e-8, 1e-9, 5e-9), (1e-5, 5e-6, 2e-8), (1e-3, 5e-6, 2e-8)], controls


def test_frequencies(binary):
    Path("ac").write_text(".param f=1k\n.include stage\n.ac freq={f}\n"
                          ".measure gain v(out) mag\n.measure lag v(out) phase\n")
    stage = Path("stage")
    original = ("V1 in 0 .7 ac 1\nR1 in out 1k\nD1 out 0 junction\n"
                ".model junction d\nC1 out 0 2n\n")
    stage.write_text(original)
    for flags in [(), ("--generic",)]:
        with Sequence(binary, *flags) as seq:
            first = seq.check("ac", "f=1k", action="read")
            assert first["stats"]["newton"] > 0
            for edit in ("f=10k", "F=1Meg", "ac.freq=2", "AC.FREQ=3G"):
                point = seq.check("ac", edit, frozen=True, action="frequency")
                assert point["stats"]["newton"] == 0 and point["stats"]["solves"] > 0
            # A changed bias, undo, failed override and an AC solve failure
            # must not leak stamps or stale controls into the next point.
            assert seq.check("ac", "f=1k", "V1.dc=.5", frozen=True)["stats"]["newton"] > 0
            seq.check("ac", "f=5k", "V1.dc=.5", frozen=True, action="frequency")
            assert seq.check("ac", frozen=True)["results"] == first["results"]
            for edits in [("f=0",), ("f=3", "f=4"), ("ac.freq=bad",), ("f=1e308",)]:
                seq.check("ac", *edits, frozen=True, error=True)
                seq.check("ac", "f=4k", frozen=True)
            seq.check("ac", "f=3k", "ac.freq=9k", frozen=True)
            seq.check("ac", "f=9k", frozen=True)
            assert seq.check("ac", frozen=True)["results"] == first["results"]
            # Replace the include, preserving its byte count and mtime.
            before = stage.stat()
            stage.write_text(original.replace("2n", "9n"))
            os.utime(stage, ns=(before.st_atime_ns, before.st_mtime_ns))
            assert seq.ask("-", "f=1k")["results"] == first["results"]
            assert seq.check("ac", "f=1k", action="read")["results"] != first["results"]
            stage.write_text(original)
            seq.check("ac", "f=1k", action="read")

    # ac.freq can shadow one use of a parameter shared with a device.
    stage.write_text(original.replace("1k", "{f}"))
    with Sequence(binary) as seq:
        seq.check("ac", "f=1k")
        changed = seq.check("ac", "f=10k", frozen=True)
        assert changed["stats"]["newton"] > 0
        seq.check("ac", "ac.freq=1k", "f=10k", frozen=True, action="frequency")
        seq.check("ac", "f=1k", frozen=True)

    # A passive port reduction also depends on frequency.
    stage.write_text("V1 in 0 ac 1\nR1 in out 1k\nC1 out 0 1n\n")
    with Sequence(binary) as seq:
        a = seq.ask("ac")
        b = seq.ask("-", "f=10Meg")
        assert a["stats"]["method"] == b["stats"]["method"] == "ports-ac"
        assert b["results"]["gain"]["value"] < .02 < a["results"]["gain"]["value"]
        assert seq.ask("-")["results"] == a["results"]

    # Force a changing port matrix, including a purely real delayed-wave
    # stamp at a full cycle. The line delay is an exact binary fraction.
    stage.write_text("V1 in 0 .3 ac 1\nRs in a 50\n"
                     "T1 a 0 out 0 z0=50 td=0.0009765625\nRl out 0 80\n")
    with Sequence(binary, "--generic") as seq:
        seq.check("ac", "f=1024")
        for freq in ["11", "1024", "15"]:
            point = seq.check("ac", "f="+freq, frozen=True, action="frequency")
            assert point["stats"]["newton"] == 0

    # A failed bias is never an AC plan. A physical edit should still recover.
    stage.write_text("V1 in 0 1 ac 1\nV2 in 0 2\nR1 in out 1k\nR2 out 0 1k\n")
    with Sequence(binary) as seq:
        seq.check("ac", "f=1k", error=True)
        seq.check("ac", "f=4k", frozen=True, error=True)
        stage.write_text(original)
        assert seq.check("ac", "f=4k", action="read")["stats"]["newton"] > 0

    path = str(Path(__file__).resolve().parents[1]/"mi_experiment/filter.mi")
    with Sequence(binary, "--experiment", "response", "--record") as seq:
        a = seq.check(path, "tone.freq=1MHz")
        b = seq.check(path, "ac.freq=50kHz", frozen=True, action="frequency")
        assert b["record"]["experiment"]["freq"] == 5e4 and b["stats"]["newton"] == 0
        assert a["results"] != b["results"]
        for edits in [("ac.freq=2V",), ("tone.freq=-1Hz",), ("ac.freq=2Hz", "tone.freq=3Hz")]:
            seq.check(path, *edits, frozen=True, error=True)
        seq.check(path, "tone.freq=50kHz", "dut.c=2nF", frozen=True)
        seq.check(path, "tone.freq=3MHz", "dut.c=2nF", frozen=True, action="frequency")
        seq.ask("-", "--experiment", "settled")
        assert seq.check(path, frozen=True)["results"] == a["results"]


def test_checked(binary):
    checked = Path("pair.mi")
    checked.write_text("param high = 1V\nnet n\ndrive = V(n, 0, high)\n"
                       "bias = op()\nrail = bias.v(n)\n")
    Path("native").write_text("V1 n 0 3\n.op\n.measure rail v(n)\n")
    with Sequence(binary, "--generic") as seq:
        seq.check("native")
        first = seq.check("pair.mi", action="read")
        seq.check("pair.mi", "high=5V", frozen=True, action="rebind")
        seq.check("pair.mi", "high=5A", frozen=True, error=True)
        seq.check("pair.mi", frozen=True)
        before = checked.stat()
        checked.write_text(checked.read_text().replace("1V", "2V"))
        os.utime(checked, ns=(before.st_atime_ns, before.st_mtime_ns))
        compare(seq.count+1, seq.ask("-"), first)
        seq.check("pair.mi", action="read")
        seq.check("native", action="read")
        seq.check("native", frozen=True)
        seq.check("pair.mi")
        checked.unlink()
        seq.check("pair.mi", error=True)
        seq.ask("-", error=True)
        seq.check("native")
        checked.write_text("invalid incoming design")
        seq.check("pair.mi", error=True)
        seq.ask("-", error=True)
    path = Path(__file__).resolve().parents[1]/"mi_experiment/filter.mi"
    with study(path, mirch=binary, experiment="charge", early="at(step.v(out), 2us)") as base:
        a = base.ask()
        b = base.edit("dut.r", "2kOhm").ask(late="at(step.v(out), 4us)")
        assert b.value("early", "V") < a.value("early", "V")
        assert b.value("late", "V") == a.value("early", "V")
        assert base.ask().row["results"] == a.row["results"]


def test_width(binary):
    # The README's apparent speedup is a false pulse. For the actual data
    # delay change, see the independent integral in which_transition.md.
    narrow, wide, restored = width.measure(binary)
    assert narrow.row["results"] == restored.row["results"]
    assert not width.early(narrow) and width.early(wide)
    assert narrow.status("up") == narrow.status("down") == "no_crossing_in_window"
    pulse_ps = 1e12 * (wide.value("up", "s") - wide.value("down", "s"))
    assert abs(pulse_ps - 62) < .05, pulse_ps
    delays = []
    for answer, expected_ns in [(narrow, 3.076), (wide, 1.044)]:
        first_ns = 1e9 * answer.value("first", "s")
        assert abs(first_ns - expected_ns) < .0005, first_ns
        delays.append(1e12 * (answer.value("response", "s") - answer.value("input", "s")))
    assert abs(delays[1] - delays[0] - 4.78455) < .005, delays


def test_script(binary):
    path = Path('edited "RC" \\ trial.cir')
    path.write_text("V1 in 0 1\nR1 in out 1k\nC1 out 0 1n\n.tran init=given to=2u\n"
                    ".measure end v(out) at=2u\n")
    shared = "v(in) at=0"
    edge = "v(out) rise=1 level=.5"
    standalone = subprocess.run([binary, "--ask", "edge "+edge, str(path),
                                 "--ask", "rail "+shared], capture_output=True,
                                text=True, check=True, timeout=10)
    expected = json.loads(standalone.stdout)["results"]
    with study(path, mirch=binary, rail=shared) as nominal:
        slow = nominal.edit("C1.c", "4n")
        first = nominal.ask(edge=edge)
        assert first.row["results"] == expected
        path.unlink()
        later = slow.ask(edge=edge)
        assert later.status("edge") == "no_crossing_in_window"
        assert later.value("rail", "V") == 1.0
        assert later.value("end", "V") < first.value("end", "V")
        for name, unit in (("edge", "s"), ("rail", "A")):
            try:
                later.value(name, unit)
                raise AssertionError("accepted a missing event or the wrong unit")
            except ValueError:
                pass
        revised = nominal.ask(mid="v(out) at=1u").row
        assert set(revised["results"]) == {"rail", "mid", "end"}
        assert revised["stats"]["elaboration"] == "probe"
        assert slow.edit("c1.C", "1n").ask(edge=edge).row["results"] == expected
        divergent = slow.edit("R1.r", "250")
        assert abs(divergent.ask(edge=edge).value("edge", "s") - first.value("edge", "s")) < 1e-14
        try:
            nominal.ask(extra="v(out) at=1u\n.control")
            raise AssertionError("accepted multiline input")
        except ValueError:
            pass
        assert nominal.ask(edge=edge).row["results"] == expected
    try:
        nominal.ask()
        raise AssertionError("silently opened a new snapshot")
    except RuntimeError:
        pass


if __name__ == "__main__":
    binary = str(Path(sys.argv[1]).resolve())
    with tempfile.TemporaryDirectory() as temp:
        previous = os.getcwd()
        try:
            os.chdir(temp)
            test(binary)
            test_controls(binary)
            ports.check(binary, Sequence)
            test_script(binary)
            test_width(binary)
            test_checked(binary)
            test_frequencies(binary)
        finally:
            os.chdir(previous)
