"""A triangle drives +1 mA then −1 mA through a 1 pF capacitor."""
import csv
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory


DECK = """Vdrive a 0 pwl(0 0 1n 1 2n 0 3n 0)
C1 a 0 1p
.tran to=3n
.measure state v(a) at=1n
.measure peak i(C1) at=1n
"""


def export(source, dest, *flags, error=None):
    reply = subprocess.run([sys.executable, "tools/vcd.py", source, dest, *flags],
                           text=True, capture_output=True, timeout=5)
    if error:
        assert reply.returncode and error in reply.stderr, reply.stderr
    else:
        assert reply.returncode == 0, reply.stderr
    return reply.stderr


def independent(path, samples):
    from vcd.reader import tokenize, TokenKind
    from vcdvcd import VCDVCD
    with path.open("rb") as f:
        assert sum(token.kind == TokenKind.CHANGE_REAL for token in tokenize(f)) == 3 * len(samples)
    reader = VCDVCD(str(path))
    assert float(reader.timescale["timescale"]) == 1e-15
    for i, index in enumerate((0, 1, 3)):
        series = reader[reader.signals[index]].tv
        assert [(t, float(v)) for t, v in series] == [(round(s[0]*1e15), s[i]) for s in samples]
    assert reader[reader.signals[2]].tv == [(0, "x"), (0, "1"), (10**6, "0"), (2*10**6, "x")]


with TemporaryDirectory() as folder:
    root = Path(folder)
    for suffix, label in [("csv", "peak[A]"), ("npy", "peak[A]"), ("raw", "i(peak)")]:
        source, dest = root / ("ramp." + suffix), root / (suffix + ".vcd")
        subprocess.run([sys.argv[1], "-", "--trace", source, "--trace-probe", "peak",
                        "--trace-probe", "state"], input=DECK, text=True, check=True,
                       stdout=subprocess.DEVNULL, timeout=10)
        if suffix == "csv":
            with source.open() as f:
                samples = [list(map(float, row)) for row in list(csv.reader(f))[1:]]
        assert "3 samples share" in export(source, dest, "--logic", label + "=-.0005,.0005")
        lines = dest.read_text().splitlines()
        assert [s for s in lines if s.startswith("#")] == ["#0", "#1000000", "#2000000", "#3000000"]
        assert [s for s in lines if s.endswith("d1")] == ["xd1", "1d1", "0d1", "xd1"]
        for i, expected in enumerate(zip(*samples)):
            assert tuple(float(s[1:].split()[0]) for s in lines if s.endswith(f" a{i}")) == expected
        if "--independent" in sys.argv:
            independent(dest, samples)

    source, dest = root / "window.csv", root / "window.vcd"
    source.write_text('time,"v(a,b)",v_a_b,$end\n1e-9,0,1,2\n1.001e-9,1,2,3\n')
    export(source, dest, "--timescale", "10ps", error="share tick")
    export(source, dest, "--logic", "unknown=0,1", error="unknown logic input")
    export(source, dest, "--logic", "v_a_b=1,1", error="LOW < HIGH")
    assert not dest.exists()
    assert "share a tick" in export(source, dest, "--timescale", "10ps", "--allow-same-tick")
    before = dest.read_text()
    assert "#100\n" in before and "#0\n" not in before
    assert "ch1_v_a_b" in before and "ch2_v_a_b" in before and r"\u0024end" in before
    export(source, dest, error="exists")
    assert before == dest.read_text()
    # A narrow transition past 2^53 ticks. Multiplying these timestamps
    # by 1e15 in binary64 before rounding would move the first edge.
    source.write_text("time,v,other\n1000,.5,3\n1000.000000000001,.2,4\n"
                      "1000.000000000002,.8,5\n1000.1,1,6\n1001,1,7\n")
    logic = root / "events.vcd"
    export(source, logic, "--logic-only", error="needs at least one")
    export(source, logic, "--logic-only", "--logic", "v=.2,.8")
    lines = logic.read_text().splitlines()
    assert all("real" not in line and "other" not in line for line in lines)
    assert [s for s in lines if s.endswith("d1")] == ["xd1", "0d1", "1d1"]
    assert [int(s[1:]) for s in lines if s.startswith("#")] == [
        10**18, 10**18 + 1023, 10**18 + 2046, 1001 * 10**15]
    source.write_text("time,v\n0,0\n10000,1\n")
    export(source, root / "overflow", error="coarser")
    source.write_text("time,v\n0,0\n1,nan\n")
    export(source, root / "partial", error="nonfinite")
    assert not (root / "partial").exists()
