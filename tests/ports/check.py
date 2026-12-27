"""Cross-check complex waves, on-axis and at extreme cancellation."""
import cmath
import json
import math
from pathlib import Path
import subprocess
import sys

exe = sys.argv[1]


def run(deck, *args, error=None):
    proc = subprocess.run([exe, "ports", "-", *args], input=deck, text=True,
                          capture_output=True, timeout=10)
    if error:
        assert proc.returncode == 2, (args, proc)
        row = json.loads(proc.stdout)
        assert row["solve"] == "not_run" and not row.get("points"), row
        assert row["error"]["code"].startswith(error), row
        return
    assert proc.returncode == 0, (args, proc.stderr)
    row = json.loads(proc.stdout)
    assert row["solve"] == "ok"
    return row


def check(matrix, expected, tol=5e-14):
    assert len(matrix) == len(expected)
    for row, want in zip(matrix, expected):
        assert len(row) == len(want)
        for pair, z in zip(row, want):
            assert abs(complex(*pair)-z) < tol, (matrix, expected)


line = Path(__file__).with_name("line.cir").read_text()
pair = ["--port", "tx,0,50", "--port", "rx,0,50"]
q = run(line, *pair)
# At a quarter wave the input impedance is 75^2 / 50 ohms.
check(q["points"][0]["s"], [[5/13, -12j/13], [-12j/13, 5/13]])
# An extra trial factor can test a possible pole at a rounded multiple
# of a quarter wave. Away from one, both drives share a single factor.
assert run(line, *pair, "--freq", "125Meg")["stats"]["factors"] == 1
# The cable *without* its two port loads is singular at a half wave.
half = run(line, *pair, "--freq", "500Meg")
check(half["points"][0]["s"], [[0,-1],[-1,0]])

# An ideal matched cable is nonsingular even at integer half wavelengths.
for sign in (1, -1):
    near = "tx,0,75" if sign == 1 else "0,tx,75"
    row = run(line, "--port", near, "--port", "RX,0,75", "--linear", "250Meg", "1G", "4")
    # Binary-exact delays give the same responses without detuning tests.
    exact = run(line.replace("1n","0.25"), "--port", near, "--port", "RX,0,75",
                "--linear", "1", "4", "4")
    assert exact["stats"]["factors"] <= 4
    assert [p["hz"] for p in row["points"]] == [250e6, 500e6, 750e6, 1e9]
    for point, binary in zip(row["points"], exact["points"]):
        delay = sign * cmath.exp(-1j*math.tau*point["hz"]*1e-9)
        check(point["s"], [[0, delay], [delay, 0]])
        check(binary["s"], [[0,delay],[delay,0]])

# Different references meet through a series impedance. Check normalization
# on both sides and on an out-of-order repeated frequency request.
series = "Rlink tx rx 25\n.ac freq=1Meg\n"
changed = run(series, "--port", "tx,0,50", "--port", "rx,0,75",
              "--freq", "10k", "--freq", "1k", "--freq", "10k")
assert [x["hz"] for x in changed["points"]] == [1e4, 1e3, 1e4]
t = 2*math.sqrt(50*75)/150
for x in changed["points"]:
    check(x["s"], [[1/3, t], [t, 0]])

# Two nearly shorted contacts. Their difference is far below one ULP of
# their common voltage. Omitting residual refinement can reverse S11.
foil = run(series, *pair, "--port", "tx,rx,50", "Rlink.r=1e-16")
s = foil["points"][0]["s"]
for i, j, value in [(0,0,1e-18), (1,1,1e-18), (2,0,2e-18), (1,2,-2e-18)]:
    assert abs(complex(*s[i][j]) - value) < 1e-30, s

# The port resistor is absent at DC. A DC load would move the MOS bias.
gate = """.param drive=1
Vgg bias 0 {drive}
Vdd supply 0 3
Rg g bias 1k
Rd d supply 1k
Mx d g 0 0 nch w=1u l=1u
.model nch nmos (level=1 vto=.5 kp=1m lambda=0)
.ac freq=1k
"""
for v, gm in [("1", .5e-3), (".4", 0)]:
    row = run(gate, "--port", "g,0,1k", "--port", "d,0,1k", "drive="+v)
    check(row["points"][0]["s"], [[0, 0], [-gm*500, 0]])

typed = "net A\npart = R(A,0,50Ohm)\ntone = ac(freq=1MHz)\n"
reply = run(typed, "--mi", "--port", "part.p,0,50Ohm", "--band", "1kHz", "1MHz", "4")
for i, point in enumerate(reply["points"]):
    assert math.isclose(point["hz"], 10**(i+3))
    check(point["s"], [[0]])
run(typed, "--mi", "--port", "a,0,50Ohm", error="E_NODE")
run(typed, "--mi", "--port", "A,0,50V", error="E_")
run(typed, "--mi", "--port", "A,0,50Ohm", "--port", "0,part.p,50Ohm", error="E_PORT")
run(series, *pair, "--freq", "1k", "--band", "1k", "2k", "2", error="E_OPTION")
run(series, *pair, "--linear", "1k", "2k", "2.5", error="E_AC_FREQ")
run(series, *pair, "--port", "tx,tx,50", error="E_PORT")
run(series, "--port", "tx,0,0", error="E_PORT")
run(series, "--port", "tx,50", error="E_PORT")
run(series.replace(".ac freq=1Meg", ".op"), *pair, error="E_PORT")
run("I1 tx 0 ac 1\n"+series, *pair, error="E_PORT_DRIVE")
run("Dhot p 0 heat\n.model heat d rth=1k cth=160n\n.ac freq=1k\n",
    "--port", "@Dhot[dt],0,50", error="E_PORT")

# Each terminal can be a return for an entire unexcited block. The three
# references are local to their loads, including an AC-only capacitive loop.
isolated = """R1 p q 100
Rb p 0 1
C1 q r 1n
.ac freq=1Meg
"""
cut = run(isolated, "--port", "p,0,50", "--port", "p,q,50", "--port", "q,r,50")
u = 1j * math.tau * 1e6 * 50e-9
check(cut["points"][0]["s"], [[-49/51,0,0], [0,1/3,0], [0,0,(1-u)/(1+u)]])
assert cut["stats"]["method"] == "ac-waves-local"
joined = run("Rlo r 0 1k\n"+isolated, "--port", "p,0,50", "--port", "p,q,50", "--port", "q,r,50")
assert abs(complex(*joined["points"][0]["s"][1][0])) > 1e-6

# Balanced bridge without a cut vertex. The two midpoints, and therefore
# the sense tap between them, have the same voltage under input drive.
bridge = """R1 src a 25
R2 src b 25
R3 a 0 25
R4 b 0 25
R5 a tap 25
R6 b tap 100
.ac freq=1Meg
"""
probes = ["--port", "src,0,50", "--port", "tap,a,50"]
check(run(bridge, *probes)["points"][0]["s"], [[-1/3,0],[0,-7/17]])
# Rational reference from bench/ports/mesh.py --bridges --case 259.
edited = run(bridge, *probes, "R3.r=25.000001")["points"][0]["s"]
for i in (0,1):
    assert abs(complex(*edited[i][1-i]) + 7.843137136485968e-10) < 2e-16, edited
