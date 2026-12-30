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

# u1 and u2 are Z0 times port current. With unit forward gain, u2
# follows v2 exactly for a reverse drive and zero reverse transmission.
# Even a sub-ulp reverse path must still reach the other end of the line.
isolator = """T2 rx 0 v2 0 z0=50 td=.5n
Gp1 tx 0 u1 0 .02
Ru1 u1 0 1
Gu1 0 u1 tx 0 1
Gp2 v2 0 u2 0 .02
Ru2 u2 0 1
Gu2 0 u2 v2 0 1
Gv u2 0 tx 0 1
Gi u2 0 u1 0 1
.ac freq=10Meg
"""
for reverse in (0, 1e-19, 1):
    extra = f"Gvr u1 0 v2 0 {reverse}\nGir u1 0 u2 0 {reverse}\n" if reverse else ""
    s = run(isolator + extra, *pair)["points"][0]["s"]
    delay = cmath.exp(-1j*math.tau*10e6*.5e-9)
    check(s, [[0, reverse*delay], [delay, 0]])
    assert abs(complex(*s[0][1]) - reverse*delay) <= 1e-13*reverse, s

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
# Exact matching forces the wider arithmetic retry on supported builds.
if reply["stats"]["method"] == "ac-waves-mesh":
    # A series extension below one ulp of 50 ohms still reflects.
    tiny = run("R1 p mid 50\nR2 mid 0 1e-16\n.ac freq=1Meg\n", "--port", "p,0,50")
    check(tiny["points"][0]["s"], [[1e-18]], 1e-30)
    # The monitor sees a tiny split current even when its two independent
    # incident currents cancel. The normalized term is approximately
    # -2*sqrt(N/Z)*r/P for P=1e15, N=r=1e-15, Z=50 ohms.
    contact = run(series, "Rlink.r=1e-15", "--port", "tx,0,1e15",
                  "--port", "rx,0,1e-15", "--port", "tx,rx,50")
    signal = -2*math.sqrt(1e-15/50)*1e-30
    mat = contact["points"][0]["s"]
    for i, j in ((1,2), (2,1)):
        assert abs(complex(*mat[i][j])-signal) < 1e-10*abs(signal), mat

    # All drives inside a subnetwork sharing only terminal 1 with
    # ground leave that terminal idle. Summing opposing cycle currents
    # after crossing terminal 1 could create a spurious outgoing wave.
    isolated = """C0 1 0 1p
C1 2 1 1p
R2 3 2 100n
R3 4 1 10p
C4 5 2 10
R5 6 4 1p
R6 4 6 10u
C7 2 5 100u
R8 3 4 100n
R9 1 2 10G
R10 1 5 10u
.ac freq=1
"""
    idle = run(isolated, "--port", "0,1,1G", "--port", "2,4,50",
               "--port", "3,6,1n", "--port", "3,4,1n")
    assert idle["stats"]["method"] == "ac-waves-mesh"
    mat = idle["points"][0]["s"]
    for i in range(1,4):
        assert complex(*mat[0][i]) == complex(*mat[i][0]) == 0, mat

# The transverse cosine modes independently predict all directional
# entries, including polarity reversal and a mirrored set of bridges.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from bench.ports import rc_bus

for bridge in (False, True):
    n, m = 12, 5
    body = "\n".join(rc_bus.circuit(n, m, bridge).splitlines()[m:]) + "\n.ac freq=1Meg\n"
    args = ["--band", "1Meg", "100Meg", "4"]
    for k in range(m):
        args += ["--port", f"0,t{k}_0,50" if k % 2 else f"t{k}_0,0,50"]
    points = run(body, *args)
    assert points["stats"]["method"] == "ac-waves-mesh"
    assert points["stats"]["factors"] == 4 and points["stats"]["solves"] == 4*m
    assert rc_bus.score(n, m, 4, bridge, points["points"]) < 1e-12
    # Tiny capacitive admittance beside well-grounded conductances.
    low = run(body, "--band", ".1", "10", "3", *args[4:])
    assert low["stats"]["factors"] == 3 and low["stats"]["solves"] == 3*m
    assert rc_bus.score(n, m, 3, bridge, low["points"], start=.1) < 1e-12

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
cut = run(isolated, "--generic", "--port", "p,0,50", "--port", "p,q,50", "--port", "q,r,50")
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
for path in [(), ("--generic",)]:
    check(run(bridge, *path, *probes)["points"][0]["s"], [[-1/3,0],[0,-7/17]])
# Rational reference from bench/ports/mesh.py --bridges --case 259.
edited = run(bridge, *probes, "R3.r=25.000001")["points"][0]["s"]
for i in (0,1):
    assert abs(complex(*edited[i][1-i]) + 7.843137136485968e-10) < 2e-16, edited

# Scaling both resistors in one leg by 3/2 preserves the divider ratio.
scaled = run(bridge, *probes, "R2.r=37.5", "R4.r=37.5", "R6.r=25")
check(scaled["points"][0]["s"], [[-1/4,0],[0,-17/35]])
