"""Continuous launch-window checks independent of either impulse construction."""
import math


def bus(run, binary, m=64):
    # One quiet center lane, two independently timed neighbors, all
    # with the same path G. The center cannot see the antisymmetric
    # transverse mode. The remaining two modes have C and C+3Cc.
    # Each input contributes (fast response - slow response)/3.
    lines = []
    edges = {"Va": (20, 15), "Vb": (140, 8)}
    for name, (start, width) in edges.items():
        lines.append(f"{name} {name[1]}0 0 pwl(0 0 {start}p 0 {start+width}p 1)")
    for i in range(1, m+1):
        for k in ("a", "x", "b"):
            prev = 0 if k == "x" and i == 1 else f"{k}{i-1}"
            lines.append(f"R{k}{i} {prev} {k}{i} {256/m}")
            lines.append(f"C{k}{i} {k}{i} 0 {64/m}f")
        lines.extend(f"C{k}x{i} {k}{i} x{i} {128/m}f" for k in "ab")
    lines += [".tran to=500p", f".measure glitch v(x{m}) max"]
    deck = "\n".join(lines)+"\n"

    # Eigenvectors sin(j theta) for a path with a grounded near end
    # and open far end. All timing below is in ps.
    terms = []
    for k in range(1, 2*m, 2):
        theta = math.pi*k/(2*m+1)
        value = 4*math.sin(theta*.5)**2
        weight = 4*math.sin(theta)*math.sin(m*theta)/((2*m+1)*value)
        for scale, cap in ((1, 448), (-1, 64)):
            terms.append((scale*weight/3, value*m*m*1000/(256*cap)))

    def contribution(age, width):
        if age <= 0:
            return 0.
        t = min(age, width)
        return math.fsum(w*math.exp(-r*(age-t))*(-math.expm1(-r*t))/(r*width)
                         for w, r in terms)

    def crest(width):
        # Bracket the single main lobe independently of the witness.
        left, right = 0., 120.
        for _ in range(88):
            a, b = (2*left+right)/3, (2*right+left)/3
            if contribution(a, width) > contribution(b, width):
                right = b
            else:
                left = a
        return contribution((left+right)*.5, width)

    target = sum(crest(width) for _, width in edges.values())
    # A fixed launch is below the threshold. With separate delays both
    # main lobes fit at one time, strictly inside the measurement window.
    for options, code in [([], 0), (["--delay", "Va,Vb=0:200p"], 0),
                          (["--all", "0:200p"], 1)]:
        row = run(binary, deck, "--gap", "1u", "--limit", "350m", *options, code=code)
        assert row["stats"]["method"] == "rc-skew" and row["stats"]["states"] == 3*m
        assert row["upper"]-row["lower"] <= 1e-6
        w = row["witness"]
        replay = 0.
        for key, (start, width) in edges.items():
            delay = w["delays"][key]*1e12
            assert 0 <= delay <= 200
            replay += contribution(w["time"]*1e12-start-delay, width)
        assert w["lower"]-1e-13 <= replay <= w["upper"]+1e-13, (row, replay)
        if code:
            assert row["lower"] <= target <= row["upper"], (row, target)
            assert 100 < (w["delays"]["Va"]-w["delays"]["Vb"])*1e12 < 140
        else:
            assert len(set(w["delays"].values())) == 1


def plates(run, binary):
    # Capacitor divider above a nonzero bias. Vb is reversed, so
    # the two slopes reinforce. Check a differential minimum too.
    deck = """Va a 0 pwl(0 0 1n 0 1.01n 1)
Vb 0 b pwl(0 0 2n 0 2.01n -1)
I1 0 x 1u
Rhold x 0 250k
C0 x 0 1f
Ca a x 1f
Cb b x 2f
.tran to=6n
.measure glitch v(x) max
"""
    peak = .25+.75*(-math.expm1(-.01))/.01
    for text, val in [(deck, peak), (deck.replace("v(x) max", "v(0,x) min"), -peak)]:
        options = ["--all", "0:2n", "--gap", "10n"]
        for flags in ([], ["--extract"]):
            result = run(binary, text, *options, *flags)
            assert result["lower"] <= val <= result["upper"], result
            assert abs(result["witness"]["delays"]["Va"]-1e-9) < 1e-15
    # No decisions from a residual larger than the permitted voltage gap.
    run(binary, deck, "--extract", "--gap", "1e-21", code=3, solving=True)
    run(binary, deck.replace("Ca a x 1f", "La a x 1n"), "--extract", code=3)


def pulses(run, binary):
    # Integer source clocks make the listed PWL corners exact. The
    # second source changes direction with no low plateau at all.
    ramp = """Va a 0 pulse(1 -1 1 1 1 1 4)
Ib 0 x pulse(0 1 0 1 2 1 4)
R1 a x 1
C1 x 0 1
.tran to=11
.measure crest v(x) max from=7
"""
    pwl = ramp.replace("pulse(1 -1 1 1 1 1 4)",
                       "pwl(0 1 1 1 2 -1 3 -1 4 1 5 1 6 -1 7 -1 8 1 9 1 10 -1 11 -1 12 1)")
    pwl = pwl.replace("pulse(0 1 0 1 2 1 4)",
                      "pwl(0 0 1 1 2 1 4 0 5 1 6 1 8 0 9 1 10 1 12 0)")
    for delays in (["--all", "0:2"], ["--delay", "Va,Ib=0:2"]):
        control = run(binary, pwl, "--gap", "100n", *delays)
        got = run(binary, ramp, "--extract", "--gap", "100n", *delays)
        assert max(got["lower"], control["lower"]) <= min(got["upper"], control["upper"])
        w = got["witness"]
        assert 7 <= w["time"] <= 11 and set(w["delays"]) == {"Va", "Ib"}
        if delays[0] == "--delay":
            assert len(set(w["delays"].values())) == 1
        else:
            assert abs(w["delays"]["Va"]-w["delays"]["Ib"]) > .25
    # First knot lies after stop. The best voltage is the DC value.
    late = ramp.replace("1 -1 1 1 1 1 4", "1 -1 100 1 1 1 4").replace("0 1 0 1 2 1 4", "0 1 50 1 2 1 4")
    row = run(binary, late, "--all", "0:2", "--extract")
    assert row["lower"] <= 1 <= row["upper"] and len(row["witness"]["delays"]) == 2


def routes(run, binary):
    pulses(run, binary)
    # The capacitor island x,y floats in the AC storage matrix. Static
    # common mode and a resistive chord still have to be represented.
    deck = """Va a 0 pwl(0 0 1n .2 3n -.1)
Istep y x pwl(0 0 1n 1m 2n 0)
R1 a x 360
R2 x y 300
R3 y 0 100
R4 x 0 1k
C1 x y 3p
.tran to=6n
.measure peak v(x,y) min from=2n to=4n
"""
    for delays in (["--all", "0:1n"], ["--delay", "Va,Istep=0:1n"]):
        dense = run(binary, deck, "--gap", "100n", *delays)
        sparse = run(binary, deck, "--gap", "100n", "--extract", *delays)
        assert max(dense["lower"], sparse["lower"]) <= min(dense["upper"], sparse["upper"])
    # Slab count in the dense solver scales with stop/(RC).
    # Even two nodes can have a very fast charging time.
    stiff = """V1 a 0 pwl(0 0 10p 1)
R1 a y 10
C1 y 0 1f
.tran to=1n
.measure pk v(y) max
"""
    wide = run(binary, stiff, "--all", "0:100p", "--gap", "1u")
    assert wide["stats"]["method"] == "rc-skew" and wide["lower"] <= 1 <= wide["upper"]
    # The last edge is a single floating-point spacing wide. Neither
    # it nor a launch delayed past the horizon can affect this window.
    for wave, shift, expected in [("0 0 1 1 2 1 2.0000000000000004 2", "0:0", math.exp(-1)),
                                  ("0 0 1e-16 1", "1:2", 0.)]:
        clipped = f"""Va a 0 pwl({wave})
R1 x a 1
C1 x 0 1
.tran to=3
.measure pk v(x) max to=1
"""
        data = run(binary, clipped, "--extract", "--delay", "Va="+shift)
        assert data["lower"] <= expected <= data["upper"], data
        assert "Va" in data["witness"]["delays"]
    # Two slope changes through the observation window are not always
    # the ends of one ramp. The return slope drives an interior crest.
    triangle = """Va a 0 pwl(0 0 1 1 2 0)
R1 x a 1
C1 x 0 1
.tran to=2
.measure pk v(x) max
"""
    crest = 1-math.log(2-math.exp(-1))
    for flags in ([], ["--extract"]):
        data = run(binary, triangle, *flags, "--limit", ".45", "--gap", "1n", code=1)
        assert data["lower"] <= crest <= data["upper"], data
        assert data["decision"] == "fail"
    # The one-ramp mean value bound need not contract when two
    # independently shaped inputs share a delay. Both solvers used
    # to exhaust their stationary search before reaching the maximum.
    locked = """Va a 0 pwl(0 1 1 3 2 0 4 -1)
Vb 0 b pwl(0 -3 1 -1 2 -1 4 -1)
Ic y a pwl(0 0 1 -2 2 -2 4 3)
R0 x a 4
R1 y a 7
R2 x 0 1
R3 y a 1
R4 x a 4
C5 x y 6
C6 y b 3
C7 x y 4
.tran to=7
.measure x v(x,a) max from=3
"""
    for flags in ([], ["--extract"]):
        got = run(binary, locked, *flags, "--all", "0:2", "--delay", "Va,Vb=0:2", "--gap", "1u")
        assert 1.036912 < got["lower"] <= got["upper"] < 1.036914, got
        delays = got["witness"]["delays"]
        assert delays["Va"] == delays["Vb"] and 1.85 < delays["Ic"] < 1.86
    bus(run, binary)
    plates(run, binary)
