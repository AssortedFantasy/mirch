"""Compare synthesized channels to fresh circuit solves between input samples."""
import math
from pathlib import Path
import sys
import time

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from gauntlet import main, near, require

CASES = Path(__file__).resolve().parent / "channels"
PORTS = (2, 2, 2, 4, 4, 6, 8, 2, 2, 4, 6)
# These exact synthetic networks admit much closer recovery than the requested
# file limits. Allow the fitter's 1e-7 gain reduction plus 1e-7 for recovery.
BUDGET = 2e-7


def star(n, hz):
    # Replace each driven arm, including its 50 ohm source, by its Thevenin
    # equivalent at the hub. A unit incident wave has 2 V open circuit.
    s = 1j * math.tau * hz
    r = [15, 22, 18, 25, 12, 20][:n]
    c = [1.2, 1.5, 1.1, 1.7, 1.3, 1.4][:n]
    inductance = [4, 5.5, 4.8, 6.2, 3.7, 5.1][:n]
    z = [1/(1/(50+rs) + s*cp*1e-12) for rs, cp in zip(r, c)]
    y = [1/(zc + s*ln*1e-9) for zc, ln in zip(z, inductance)]
    result = [[0j]*n for _ in r]
    for j in range(n):
        drive = 2*z[j]/(50+r[j])
        hub = drive*y[j] / (1/80 + s*2e-12 + sum(y))
        for i in range(n):
            source = drive if i == j else 0
            node = source - z[i]*y[i]*(source-hub)
            result[i][j] = node + r[i]*(2*(i == j)-node)/(50+r[i]) - (i == j)
    return result


def ladder(sections):
    # Multiply the ABCD matrices of series Z then shunt Y. Each section
    # has unit determinant, so the two transmissions are equal.
    a, b, c, d = 1, 0, 0, 1
    for z, y in sections:
        b, d = b+a*z, d+c*z
        a, c = a+b*y, c+d*y
    den = a + b/50 + 50*c + d
    return [[(a + b/50 - 50*c - d)/den, 2/den],
            [2/den, (-a + b/50 - 50*c + d)/den]]


def crystal(hz):
    s = 1j * math.tau * hz
    sections = [(0, 1e-7)]
    for r, cf, cp in zip((18, 24, 22, 35), (20.1, 20.08, 20.12, 20.06), (55, 95, 70, 0)):
        series = r + s*.0126 + 1/(s*cf*1e-15)
        sections.append((1/(1/series + s*4.5e-12), s*cp*1e-12))
    return ladder([*sections, (0, 1e-7)])


def dc_matrix(case, n):
    if case >= 9:
        return star(n, 0)
    if case <= 3:
        # Shunt inductors short behind R1 and R2 in 01. Series capacitors
        # open in 02 and 03, leaving just the two leakage resistors.
        left, right = (2, 3) if case == 1 else (1e7, 1e7)
        return [[(left-50)/(left+50), 0], [0, (right-50)/(right+50)]]

    # Mutual inductors and capacitors decouple at DC.
    lanes = {
        4: [(8, 2, 1/2000), (5, 2.5, 1/2000)],
        5: [(6, .4, 0), (5, .4, 0)],
        6: [(4, .4, 0), (6, .55, 0), (5, .7, 0)],
        7: [(4, 1.8, 1/1500), (5, 2, 1/1500), (4, 2.2, 1/1500), (6, 2.4, 1/1500)],
        8: [(1, .5 + .05 + .05, 1/10)],
    }
    result = [[0.]*n for _ in range(n)]
    for k, (count, r, g) in enumerate(lanes[case]):
        i = 2*k
        result[i][i:i+2], result[i+1][i:i+2] = ladder([(r, g)]*count)
    return result


def check_bias(replay, circuit, pins, predicted, reported, limit):
    # Drive each port through a 50 ohm source. The matched load voltage
    # equals the outgoing wave, plus the 1 V incident wave on the drive.
    deck = replay.work / "bias.cir"
    worst = 0.
    for j in range(len(pins)):
        rows = [circuit, "Vsrc src 0 2", ".op"]
        for i, pin in enumerate(pins):
            node = "src" if i == j else "0"
            rows.extend([f"R{i} {pin} {node} 50", f".measure {pin} v({pin})"])
        deck.write_text("\n".join([*rows, ".end", ""]))
        measured = replay.measure(deck)
        for i, pin in enumerate(pins):
            value = measured[pin] - (i == j)
            near(f"DC S{i+1}{j+1} vs JSON", value, reported[i][j], 1e-9)
            error = abs(value-predicted[i][j])
            require(error <= limit, f"DC S{i+1}{j+1} error {error} exceeds {limit}")
            worst = max(worst, error)
    return worst


def check(case, replay):
    path, = CASES.glob(f"{case:02d}_*.cir")
    n = PORTS[case-1]
    limit = .03 if 3 <= case <= 7 else .02
    pins = [f"p{i+1}" for i in range(n)]
    ports = [arg for pin in pins for arg in ("--port", pin+",0,50")]
    band = ["--band", "50Meg", "1G", "120"] if case == 1 else []
    data = replay.invoke("ports", path, *ports, *band, "--touchstone", raw=True)
    dc = dc_matrix(case, n)
    if case == 1:
        # Recreate the 121-point file, including the archived DC precision.
        row = f"0 {dc[0][0]:.12f} 0 0 0 0 0 {dc[1][1]:.12f} 0"
        data = data.replace("[Number of Frequencies] 120", "[Number of Frequencies] 121")
        data = data.replace("[Network Data]\n", f"[Network Data]\n{row}\n")
    source = replay.work / f"source.s{n}p"
    source.write_text(data)
    output = replay.work / "fit.inc"
    policy = [] if case == 1 else ["--dc", "extrapolate"]
    start = time.monotonic()
    fit = replay.invoke("channel", source, "--ohms", *(["50"]*n), "--name", "holdout",
                        "--max-error", str(limit), *policy, "-o", output)
    elapsed = time.monotonic() - start
    require(fit["dc_source"] == ("measured" if case == 1 else "extrapolated"), fit["dc_source"])
    require(0 <= fit["gain_bound"] <= 1+1e-12, fit["gain_bound"])
    for field in ("fit_error", "validation_error"):
        require(0 <= fit[field] <= limit, (field, fit[field]))
    require(1-1e-7 <= fit["gain_scale"] <= 1, fit["gain_scale"])
    pairs = " ".join(pin+" 0" for pin in pins)
    circuit = f'.include "fit.inc"\nXdut {pairs} holdout'
    dc_error = check_bias(replay, circuit, pins, dc, fit["dc_s"], 1e-12 if case == 1 else BUDGET)

    # Touchstone 2.0 from ports has one frequency followed by n*n complex
    # pairs. Sweep the emitted subcircuit and the source at every midpoint.
    network = data.split("[Network Data]")[1].split("[End]")[0].split()
    width = 1 + 2*n*n
    hz = list(map(float, network[::width]))
    mids = [(a+b)/2 for a, b in zip(hz, hz[1:])]
    grid = [arg for f in mids for arg in ("--freq", str(f))]
    deck = replay.work / "check.cir"
    deck.write_text(circuit+"\n.ac freq=1Meg\n.end\n")
    reference = replay.invoke("ports", path, *ports, *grid)["points"]
    emitted = replay.invoke("ports", deck, *ports, *grid)["points"]
    require(len(reference) == len(emitted) == len(mids) > 0, "missing holdout frequency")
    worst = (0., 0., 0, 0)
    for f, ref, out in zip(mids, reference, emitted):
        require(f == ref["hz"] == out["hz"], (f, ref["hz"], out["hz"]))
        control = crystal(f) if case == 3 else None
        if case >= 9:
            control = star(n, f)
        for i in range(n):
            for j in range(n):
                target = complex(*ref["s"][i][j])
                if control:
                    near(f"source S{i+1}{j+1} at {f} Hz", abs(target-control[i][j]), 0, 1e-10)
                error = abs(complex(*out["s"][i][j])-target)
                require(math.isfinite(error), (f, i, j, error))
                worst = max(worst, (error, f, i+1, j+1))
    error, f, i, j = worst
    require(error <= BUDGET, f"S{i}{j} error {error} at {f} Hz exceeds {BUDGET}")
    return f"fit {elapsed:.3f}s, {len(mids)} midpoints, max |ΔS| {error:.3g}, DC {dc_error:.3g}"


if __name__ == "__main__":
    raise SystemExit(main(__doc__, check, len(PORTS)))
