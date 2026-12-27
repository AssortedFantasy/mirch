"""Cross-check frequency samples and band integrals independently of one another."""

import argparse
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess
import tempfile


HERE = Path(__file__).resolve().parent
K = 1.380649e-23
T = 300.15
LO, HI = 1, 100_000


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def mirch(exe, case, source, ppd, deck=None, sampled=False):
    cmd = [exe, "--noise", "--input", source, "--band", "1", "100k", str(5*ppd+1)]
    if case == "muted":
        cmd.extend(["--mute-noise", "R2"])
    path = HERE / (("divider" if case == "muted" else case)+".cir")
    if sampled:
        cmd.append("--sampled")
    cmd.append("-" if deck else path)
    data = json.loads(subprocess.check_output(cmd, input=deck, text=True))
    return data["results"]["noise"]


def reference(exe, case, source, ppd):
    path = HERE / (("divider" if case == "muted" else case)+".cir")
    deck = path.read_text().split(".ac ")[0]
    if case == "muted":
        deck = deck.replace("R2 out 0 10k", "R2 out 0 10k noisy=0")
    deck += f""".control
set numdgt=17
set wr_singlescale
set wr_vecnames
noise v(out) {source} dec {ppd} 1 100k
print onoise_total inoise_total
setplot noise1
wrdata spectrum.dat onoise_spectrum inoise_spectrum
quit
.endc
.end
"""
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "ref.cir"
        path.write_text(deck)
        result = subprocess.run([exe, "-n", "-b", path.name], cwd=tmp, text=True,
                                capture_output=True, check=True)
        rows = (Path(tmp) / "spectrum.dat").read_text().splitlines()[1:]
        totals = re.findall(r"[oi]noise_total\s*=\s*(\S+)", result.stdout)
        if len(totals) != 2 or len(rows) != ppd*5+1:
            raise ValueError((case, result.stdout, result.stderr))
        return list(map(float, totals)), [list(map(float, row.split())) for row in rows]


def analytic(case):
    # Power gain shape is a single real pole. All inputs here are white.
    if case == "tia":
        tau, gain, referred = 1e-5, 100000**2/100001, 4*K*T/1e5
    else:
        tau = .005 if case == "filter" else 0
        gain, referred = .5, 4*K*T*(1e4 if case == "muted" else 2e4)
    w = 2*math.pi*tau
    effective = (math.atan(HI*w)-math.atan(LO*w))/w if tau else HI-LO
    return gain*math.sqrt(effective*referred), math.sqrt((HI-LO)*referred)


def compare(exe, ng, case, ppd):
    source = "Iphoto" if case == "tia" else "V1"
    result = mirch(exe, case, source, ppd)
    ref, points = reference(ng, case, source, ppd)
    out, inp = analytic(case)
    max_error = 0
    for (f, o, i), p in zip(points, result["points"], strict=True):
        if not math.isclose(f, p["hz"], rel_tol=1e-11):
            raise ValueError((case, f, p["hz"]))
        max_error = max(max_error, abs(math.sqrt(p["output_psd"])/o-1),
                        abs(math.sqrt(p["input_psd"])/i-1))
    if max_error > 3e-7:
        raise ValueError((case, ppd, max_error))
    return dict(case=case, points_per_decade=ppd, max_relative_asd_difference=max_error,
                input_unit="A" if source == "Iphoto" else "V", output_unit="V",
                exact=[out, inp], mirch=[result["output_rms"], result["input_rms"]], ngspice=ref)


def resonance(exe, f0, ppd):
    # Parallel RLC. Integrate the rational spectrum by partial fractions.
    c, r = 1e-6, 1e6
    l = 1/((2*math.pi*f0)**2*c)
    deck = f"""I1 0 out 0 ac 1
R1 out 0 {r}
C1 out 0 {c}
L1 out 0 {l:.17g}
.ac freq=1
.measure noise v(out) mag
"""
    q = 2*math.pi*f0*c*r
    a = .5/q
    b = math.sqrt(1-a*a)

    def primitive(f):
        x = f/f0
        log = math.log(((x-b)**2+a*a)/((x+b)**2+a*a))/(8*b)
        angle = (math.atan((x-b)/a)+math.atan((x+b)/a))/(4*a)
        return f0*(log+angle)/(q*q)

    exact = math.sqrt(4*K*T*r*(primitive(HI)-primitive(LO)))
    sampled = mirch(exe, "rlc", "I1", ppd, deck, sampled=True)["output_rms"]
    corrected = mirch(exe, "rlc", "I1", ppd, deck)["output_rms"]
    if abs(corrected/exact - 1) > 1e-8:
        raise ValueError((f0, corrected, exact))
    return dict(f0=f0, points_per_decade=ppd, exact=exact, sampled=sampled,
                ratio=sampled/exact, corrected=corrected)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mirch", type=Path, default=Path("out/mirch"))
    parser.add_argument("--ngspice", type=Path, required=True)
    args = parser.parse_args()
    mir = args.mirch.resolve()
    ng = args.ngspice.resolve()
    rows = [compare(mir, ng, case, ppd) for case in ("divider", "muted", "filter", "tia")
            for ppd in (10, 100, 1000)]
    alias = [resonance(mir, f0, 10) for f0 in (1000, 10**3.05)]
    if not alias[0]["ratio"] > 10 or not alias[1]["ratio"] < .1:
        raise ValueError("Revisit the narrow resonance regression")
    print(json.dumps(dict(mirch_sha256=digest(mir), ngspice_sha256=digest(ng),
                          bands=rows, resonance=alias), indent=2, allow_nan=False))
