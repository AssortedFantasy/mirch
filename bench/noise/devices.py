"""Compare biased small-signal noise amplitude spectra with ngspice 47."""

import argparse
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess
import tempfile


def reference(ngspice, cards, source, low_hz, high_hz, ppd, *, gmin=1e-16):
    """Return frequency, output V/sqrt(Hz), and referred V or A/sqrt(Hz)."""
    deck = f"""* Active noise
{cards}
.options reltol=1e-8 abstol=1e-15 vntol=1e-10 gmin={gmin}
.control
set numdgt=17
set wr_singlescale
noise v(out) {source} dec {ppd} {low_hz} {high_hz}
setplot noise1
wrdata samples.dat onoise_spectrum inoise_spectrum
quit
.endc
.end
"""
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "ref.cir"
        path.write_text(deck)
        result = subprocess.run([ngspice.resolve(), "-n", "-b", path.name], cwd=tmp,
                                text=True, timeout=30, capture_output=True)
        table = path.with_name("samples.dat")
        log = result.stdout + result.stderr
        if result.returncode or not table.exists() or re.search(r"warning|error|failed", log, re.I):
            raise ValueError(log)
        return [tuple(map(float, row.split())) for row in table.read_text().splitlines()]


def fixtures(model):
    yield "diode", """Vg g 0 1 ac 1
R1 g out 1k
D1 out 0 dx
.model dx d (is=1e-14 n=1.1 kf=1e-18 af=1.2)"""
    for kind, sign in (("n", 1), ("p", -1)):
        common = f"Vdd vdd 0 {3*sign}\nR1 vdd out 1k\n"
        for nlev in range(4):
            yield f"{kind}mos{nlev}", common + f"""Vg g 0 {sign} ac 1
M1 out g 0 0 dev w=4u l=2u
.model dev {kind}mos (vto={.4*sign} kp=300u lambda=.1 kf=1e-23 af=1.1 nlev={nlev})"""
        yield f"{kind}jf", common + f"""Vg g 0 {-.2*sign} ac 1
J1 out g 0 dev 2
.model dev {kind}jf (vto=-1 beta=200u lambda=.1 kf=2e-17 af=1.2)"""
        bjt = "npn" if sign == 1 else "pnp"
        yield bjt, common + f"""Vg g 0 {.67*sign} ac 1
Q1 out g 0 dev
.model dev {bjt} (is=1e-16 bf=100 rb=2 rc=5 re=1 kf=2e-17 af=1.2)"""
    if not model:
        return
    if hashlib.sha256(model.read_bytes()).hexdigest() != (
            "d57b9f93bcbb4bf03794ca35678670c728e3a6fb320a3beaf119cf6fe8f314a6"):
        raise ValueError("Expected the pinned TL072.301 from bench/macromodel")
    for temperature in (-40, 27, 125):
        for clamp in (False, True):
            extra = "Dclamp 0 inv dsh\n.model dsh d (is=2e-8 n=1.1 eg=.72 xti=2)" if clamp else ""
            yield f"tia{temperature}" + ("-clamp" if clamp else ""), f""".temp {temperature}
Vp p 0 5
Vn n 0 -5
Ipd pd 0 0 ac 1
Cpd pd 0 18p
Rpd pd 0 82Meg
Rlead pd pkg 4
Lpkg pkg inv 3n
Cload out 0 20p
Rf inv out {"51k" if clamp else "91k"}
Cf inv out {"3.9p" if clamp else "1.2p"}
Xamp 0 inv p n out TL072
.include "{model.resolve()}"
{extra}"""


def compare(mirch, ngspice, name, cards):
    source = "Ipd" if name.startswith("tia") else "Vg"
    rows = reference(ngspice, cards, source, 1, 1e7, 10)
    if len(rows) != 71:
        raise ValueError((name, "reference sample count", len(rows)))
    deck = cards + "\n.ac freq=1\n.measure probe v(out) mag\n"
    cmd = [mirch, "noise", "-", "--input", source, "--band", "1", "1e7", "71",
           "--junction-shot", "net"]
    data = json.loads(subprocess.check_output(cmd, input=deck, text=True, timeout=30))
    worst = 0
    for (hz, out, inp), point in zip(rows, data["results"]["probe"]["points"], strict=True):
        if not (out > 0 and inp > 0 and math.isfinite(out) and math.isfinite(inp)):
            raise ValueError((name, hz, "invalid reference amplitude", out, inp))
        if not math.isclose(hz, point["hz"], rel_tol=1e-11):
            raise ValueError((name, hz, point["hz"]))
        error = max(abs(math.sqrt(point["output_psd"])/out-1),
                    abs(math.sqrt(point["input_psd"])/inp-1))
        if not error <= 5e-6:
            raise ValueError((name, hz, point, out, inp, error))
        worst = max(worst, error)
    return worst


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mirch", type=Path, default=Path("out/mirch"))
    parser.add_argument("--ngspice", type=Path, required=True)
    parser.add_argument("--model", type=Path, help="also check the pinned TL072.301")
    args = parser.parse_args()
    print(json.dumps({name: compare(args.mirch, args.ngspice, name, cards)
                      for name, cards in fixtures(args.model)}, indent=2, allow_nan=False))
