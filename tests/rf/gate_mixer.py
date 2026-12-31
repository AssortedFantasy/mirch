"""Check two-tone gate-current truncation and the LO phase of the IF."""
import json
from pathlib import Path
import subprocess
import sys

CASES = Path(__file__).resolve().parents[1] / "quecto" / "cases"


def mixer(mode):
    # Same network as the body-contact replay, with the two original
    # gate-current cards. Keep the unmeasured inputs for the refusals.
    path, = CASES.glob("04_*.cir")
    card = f"rgatemod={mode} igcmod=1" + (" rshg=10 ngcon=1" if mode else "")
    return path.read_text().replace(
        "rgatemod=0 igcmod=0 rbodymod=1 rbpb=50 rbpd=50 rbps=50 rbdb=50 rbsb=50", card)


def run(deck, refuse=False):
    p = subprocess.run([sys.argv[1], "-"], input=deck, capture_output=True,
                       text=True, timeout=60)
    row = json.loads(p.stdout)
    if refuse:
        assert p.returncode > 0 and row["solve"] == "failed", row
        assert row["error"]["code"] == "E_HB_ORDER" and "results" not in row, row
        return row["error"]["message"]
    assert p.returncode == 0 and row["status"] == "ok", row
    return {key: item["value"] for key, item in row["results"].items()}


def check(mode, transient):
    deck = mixer(mode)
    message = run(deck, refuse=True)
    assert "Quadrature is still unresolved" in message, message
    assert "sampled mean-square gate current" in message, message
    assert ("across the gate contacts" in message) == bool(mode), message

    # Keep the original partition. At 100 mV LO the two sides exchange
    # under a half-turn. A quarter-turn rotates the k=-1 IF by -j.
    meters = "".join(f".measure {side}{part} v(if{side}) {part} k=-1 l=1\n"
                     for side in ("p", "n") for part in ("real", "imag"))
    small = deck.replace("0.35 2.4g", "0.10 2.4g").replace(".end", meters+".end")

    def phasor(source):
        y = run(source)
        a = complex(y["preal"], y["pimag"])
        b = complex(y["nreal"], y["nimag"])
        assert abs(a+b) < 1e-10, (a, b)
        return a

    reference = phasor(small)
    assert abs(abs(reference)-transient) < 2e-7, reference
    shifted = small.replace("2.4g 0)", "2.4g 90)").replace("2.4g 180)", "2.4g 270)")
    assert abs(phasor(shifted)+1j*reference) < 1e-10


def check_reversal():
    # With both contacts resistive, BSIM4 changes orientation at the
    # internal D/S crossing. A 90 degree RF rotation multiplies IF by j.
    deck = """Vrf in 0 tone(0 .05 2.45G 0)
Vlo lo 0 tone(.7 .1 2.4G 0)
R1 out 0 200
C1 out 0 1p
M1 in lo out 0 n4 w=40u l=100n
.model n4 nmos (level=54 version=4.8.3 igcmod=0 igbmod=0 rgatemod=3
+ rbodymod=1 rsh=17 rshg=8 vth0=.44 u0=.06)
.hb freq=2.4G harmonics=3 freq2=2.45G harmonics2=1 rtol=1e-7
.measure re v(out) real k=-1 l=1
.measure im v(out) imag k=-1 l=1
.measure dc v(out) real
.end
"""

    def measure(source):
        row = run(source)
        return complex(row['re'], row['im']), row['dc']

    coarse, dc = measure(deck)
    rotated, mean = measure(deck.replace('2.45G 0)', '2.45G 90)'))
    assert abs(rotated-1j*coarse) < 1e-11 and abs(mean-dc) < 1e-11, (coarse, rotated)
    # ngspice 47, 20–40 ns at 0.25 ps. The low RF order omits about
    # 31 uV of conversion. Resolving the crossing alone cannot restore it.
    target = complex(-.00023388936, .00517325704)
    fine, bias = measure(deck.replace('harmonics2=1', 'harmonics2=3'))
    assert abs(abs(coarse)-abs(target)) < 32e-6, coarse
    assert abs(fine-target) < 30e-9 and abs(bias-.00013810655) < 20e-9, (fine, bias)


if __name__ == "__main__":
    check_reversal()
    check(0, 992.185e-6)
    check(3, 76.741e-6)
