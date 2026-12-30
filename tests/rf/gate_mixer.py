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


if __name__ == "__main__":
    check(0, 992.185e-6)
    check(3, 76.741e-6)
