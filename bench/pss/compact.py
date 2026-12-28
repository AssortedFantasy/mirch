#!/usr/bin/env python3
"""Compare a checked mixed BSIM4/CMG buffer's PAC gain with pulse edits."""
import argparse
import json
from pathlib import Path
import subprocess

ROOT = Path(__file__).resolve().parents[2]
DECK = ROOT / "tests/mi_device/buffer.mi"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mirch", type=Path, default=ROOT / "out/mirch")
    parser.add_argument("--json", action="store_true")
    args = parser.parse_args()
    text = DECK.read_text().replace('"cards/buffer.cir"', f'"{DECK.parent}/cards/buffer.cir"')

    def run(offset):
        # Add the same DC voltage to both pulse levels, keeping all edges fixed.
        deck = text.replace("pulse(0V, 800mV,", f"pulse({offset}mV, {800+offset}mV,")
        if deck == text:
            raise ValueError("Expected a 0 to 800 mV drive in the mixed buffer.")
        cmd = [args.mirch.resolve(), "pss", "--mi", "-", "--experiment", "switching",
               "--period", "1ns", "--probe", "out"]
        if offset == 0:
            cmd += ["--pac", "drive", "1MHz", "1"]
        result = subprocess.run(cmd, cwd=ROOT, input=deck, text=True, capture_output=True, timeout=60)
        if result.returncode:
            raise RuntimeError(result.stdout or result.stderr)
        return json.loads(result.stdout)

    nominal = run(0)
    gain = nominal["pac"]["sidebands"][1]
    slope = (run(1)["mean_v"]-run(-1)["mean_v"])/.002
    if args.json:
        print(json.dumps(dict(mean_v=nominal["mean_v"], gain_1mhz=gain,
                              finite_difference=slope), allow_nan=False))
    if not abs(complex(gain["re"], gain["im"]) - slope) < .001:
        raise AssertionError(f"Mixed buffer PAC gain differs from line edits {gain} vs {slope}")


if __name__ == "__main__":
    main()
