"""Run from the repository root with python3 -m examples.import_spice.sweep."""
import json
from pathlib import Path
import subprocess

from tools.import_spice import plan


def sweep(mirch="out/mirch"):
    source = Path(__file__).with_name("sensor.cir").read_text(encoding="utf-8")
    native = plan(source).native()  # Refuses an incomplete or ambiguous migration.
    for pf in (500, 1000, 2000, 10000):
        case = subprocess.run([mirch, "-", f"Cload.c={pf}p"], input=native,
                              capture_output=True, text=True)
        result = json.loads(case.stdout)
        if result["status"] not in ("ok", "incomplete"):
            raise RuntimeError(result.get("error", result))
        yield pf, result["results"]


if __name__ == "__main__":
    for pf, results in sweep():
        half = results["half"]
        delay = f"{half['value'] * 1e6:.4f} µs" if half["status"] == "ok" else half["status"]
        print(f"{pf:5} pF   at 2 µs  {results['sample']['value']:.5f} V   half voltage  {delay}")
