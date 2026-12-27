"""Generate a flat RC fanout with one exceptional load and check all requested answers."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import resource
import subprocess
import tempfile
import time


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mirch", type=Path)
    parser.add_argument("branches", type=int)
    args = parser.parse_args()
    n = args.branches
    if n < 2:
        parser.error("at least two branches are needed")
    with tempfile.TemporaryDirectory() as scratch:
        path = Path(scratch) / "fanout.cir"
        start = time.perf_counter()
        with path.open("w") as deck:
            deck.write("V1 in 0 1\n")
            for j in range(n):
                cap = "1p" if j == n // 2 else "1n"
                deck.write(f"R{j} in x{j} 1k\nC{j} x{j} 0 {cap}\n")
            deck.write(f""".tran to=1 init=given
.measure fast v(x{n//2}) rise=1 level=0.5
.measure slow v(x0) rise=1 level=0.5
.measure peak v(x{n//2},x0) max
.measure amps i(V1) at=1u
.measure charge i(V1) integral
""")
        generated = time.perf_counter()
        proc = subprocess.run([args.mirch, path], check=True, capture_output=True, timeout=120)
        data = json.loads(proc.stdout)
        done = time.perf_counter()
        if data["status"] != "ok" or data["stats"]["method"] != "exact-rc" or data["stats"]["steps"]:
            raise RuntimeError(data)
        expected = {
            "fast": (1e-9 * math.log(2), "s"),
            "slow": (1e-6 * math.log(2), "s"),
            "peak": (1000**(-1/999) * .999, "V"),
            "amps": (-(n - 1) * .001 / math.e, "A"),
            "charge": (-((n - 1) * 1e-9 + 1e-12), "C"),
        }
        for name, (target, unit) in expected.items():
            result = data["results"][name]
            if (result["status"] != "ok" or result["unit"] != unit
                    or not math.isclose(result["value"], target, rel_tol=1e-12)):
                raise RuntimeError(f"{name} expected {target} {unit}, got {result}")
        print(json.dumps({
            "branches": n, "generated_seconds": generated - start,
            "through_consumption_seconds": done - start,
            "child_peak_rss": resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,
            "input_sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
            "binary_sha256": hashlib.sha256(args.mirch.read_bytes()).hexdigest(),
            "result": data,
        }))


if __name__ == "__main__":
    main()
