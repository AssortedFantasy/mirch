"""Time a complete sparse-edit script externally, then score against ngspice."""
import json
from pathlib import Path
import subprocess
import sys


def worker(binary, strategy, copies, edits):
    import resource

    # One independent worker per trial, including override generation, simulator
    # launch, the first complete read, four snapshot rebindings and consumption.
    path = Path(__file__).resolve().with_name("bank.cir")
    lines = []
    for i, count in enumerate((0, 1, edits, 1, 0)):
        deck = "-" if i else f'"{path}"'
        fields = " ".join(f"Xbank[{999999-j}].tail=40f" for j in range(count))
        lines.append(f"c{i} {deck} copies={copies} tran.atol=1e-6 {fields}\n")
    request = "".join(lines)
    p = subprocess.run([binary, strategy, "--batch", "--reuse"], input=request, text=True,
                       capture_output=True, timeout=60)
    if p.returncode:
        raise ValueError(p.stderr[:1000])
    rows = [json.loads(s) for s in p.stdout.splitlines()]
    print(json.dumps(dict(rows=rows, request_bytes=len(request.encode()),
                          child_peak_kib=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss)))


def trial(binary, strategy, copies, edits, times, charges):
    import time
    from reference import NAMES, score

    cmd = [sys.executable, "-S", __file__, "--worker", str(binary), strategy, str(copies), str(edits)]
    start = time.perf_counter_ns()
    observed = json.loads(subprocess.check_output(cmd, timeout=65))
    total = time.perf_counter_ns() - start
    counts = (0, 1, edits, 1, 0)
    for i, (n, row) in enumerate(zip(counts, observed["rows"], strict=True)):
        if (row["case"] != f"c{i}" or row["status"] != "ok"
                or row["stats"]["original_unknowns"] != (16 if n else 10)):
            raise ValueError(row)
        expected = times.copy() if n else times[:2] * 2
        expected.append(charges[0]*(copies-n) + charges[1]*n)
        row["edits"] = n
        row.update(score([row["results"][key]["value"] for key in NAMES], expected))
    for a, b in ((0, 4), (1, 3)):
        if observed["rows"][a]["results"] != observed["rows"][b]["results"]:
            raise ValueError(f"stale state after case {a}")
    return dict(**observed, strategy=strategy, elapsed_ns=total, copies=copies, edits=edits)


def main():
    import argparse
    import hashlib
    import tempfile
    from reference import ng_reference

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mirch", type=Path)
    parser.add_argument("ngspice", type=Path)
    parser.add_argument("--copies", type=int, default=1_000_000_000)
    parser.add_argument("--edits", type=int, default=4096)
    parser.add_argument("--repeat", type=int, default=3)
    args = parser.parse_args()
    if not 1_000_000 <= args.copies <= 2_147_483_647 or not 1 <= args.edits <= 999_957:
        parser.error("copies must include index 999999 and edits must leave index 42 unmodified")
    if args.repeat < 1:
        parser.error("repeat must be positive")
    with tempfile.TemporaryDirectory() as tmp:
        times, charges, _, digest = ng_reference(args.ngspice.resolve(), Path(tmp), .25)
    print(json.dumps(dict(mirch_sha256=hashlib.sha256(args.mirch.read_bytes()).hexdigest(),
                          reference_sha256=digest, crossings_s=times, charges_C=charges)))
    order = ["--logic", "--generic"]
    for _ in range(args.repeat):
        for strategy in order:
            print(json.dumps(trial(args.mirch.resolve(), strategy, args.copies, args.edits,
                                   times, charges)), flush=True)
        order.reverse()


if __name__ == "__main__":
    if sys.argv[1:2] == ["--worker"]:
        worker(sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5]))
    else:
        main()
