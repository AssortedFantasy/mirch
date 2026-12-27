"""Scale a robust SRAM read proof with completely unknown neighbors."""
import argparse
import hashlib
import json
from pathlib import Path
import resource
import subprocess
import sys
import tempfile
import time

ROOT = Path(__file__).resolve().parents[2]
PROVER = ROOT / "lab" / "charge" / "prove.py"


def generate(path, rows):
    # Row 0 shares both bitlines with every other cell. The other access
    # gates are held at ground. Even noncomplementary initial pairs are legal.
    args = ["--at-most", ".182", "--box", "--cap-tol", ".3",
            "--kp-tol", ".15", "--vto-tol", ".02", "--details"]
    initial = {"q":"0:.05", "qb":".95:1", "bl":"0:1", "blb":".95:1"}
    with path.open("w") as out:
        out.write((ROOT / "tests" / "charge" / "read.cir").read_text())
        for i in range(1,rows):
            out.write(f"""Mpd{i} q{i} qb{i} 0 0 n w=4u l=1u
Mpu{i} q{i} qb{i} rail rail p w=1u l=1u
Mnd{i} qb{i} q{i} 0 0 n w=4u l=1u
Mnu{i} qb{i} q{i} rail rail p w=1u l=1u
Ma{i} bl 0 q{i} 0 n w=2u l=1u
Mab{i} blb 0 qb{i} 0 n w=2u l=1u
Cq{i} q{i} 0 2f ic={i%2}
Cqb{i} qb{i} 0 2f ic={1-i%2}
""")
            initial[f"q{i}"] = initial[f"qb{i}"] = "0:1"
    for p, limits in initial.items():
        args.extend(["--initial",f"{p}={limits}"])
    return args


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mirch",type=Path,default=Path("out/mirch"))
    parser.add_argument("--rows",type=int,default=256)
    parser.add_argument("--repeat",action="store_true",
                        help="certify any positive number of copies sharing both bitlines")
    args = parser.parse_args()
    if args.rows <= 0:
        parser.error("positive row count required")
    with tempfile.TemporaryDirectory() as temp:
        path = Path(temp)/"array.cir"
        start = time.perf_counter()
        settings = generate(path,args.rows)
        if args.repeat:
            settings.extend(["--repeat-at","bl,blb"])
        p = subprocess.run([sys.executable,PROVER,path,"q","--mirch",args.mirch,*settings],
                           capture_output=True,timeout=120,check=False)
        data = json.loads(p.stdout)
        done = time.perf_counter()
        if p.returncode or data["status"] != "proved" or not data["bound_all_times"]:
            raise RuntimeError((p.returncode, p.stderr[:1024], data.get("reason", data["status"])))
        bounds = data["box_V"]
        if (data["storage_nodes"] != 2*args.rows+2 or float(bounds["qb"][0]) < .95
                or float(bounds["q"][1]) > .182):
            raise AssertionError((args.rows,bounds["q"],bounds["qb"]))
        print(json.dumps({
            "rows_per_copy": args.rows, "storage_nodes_per_copy":data["storage_nodes"],
            "copies": data.get("copies",{}).get("count",1),
            "dimensions_for_one_copy": 12*args.rows + 2*data["storage_nodes"],
            "q_V":bounds["q"], "qb_V":bounds["qb"], "method":data["method"],
            "through_consumption_s": done-start,
            "child_peak_rss": resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,
            "input_sha256":hashlib.sha256(path.read_bytes()).hexdigest(),
            "binary_sha256":hashlib.sha256(args.mirch.read_bytes()).hexdigest(),
        }))


if __name__ == "__main__":
    main()
