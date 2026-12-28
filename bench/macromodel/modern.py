"""Compare transimpedance and DC offsets with two unmodified TI op-amp models."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from bench.macromodel.run import launch
from bench.refpaths import examples_directory, ngspice_executable


# Verify the original bytes, including line endings, before sourcing either file.
PARTS = {
    "TLV9002.lib": ("8d482d075395aa6d995354f6289f819120ba66126c88c23fb1113b8c14a81b18", 2.5),
    "OPA1611.LIB": ("b6bcad844e31ec3cb838285748a542336fdf2e54ba90ad411d4253b9ca1c234b", 5),
}
DC = {"out": "v(out)", "inv": "v(inv)", "pos": "i(vp)", "neg": "i(vn)"}
AC = {"real": "v(out) real", "imag": "v(out) imag"}
LIMIT = {"out": 1e-5, "inv": 1e-5, "pos": 1e-8, "neg": 1e-8, "real": 1., "imag": 1.}


def jobs(filename, rail):
    for current, temp in [(1, 27), (-1, 27), (1, -40), (1, 85)]:
        circuit = f"""* Photodiode transimpedance amplifier
Vp vp 0 {rail}
Vn vn 0 -{rail}
Ipd 0 inv {current}u
Rf inv out 100k
Xop 0 inv vp vn out {Path(filename).stem}
.include {filename}
.temp {temp}
"""
        yield f"{current}uA-{temp}C", circuit, None
        if current == 1 and temp == 27:
            driven = circuit.replace("inv 1u", "inv 1u ac 1")
            yield "100kHz", driven, 100000
            for cap in (1, 4.7):
                yield f"1MHz-{cap}pF", driven + f"Cpd inv 0 15p\nCf inv out {cap}p\n", 1000000


def reference(ng, cwd, cards, freq, gmin):
    # Read the deck only after setting the compatibility mode from ngspice's
    # optran example. Keep both the runner and the HOME directory private.
    (cwd / "part.cir").write_text(cards + f".option klu gmin={gmin} reltol=1e-8 "
                                "abstol=1e-15 vntol=1e-10\n.end\n")
    op = f"ac lin 1 {freq} {freq}" if freq else "op"
    probes = ["v(out)"] if freq else list(DC.values())
    (cwd / "read.cir").write_text(f"""* AC/DC comparison
.control
set ngbehavior=ltpsa
set numdgt=17
source part.cir
{op}
print {' '.join(probes)}
quit
.endc
.end
""")
    p = launch([ng, "-n", "-b", "read.cir"], cwd)
    log = p.stderr + p.stdout
    if ("Using KLU as Direct Linear Solver" not in log or
            re.search(r"(?im)^\s*(error|warning|fatal)|simulation aborted", log)):
        raise ValueError(f"ngspice failure {p.stderr[:240]} {p.stdout[-240:]}")
    rows = re.findall(r"^(\S+) = (\S+)$", p.stdout, re.M)
    if [k for k, v in rows] != probes:
        raise ValueError(f"unexpected probes {rows}")
    values = rows[0][1].split(",") if freq else [v for k, v in rows]
    return dict(zip(AC if freq else DC, map(float, values), strict=True))


def candidate(mirch, cwd, cards, freq):
    probes = AC if freq else DC
    analysis = f".ac freq={freq}" if freq else ".op"
    measures = "".join(f".measure {key} {probe}\n" for key, probe in probes.items())
    (cwd / "job.cir").write_text(cards + analysis + "\n" + measures + ".end\n")
    p = launch([mirch, "--legacy", "job.cir"], cwd)
    result = json.loads(p.stdout)
    if p.stderr or result["solve"] != "ok" or result["status"] != "ok":
        raise ValueError(p.stderr or p.stdout[:240])
    values = {}
    for key, m in result["results"].items():
        unit = "A" if key in ("pos", "neg") else "V"
        if m["unit"] != unit or m["status"] != "ok":
            raise ValueError(f"invalid {key} measurement {m}")
        values[key] = m["value"]
    if values.keys() != probes.keys():
        raise ValueError(f"unexpected measurements {values}")
    return values


def compare(a, b, fraction):
    for key, actual in a.items():
        error = abs(actual - b[key])
        if not math.isfinite(error) or error > LIMIT[key]*fraction:
            raise ValueError(f"{key}={actual}, expected {b[key]} within {LIMIT[key]*fraction:g}")


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--models", type=Path, default=examples_directory() / "optran/models")
    cli.add_argument("--ngspice", type=Path)
    cli.add_argument("--mirch", type=Path, default=Path("out/mirch"))
    cli.add_argument("--reference-only", action="store_true")
    cli.add_argument("--report", type=Path)
    args = cli.parse_args()
    ng = ngspice_executable(cli, args.ngspice)
    mirch = args.mirch.resolve()
    report = {"cases": {}, "absolute_limits": LIMIT}
    failed = False
    for filename, (digest, rail) in PARTS.items():
        path = args.models / filename
        if not path.is_file() or hashlib.sha256(data := path.read_bytes()).hexdigest() != digest:
            cli.error(f"expected {path} with SHA-256 {digest}. See bench/macromodel/README.md")
        for label, cards, freq in jobs(filename, rail):
            name = f"{filename}-{label}"
            row = report["cases"][name] = {}
            try:
                with tempfile.TemporaryDirectory() as tmp:
                    cwd = Path(tmp)
                    (cwd / filename).write_bytes(data)
                    row["coarse"] = reference(ng, cwd, cards, freq, "1e-14")
                    row["fine"] = reference(ng, cwd, cards, freq, "1e-16")
                    compare(row["coarse"], row["fine"], .2)
                    if not args.reference_only:
                        row["mirch"] = candidate(mirch, cwd, cards, freq)
                        compare(row["mirch"], row["fine"], 1)
            except (OSError, ValueError, TypeError, KeyError, subprocess.TimeoutExpired) as exc:
                row["error"] = str(exc)
                failed = True
                print(name, exc, file=sys.stderr)
    if args.report:
        args.report.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    return int(failed)


if __name__ == "__main__":
    sys.exit(main())
