"""Compare full and passive-reduced extracted buses inside a switching transistor circuit."""
from pathlib import Path
import argparse
import io
import json
import subprocess
import sys
import tempfile
import time

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT/"python"))
from mirch.spef import read_spef


def generate(n):
    lines = ['*SPEF "IEEE 1481-1998"', '*DESIGN "bus"', '*DIVIDER /', '*DELIMITER :',
             '*R_UNIT 1 OHM', '*C_UNIT 1 FF']

    def node(i, j):
        return f"drv{i}:Y" if not j else (f"rx{i}:A" if j == n else f"d{i}:{j}")

    for i, ohms in enumerate((750., 862.5)):
        lines += [f"*D_NET d{i} 144", "*CONN", f"*I drv{i}:Y O *D inv", f"*I rx{i}:A I *D inv",
                  "*CAP"]
        for j in range(1, n+1):
            lines += [f"{j} {node(i,j)} {72/n}", f"{j+n} {node(i,j)} {node(1-i,j)} {72/n}"]
        lines.append("*RES")
        for j in range(1, n+1):
            lines.append(f"{j} {node(i,j-1)} {node(i,j)} {ohms/n}")
        lines.append("*END")
    return "\n".join(lines)+"\n"


def host(network):
    link = network.stitch()
    body = """.model n nmos (level=1 vto=.35 kp=180u lambda=.02)
.model p pmos (level=1 vto=-.35 kp=90u lambda=.02)
.subckt inv A Y vdd
Mn Y A 0 0 n w=2u l=180n
Mp Y A vdd vdd p w=4u l=180n
Cg A 0 3f
Cd Y 0 1f
.ends inv
Vdd vp 0 1
V1 a 0 pulse(0 1 200p 25p 25p 1n 2n)
.param launch=170p
V2 b 0 pulse(1 0 {launch} 40p 30p 1n 2n)
Xdrv0 a d0 vp inv
Xdrv1 b d1 vp inv
Xrx0 d0 q vp inv
Xrx1 d1 r vp inv
Cq q 0 10f
Cr r 0 10f
.tran to=1n rtol=1e-6 atol=1e-9
.measure arrival v(q) rise=1 level=.5
.measure falling v(r) fall=1 level=.5
.measure sample v(q) at=615p
.measure charge i(Vdd) integral from=0 to=1n
"""
    return body+f'.measure gate v({link.nodes["rx0:A"]}) fall=1 level=.5\n'+link.deck+'.end\n'

def solve(args, folder, full, mode):
    path = folder/(mode+".cir")
    start = time.perf_counter()
    network = full if mode == "full" else full.reduce(
        args.band_hz, error_f=args.error_f, max_order=args.max_order)
    path.write_text(host(network))
    built = time.perf_counter()
    edits = " tran.rtol=2.5e-7 tran.atol=2.5e-10" if args.refine else ""
    queries = "".join(f"run{i} {path.name if not i else '-'} launch={t}p{edits}\n"
                      for i, t in enumerate(args.launch_ps))
    job = subprocess.run([args.mirch.resolve(), "--stream", "--reuse"], cwd=folder, input=queries,
                         capture_output=True, text=True, check=True, timeout=args.timeout)
    rows = []
    for t, line in zip(args.launch_ps, job.stdout.splitlines(), strict=True):
        row = json.loads(line)
        if row["status"] != "ok" or any(v["status"] != "ok" for v in row["results"].values()):
            raise RuntimeError(f"{mode} at {t} ps: {line[:600]}")
        val = {k: v["value"] for k, v in row["results"].items()}
        stats = row["stats"]
        rows.append(dict(launch_ps=t, gate_ps=val["gate"]*1e12, arrival_ps=val["arrival"]*1e12,
                         falling_ps=val["falling"]*1e12, at_615ps_V=val["sample"],
                         supply_fC=-val["charge"]*1e15, steps=stats["steps"], method=stats["method"],
                         unknowns=stats["unknowns"], elaboration=stats["elaboration"]))
    print(json.dumps(dict(mode=mode, elements=len(full.components) if mode == "full"
                          else network.report["elements"], reduction=getattr(network, "report", None),
                          deck_s=built-start, sweep_s=time.perf_counter()-built, results=rows)),
          flush=True)
    return rows


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("sections", type=int)
    cli.add_argument("--mirch", type=Path, default=ROOT/"out/mirch")
    cli.add_argument("--band-hz", type=float, default=25e9)
    cli.add_argument("--error-f", type=float, default=1e-18)
    cli.add_argument("--max-order", type=int, default=32)
    cli.add_argument("--launch-ps", type=float, nargs="+", default=[170., 230., 120., 170.])
    cli.add_argument("--refine", action="store_true", help="tighten transient tolerances by 4x")
    cli.add_argument("--timeout", type=float, default=300., help="seconds per sweep")
    cli.add_argument("--save", type=Path, help="new directory to keep the SPEF and two circuits")
    args = cli.parse_args()
    if args.sections < 2 or not all(0 < ps <= 450 for ps in args.launch_ps):
        cli.error("use at least two sections and launch in (0, 450] ps")
    with tempfile.TemporaryDirectory() as temporary:
        folder = args.save or Path(temporary)
        if args.save:
            folder.mkdir(parents=True)
        start = time.perf_counter()
        text = generate(args.sections)
        if args.save:
            (folder/"bus.spef").write_text(text)
        network = read_spef(io.StringIO(text)).extract()
        print(json.dumps(dict(sections=args.sections, setup_s=time.perf_counter()-start,
                              full=network.summary())), flush=True)
        reference = solve(args, folder, network, "full")
        reduced = solve(args, folder, network, "reduced")
    pairs = list(zip(reference, reduced, strict=True))
    timing = max(abs(r[name]-f[name])*1000 for f, r in pairs
                 for name in ("gate_ps", "arrival_ps", "falling_ps"))
    voltage = max(abs(r["at_615ps_V"]-f["at_615ps_V"]) for f, r in pairs)
    charge = max(abs(r["supply_fC"]/f["supply_fC"]-1) for f, r in pairs)
    flips = [f["launch_ps"] for f, r in pairs if (f["at_615ps_V"] >= .5) != (r["at_615ps_V"] >= .5)]
    print(json.dumps(dict(worst_timing_fs=timing, worst_sample_V=voltage,
                          worst_relative_charge=charge, changed_at_615ps=flips)))
    # These are engineering checks for this experiment. The AC residual
    # bound alone cannot guarantee any of them on a nonlinear trajectory.
    if flips or not (timing < 2 and voltage < 1e-4 and charge < 1e-5):
        raise SystemExit("replay the timing, sampled voltage or supply charge discrepancy")


if __name__ == "__main__":
    main()
