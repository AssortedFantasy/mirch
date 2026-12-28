"""Find the single destructive read in a checkerboard of ASAP7 6T cells."""
import argparse
from hashlib import sha256
import json
import math
from pathlib import Path
import resource
import subprocess
import sys
import tempfile
import time

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from bench.asap7.bank_ref import read
from bench.asap7.check import MODULE, require


ROWS = 16
RAIL = .77
KINDS = {"narrow": (1, True), "nominal": (3, False), "defect": (3, True)}
# ngspice 47 KLU, Gear, 0.05 ps ceiling. Orient each column so Q starts low.
GOLD = {
    "narrow": dict(charge=8.411924560155556e-18, sense=.22598603934038075, peak=.1773208580219627,
                   q=2.731586048310423e-7, qb=.7699988735846212),
    "nominal": dict(charge=1.1030272521761287e-16, sense=.30123717413858936, peak=.30579930825560214,
                    q=4.747742114642535e-7, qb=.7699995490886553),
    "defect": dict(charge=2.7318930088962614e-16, sense=-.06268794372619524, peak=.7699995495823885,
                   q=.7699995492278441, qb=3.803568845434667e-7),
}


def kind(col, columns):
    if col == columns-1:
        return "defect"
    return "nominal" if col % 2 else "narrow"


def deck(columns, indices, method, *, supply="common", shift=45):
    net = ['.lib "process.lib" ff', '.temp 27']
    clamps, measures = [], []
    if supply != "split":
        net += ["Vdd pad 0 .77", "Rfeed pad rail 500"] if supply == "feed" else ["Vdd rail 0 .77"]
        measures.append(".measure total i(Vdd) integral")
    net.append("Vwl wl 0 pulse(0 .77 15p 5p 5p 85p 10n)")
    if supply in ("probes", "split"):
        for name in KINDS:
            net.append(f"V{name} rail {name} 0" if supply == "probes" else f"V{name} {name} 0 .77")
            measures.append(f".measure {name} i(V{name}) integral")
    for col in indices:
        group = kind(col, columns)
        fins, shifted = KINDS[group]
        rail = group if supply in ("probes", "split") else "rail"
        for row in range(ROWS):
            key = f"{col}x{row}"
            high, low = "lr" if (row+col) % 2 == 0 else "rl"
            selected = row == ROWS-1
            gate = "wl" if selected else "0"
            for side, other in (("l", "r"), ("r", "l")):
                node, feedback = side+key, other+key
                line = "b"+node
                delta = f" delvto=-{shift}m" if selected and shifted and side == high else ""
                net += [f"Mp{node} {node} {feedback} {rail} {rail} pmos_rvt l=21n nfin=1{delta}",
                        f"Mn{node} {node} {feedback} 0 0 nmos_rvt l=21n nfin=1{delta}",
                        f"Ma{node} {line} {gate} {node} 0 nmos_rvt l=21n nfin={fins}",
                        f"C{line} {line} 0 .75f"]
                if row:
                    net.append(f"R{line} {line} b{side}{col}x{row-1} 5.333333333333333")
                clamps += [f"v({node})={RAIL if side == high else 0}", f"v({line})=.77"]
                measures.append(f".measure {node} v({node}) at=165p")
            diff = f"v({high}{key},{low}{key})"
            if selected:
                measures += [f".measure before{col} {diff} at=14p",
                             f".measure peak{col} v({low}{key}) max from=15p",
                             f".measure sense{col} v(b{high}{col}x0,b{low}{col}x0) at=105p"]
            else:
                measures.append(f".measure idle{key} {diff} min")
    tran = ".tran to=165p init=prebias maxstep=1p rtol=.001"
    if method != "auto":
        tran += f" method={method}"
    return "\n".join([*net, tran, ".prebias " + " ".join(clamps) + " current_ramp=5p",
                      *measures, ".end", ""])


def result(row, name, unit="V"):
    item = row["results"][name]
    require(item["status"] == "ok" and item["unit"] == unit and math.isfinite(item["value"]),
            f"bad measurement {name}: {item}")
    return item["value"]


def column(row, col, columns):
    """Return all the storage observations, with the expected high side first."""
    cells = []
    for i in range(ROWS):
        key = f"{col}x{i}"
        l, r = result(row, "l"+key), result(row, "r"+key)
        one, zero = (r, l) if (col+i) % 2 else (l, r)
        selected = i == ROWS-1
        margin = result(row, f"before{col}" if selected else "idle"+key)
        require(margin >= .9*RAIL, f"row {i} column {col} initial/idle margin {margin} V")
        flip = selected and col == columns-1
        high, low = (zero, one) if flip else (one, zero)
        require(abs(high-RAIL) < .01 and abs(low) < .01,
                f"row {i} column {col} expected {'flip' if flip else 'retention'}, L={l}, R={r} V")
        cells.extend([one, zero, margin])
    sample = dict(peak=result(row, f"peak{col}"), sense=result(row, f"sense{col}"), q=zero, qb=one)
    return sample, cells


V_LIMIT = .5e-3
Q_LIMIT = .5e-18


def simulate(args, folder, text, *, profile=False):
    path = folder / "bank.cir"
    path.write_text(text)
    cmd = [args.mirch, "--osdi", args.process / "process.osdi"]
    if profile:
        cmd += ["--generic", "--profile"]
    cmd.append(path)
    proc = subprocess.run(cmd, text=True, capture_output=True, timeout=300)
    require(not proc.returncode, f"Mirch exit {proc.returncode}: {(proc.stderr or proc.stdout)[:500]}")
    row = json.loads(proc.stdout)
    require(row["solve"] == row["status"] == "ok", f"incomplete solve: {row.get('error')}")
    return row


def solve(args, folder, indices, report):
    text = deck(args.columns, indices, args.method)
    row = simulate(args, folder, text, profile=args.profile)
    report["solved"] += 1
    stats = row["stats"]
    expected = len(indices)*ROWS*(6*4+4) + 4
    require(stats["original_unknowns"] == expected, f"expected {expected} unknowns, got {stats['original_unknowns']}")
    require(len(stats["prebias"]["clamps"]) == 4*ROWS*len(indices), "missing prebias clamps")
    if args.method != "auto":
        require(stats["method"] == args.method, f"unexpected integrator {stats['method']}")
    keys = ("method", "steps", "rejected", "newton", "factors", "factor_columns", "seconds",
            "original_unknowns", "unknowns", "profile", "worst_backward_error")
    if args.profile:
        require(stats["profile"]["device_evaluations"] > 0, "no device evaluations in requested profile")
    report["solves"].append(dict(deck_sha256=sha256(text.encode()).hexdigest(),
                                 **{k: stats[k] for k in keys if k in stats}))
    return {i: column(row, i, args.columns) for i in indices}, -result(row, "total", "C")


def run(args, folder, refs, report, reduced):
    start = time.perf_counter()
    n = args.columns
    counts = {"narrow": n//2, "nominal": (n-1)//2, "defect": 1}
    if reduced:
        # Ideal source voltages isolate columns. Keep all sixteen rows and
        # weight only extensive observables, never voltages or device sizes.
        data, charge = {}, 0.
        for i in (0, 1, n-1):
            single, delivered = solve(args, folder, [i], report)
            group = kind(i, n)
            require(abs(delivered-refs[group]["charge"]) <= Q_LIMIT,
                    f"{group} representative delivered {delivered} C")
            data[i] = single[i]
            charge += counts[group]*delivered
    else:
        data, charge = solve(args, folder, range(n), report)
    error = 0.
    for i, (sample, _) in data.items():
        ref = refs[kind(i, n)]
        for key, value in sample.items():
            delta = abs(value-ref[key])
            require(delta <= V_LIMIT, f"column {i} {key}={value} V, expected {ref[key]} V")
            error = max(error, delta)
    expected = sum(counts[k]*ref["charge"] for k, ref in refs.items())
    require(abs(charge-expected) <= n*Q_LIMIT, f"bank delivered {charge} C, expected {expected} C")
    report["representatives" if reduced else "full"] = dict(
        seconds=time.perf_counter()-start, charge_C=charge, charge_error_C=abs(charge-expected),
        max_error_V=error, samples_V={kind(i, n): data[i][0] for i in (0, 1, n-1)},
        min_idle_V=min(min(cells[2:-3:3]) for _, cells in data.values()),
        flipped=[i for i, (sample, _) in data.items() if sample["q"] > sample["qb"]])
    return {i: (*cells, *sample.values()) for i, (sample, cells) in data.items()}


def references(args):
    refs = {}
    for group, (fins, shifted) in KINDS.items():
        coarse, fine = [read(args.ngspice, args.process, fins, shifted, step) for step in (.1, .05)]
        for key, value in fine.items():
            tol = (Q_LIMIT if key == "charge" else V_LIMIT)/5
            require(abs(coarse[key]-value) <= tol and abs(GOLD[group][key]-value) <= tol,
                    f"ngspice {group} {key} drift: coarse={coarse[key]} fine={value} saved={GOLD[group][key]}")
        refs[group] = fine
    return refs


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mirch", type=Path, default=ROOT / "out/mirch")
    parser.add_argument("--process", type=Path, default=ROOT / "out/process/asap7-corners")
    parser.add_argument("--columns", type=int, default=24, help="at least 3, use 224 for 100k unknowns")
    parser.add_argument("--mode", choices=("full", "representatives", "both"), default="full")
    parser.add_argument("--method", choices=("bdf", "auto"), default="bdf")
    parser.add_argument("--ngspice", type=Path, help="refresh three columns at two resolutions")
    parser.add_argument("--profile", action="store_true", help="collect the solver time breakdown")
    parser.add_argument("--json", action="store_true")
    args = parser.parse_args()
    if args.columns < 3:
        parser.error("need at least three columns for the two controls and one weakened cell")
    args.process = args.process.resolve()
    if args.ngspice:
        args.ngspice = args.ngspice.resolve()
    full = args.mode != "representatives"
    reduced = args.mode != "full"
    report = dict(columns=args.columns, rows=ROWS, requested=int(full)+3*reduced,
                  solved=0, verified=False, errors=[], solves=[], reference_seconds=0.)
    start = time.perf_counter()
    try:
        module = args.process / "process.osdi"
        require(sha256(module.read_bytes()).hexdigest() == MODULE, "expected pinned CMG 107 module")
        library = args.process / "process.lib"
        report["library_sha256"] = sha256(library.read_bytes()).hexdigest()
        if args.ngspice:
            then = time.perf_counter()
            try:
                refs = references(args)
            finally:
                report["reference_seconds"] = time.perf_counter()-then
        else:
            refs = GOLD
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            (folder / "process.lib").symlink_to(library)
            if full:
                values = run(args, folder, refs, report, False)
            if reduced:
                predicted = run(args, folder, refs, report, True)
            if full and reduced:
                by_kind = {kind(i, args.columns): row for i, row in predicted.items()}
                diff = max(abs(x-y) for i, row in values.items()
                           for x, y in zip(row, by_kind[kind(i, args.columns)], strict=True))
                delta = abs(report["full"]["charge_C"]-report["representatives"]["charge_C"])
                report.update(reconstruction_error_V=diff, reconstruction_error_C=delta)
                require(diff <= V_LIMIT and delta <= args.columns*Q_LIMIT,
                        f"representative replay differs by {diff} V, {delta} C")
        report["verified"] = report["solved"] == report["requested"]
    except (OSError, ValueError, KeyError, IndexError, TypeError, subprocess.SubprocessError) as exc:
        report["errors"].append(str(exc))
    report["seconds"] = time.perf_counter()-start-report["reference_seconds"]
    report["peak_child_KiB"] = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
    if args.json:
        print(json.dumps(report, allow_nan=False))
    else:
        print(f"{ROWS} × {args.columns} cells, {report['solved']}/{report['requested']} solved")
        for mode in ("full", "representatives"):
            if mode in report:
                r = report[mode]
                print(f"{mode} in {r['seconds']:.3f} s, flipped columns {r['flipped']}, "
                      f"max error {r['max_error_V']*1e6:.3f} µV, delivered {r['charge_C']*1e15:.6g} fC")
        if args.profile:
            for solve in report["solves"]:
                p = solve["profile"]
                print(f"{solve['original_unknowns']} unknowns, devices {p['device_seconds']:.3f} s, "
                      f"linear {p['linear_seconds']:.3f} s, startup {p['initial_seconds']:.3f} s, "
                      f"other {p['other_seconds']:.3f} s")
        for error in report["errors"]:
            print(error, file=sys.stderr)
    return int(not report["verified"])


if __name__ == "__main__":
    sys.exit(main())
