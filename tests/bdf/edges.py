"""Replay transient failures with voltage, edge and work checks. See README.md."""
import argparse
import json
import math
from pathlib import Path
import re
import subprocess
import time


HERE = Path(__file__).resolve().parent
GROUPS = {
    "core": ("bridge",),
    "bulk": ("hold", "hold-rds"),
    "fin": ("pass", "shifter", "pump", "quiet"),
    "stack": ("oai", "nor"),
    "long": ("carry", "ring"),
}

# Predicted voltages in V and absolute budgets. The original measurement
# alone can miss a broken switch, a missed pulse or an entire lost cycle.
SAMPLES = {
    "bridge": (14.24277, .001, ("out", "2.75m", 22.6602, .002), ("out", "3m", 8.63867, .001)),
    "hold": (.8911924, 50e-6, ("out", "20n", 1.90762, .001), ("out", "45n", 1.93167, .001)),
    "hold-rds": (.6412429, 50e-6, ("out", "20n", 1.57278, .001), ("out", "45n", 1.58930, .001)),
    "pass": (.00298235, 20e-6, ("out", "10p", .79909, .001), ("n5", "140p", .78229, .001)),
    "shifter": (.710145, .0002, ("out", "120p", .949997, .0001), ("outb", "320p", -.13911, .001)),
    "oai": (.001144, .0001, ("out", "3n", 3.29987, .002), ("out", "13n", .02613, .002)),
    "pump": (.557529, .0001, ("out", "100p", .24520, .0002), ("out", "300p", .35917, .0002)),
    "carry": (1.8, .0001, ("c8", "1n", 0, .0001)),
    "ring": (-.02046, .005),
    "nor": (0, 1e-6, ("out", "2.05n", .25048, .002), ("out", "8n", .000242, .0001)),
    "quiet": (12.612e-6, .1e-6, ("out", "34p", .02806, .0002)),
}
EDGES = {
    "carry": [("c8", "rise=1", 4.63730e-9), ("c8", "fall=1", 24.74620e-9)],
    "ring": [("n0", "rise=1", .78525e-9), ("n0", "rise=22", 29.14705e-9),
             ("n0", "fall=23", 29.83021e-9)],
}
# Distinct circuits. Explicit diffusion geometry changes both junction
# capacitance and current. These targets come from the modified decks.
DIFFUSION = {
    "oai": (.00119323, 2e-6, ("out", "3n", 3.299861, 1e-4), ("out", "13n", .027557, .0001)),
    "nor": (0, 1e-6, ("out", "2.05n", .25063, .0005), ("out", "8n", .0002487, 2e-6)),
}


def with_diffusion(path):
    def add(match):
        w, length = float(match[2]), .1  # micrometres
        a, p = w*length, 2*(w+length)
        return match[1] + f" as={a:g}p ad={a:g}p ps={p:g}u pd={p:g}u"
    return re.sub(r"^(M.* w=([\d.]+)u .*)$", add, path.read_text(), flags=re.M)


def replay(name, mirch, *, timeout=60, show=False, diffusion=False, tight=False, trap=False):
    path = HERE/"edges"/(name+".cir")
    cmd = [mirch, "run", "-" if diffusion else path, "--json"]
    if name in GROUPS["fin"]:
        cmd.extend(["--osdi", HERE.parents[1]/"out/process/asap7-corners/process.osdi"])
    expected, tolerance, *samples = (DIFFUSION if diffusion else SAMPLES)[name]
    checks = {"vo" if name == "bridge" else "vf": ("V", expected, tolerance)}
    for j, (node, at, target, budget) in enumerate(samples):
        cmd.extend(["--ask", f"sample{j} v({node}) at={at}"])
        checks[f"sample{j}"] = ("V", target, budget)
    for j, (node, direction, target) in enumerate(EDGES.get(name, [])):
        cmd.extend(["--ask", f"edge{j} v({node}) {direction} level=.9"])
        checks[f"edge{j}"] = ("s", target, 5e-12)
    if name == "ring":
        cmd.extend(["--ask", "up v(n0) rise=23 level=.9", "--ask", "down v(n0) fall=24 level=.9"])
    if trap:
        cmd.extend(["tran.method=trap", "--ask", "start v(out) at=37.1n",
                    "--ask", "stop v(out) at=37.2n",
                    "--ask", "area i(Chold) integral from=37.1n to=37.2n"])
    if tight:
        cmd.extend(["tran.rtol=1e-6", "tran.atol=1e-9"])
    # Limit accepted work independently of wall time on a particular host.
    cmd.append("tran.maxsteps=" + ("200000" if name == "ring" else "50000"))
    start = time.monotonic()
    proc = subprocess.run(cmd, text=True, capture_output=True, timeout=timeout,
                          input=with_diffusion(path) if diffusion else None)
    elapsed = time.monotonic() - start
    if proc.returncode < 0 or not proc.stdout:
        raise ValueError(f"exit {proc.returncode} {proc.stderr[-300:]}")
    row = json.loads(proc.stdout)
    if name in GROUPS["stack"] and not diffusion and row["status"] == "failed":
        # Failing fast is useful but does not establish a voltage. A future
        # successful solve must pass the original electrical checks below.
        error = row["error"]
        node = "@Mp0_0[body]" if name == "oai" else "@Mp2[body]"
        if (proc.returncode != 1 or row["solve"] != "failed" or row.get("results")
                or error["code"] != "E_NEWTON" or node not in error["message"]
                or "dQ/dV=-" not in error["message"]):
            raise ValueError(error)
        if show:
            print(name, "unresolved E_NEWTON", node, f"{elapsed:.3f} s", flush=True)
        return
    status = "incomplete" if name == "ring" else "ok"
    if proc.returncode != int(status != "ok") or row["status"] != status or row["solve"] != "ok":
        raise ValueError(row.get("error", row.get("results")))
    if name == "ring":
        for key in ("up", "down"):
            if row["results"][key]["status"] != "no_crossing_in_window":
                raise ValueError(f"unexpected crossing {row['results'][key]}")
    for key, (unit, target, budget) in checks.items():
        actual = row["results"][key]
        if (actual["unit"] != unit or actual["status"] != "ok" or
                not abs(actual["value"] - target) <= budget):
            raise ValueError(f"{key} got {actual}, expected {target} ± {budget} {unit}")
    if name == "bridge":
        # After 2.9 ms the rectified drive is below the capacitor voltage.
        # Both conducting paths switch off. Only the 200 Ω load discharges it.
        decay = row["results"]["vo"]["value"] * math.exp(-100e-6/(200*1e-6))
        if abs(row["results"]["sample1"]["value"] - decay) > 1e-4:
            raise ValueError(f"bridge discharge violates the 200 µs RC prediction {decay} V")
    if trap:
        values = row["results"]
        charge = 50e-15*(values["stop"]["value"] - values["start"]["value"])
        if (row["stats"]["method"] != "trap" or values["area"]["unit"] != "C"
                or not abs(charge - values["area"]["value"]) <= 1e-20
                or not 2.4e-15 < charge < 2.5e-15):
            raise ValueError(f"Chold charge mismatch, CΔV = {charge} C, got {values}")
    if show:
        stats = row["stats"]
        if diffusion:
            name += " + diffusion" + (" (tight)" if tight else "")
        print(name, stats["method"], stats["steps"], "steps", stats["rejected"], "rejected",
              f"{elapsed:.3f} s", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mirch", type=Path)
    parser.add_argument("groups", nargs="+", choices=[*GROUPS, "all"])
    parser.add_argument("--timeout", type=float, default=60)
    parser.add_argument("--show", action="store_true")
    args = parser.parse_args()
    failures = []
    for group, names in GROUPS.items():
        if group in args.groups or "all" in args.groups:
            for name in names:
                variants = [{}]
                if name == "hold-rds":
                    variants.append(dict(trap=True))
                if group == "stack":
                    variants.extend([dict(diffusion=True), dict(diffusion=True, tight=True)])
                for flags in variants:
                    try:
                        replay(name, args.mirch, timeout=args.timeout, show=args.show, **flags)
                    except (ValueError, subprocess.TimeoutExpired) as exc:
                        failures.append(f"{name}.cir {flags} {exc}")
    if failures:
        raise SystemExit("\n".join(failures))


if __name__ == "__main__":
    main()
