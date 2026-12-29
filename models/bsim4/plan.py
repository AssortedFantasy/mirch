"""Check mixed-revision transient plans and time comparable fresh solves."""

import argparse
import json
import os
from pathlib import Path
import resource
import statistics
import subprocess
import tempfile
import time


def chain():
    """One connected chain, repeated cards, body resistance on alternating stages."""
    rows = ["Vdd vdd 0 1.2", "Vin y0 0 pulse(0 1.2 50p 25p 25p 250p 1n)"]
    for k, rev in enumerate(["4.5", "4.6.5", "4.7", "4.8.3"]):
        for polarity, vt, u in [("n", "0.45", "0.05"), ("p", "-0.45", "0.025")]:
            rows.append(f".model {polarity}{k} {polarity}mos (level=54 version={rev} "
                        f"vth0={vt} u0={u} rbodymod={k % 2})")
    for j in range(1, 13):
        rows += [f"Mn{j} y{j} y{j-1} 0 0 n{j%4} w=1u l=180n",
                 f"Mp{j} y{j} y{j-1} vdd vdd p{j%4} w=2u l=180n",
                 f"C{j} y{j} 0 {1+j%3}f"]
    rows += [".tran to=700p maxstep=8p rtol=1e-3 atol=1e-5",
             ".measure first v(y2) rise=1 level=0.6",
             ".measure last v(y2) fall=1 level=0.6",
             ".measure supply i(Vdd) integral"]
    rows.extend(f".measure final{j} v(y{j}) at=700p" for j in range(1, 13))
    return "\n".join([*rows, ".end", ""])


def tier(count):
    rows = ["Vdd d 0 1.2", "Vg g 0 pulse(0.5 1.1 20p 15p 15p 40p 250p)",
            ".model n nmos (level=54 version=4.8.3 vth0=0.45 u0=0.05)"]
    rows.extend(f"Mn{j} d g 0 0 n w=1u l=180n" for j in range(1, count+1))
    rows += [".tran to=120p maxstep=10p rtol=1e-3 atol=1e-5",
             ".measure supply i(Vdd) integral", ".measure drain i(Vdd) at=65p"]
    return "\n".join([*rows, ".end", ""])


def comparable(line):
    row = json.loads(line)
    if row.get("status") != "ok":
        raise ValueError(f"unsuccessful simulation {row}")
    for key in ("seconds", "simulated_per_second"):
        row["stats"].pop(key, None)
    return row


def restrict(cpus):
    if not hasattr(os, "sched_getaffinity"):
        return None
    allowed = sorted(os.sched_getaffinity(0))[:cpus]
    return lambda: os.sched_setaffinity(0, allowed)


def physical(line):
    row = comparable(line)
    row.pop("case")
    row["stats"].pop("elaboration", None)
    return row


def check(engine, deck):
    edits = ["", "Vdd.dc=1.15", "Mn1.w=1.1u", ""]
    commands = "".join(f'{i} "{deck if i == 0 else "-"}" {edit}\n' for i, edit in enumerate(edits))
    # On Linux one allowed CPU forces serial setup and evaluation on the
    # independent fresh solves. Check both sides of every worker threshold
    # with the caller's allowed CPUs and a narrow two-CPU mask.
    for count in (None, 15, 16, 1023, 1024):
        deck.write_text(chain() if count is None else tier(count))
        expected = []
        for edit in edits:
            fresh = subprocess.check_output([engine, "--generic", deck, *edit.split()],
                                            text=True, timeout=15, preexec_fn=restrict(1))
            expected.append(physical(fresh))
        for pin in (None, restrict(2)) if hasattr(os, "sched_getaffinity") else (None,):
            # Ask for three lanes on two CPUs. The explicit setting
            # bypasses the small-plan probe but still respects affinity.
            env = dict(os.environ, MIRCH_THREADS="3") if pin else None
            output = subprocess.check_output([engine, "--generic", "--batch", "--reuse"],
                                             text=True, input=commands, timeout=30, preexec_fn=pin,
                                             env=env)
            for edit, want, line in zip(edits, expected, output.splitlines(), strict=True):
                actual = physical(line)
                if actual != want:
                    raise ValueError(f"plan mismatch on {engine} count={count} {edit}\n"
                                     f"expected {want}\nactual {actual}")


def cpu():
    r = resource.getrusage(resource.RUSAGE_CHILDREN)
    return r.ru_utime + r.ru_stime


def timing(engines, deck, repetitions):
    baseline = None
    wall, work = ({e: [] for e in engines} for _ in range(2))
    for i in range(repetitions):
        for engine in engines if i % 2 == 0 else engines[::-1]:
            used = cpu()
            start = time.perf_counter()
            row = comparable(subprocess.check_output([engine, "--generic", deck],
                                                     text=True, timeout=300))
            wall[engine].append(time.perf_counter()-start)
            work[engine].append(cpu()-used)
            if baseline is None:
                baseline = row
            elif baseline != row:
                raise ValueError(f"{engine} {deck} diverged\n{baseline}\n{row}")
    for engine in engines:
        print(json.dumps(dict(binary=str(engine), deck=str(deck), wall_seconds=wall[engine],
                              cpu_seconds=work[engine], median_wall=statistics.median(wall[engine]),
                              median_cpu=statistics.median(work[engine]), stats=baseline["stats"])),
              flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mirch", nargs="+", type=Path)
    parser.add_argument("--deck", type=Path, action="append", default=[])
    parser.add_argument("--repetitions", type=int, default=5)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        for engine in args.mirch:
            check(engine, Path(tmp) / "mixed.cir")
        for deck in args.deck:
            timing(args.mirch, deck, args.repetitions)
