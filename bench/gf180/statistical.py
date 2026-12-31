"""Replay the original GF180 statistical library and check the area law."""
import argparse
import json
from math import sqrt
from pathlib import Path
from statistics import correlation, stdev
import subprocess
from tempfile import TemporaryDirectory

from gf180 import files, require


PAIR = """Vg g 0 1.15
V1 d1 0 1
V2 d2 0 1
XA d1 g 0 0 nmos_3p3 w=1.2u l=.35u
XB d2 g 0 0 nmos_3p3 w=1.2u l=.35u
"""


def check(args, folder):
    cache = args.cache.resolve()
    files(cache)
    include = f'.include "{cache}/design.ngspice"\n'
    models = f'.lib "{cache}/sm141064.ngspice" statistical\n'
    deck = folder / "pair.cir"
    deck.write_text(include + models + PAIR + ".op\n.measure a i(V1)\n.measure b i(V2)\n")

    def stream(cases, *options):
        rows = "".join(f's{i} "{deck if not i else "-"}" --seed {seed} {edit}\n'
                       for i, (seed, edit) in enumerate(cases))
        p = subprocess.run([args.mirch, "--stream", "--reuse", "--sampling", args.sampling, *options], input=rows,
                           capture_output=True, text=True, timeout=90)
        require(p.returncode == 0, p.stderr[:2048])
        result = list(map(json.loads, p.stdout.splitlines()))
        require(len(result) == len(cases), "missing rows")
        for i, row in enumerate(result):
            require(row["case"] == f"s{i}" and row.get("status", "ok") == "ok", str(row)[:400])
        return result

    off = "sw_stat_mismatch=0"
    nominal = off + " sw_stat_global=0"
    cases = [(1, ""), (2, ""), (1, off), (2, off), (1, nominal), (2, nominal), (1, "")]
    pairs = [[row["results"][key]["value"] for key in "ab"] for row in stream(cases)]
    first, second, p1, p2, n1, n2, replay = pairs
    require(first == replay and first != second, "failed seed replay")
    require(p1[0] == p1[1] and p2[0] == p2[1] and p1 != p2, "shared process draw")
    require(n1[0] == n1[1] and n1 == n2, "disabled switches changed nominal currents")

    # Draw in the pinned fets_mm wrapper. Multiplying effective W by four
    # must halve *this same* threshold offset, including its sign.
    seeds = range(1, 257)
    inspect = stream([(n, edit) for n in seeds for edit in ("", "XA.w=5.1u XB.w=5.1u")],
                     "--inspect")
    offsets = []
    for i, row in enumerate(inspect):
        a, b = [d for d in row["devices"] if d["name"] in ("XA.m0", "XB.m0")]
        require(a["model"] == b["model"] == "nmos_3p3.8" and a["vth0"] == b["vth0"],
                f"wrong shared model at row {i}")
        pair = (a["delvto"], b["delvto"])
        if not i % 2:
            offsets.append(pair)
        else:
            require(all(abs(2*x-y) < 1e-15 for x, y in zip(pair, offsets[-1])),
                    f"wrong mismatch scaling at seed {i//2+1}")

    for (a, b), (ia, ib) in zip(offsets[:2], [first, second]):
        require((a-b)*(ia-ib) > 0, "higher NMOS threshold should reduce supply draw")
    predicted = sqrt(2)*.7071*.007148e-6 / sqrt((.35e-6-1.5e-7)*(1.2e-6+1e-7))
    observed = stdev(a-b for a, b in offsets)
    rho = correlation(*zip(*offsets))
    require(abs(observed/predicted-1) < .2 and abs(rho) < .25, "unexpected mismatch spread")
    report = dict(sampling=args.sampling, pairs_A=pairs, seeds=len(offsets), predicted_sd_V=predicted,
                  observed_sd_V=observed, correlation=rho)

    if args.ngspice:
        # Only the nominal sample is directly comparable between generators.
        reference = folder / "nominal.cir"
        reference.write_text("GF180 nominal\n" + include + ".param " + nominal + "\n" +
                             models + PAIR + """.control
set numdgt=17
set wr_singlescale
op
wrdata result i(v1) i(v2)
quit
.endc
.end
""")
        p = subprocess.run([args.ngspice.resolve(), "-n", "-b", reference.name],
                           capture_output=True, text=True, timeout=30, cwd=folder)
        require(p.returncode == 0 and (folder/"result").is_file(), p.stderr[:2048])
        _, ia, ib = map(float, (folder/"result").read_text().split())
        require(max(abs(ia-n1[0]), abs(ib-n1[1])) < 1e-12, "nominal disagreement with ngspice")
        report["ngspice_A"] = [ia, ib]
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    parser.add_argument("--mirch", type=Path, required=True)
    parser.add_argument("--ngspice", type=Path)
    parser.add_argument("--sampling", choices=("native", "ngspice47"), default="native")
    with TemporaryDirectory() as tmp:
        print(json.dumps(check(parser.parse_args(), Path(tmp)), indent=2))
