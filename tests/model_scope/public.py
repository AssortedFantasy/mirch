"""Optional offline check of mixed libraries against strict BSIM4 imports."""

import argparse
import json
import math
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from bench.gf180 import gf180
from bench.pdk import sky130, skyfamily


def build(cache, root, sky, corners):
    # Keep the complete process adapter's global families. Include the
    # unmodified original wrappers *as well*, without instantiating them.
    lines = []
    for corner in corners:
        if sky:
            cards = skyfamily.library(cache, corner, sky130.MODELS)
            wrappers = "".join(f'.include "{cache/sky130.process_file(device, suffix)}"\n'
                               for suffix in (corner + ".corner", "mismatch.corner")
                               for device in sky130.MODELS)
        else:
            cards = gf180.library(cache, corner)
            wrappers = f'.lib "{cache}/sm141064.ngspice" fets_mm\n'
        (root/f"{corner}.inc").write_text(cards)
        lines.append(f'.lib {corner}\n.include "{corner}.inc"\n{wrappers}.endl\n')
    (root/"mixed.lib").write_text("".join(lines))


def inverter(sky, experiment):
    rail, length, wn, wp = ("1.8V", "150nm", "650nm", "1um") if sky else ("3.3V", "280nm", "1um", "2um")
    n, p = ["sky130_fd_pr__" + d for d in sky130.MODELS] if sky else ["nmos_3p3", "pmos_3p3"]
    bias = "pulse(0V, supply, 500ps, 50ps, 50ps, 2ns, 5ns)" if experiment == "switching" else "supply/2"
    geometry = "nf=1, ad=0[m^2], as=0[m^2], pd=0m, ps=0m, sa=0m, sb=0m, sd=0m, nrd=0, nrs=0"
    return f"""param supply = {rail}
net rail, input, out
power = V(rail, 0, supply)
drive = V(input, 0, {bias}, ac=1V)
pull_down = MOS(d=out, g=input, s=0, b=0, model=down.{n}, l={length}, w={wn}, {geometry})
pull_up = MOS(d=out, g=input, s=rail, b=rail, model=up.{p}, l={length}, w={wp}, {geometry})
load = C(out, 0, 5fF)
experiment switching {{
    step = tran(stop=5ns, maxstep=5ps, start=dc, temperature=300.15K)
    fall = crossings(step.v(out), falling=supply/2).first
    rise = crossings(step.v(out), rising=supply/2).first
    charge = integral(step.i(power.p))
}}
experiment dc {{
    point = op(temperature=300.15K)
    bias_current = point.i(power.p)
    output = point.v(out)
}}
experiment linear {{
    tone = ac(freq=1GHz, temperature=300.15K)
    gain = mag(tone.v(out))
    current = mag(tone.i(power.p))
}}
"""


def trial(exe, cache, root, sky, method, show):
    nominal, slow = ("tt" if sky else "typical"), "ss"
    build(cache, root, sky, (nominal, slow))
    for experiment in ("dc", "linear", "switching"):
        body = inverter(sky, experiment)
        options = ["--experiment", experiment]
        if experiment == "switching" and method != "auto":
            options.append("tran.method=" + method)
        # Read both corners before the frozen swap. Their selected files
        # have different dependencies, especially the raw SkyWater includes.
        (root/"pair.mi").write_text(f'models down from "mixed.lib" section {nominal}\n'
                                    f'models up from "mixed.lib" section {slow}\n' + body)
        jobs = f"first pair.mi\nswap - down.section={slow} up.section={nominal}\nundo -\n"
        jobs = jobs.replace("\n", " " + " ".join(options) + "\n")
        p = subprocess.run([exe, "--stream", "--reuse", "--record"], input=jobs, cwd=root,
                           text=True, capture_output=True, timeout=30)
        if p.returncode:
            raise AssertionError((cache, experiment, p.stderr))
        records = [json.loads(line) for line in p.stdout.splitlines()]
        assert [r["case"] for r in records] == ["first", "swap", "undo"]
        # Agreement alone would miss an importer that simply skipped the
        # wrapper includes. Require them in each request's captured inputs.
        required = {cache/"sm141064.ngspice"}
        if sky:
            required = {cache/sky130.process_file(device, suffix) for device in sky130.MODELS
                        for suffix in (nominal + ".corner", slow + ".corner", "mismatch.corner")}
        for record in records:
            seen = {Path(f["path"]) for f in record["record"]["inputs"]}
            assert required <= seen, required - seen
        rows = [r["results"] for r in records]
        assert len(rows) == 3 and rows[0] == rows[2] and rows[0] != rows[1], rows

        for i, (a, b) in enumerate([(nominal, slow), (slow, nominal), (nominal, nominal)]):
            # Pin each side to a separate strict file. A single namespace
            # suffices for equal corners and avoids double-importing a file.
            strict = f'models down from "{a}.inc" strict\n'
            if a != b:
                strict += f'models up from "{b}.inc" strict\n'
            (root/"control.mi").write_text(strict + (body if a != b else body.replace("up.", "down.")))

            def solve(path):
                p = subprocess.run([exe, path, *options], cwd=root, text=True, capture_output=True, timeout=30)
                if p.returncode:
                    raise AssertionError((cache, experiment, a, b, path, p.stderr))
                return json.loads(p.stdout)["results"]

            if a == b:
                (root/"nominal.mi").write_text(f'models down from "mixed.lib" section {a}\n'
                                               + body.replace("up.", "down."))
                rows[i] = solve("nominal.mi")
            reference = solve("control.mi")
            assert reference.keys() == rows[i].keys()
            for key, expected in reference.items():
                actual = rows[i][key]
                assert actual["status"] == expected["status"] == "ok", (key, actual, expected)
                assert math.isclose(actual["value"], expected["value"], rel_tol=1e-10), (key, actual, expected)
            values = {name: result["value"] for name, result in rows[i].items()}
            if experiment == "switching":
                assert 525e-12 < values["fall"] < 1e-9 and 2575e-12 < values["rise"] < 3e-9, values
                assert values["charge"] < 0, values
            elif experiment == "dc":
                assert values["bias_current"] < 0 and 0 < values["output"] < (1.8 if sky else 3.3), values
            else:
                assert values["gain"] > 0 and values["current"] > 0, values
            if show:
                print(json.dumps(dict(kit=cache.name, nmos=a, pmos=b, results=rows[i])))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("--cache", type=Path, default=ROOT/"out/process/cache")
    parser.add_argument("--method", choices=("auto", "bdf", "trap", "sdirk2"), default="auto")
    parser.add_argument("--show", action="store_true")
    args = parser.parse_args()
    for kit in ("gf180", "sky130"):
        with TemporaryDirectory() as tmp:
            trial(args.binary.resolve(), (args.cache/kit).resolve(), Path(tmp), kit == "sky130", args.method, args.show)
