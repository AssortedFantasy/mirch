"""Check the unmodified IHP wrapper's selected diffusion geometry and signed currents."""

import argparse
import json
import math
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory

from build import EXTRA_FILES, FILES, MODULES, checked
from check import ngspice


# Independent hand counts of source and drain stripes for W=1.2 um,
# 0.34 um outside contacts and 0.38 um shared contacts. Areas in um^2,
# perimeters in um. The last case supplies the extracted values directly.
CASES = [
    ("ng=1", 77, (.408, .408, 3.08, 3.08)),
    ("ng=2", 90, (.408, .228, 3.76, 1.96)),
    ("ng=3", 77, (.288, .288, 3.04, 3.04)),
    ("ng=4", 90, (.318, .228, 3.92, 2.72)),
    ("ng=2 as=.5p ad=.25p ps=4u pd=2u", 104, (.5, .25, 4, 2)),
    ("", 77, (.408, .408, 3.08, 3.08)),
]
PAIR = """Vg g 0 1
V1 d1 0 1 ac 1
V2 d2 0 1 ac 1
XA d1 g 0 0 sg13_lv_nmos w=1.2u l=.35u {edit}
XB d2 g 0 0 sg13_lv_nmos w=1.2u l=.35u
"""
DC = ".op\n.measure a i(V1)\n.measure b i(V2)\n"
AC = ".ac freq=1G\n.measure a i(V1) imag\n.measure b i(V2) imag\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mirch", type=Path)
    parser.add_argument("tech", type=Path, help="IHP ihp-sg13g2/libs.tech directory")
    parser.add_argument("modules", type=Path)
    parser.add_argument("ngspice", type=Path)
    args = parser.parse_args()
    args.ngspice = args.ngspice.resolve()
    with TemporaryDirectory() as tmp:
        root = Path(tmp)
        for name, digest in (FILES | EXTRA_FILES).items():
            (root / name).write_bytes(checked(args.tech / "ngspice/models" / name, digest))
        command = [args.mirch.resolve()]
        for name, digest in MODULES.items():
            (root / name).write_bytes(checked(args.modules / name, digest))
            command += ["--osdi", "./" + name]

        def run(*opts, text=None):
            proc = subprocess.run([*command, *opts], input=text, capture_output=True,
                                  cwd=root, text=True, timeout=30)
            if proc.returncode:
                raise ValueError(f"{opts} {proc.stderr[:800]} {proc.stdout[:800]}")
            return [json.loads(line) for line in proc.stdout.splitlines()]

        def sweep(corner, edits, probes):
            deck = f".lib cornerMOSlv.lib mos_{corner}\n" + PAIR.format(edit="") + probes
            (root / "pair.cir").write_text(deck)
            text = "".join(f"c{i} {'pair.cir' if not i else '-'} {edit}\n"
                           for i, edit in enumerate(edits))
            rows = run("--batch", "--reuse", text=text)
            currents = []
            for edit, row in zip(edits, rows, strict=True):
                fresh, = run("pair.cir", *edit.split())
                if row["results"] != fresh["results"] or row["status"] != "ok":
                    raise ValueError(f"stale {corner} binding for {edit}: {row}")
                currents.append(tuple(row["results"][k]["value"] for k in ("a", "b")))
            if currents[0] != currents[-1]:
                raise ValueError(f"{corner} undo failed: {currents}")
            return currents

        edits = [" ".join("XA." + field for field in case.split()) for case, _, _ in CASES]
        pairs = sweep("tt", edits, DC)
        ac = sweep("tt", edits, AC)
        errors = []
        for (fields, line, geometry), edit, (a, b), (ai, bi) in zip(CASES, edits, pairs, ac, strict=True):
            inspection, = run("--inspect", "pair.cir", *edit.split())
            device, = [item for item in inspection["devices"] if item["name"] == "XA.Nsg13_lv_nmos"]
            if (not device["origin"].endswith(f"sg13g2_moslv_mod.lib:{line} in XA")
                    or device["pins"] != ["d1", "g", "0", "0"] or device["module"] != "psp103va"):
                raise ValueError(f"wrong device or branch for {edit}: {device}")
            for key, scale, expected in zip(("as", "ad", "ps", "pd"), (1e12, 1e12, 1e6, 1e6),
                                            geometry, strict=True):
                value = scale * device["parameters"][key]
                if not math.isclose(value, expected, rel_tol=1e-13):
                    raise ValueError(f"{edit} {key} got {value}, expected {expected}")
            if b != pairs[0][1] or bi != ac[0][1]:
                raise ValueError(f"sibling changed for {edit}")
            text = PAIR.format(edit=fields) + ".option reltol=1e-9 abstol=1e-15 vntol=1e-11"
            log = ngspice(args, root, "tt", text, "op\nprint i(v1)\nac lin 1 1e9 1e9\nprint i(v1)")
            dc_ref, ac_ref = re.findall(r"^i\(v1\) = (\S+)$", log, re.M)
            for value, ref in ((a, float(dc_ref)), (ai, float(ac_ref.split(",")[1]))):
                errors.append(abs(value - ref))
                if not math.isclose(value, ref, rel_tol=1e-8, abs_tol=1e-15):
                    raise ValueError(f"{edit} got {value} A, ngspice {ref} A")

        # The extracted and default junctions can look identical at DC.
        if abs(ac[1][0] - ac[4][0]) < 1e-8:
            raise ValueError("extracted junctions lost their AC signature")
        samples = sweep("tt_stat", ["--seed 1", "--seed 2", "--seed 1"], DC)
        if any(a != b for a, b in samples) or samples[0] == samples[1]:
            raise ValueError(f"expected shared process variation and distinct seeds: {samples}")
        print(json.dumps(dict(tt_A=pairs, imag_A=ac, max_error_A=max(errors), tt_stat_A=samples)))


if __name__ == "__main__":
    main()
