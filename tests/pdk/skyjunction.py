"""Opt-in raw SKY130 diode vs SI cards and checked model import."""
import argparse
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from bench.pdk.skyfamily import CORNERS, JUNCTIONS, junctions

NAMES = ["sky130_fd_pr__diode_"+d for d in JUNCTIONS]


def reference(exe, root, deck):
    sources = " ".join(f"i(v{i})" for i in range(len(NAMES)))
    control = f"""
.options gmin=1e-24 abstol=1e-21 vntol=1e-11 reltol=1e-9
.control
set numdgt=17
set wr_singlescale
op
wrdata dc {sources}
ac lin 1 1Meg 1Meg
wrdata ac {sources}
quit
.endc
.end
"""
    (root/"ref.cir").write_text(deck+control)
    for output in ("dc", "ac"):
        (root/output).unlink(missing_ok=True)
    p = subprocess.run([exe, "-b", "-n", "ref.cir"], cwd=root, text=True,
                       capture_output=True, timeout=30, check=True)
    assert "ngspice-47 done" in p.stdout and "error" not in p.stderr.lower(), p.stderr
    currents = [float(x) for x in (root/"dc").read_text().split()[1:]]
    values = [float(x) for x in (root/"ac").read_text().split()[1:]]
    assert len(currents) == len(NAMES) and len(values) == 2*len(NAMES)
    return list(zip(currents, values[::2], values[1::2]))


def check(args, root):
    def run(*words, src=None):
        p = subprocess.run([args.mirch,*words], input=src, capture_output=True,
                           text=True, timeout=45)
        assert p.returncode == 0, (words, p.stderr[-600:])
        return json.loads(p.stdout)

    design = root/"process"
    options = ("--cache", args.cache, "--json")
    lock = run("pdk", "init", "sky130", design, "--junctions", "--all-corners", *options)
    assert lock["junctions"] and run("pdk", "verify", design, *options) == lock
    pad = design/"pad.mi"
    pad.write_text('models process from "process.lib" section tt\nnet pad\n'
                   'feed = V(pad, 0, .55V)\n'
                   f'part = D(pad, 0, model=process.{NAMES[0]}, area=6[um^2], pj=10um)\n'
                   'bias = op()\ncurrent = bias.i(feed)\n')
    count = 0
    for corner in CORNERS:
        raw, si, pins = junctions(args.cache, corner)
        assert pins.items() <= lock["inputs_sha256"].items()
        for temp in (-40, 27, 125):
            def deck(lib, shape):
                lines = ["* device checks", lib, f".temp {temp}"]
                for i, name in enumerate(NAMES):
                    lines.extend([f"V{i} n{i} 0 .55 ac 1", f"D{i} n{i} 0 {name} {shape}"])
                return "\n".join(lines)+"\n"

            def test(source, *mode):
                def solve(analysis, probes):
                    text = source+analysis+"\n"
                    for i in range(len(NAMES)):
                        for label, attr in probes:
                            text += f".measure {label}{i} i(V{i}) {attr}\n"
                    return run(*mode, "-", src=text)["results"]
                dc = solve(".op", [("i","")])
                ac = solve(".ac freq=1Meg", [("g","real"), ("b","imag")])
                return [(dc[f"i{i}"]["value"], ac[f"g{i}"]["value"], ac[f"b{i}"]["value"])
                        for i in range(len(NAMES))]

            source = deck(raw, "area=6 pj=10")
            expected = test(source, "--legacy")
            actual = test(deck(si, "area=6p pj=10u"))
            refs = reference(args.ngspice.resolve(), root, source) if args.ngspice else None
            for i, name in enumerate(NAMES):
                for j, value in enumerate(actual[i]):
                    assert math.isclose(value, expected[i][j], rel_tol=1e-9), (name, corner, temp, j, value, expected[i][j])
                    if refs:
                        assert math.isclose(value, refs[i][j], rel_tol=5e-5), (name, corner, temp, j, value, refs[i][j])
                count += 1
            op = run(pad, f"process.section={corner}", f"bias.temperature={temp+273.15}K")
            assert math.isclose(op["results"]["current"]["value"], expected[0][0], rel_tol=1e-9)
    print(f"Verified {count} SKY130 junction points, DC and complex AC")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mirch", type=Path)
    parser.add_argument("cache", type=Path)
    parser.add_argument("--ngspice", type=Path)
    with tempfile.TemporaryDirectory() as tmp:
        check(parser.parse_args(), Path(tmp))
