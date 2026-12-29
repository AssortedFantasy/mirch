"""Optional ASAP7 SDIRK2 launch through a short but finite supply contact."""
import argparse
import json
from pathlib import Path
import subprocess
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from tests.linear.adders import cell


def launch(args, contact):
    process = args.process.resolve()
    lines = [f'.lib "{process}/process.lib" tt', "Vbat raw 0 .7", contact, "Vreturn ref 0 0",
             *cell("28t_out")]
    for i in range(8):
        lines += [f"Va{i} a{i} 0 .7", f"Vb{i} b{i} 0 0"]
    lines.append("Vcarry c0 0 pulse(0 .7 20p 10p 10p 200p 500p)")
    for i in range(8):
        lines += [f"Xb{i} a{i} b{i} c{i} s{i} c{i+1} rail ref bit", f"Cs{i} s{i} 0 1f"]
    lines += [".tran to=20.1p maxstep=1p maxsteps=800 method=sdirk2 rtol=2e-6 atol=2e-9",
              ".measure input v(c0) at=20.1p", ".measure sum v(s0) at=20.1p",
              ".measure near v(c1) at=20.1p", ".measure rail v(rail) at=20.1p",
              ".measure total i(Vbat) integral", ".end", ""]
    proc = subprocess.run([args.mirch, "--osdi", process / "process.osdi", "--generic", "-"],
                          input="\n".join(lines), capture_output=True, text=True, timeout=20)
    if proc.returncode:
        raise AssertionError((contact, proc.stderr, proc.stdout))
    row = json.loads(proc.stdout)
    result = {name: item["value"] for name, item in row["results"].items()}
    # At 1% into the linear ramp, the first bit still has 1 + 0 + 0.
    assert abs(result["input"] - .007) < 1e-12, result
    assert result["sum"] > .69 and abs(result["near"]) < .01, result
    return result


def regeneration(args):
    from tests.bdf.compact import comparator

    process = args.process.resolve()
    results = []
    for swap in (False, True):
        deck = (f'.lib "{process}/process.lib" tt\n.temp 25\nVdd vdd 0 .7\n'
                + comparator(swap, small_signal=1e-6) + ".end\n")
        proc = subprocess.run([args.mirch, "--osdi", process / "process.osdi", "--generic", "-",
                               "tran.method=sdirk2", "tran.rtol=1e-7", "tran.atol=1e-10"],
                              input=deck, capture_output=True, text=True, timeout=120)
        if proc.returncode:
            raise AssertionError((swap, proc.stderr, proc.stdout))
        values = {k: v["value"] for k, v in json.loads(proc.stdout)["results"].items()}
        late = values["high"] - values["low"]
        assert 0 < values["early"] < late < .14 and values["charge"] < 0, values
        results.append(late)
    # The low side swaps with the input. A sign error or an accumulated
    # asymmetric contact bias would survive this comparison.
    assert abs(results[0]-results[1]) < 1e-6, results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("process", type=Path)
    parser.add_argument("--mirch", type=Path, default=Path("out/mirch"))
    parser.add_argument("--regeneration", action="store_true",
                        help="also resolve a 1 µV comparator in both orientations at 1e-7 / 1e-10")
    args = parser.parse_args()
    if args.regeneration:
        regeneration(args)
    ideal = launch(args, "Vfeed raw rail 0")
    for nodes in ("raw rail", "rail raw"):
        # The charge returned to the source raises the rail by ~1.7 nV.
        # Check that the contact survives, and that changing its orientation
        # cannot alter any physical voltage or flip the measured charge.
        sensed = launch(args, f"Rfeed {nodes} 100u")
        assert 0 < sensed["rail"] - ideal["rail"] < 1e-8, sensed
        assert ideal["total"] > 0 and abs(sensed["total"]/ideal["total"] - 1) < 1e-3, sensed
        for name in ("sum", "near"):
            assert abs(sensed[name] - ideal[name]) < 2e-8, sensed


if __name__ == "__main__":
    main()
