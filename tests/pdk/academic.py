"""Offline CLI checks against all twelve independently converted academic libraries."""
import argparse
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

from roundtrip import invoke

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from bench.academic import convert


def check(exe, cache, root):
    options = ("--cache", cache, "--json")
    unexpected = root / "unexpected"
    invoke(exe, "pdk", "init", "gf180", unexpected, "--ngspice47", *options, error="ngspice47")
    assert not unexpected.exists()

    def run(dst, *edits):
        reply = invoke(exe, "run", dst / "inverter.mi", *edits, "--json")
        assert reply["status"] == "ok", (dst, edits, reply)
        return reply["results"]

    free = {}
    for source in convert.KITS:
        kit, corner = source.rsplit("-", 1) if source in convert.FREE else (source.lower(), "nom")
        dst = root / source
        make = ("pdk", "init", kit, dst, "--corner", corner, *options)
        invoke(exe, *make, error="ngspice47")
        assert not dst.exists()
        lock = invoke(exe, *make, "--ngspice47")
        library, report = convert.ngspice47(cache, source)
        assert (dst / "process.inc").read_bytes() == library.encode(), source
        assert lock["compatibility"] == "ngspice47" and lock["conversion"] == [report], source
        assert lock["kit"] == kit and lock["corner"] == corner, source
        assert lock == invoke(exe, "pdk", "verify", dst, *options)
        base = run(dst)
        loaded = run(dst, "load.value=10fF")
        for key in ("fall_delay", "rise_delay"):
            assert 0 < base[key]["value"] < loaded[key]["value"] < 2e-9, (source, key)
        assert base["high"]["value"] > .5 and abs(base["low"]["value"]) < .05, source
        if source in convert.FREE:
            free[corner] = (library, report, base, loaded)

    dst = root / "all corners"
    lock = invoke(exe, "pdk", "init", "freepdk45", dst, "--all-corners", "--corner", "ss",
                  "--ngspice47", *options)
    verify = ("pdk", "verify", dst, *options)
    assert lock == invoke(exe, *verify)
    assert lock["compatibility"] == "ngspice47" and set(lock["sections"]) == free.keys()
    assert lock["conversion"] == [free[k][1] for k in lock["sections"]]
    assert run(dst) == free["ss"][2]
    data = (dst / "process.lib").read_bytes()
    for corner, (library, _, base, loaded) in free.items():
        assert data.count(library.encode()) == 1, corner
        assert run(dst, f"process.section={corner}") == base, corner
        assert run(dst, f"process.section={corner}", "load.value=10fF") == loaded, corner
    # The bit-identical library alone must not attest to a forged conversion history.
    lock["conversion"][0]["mapping"] = "4.0"
    (dst / "process.json").write_text(json.dumps(lock))
    invoke(exe, *verify, error="E_PDK")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("solver", type=Path)
    parser.add_argument("cache", type=Path)
    args = parser.parse_args()
    with TemporaryDirectory(prefix="academic µ ") as tmp:
        check(args.solver.resolve(), args.cache.resolve(), Path(tmp))
