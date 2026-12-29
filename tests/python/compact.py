"""Compare a Python-built inverter with a fresh PDK project's checked design."""

import argparse
import hashlib
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "python"))
from mirch import Circuit


def inverter(project, section, kit):
    if kit == "asap7":
        rail, n, p = .7, "nmos_rvt", "pmos_rvt"
        down = up = dict(l="21n", nfin=3)
    elif kit == "freepdk45":
        rail, n, p = 1, "nmos_vtg", "pmos_vtg"
        down, up = dict(l="45n", w="200n"), dict(l="45n", w="400n")
    else:
        diffusion = dict(nf=1, ad=0, pd=0, ps=0, sa=0, sb=0, sd=0, nrd=0, nrs=0, **{"as": 0})
        if kit == "sky130":
            rail, n, p = 1.8, "sky130_fd_pr__nfet_01v8", "sky130_fd_pr__pfet_01v8"
            down, up = dict(l="150n", w="650n", **diffusion), dict(l="150n", w="1u", **diffusion)
        elif kit == "gf180":
            rail, n, p = 3.3, "nmos_3p3", "pmos_3p3"
            down, up = dict(l="280n", w="1u", **diffusion), dict(l="280n", w="2u", **diffusion)
        else:
            raise ValueError(f"no independent inverter for {kit}")

    library = project / ("process.lib" if section else "process.inc")
    circuit = (Circuit().temperature(25).include(library, section=section)
               .voltage("Vdd", "rail", 0, rail)
               .voltage("Vin", "input", 0, f"pulse(0 {rail} 500p 50p 50p 2n 5n)")
               .mosfet("Mn", "out", "input", 0, 0, n, **down)
               .mosfet("Mp", "out", "input", "rail", "rail", p, **up)
               .capacitor("Cload", "out", 0, "5f")
               .tran("5n", maxstep="5p")
               .measure("output_down", f"v(out) fall=1 level={rail / 2}")
               .measure("output_up", f"v(out) rise=1 level={rail / 2}")
               .measure("low", "v(out) at=2n").measure("high", "v(out) at=5n")
               .measure("charge", "i(Vdd) integral"))
    return circuit, rail


def check(project, args):
    info = json.loads((project / "process.json").read_text())
    kit = info["kit"]
    options = dict(mirch=args.mirch, record=True)
    if kit == "asap7":
        module = args.asap7_osdi
        # A library prepared without a host binary has no module pin.
        # Verify the native build against its separate manifest in that
        # case. Never override a pin supplied by the project itself.
        expected = info.get("module_sha256", args.asap7_sha256)
        if not expected:
            raise ValueError("a library-only project requires --asap7-sha256 from the native module manifest")
        if not module or hashlib.sha256(module.read_bytes()).hexdigest() != expected:
            raise ValueError("supply the matching trusted --asap7-osdi module")
        options["osdi"] = module
    checked = Circuit.from_file(project / "inverter.mi")
    with checked.study(experiment="switching", **options) as design:
        for section in info.get("sections", [None]):
            candidate, rail = inverter(project, section, kit)
            control = design.edit("process.section", section) if section else design
            with candidate.study(**options) as native:
                for ff in (5, 12, 3):
                    a = native.edit("Cload.c", f"{ff}f").ask()
                    b = control.edit("load.value", f"{ff}fF").ask()
                    key = kit, section, ff
                    assert a.value("low", "V") < .1 * rail < .9 * rail < a.value("high", "V"), key
                    assert 500e-12 < a.value("output_down", "s") < 2.5e-9 < a.value("output_up", "s") < 5e-9, key
                    assert a.value("charge", "C") < 0, key
                    for name, unit, limit in [("output_down", "s", 1e-16), ("output_up", "s", 1e-16),
                                              ("low", "V", 1e-7), ("high", "V", 1e-7), ("charge", "C", 1e-20)]:
                        x, y = a.value(name, unit), b.value(name, unit)
                        assert abs(x - y) <= limit, (key, name, x, y, unit)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("projects", type=Path, nargs="+", help="fresh pdk init directories")
    parser.add_argument("--mirch", type=Path)
    parser.add_argument("--asap7-osdi", type=Path)
    parser.add_argument("--asap7-sha256", help="trusted native module digest for a library-only project")
    args = parser.parse_args()
    for directory in args.projects:
        check(directory, args)
