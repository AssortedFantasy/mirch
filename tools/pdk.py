"""Materialize pinned process cards and an editable, checked circuit.

No solver loads Python from the deck or a PDK directory. Only the explicit
--fetch switch permits this command to download the public inputs.
"""
import argparse
from dataclasses import dataclass
import hashlib
import importlib
import json
import os
from pathlib import Path
import sys
import subprocess

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from bench.academic import convert
from tools import models
from tools.cli_errors import Parser, invalid, requested_json


@dataclass(frozen=True)
class Kit:
    module: str | convert.Compatible
    engine: str
    rail: str
    n: str
    p: str
    length: str
    nsize: str
    psize: str
    layout: str
    scope: str

    def adapter(self):
        if isinstance(self.module, convert.Compatible):
            return self.module
        return importlib.import_module("bench." + self.module)


ZERO = (", nf=1, ad=0[m^2], as=0[m^2], pd=0m, ps=0m,\n"
        "           sa=0m, sb=0m, sd=0m, nrd=0, nrs=0")
KITS = {
    "sky130": Kit("pdk.skyfamily", "BSIM4", "1.8V", "sky130_fd_pr__nfet_01v8",
                  "sky130_fd_pr__pfet_01v8", "150nm", "w=650nm", "w=1um", ZERO,
                  "SkyWater MOS. Add --junctions or --analog. Use --analog-only for a core RC example."),
    "asap7": Kit("asap7.cards", "BSIM-CMG 107 via OSDI", "700mV", "nmos_rvt",
                 "pmos_rvt", "21nm", "nfin=3", "nfin=3", "",
                 "Predictive FinFET models for research. Requires a separate CMG 107 module."),
    "sg13g2": Kit("ihp.build", "PSP103VA via OSDI", "1.2V", "sg13_lv_nmos",
                  "sg13_lv_pmos", "130nm", "w=1um", "w=2um", "",
                  "IHP fixed-geometry PSP103VA MOS. Use --analog to add passives, PNP and diodes, "
                  "--analog-only for core or --r3 with the R3_CMC resistor module."),
    "gf180": Kit("gf180.gf180", "BSIM4", "3.3V", "nmos_3p3", "pmos_3p3",
                 "280nm", "w=1um", "w=2um", ZERO,
                 "GF180MCU MOS. Statistical variation and mismatch disabled."),
}


def academic_kit(key):
    adapter = convert.Compatible(key)
    volts, length, width = convert.geometry(key, "vtg" if adapter.free else "")
    suffix = "_vtg" if adapter.free else ""
    return Kit(adapter, "BSIM4.5", f"{volts:g}V", "nmos"+suffix, "pmos"+suffix,
               f"{length}nm", f"w={width}nm", f"w={width*2}nm", "",
               "Requires --ngspice47 to interpret BSIM4 4.0 cards using 4.5.0 equations.")


KITS["freepdk45"] = academic_kit("freepdk45-nom")
for key in convert.KITS:
    if key not in convert.FREE:
        KITS[key.lower()] = academic_kit(key)


def example(kit, section=None):
    library = "process.lib" if section else "process.inc"
    selection = f" section {section}" if section else ""

    def transistor(name, model, source, size):
        return (f"{name} = MOS(d=out, g=input, s={source}, b={source}, model=process.{model},\n"
                f"           l={kit.length}, {size}{kit.layout})")
    return inverter(f'models process from "{library}"{selection}', kit.rail,
                    transistor("pull_down", kit.n, "0", kit.nsize),
                    transistor("pull_up", kit.p, "rail", kit.psize), "298.15K")


def inverter(declaration, rail, pull_down, pull_up, temperature, *, bdf=False):
    method = ", method=bdf" if bdf else ""
    return f'''# Edit this design freely. Keep the process library next to this file.
# Ideal input, lumped load and no extracted layout. Supply energy excludes the driver.
{declaration}
param supply = {rail}
net rail, input, out
power = V(rail, 0, supply)
drive = V(input, 0, pulse(0V, supply, 500ps, 50ps, 50ps, 2ns, 5ns))
{pull_down}
{pull_up}
load = C(out, 0, 5fF)

experiment switching {{
    step = tran(stop=5ns, maxstep=5ps, start=dc, temperature={temperature}{method})
    input_up = crossings(step.v(input), rising=supply/2).first
    input_down = crossings(step.v(input), falling=supply/2).first
    output_up = crossings(step.v(out), rising=supply/2).first
    output_down = crossings(step.v(out), falling=supply/2).first
    fall_delay = elapsed(input_up, output_down)
    rise_delay = elapsed(input_down, output_up)
    low = at(step.v(out), 2ns)
    high = at(step.v(out), 5ns)
    charge = integral(step.i(power.p))
    energy = delivered(power, charge)
}}
'''


def describe(name):
    kit = KITS[name]
    adapter = kit.adapter()
    info = dict(kit=name, engine=kit.engine, scope=kit.scope, sources=adapter.SOURCES,
                devices=list(adapter.DEVICES), corners=list(adapter.CORNERS))
    if isinstance(adapter, convert.Compatible):
        info["compatibility"] = "ngspice47"
    return info


def source_cache(name, cache):
    if cache is not None:
        return cache
    home = Path(os.environ.get("XDG_CACHE_HOME") or Path.home()/".cache")
    return home/"mirch"/name


def resolve(name, corner, cache, fetch=False, *, all_corners=False, ngspice47=False, junctions=False,
            analog=False, analog_only=False, r3=False):
    if r3 and name != "sg13g2":
        raise ValueError("--r3 requires sg13g2")
    analog_only = analog_only or r3
    analog = analog or analog_only
    if junctions and name != "sky130":
        raise ValueError("--junctions selects the SKY130 standalone diode cards")
    info = describe(name)
    if analog:
        if name == "sky130":
            from bench.pdk import skyanalog
            info["corners"] = list(skyanalog.CORNERS)
        elif name == "sg13g2":
            from bench.ihp import analog as ihp, r3 as sheet
            mos = [] if analog_only else info["corners"][1:]
            info["corners"] = [*ihp.CORNERS, *mos]
            if r3:
                info["corners"].extend(sheet.CORNERS)
        else:
            raise ValueError("--analog requires sky130 or sg13g2")
    if "compatibility" in info and not ngspice47:
        raise ValueError(f"{name} requires --ngspice47. {convert.MAPPING}")
    if "compatibility" not in info and ngspice47:
        raise ValueError(f"--ngspice47 does not apply to {name}")
    if corner not in info["corners"]:
        raise ValueError(f"unknown {name} corner {corner!r}. Choose from {', '.join(info['corners'])}")
    adapter = KITS[name].adapter()
    cache = source_cache(name, cache)
    selection = info["corners"] if all_corners else [corner]
    reports = []
    try:
        if ngspice47:
            libraries, inputs, reports = adapter.read(cache, selection, fetch)
        else:
            inputs = {} if analog_only else adapter.files(cache, fetch=fetch)
            libraries = {}
            devices = {}
            if analog and name == "sg13g2":
                text,extra = ihp.sources(cache, fetch, r3)
                inputs.update(extra)
            for section in selection:
                if analog and name == "sky130":
                    active = skyanalog.transistor_corner(section)
                else:
                    active = section if section in adapter.CORNERS else "tt"
                if active not in devices:
                    devices[active] = "" if analog_only else adapter.library(cache, active)
                libraries[section] = devices[active]
                if analog and name == "sg13g2":
                    libraries[section] += ihp.library(text, section, r3)
                    continue
                if analog:
                    cards, extra = skyanalog.library(cache, section, fetch)
                elif junctions:
                    _, cards, extra = adapter.junctions(cache, section, fetch)
                else:
                    continue
                inputs.update(extra)
                libraries[section] += cards
    except (ValueError, OSError) as e:
        hint = "" if fetch else " Use --cache DIR with verified inputs or init --fetch for missing files."
        raise ValueError(f"cannot verify {name} inputs in {cache}. {e}.{hint}") from e

    def body(section):
        text = libraries[section]
        if not text.strip():
            raise ValueError(f"empty process library for {name} {section}")
        return text.encode()

    if all_corners:
        # Keep each section byte-identical to the corresponding single export.
        # Bind the starter choice in the library digest, leaving inverter.mi editable.
        parts = [f"* Initial {name} section {corner}\n".encode()]
        for section in info["corners"]:
            label = section.upper()
            parts.extend((f".lib {label}\n".encode(), body(section), f".endl {label}\n".encode()))
        cards = b"".join(parts)
    else:
        cards = body(corner)
    lock = dict(schema="mirch.pdk.v1", kit=name, corner=corner, engine=info["engine"],
                sources=info["sources"], inputs_sha256=inputs,
                library_sha256=hashlib.sha256(cards).hexdigest())
    if analog and name == "sg13g2":
        lock["normalization"] = ihp.NORMALIZATION
    if r3:
        lock.update(r3=True, engine="R3_CMC via OSDI")
    elif analog_only:
        lock.update(analog_only=True, engine="core")
    elif analog:
        lock["analog"] = True
    elif junctions:
        lock["junctions"] = True
    if reports:
        lock.update(compatibility=info["compatibility"], conversion=reports)
    if all_corners:
        lock["sections"] = info["corners"]
    return cards, lock


def library_name(lock):
    return "process.lib" if "sections" in lock else "process.inc"


def starter(lock):
    if lock.get("r3"):
        return "divider.mi"
    if lock.get("analog_only"):
        return "detector.mi" if lock["kit"] == "sg13g2" else "settle.mi"
    return "inverter.mi"


def init(args):
    dst = args.directory
    if dst.exists() or dst.is_symlink():
        raise ValueError(f"{dst} already exists. Choose a new directory to preserve your edits.")
    if args.kit == "local":
        from tools import pdk_local
        return pdk_local.prepare(args, inverter)
    if args.profile:
        raise ValueError("--profile requires the local kit")
    corner = args.corner if args.corner is not None else describe(args.kit)["corners"][0]
    if args.sources and not args.build_module:
        raise ValueError("--sources requires --build-module")
    module = None
    target = "sg13g2-r3" if args.r3 else args.kit
    if args.analog_only and (args.build_module or args.module):
        raise ValueError("--analog-only runs in the core build without a module")
    if args.build_module or args.module:
        from tools import pdk_module
        pin = pdk_module.digest(target)  # Reject non-OSDI kits before fetching.
        if args.module:
            module = models.native_module(args.module, args.module_sha256 or pin)
        else:
            models.require_compiler("pass --module FILE to pdk init")
    cache = source_cache(args.kit, args.cache)
    cards, lock = resolve(args.kit, corner, cache, args.fetch, all_corners=args.all_corners,
                          ngspice47=args.ngspice47, junctions=args.junctions, analog=args.analog,
                          analog_only=args.analog_only, r3=args.r3)
    if args.build_module:
        module = pdk_module.build(target, cache, args.sources, args.fetch, local_build=args.local_build)
    if module is not None:
        lock["module_sha256"] = hashlib.sha256(module).hexdigest()
    dst.parent.mkdir(parents=True, exist_ok=True)
    # mkdir reserves the destination exclusively even if two initializers race.
    dst.mkdir()
    if module is not None:
        with (dst/"process.osdi").open("xb") as output:
            output.write(module)
    if args.kit == "sg13g2" and (args.r3 or args.analog_only):
        from bench.ihp import analog
        design = analog.starter(corner if args.all_corners else None,args.r3)
    elif args.analog_only:
        from bench.pdk import skyanalog
        design = skyanalog.starter(corner if args.all_corners else None)
    else:
        design = example(KITS[args.kit], corner if args.all_corners else None)
    for name, data in ((library_name(lock), cards), (starter(lock), design.encode()),
                       ("process.json", (json.dumps(lock, indent=2, sort_keys=True)+"\n").encode())):
        with (dst/name).open("xb") as output:
            output.write(data)
    return lock


def verify(args):
    dst = args.directory
    lock = json.loads((dst/"process.json").read_bytes())
    if not isinstance(lock, dict) or lock.get("schema") != "mirch.pdk.v1":
        raise ValueError(f"{dst}/process.json is not a Mirch process manifest")
    name = lock.get("kit")
    if args.local_build and name not in ("asap7", "sg13g2"):
        raise ValueError("--local-build requires an ASAP7 or SG13G2 module")
    if args.module_sha256 and name not in ("asap7", "sg13g2"):
        raise ValueError("--module-sha256 requires an ASAP7 or SG13G2 module")
    if name == "local":
        if args.action == "cells":
            raise ValueError("pdk cells requires a pinned ASAP7 or SKY130 project")
        from tools import pdk_local
        return pdk_local.prepare(args, inverter, lock)
    if getattr(args, "profile", None):
        raise ValueError("--profile requires a local project")
    if not isinstance(name, str) or name not in KITS:
        raise ValueError(f"unknown process kit in {dst}/process.json")
    # Regenerate from known sources. A matching pair of edited files is insufficient.
    # Refuse a downgraded manifest alongside an unverified process.lib.
    all_corners = "sections" in lock
    other = dst / ("process.inc" if all_corners else "process.lib")
    if other.exists() or other.is_symlink():
        raise ValueError(f"unexpected {other} for {dst}/process.json")
    cards, expected = resolve(name, lock.get("corner"), args.cache, all_corners=all_corners,
                              ngspice47=lock.get("compatibility") == "ngspice47",
                              junctions=lock.get("junctions") is True, analog=lock.get("analog") is True,
                              analog_only=lock.get("analog_only") is True, r3=lock.get("r3") is True)
    module = dst/"process.osdi"
    if args.local_build or args.module_sha256 or "module_sha256" in lock or module.exists() or module.is_symlink():
        from tools import pdk_module
        target = "sg13g2-r3" if expected.get("r3") else name
        if expected.get("analog_only"):
            raise ValueError("unexpected OSDI module for an analog-only project")
        if args.local_build:
            # Never use a digest from process.json as a trust anchor. Recreate
            # the exact bytes offline without executing the supplied module.
            rebuilt = pdk_module.build(target, source_cache(name, args.cache), args.sources,
                                       fetch=False, local_build=True)
            expected["module_sha256"] = hashlib.sha256(rebuilt).hexdigest()
        else:
            expected["module_sha256"] = args.module_sha256 or pdk_module.digest(target)
        if hashlib.sha256(module.read_bytes()).hexdigest() != expected["module_sha256"]:
            kind = "local build of" if args.local_build else "pinned"
            raise ValueError(f"{module} differs from the {kind} {name} module")
    if lock != expected:
        raise ValueError(f"{dst}/process.json differs from the pinned {name} process")
    library = dst / library_name(expected)
    if library.read_bytes() != cards:
        raise ValueError(f"{library} differs from the verified {name} library")
    return lock


def main():
    parser = Parser(prog="mirch pdk", description=__doc__, allow_abbrev=False, example="pdk list")
    parser.add_argument("--mirch", type=Path, default=ROOT/"out/mirch", help=argparse.SUPPRESS)
    parser.add_argument("--json", action="store_true")
    parser.add_argument("--bsim4-solver", help=argparse.SUPPRESS)
    parser.add_argument("--osdi-solver", help=argparse.SUPPRESS)
    commands = parser.add_subparsers(dest="action", required=True)
    listing = commands.add_parser("list", help="show supported adapters and required engines", allow_abbrev=False)
    make = commands.add_parser("init", help="write process cards, process.json and a checked example", allow_abbrev=False)
    make.add_argument("kit", metavar="KIT", choices=[*KITS, "local"],
                      help="see mirch pdk list for adapters, or use local with --profile FILE")
    make.add_argument("directory", type=Path, help="new design directory")
    make.add_argument("--corner", help="initial process corner (default first listed)")
    make.add_argument("--ngspice47", action="store_true",
                      help="interpret FreePDK45 and bulk PTM version 4.0 as BSIM4v5, keeping last repeats")
    devices = make.add_mutually_exclusive_group()
    devices.add_argument("--analog-only", action="store_true",
                         help="SKY130 or SG13G2 analog devices and a core example, without MOS cards")
    devices.add_argument("--analog", action="store_true",
                         help="add SKY130 or SG13G2 analog devices and family corners to the MOS catalog")
    devices.add_argument("--r3", action="store_true",
                         help="SG13G2 R3_CMC resistors and analog devices, with an OSDI divider example")
    devices.add_argument("--junctions", action="store_true",
                      help="add eight SKY130 standalone diode models with SI area and perimeter")
    make.add_argument("--all-corners", action="store_true",
                      help="write every process corner as a named section in process.lib")
    make.add_argument("--fetch", action="store_true", help="allow downloading missing pinned files")
    module = make.add_mutually_exclusive_group()
    module.add_argument("--build-module", action="store_true",
                        help="compile pinned ASAP7 or SG13G2 model to process.osdi with verified OpenVAF")
    module.add_argument("--module", type=Path, metavar="FILE",
                        help="copy a verified precompiled ASAP7 or SG13G2 module to process.osdi")
    check = commands.add_parser("verify", help="regenerate the library offline and compare", allow_abbrev=False)
    check.add_argument("directory", type=Path)
    cells = commands.add_parser("cells", help="list pins or build .mi cell libraries", allow_abbrev=False)
    cells.add_argument("directory", type=Path, help="ASAP7 or SKY130 project prepared with pdk init")
    cells.add_argument("cells", nargs="*", metavar="CELL", help="case-sensitive names (omit for inventory)")
    cells.add_argument("--flavor", help="ASAP7 rvt (default), lvt, slvt, sram or SKY130 hd")
    cells.add_argument("--name", help="new subdirectory in the project (default cells-FLAVOR)")
    mode = cells.add_mutually_exclusive_group()
    mode.add_argument("--fetch", action="store_true", help="download missing pinned cell sources")
    mode.add_argument("--verify", action="store_true", help="regenerate both views offline and compare")
    gf = commands.add_parser("gf180", help="resolve GF180 passive, bipolar and MOS X calls and diode cards to a native deck on stdout",
                             allow_abbrev=False)
    gf.add_argument("--json", action="store_true", default=argparse.SUPPRESS, help=argparse.SUPPRESS)
    gf.add_argument("input", type=Path, help="native deck with a literal .temp and GF180 X or D calls")
    from bench.gf180 import passives
    gf.add_argument("--mos", choices=passives.gf180.CORNERS, default="typical")
    for key in ("res", "mim", "moscap", "diode", "bjt"):
        gf.add_argument("--"+key, choices=passives.CORNERS, default="typical")
    for sub in (make, check, cells, gf):
        sub.add_argument("--cache", type=Path, help="source directory (default $XDG_CACHE_HOME/mirch/KIT)")
    for sub in (make, check):
        sub.add_argument("--profile", type=Path, metavar="FILE",
                         help="local JSON with engine, corners, supply and nmos/pmos bindings. "
                              "Resolve files next to the profile. See examples/mi/local/profile.json")
    for sub in (make, check, cells):
        trust = sub.add_mutually_exclusive_group()
        trust.add_argument("--local-build", action="store_true",
                           help="pin the compiled output on this trusted host. Verification recompiles offline")
        trust.add_argument("--module-sha256", type=models.digest_arg, metavar="HASH",
                           help="expected module SHA-256 from a trusted builder instead of the release pin")
        sub.add_argument("--sources", type=Path, metavar="DIR",
                         help="offline build inputs (openvaf.tgz and for ASAP7, Xyce/)")
    for sub in (listing, make, check, cells):
        sub.add_argument("--json", action="store_true", default=argparse.SUPPRESS)
    args, rest = parser.parse_known_args()
    if args.action == "init" and (args.analog_only or args.analog) and args.kit not in ("sky130","sg13g2"):
        flag = "--analog-only" if args.analog_only else "--analog"
        parser.error(f"{flag} requires sky130 or sg13g2")
    if args.action == "init" and args.r3 and args.kit != "sg13g2":
        parser.error("--r3 requires sg13g2")
    if args.action == "init" and args.junctions and args.kit != "sky130":
        parser.error("--junctions requires sky130")
    if args.action == "init" and args.module_sha256 and not args.module:
        parser.error("--module-sha256 requires --module FILE")
    if args.action == "init" and args.module and args.kit == "local":
        parser.error("--module requires an ASAP7 or SG13G2 kit")
    if args.action == "init" and args.local_build and not args.build_module:
        parser.error("--local-build requires --build-module")
    if args.action in ("verify", "cells") and args.sources and not args.local_build:
        parser.error("--sources requires --local-build for offline verification")
    # argparse stops a variadic positional at the first option, and
    # parse_intermixed_args does not support subcommands. Accept only
    # additional cell names, never misspelled switches.
    if rest:
        if args.action != "cells" or not all(word.isidentifier() for word in rest):
            parser.error("unrecognized arguments: " + " ".join(rest))
        args.cells.extend(rest)
    if args.action == "gf180":
        if args.json:
            parser.error("pdk gf180 emits a circuit and does not support --json")
        reader = passives.Passives(source_cache("gf180", args.cache))
        print(reader.circuit(args.input.read_text(), mos=args.mos, res=args.res,
                             mim=args.mim, moscap=args.moscap, diode=args.diode, bjt=args.bjt), end="")
        return
    if args.action == "cells":
        from tools import pdk_cells
        process = verify(args)
        if process.get("analog_only") or process.get("r3"):
            raise ValueError("Standard cells require MOS cards. Choose a supported MOS project.")
        kit = process["kit"]
        return pdk_cells.run(args, process, source_cache(kit, args.cache), KITS[kit].layout)
    if args.action == "list":
        kits = [describe(name) for name in KITS]
        if args.json:
            print(json.dumps(kits))
        else:
            for info in kits:
                if info["kit"].startswith("ptm-"):
                    continue
                print(f"{info['kit']}  {info['engine']}  {' '.join(info['corners'])}")
                print("  " + info["scope"])
                print("  " + ", ".join(info["devices"]))
            print("local  MOS1 or BSIM4  supply --profile FILE with model or subcircuit bindings")
            print("Bulk PTM  BSIM4.5  nom")
            print("  " + KITS["freepdk45"].scope)
            print("  " + ", ".join(name for name in KITS if name.startswith("ptm-")))
        return
    lock = init(args) if args.action == "init" else verify(args)
    if args.json:
        print(json.dumps(lock))
    else:
        status = "Wrote" if args.action == "init" else "Verified"
        sections = " ".join(lock.get("sections", [lock["corner"]]))
        print(f"{status} {lock['kit']} {sections}  {args.directory/library_name(lock)}")
        if "normalization" in lock:
            print(lock["normalization"])
        if "compatibility" in lock:
            print(convert.MAPPING)
        if args.action == "init":
            import shlex
            osdi = not args.analog_only and args.kit in ("asap7", "sg13g2")
            solver = args.osdi_solver if osdi else args.bsim4_solver
            if args.kit == "local" or args.analog_only:
                solver = str(args.mirch)
            words = [solver or "mirch"]
            if "sampling" in lock:
                words.extend(["--sampling", lock["sampling"], "--seed", "0"])
            if args.build_module or args.module:
                words.extend(["--osdi", str(args.directory/"process.osdi")])
            elif osdi:
                words.extend(["--osdi", "PATH_TO_MATCHING_MODULE"])
            if not solver:
                print(f"Use a build with {lock['engine']}.")
            elif osdi and not (args.build_module or args.module):
                print(f"Supply a trusted {lock['engine']} module or prepare a new design with --module or --build-module.")
            words.extend(["run", str(args.directory/starter(lock))])
            if os.name == "nt":
                # PowerShell needs its call operator for a quoted executable.
                print("& " + " ".join("'" + arg.replace("'", "''") + "'" for arg in words))
            else:
                print(shlex.join(words))


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, ImportError, subprocess.SubprocessError) as error:
        if requested_json():
            invalid("E_PDK", error)
        sys.exit(f"E_PDK {error}")
