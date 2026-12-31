"""Bind a local electrical library without interpreting SPICE in Python.

Trace active inputs through the same checked importer used at run time. Replay
from a temporary copy before publishing any files. The trusted profile is
supplied again for verification, never looked up via an untrusted manifest.
"""
from hashlib import sha256
from math import fsum, isclose, isfinite
import json
from pathlib import Path
import re
import shutil
import subprocess
from tempfile import TemporaryDirectory


def require(condition, message):
    if not condition:
        raise ValueError(message)


def unique(items):
    out = {}
    for key, value in items:
        require(key not in out, f"duplicate profile key {key!r}")
        out[key] = value
    return out


def fields(obj, required, optional=""):
    require(isinstance(obj, dict), "expected an object in the process profile")
    missing = set(required.split()) - obj.keys()
    extra = obj.keys() - set((required + " " + optional).split())
    require(not missing, f"missing profile field(s) {sorted(missing)}")
    require(not extra, f"unknown profile field(s) {sorted(extra)}")


def identifier(value):
    require(isinstance(value, str) and value.isascii() and value.isidentifier(),
            f"expected an identifier, got {value!r}")
    return value


def quantity(value, dimension):
    match = isinstance(value, str) and re.fullmatch(r"(\d+(?:\.\d*)?|\.\d+)[pnum]?" + dimension, value)
    require(match and isfinite(float(match[1])) and float(match[1]) > 0,
            f"expected a positive quantity in {dimension}, got {value!r}")
    return value


def read_profile(raw):
    profile = json.loads(raw, object_pairs_hook=unique)
    fields(profile, "engine corners supply nmos pmos", "length units scale mirror_width sampling")
    require(profile.get("sampling", "native") in ("native", "ngspice47"),
            "expected sampling native or ngspice47")
    require(profile["engine"] in ("MOS1", "BSIM4"), "expected engine MOS1 or BSIM4")
    quantity(profile["supply"], "V")
    if "mirror_width" in profile:
        quantity(profile["mirror_width"], "m")
    if "length" in profile or "units" not in profile:
        quantity(profile.get("length"), "m")
    corners = profile["corners"]
    require(isinstance(corners, dict) and corners, "expected at least one corner")
    require(len({identifier(c).lower() for c in corners}) == len(corners), "duplicate corner ignoring case")
    profile["corners"] = {name.lower(): entry for name, entry in corners.items()}
    for entry in corners.values():
        fields(entry, "file", "section")
        name = entry["file"]
        require(isinstance(name, str) and name and name.isprintable() and '"' not in name
                and not Path(name).is_absolute() and ".." not in Path(name).parts,
                f"expected a relative library file under the profile directory, got {name!r}")
        if "section" in entry:
            identifier(entry["section"])
    wrappers = "units" in profile
    used = set()
    for polarity in ("nmos", "pmos"):
        device = profile[polarity]
        fields(device, ("width wrapper pins w" + (" l" if "length" in profile else ""))
               if wrappers else "width model", "" if wrappers else "bin_rule")
        quantity(device["width"], "m")
        if not wrappers:
            identifier(device["model"])
            if "bin_rule" in device:
                require(profile["engine"] == "BSIM4" and device["bin_rule"] == "ngspice47",
                        f"expected ngspice47 for a BSIM4 model family in {polarity}.bin_rule")
            continue
        identifier(device["wrapper"])
        fields(device["pins"], "d g s b")
        geometry = [device[key] for key in ("w", "l") if key in device]
        keys = [*device["pins"].values(), *geometry]
        require(len({identifier(k).lower() for k in keys}) == len(keys),
                f"duplicate {polarity} pin or geometry name")
        used.update(geometry)
    if wrappers:
        fields(profile["units"], " ".join(sorted(used)))
        for unit in profile["units"].values():
            require(unit in ("1m", "1um", "1nm"), f"expected 1m, 1um or 1nm for geometry, got {unit!r}")
    if "scale" in profile:
        require(wrappers and profile["scale"] in ("1um", "1nm"), "scale requires wrappers and 1um or 1nm")
    return profile


def starters(profile, library, section, inverter):
    wrappers = "units" in profile
    kind = "components" if wrappers else "models"
    decl = f'{kind} process from "{library}"'
    if section:
        decl += f" section {section}"
    if wrappers:
        decl += " units(" + ", ".join(f"{k}={v}" for k, v in profile["units"].items()) + ")"
        if "scale" in profile:
            decl += " scale " + profile["scale"]

    def transistor(name, polarity, drain, gate, source, *, output=False, body=None):
        device = profile[polarity]
        nodes = dict(d=drain, g=gate, s=source, b=body or source)
        width = device["width"]
        if output:
            width = profile.get("mirror_width", "2*" + width)
        if wrappers:
            call = "process." + device["wrapper"]
            assignments = [f"{device['pins'][k]}={v}" for k, v in nodes.items()]
        else:
            call = "MOS"
            assignments = [f"{k}={v}" for k, v in nodes.items()] + ["model=process." + device["model"]]
        assignments.append(device.get("w", "w") + "=" + width)
        if "length" in profile:
            assignments.append(device.get("l", "l") + "=" + profile["length"])
        return f"{name} = {call}({', '.join(assignments)})"

    supply = profile["supply"]
    # MOS1 is defined only at the default 27 C.
    inv = inverter(decl, supply, transistor("pull_down", "nmos", "out", "input", "0"),
                   transistor("pull_up", "pmos", "out", "input", "rail"), "300.15K",
                   bdf=profile["engine"] == "BSIM4")
    mirror = f'''# Output drain clamped to half the rail. Edit the output width independently.
# Currents enter the positive terminal. A 1 A AC drive gives current gain.
{decl}
param supply = {supply}
net feed, ref, copy
current = I(0, feed, 10uA, ac=1A)
sensor = V(feed, ref, 0V)
bias = V(copy, 0, supply/2)
{transistor("reference", "nmos", "ref", "ref", "0")}
{transistor("output", "nmos", "copy", "ref", "0", output=True)}

experiment dc {{
    point = op(temperature=300.15K)
    gate = point.v(ref)
    reference_current = point.i(sensor.p)
    output_current = point.i(bias.p)
}}

experiment small {{
    tone = ac(freq=1MHz, temperature=300.15K)
    gain = mag(tone.i(bias.p))
}}
'''
    # A conventional inverter shorts source and body. Inspect with distinct
    # nets so a reversed bulk connection cannot pass this check by accident.
    probe = f'''{decl}
net drain, gate, source, bulk
{transistor("pull_down", "nmos", "drain", "gate", "source", body="bulk")}
{transistor("pull_up", "pmos", "drain", "gate", "source", body="bulk")}
{transistor("output", "nmos", "drain", "gate", "source", output=True, body="bulk")}
point = op()
voltage = point.v(drain)
'''
    return {"inverter.mi": inv.encode(), "mirror.mi": mirror.encode()}, probe


def library(profile, digest, selection, corner, root, sections):
    lines = [f"* Local profile SHA256 {digest} default {corner}"]
    for alias in selection:
        entry = profile["corners"][alias]
        if sections:
            lines.append(f".lib {alias}")
        if "sampling" in profile:
            lines.append(".require_sampling " + profile["sampling"])
        path = root / entry["file"]
        if "section" in entry:
            lines.append(f'.lib "{path}" {entry["section"]}')
        else:
            lines.append(f'.include "{path}"')
        for polarity in ("nmos", "pmos"):
            device = profile[polarity]
            if "bin_rule" in device:
                lines.append(f".bins {device['model']} {device['bin_rule']}")
        if sections:
            lines.append(f".endl {alias}")
    return ("\n".join(lines) + "\n").encode()


def validate_pair(row, profile, corner):
    # Equal W and L can disguise exchanged arguments. Exercise the actual
    # mirror output width too, including any change of geometry bin.
    for name, kind in (("pull_down", "nmos"), ("pull_up", "pmos"), ("output", "nmos")):
        devices = [d for d in row["devices"] if d["name"].split(".")[0] == name
                   and d["type"] in ("nmos", "pmos")]
        engine = profile["engine"]
        level = 54 if engine == "BSIM4" else 1
        require(devices and all(d["type"] == kind and d.get("level") == level for d in devices),
                f"corner {corner} must bind {name} to {engine} {kind}")
        for d in devices:
            if "bin_rule" in profile[kind]:
                require(d.get("bin_rule") == profile[kind]["bin_rule"],
                        f"corner {corner} {name} did not bind using the requested bin rule")
            require(d["pins"] == ["drain", "gate", "source", "bulk"],
                    f"corner {corner} expected D G S B on {d['name']}, got {d['pins']}")
        # Compare checked physical arguments with the primitive geometry
        # after all unit conversions, wrapper calculations and multiplicity.
        def check(key, label, measured, leaves):
            field = name + "." + profile[kind].get(key, key)
            expected = row["bindings"][field]["value"]
            require(isclose(measured, expected, rel_tol=1e-10),
                    f"corner {corner} {name} expected {label} {expected:g} m, got {measured:g} m. "
                    "Check w, l, units and scale.")
            # A constant or interchanged argument can match the initial
            # geometry by accident. Check the edit reaches a relevant field.
            visited = set()
            while leaves:
                leaf = leaves.pop()
                if leaf == field:
                    return
                if leaf not in visited:
                    visited.add(leaf)
                    leaves.extend(row["bindings"].get(leaf, {}).get("dependencies", ()))
            raise ValueError(f"corner {corner} {field} does not drive {label}")
        width = fsum(d["w"]*d.get("parameters", {}).get("m", 1) for d in devices)
        check("w", "total width", width, [d["name"]+key for d in devices for key in (".w", ".m")])
        if "length" in profile:
            for d in devices:
                check("l", "length", d["l"], [d["name"]+".l"])


def inspect(exe, stage, root, selection, sections, profile):
    """Collect the selected file closure, including same-file .lib recursion."""
    inputs, active = {}, {}
    for corner in selection:
        selected = set()
        command = [exe, "--inspect", "--record-inputs", stage/"inverter.mi"]
        if "sampling" in profile:
            command.extend(["--sampling", profile["sampling"], "--seed", "0"])
        if sections:
            command.append(f"process.section={corner}")
        result = subprocess.run(command, capture_output=True, text=True)
        if result.returncode:
            raise ValueError(f"cannot bind corner {corner}. {result.stderr.strip() or result.stdout.strip()}")
        row = json.loads(result.stdout)
        validate_pair(row, profile, corner)
        for item in row["record"]["inputs"]:
            source = Path(item["path"])
            if source in (stage/"inverter.mi", stage/"process.lib", stage/"process.inc"):
                continue
            path = source.resolve(strict=True)
            require(path.is_relative_to(root) and path.is_file(),
                    f"expected an ordinary input under {root}, got {source}")
            key = str(path.relative_to(root))
            selected.add(key)
            require(inputs.setdefault(key, item["sha256"]) == item["sha256"],
                    f"input changed while reading {key}")
        require(selected, f"no local library inputs found for {corner}")
        active[corner] = sorted(selected)
    return inputs, active


def prepare(args, inverter, lock=None):
    require(args.profile, "local processes require --profile FILE for init and verify")
    require(not args.cache, "local inputs are relative to --profile, omit --cache")
    if lock is None:
        require(not (args.fetch or args.ngspice47 or args.sources or args.build_module),
                "local profiles do not download, convert or compile models")
    raw = args.profile.read_bytes()
    profile = read_profile(raw)
    digest = sha256(raw).hexdigest()
    root = args.profile.resolve().parent
    require('"' not in str(root) and str(root).isprintable(), "unsupported profile directory name")
    corners = list(profile["corners"])
    corner = lock.get("corner") if lock is not None else (
        corners[0] if args.corner is None else args.corner.lower())
    require(corner in corners, f"unknown local corner {corner!r}. Choose from {', '.join(corners)}")
    sections = args.all_corners if lock is None else "sections" in lock
    selection = corners if sections else [corner]
    name = "process.lib" if sections else "process.inc"
    designs, probe = starters(profile, name, corner if sections else None, inverter)
    engine = profile["engine"]
    with TemporaryDirectory(prefix="mirch-pdk-") as tmp:
        stage = Path(tmp).resolve()
        (stage/"inverter.mi").write_text(probe)
        (stage/name).write_bytes(library(profile, digest, selection, corner, root, sections))
        inputs, active = inspect(args.mirch, stage, root, selection, sections, profile)
        for key, expected in inputs.items():
            data = (root/key).read_bytes()
            require(sha256(data).hexdigest() == expected, f"input changed while copying {key}")
            target = stage/"inputs"/key
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(data)
        cards = library(profile, digest, selection, corner, Path("inputs"), sections)
        (stage/name).write_bytes(cards)
        # Absolute references and aliases outside the portable tree cannot
        # silently bind back to the original installation after relocation.
        copied = inspect(args.mirch, stage, stage/"inputs", selection, sections, profile)
        require(copied == (inputs, active), "relocated library resolved different dependencies")
        expected = dict(schema="mirch.pdk.v1", kit="local", corner=corner, engine=engine,
                        profile_sha256=digest, inputs_sha256=inputs, library_sha256=sha256(cards).hexdigest())
        if "sampling" in profile:
            expected["sampling"] = profile["sampling"]
        if sections:
            expected.update(sections=selection, section_inputs=active)
        dst = args.directory
        if lock is not None:
            for key, value in inputs.items():
                require(isinstance(lock.get("inputs_sha256"), dict) and lock["inputs_sha256"].get(key) == value,
                        f"local input {key} differs from process.json")
                require(sha256((dst/"inputs"/key).read_bytes()).hexdigest() == value,
                        f"project copy of {key} differs from the local source")
            require(lock == expected, "process.json differs from the local profile or its inputs")
            require((dst/name).read_bytes() == cards, f"{name} differs from the local profile")
            other = dst / ("process.inc" if sections else "process.lib")
            require(not (other.exists() or other.is_symlink()), f"unexpected {other}")
        else:
            for file, data in designs.items():
                (stage/file).write_bytes(data)
            (stage/"process.json").write_text(json.dumps(expected, indent=2, sort_keys=True) + "\n")
            shutil.copytree(stage, dst)
        return expected
