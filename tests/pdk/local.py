"""Offline local profile, active inputs, portable project and signed predictions."""
from hashlib import sha256
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]/"python"))
from mirch import ProcessCorners, study


def check_local(exe, root, pdk):
    source = root/"source tree"
    shutil.copytree(Path(__file__).resolve().parents[2]/"examples/mi/local", source)
    profile = source/"profile.json"
    text = profile.read_text()
    path = source/"views.lib"
    path.write_text(path.read_text()+".lib unused\n.include absent.inc\n.endl\n")
    project = root/"local"
    init = ("init", "local", project, "--profile", profile, "--all-corners")
    pdk(*init, "--fetch", error="do not download")
    pdk(*init, "--corner", "absent", error="unknown local corner")
    for edit, detail in (
        (text.replace("MOS1", "BSIM4"), "BSIM4 nmos"),
        (text.replace("1.8V", "0V"), "positive quantity"),
        (text.replace('"drawn": "1um"', '"drawn": "1nm"'), "total width"),
        (text.replace('"channel": "1um"', '"channel": "1nm"'), "expected length"),
        (text.replace('"units"', '"scale":"1um", "units"'), "total width"),
        (text.replace('"w": "drawn", "l": "channel"', '"w": "channel", "l": "drawn"', 1),
         "does not drive total width"),
        (text.replace('"width": "2um"', '"width": "1um"').replace(
            '"p_unit", "width": "1um", "w": "drawn", "l": "channel"',
            '"p_unit", "width": "1um", "w": "channel", "l": "drawn"'), "pull_up.channel does not drive"),
        (text.replace('"s": "src", "b": "well"', '"b": "src", "s": "well"'), "D G S B"),
        (text.replace('"l": "channel"', '"l": "drawn"'), "duplicate"),
        (text.replace('"slow"', '"NOMINAL"'), "duplicate corner"),
        (text.replace('"units"', '"unit"'), "unknown profile field"),
        (text.replace('"engine"', '"engine":"MOS1", "engine"'), "duplicate profile key"),
        (text.replace('"views.lib"', '"../views.lib"'), "relative library"),
    ):
        profile.write_text(edit)
        pdk(*init, error=detail)
        assert not project.exists()

    # An unmodified statistical library must refuse accidental native
    # sampling after the generated starter leaves its profile directory.
    statistical = root/"statistical"
    profile.write_text(json.dumps(dict(json.loads(text), sampling="ngspice47")))
    saved = path.read_text()
    path.write_text(saved.replace("threshold=.4", "threshold=aunif(.4,.01)"))
    pdk("init", "local", statistical, "--profile", profile, "--all-corners")
    pdk("verify", statistical, "--profile", profile)
    assert json.loads((statistical/"process.json").read_text())["sampling"] == "ngspice47"
    result = subprocess.run([exe, statistical/"inverter.mi", "--seed", "3"],
                            capture_output=True, text=True, timeout=20)
    assert result.returncode and "--sampling ngspice47" in result.stdout, result
    with study(statistical/"inverter.mi", mirch=exe, seed=3, sampling="ngspice47", record=True) as base:
        sample = base.ask()
        ProcessCorners.bind(statistical, sample)
    path.write_text(saved)

    # An explicit mirror width also works with fixed-length wrappers and
    # a single corner, without requiring a 2x width inside a model bin.
    custom = json.loads(text)
    custom.pop("length")
    custom["units"].pop("channel")
    for kind in ("nmos", "pmos"):
        custom[kind].pop("l")
    custom["mirror_width"] = "1.5um"
    profile.write_text(json.dumps(custom))
    fixed = root/"fixed"
    pdk("init", "local", fixed, "--profile", profile, "--corner", "Slow")
    pdk("verify", fixed, "--profile", profile)
    mirror = json.loads(subprocess.check_output([exe, fixed/"mirror.mi", "--experiment", "dc"], timeout=20))
    assert math.isclose(mirror["results"]["output_current"]["value"], -15e-6)
    assert math.isclose(mirror["results"]["gate"]["value"], .6+math.sqrt(.1))

    profile.write_text(text)
    lock = json.loads(pdk("--json", *init))
    assert lock["sections"] == ["nominal", "slow"]
    assert set(lock["inputs_sha256"]) == {"views.lib", "models/pair.inc", "models/wrappers.inc"}
    assert str(root) not in json.dumps(lock) and str(root) not in (project/"process.lib").read_text()
    pdk("verify", project, error="--profile")
    pdk("cells", project, error="pinned")
    verify = ("verify", project, "--profile", profile, "--json")
    inv = project/"inverter.mi"
    inv.write_text(inv.read_text()+"\n# User edit\n")
    assert json.loads(pdk(*verify)) == lock
    nested = source/"models/wrappers.inc"
    original = nested.read_bytes()
    nested.write_bytes(original+b"* changed nested source\n")
    pdk(*verify, error="models/wrappers.inc")
    nested.write_bytes(original)
    copy = project/"inputs/models/wrappers.inc"
    # A stale wrapper plus an unchanged process.lib is not a verified study.
    with study(project/"mirror.mi", mirch=exe, experiment="dc", record=True) as design:
        saved = design.ask()
        copy.write_bytes(original+b"* changed copy\n")
        pdk(*verify, error="project copy")
        corners = ProcessCorners.bind(project, saved)
        answer = corners.ask(design.edit("output.drawn", "3um"), "slow")
        assert math.isclose(answer.value("output_current", "A"), -30e-6)
    with study(project/"mirror.mi", mirch=exe, experiment="dc", record=True) as changed:
        sample = changed.ask()
        copy.write_bytes(original)
        try:
            ProcessCorners.bind(project, sample)
        except ValueError as exc:
            assert "models/wrappers.inc" in str(exc), exc
        else:
            raise AssertionError("accepted a different local wrapper under the same process.lib")
    profile.write_text(text.replace("1.8V", "1.5V"))
    pdk(*verify, error="process.json differs")
    profile.write_text(text)
    assert json.loads(pdk(*verify)) == lock

    # Completely remove access to the source location, then relocate the project.
    source.rename(root/"moved source")
    relocated = project.rename(root/"new project")
    inv = relocated/"inverter.mi"
    mirror = relocated/"mirror.mi"

    def run(*args):
        return json.loads(subprocess.check_output([exe, *args], timeout=20))

    ref = run(mirror, "--experiment", "dc", "--record")
    inputs = ref["record"]["inputs"]
    assert {i["sha256"] for i in inputs[2:]} == set(lock["inputs_sha256"].values())
    assert inputs[1]["sha256"] == lock["library_sha256"]
    assert inputs[0]["sha256"] == sha256(mirror.read_bytes()).hexdigest()
    # Each nmos comprises two equal fingers. I=kp*W/L*(Vgs-Vt)^2/2
    # in saturation. With lambda=0 gain and current ratio equal width ratio.
    rows = ["base mirror.mi --experiment dc", "wider - --experiment dc output.drawn=3um",
            "cold - --experiment dc process.section=slow", "undo - --experiment dc"]
    out = subprocess.check_output([exe, "--stream", "--reuse", "--record"], cwd=relocated,
                                  text=True, input="\n".join(rows)+"\n", timeout=20)
    for index, line in enumerate(out.splitlines()):
        row = json.loads(line)
        values = row["results"]
        corner, vt = ("slow", .6) if index == 2 else ("nominal", .4)
        assert row["record"]["experiment"]["model_imports"]["process"]["section"] == corner
        assert math.isclose(values["gate"]["value"], vt+math.sqrt(.1))
        assert math.isclose(values["reference_current"]["value"], 10e-6)
        assert math.isclose(values["output_current"]["value"], -30e-6 if index == 1 else -20e-6)
    assert len(out.splitlines()) == 4 and values == ref["results"]
    assert math.isclose(run(mirror, "--experiment", "small")["results"]["gain"]["value"], 2)
    base = run(inv)["results"]
    changed = run(inv, "load.value=10fF")["results"]
    assert math.isclose(base["rise_delay"]["value"], base["fall_delay"]["value"], rel_tol=1e-5)
    assert changed["fall_delay"]["value"] > base["fall_delay"]["value"]
    # Charging 5 fF from 0 to 1.8 V requires 9 fC plus short-circuit current.
    assert 9e-15 < -base["charge"]["value"] < 9.2e-15
