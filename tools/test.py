"""Run focused Mirch checks. Use make check for integration."""

import argparse
import ast
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
import difflib
from itertools import groupby
import os
from pathlib import Path
import re
import shlex
import subprocess
import sys
import tempfile
import textwrap
from threading import Event
import time

if __package__:
    from .diagnostics import brief
else:
    from diagnostics import brief

ROOT = Path(__file__).resolve().parents[1]
MIRCH = "out/mirch"


@dataclass(frozen=True)
class Check:
    command: tuple[str, ...]
    build: tuple[str, ...] = ()
    source: str = ""


def catalog():
    """Follow the two Makefile discovery rules. Keep exceptions visible."""
    checks = {}

    def unit(name, path):
        target = f"out/check-{name}"
        checks[f"unit/{name}"] = Check((target,), (target,), path)

    def script(name, path, *args, build=()):
        checks[name] = Check((sys.executable, path, *args), build, path)

    for path in sorted(ROOT.glob("tests/*/check.cpp")):
        unit(path.parent.name, str(path.relative_to(ROOT)))
    unit("linear", "tests/linear/test.cpp")
    unit("mesh", "tests/linear/mesh.cpp")

    # Read GROUPS without importing any test code during discovery.
    smoke = "tests/check.py"
    script("smoke", smoke, MIRCH, build=(MIRCH,))
    try:
        nodes = ast.parse((ROOT / smoke).read_bytes(), smoke).body
    except (OSError, SyntaxError):
        nodes = ()  # The smoke command itself will diagnose a missing or broken driver.
    for node in nodes:
        match node:
            case ast.Assign(targets=[ast.Name(id="GROUPS")], value=ast.Tuple(elts=items)):
                for fn in items:
                    if isinstance(fn, ast.Name):
                        script("smoke/" + fn.id, smoke, MIRCH, fn.id, build=(MIRCH,))

    for path in sorted(ROOT.glob("tests/*/check.py")):
        script("cli/" + path.parent.name, str(path.relative_to(ROOT)), MIRCH, build=(MIRCH,))
    # CLI_EXTRA is a whitespace-separated list of scripts invoked with out/mirch.
    makefile = (ROOT / "Makefile").read_text().replace("\\\n", " ")
    extras = re.search(r"^CLI_EXTRA[ \t]*:=(.*)$", makefile, re.MULTILINE)
    if extras:
        for path in extras[1].split():
            name = Path(path).relative_to("tests").with_suffix("")
            script(f"cli/{name}", path, MIRCH, build=(MIRCH,))

    for name in ("analog", "digital"):
        script("gradients/" + name, f"tests/gradients/{name}.py", build=(MIRCH, "out/sensitivity"))
    for name in ("channel", "cascade", "periodic"):
        script("lab/" + name, f"lab/{name}/check.py")
    for name, binary in (("corner", "out/corner"), ("observability", MIRCH)):
        script("lab/" + name, f"lab/{name}/check.py", binary, build=(binary,))
    script("bench/cell", "bench/cell/check.py", "--mirch", MIRCH, "--step", "10000",
           "--rtol", ".001", "--feed", build=(MIRCH,))
    script("bench/refpaths", "bench/test_refpaths.py")
    script("bench/linear-anchors", "bench/linear/check.py", "--anchors")
    script("bench/rc", "bench/rc/run.py", "--waveforms", "--output", "out/check-rc.jsonl",
           build=(MIRCH,))
    script("bench/sram", "bench/sram/check.py", MIRCH, "--engines", "memory", build=(MIRCH,))
    script("bench/weak-ac", "bench/verify/weak_ac.py", MIRCH, "--sensor", build=(MIRCH,))
    for name, path in (("dc-returns", "verify/dc_returns"), ("thermal-zero", "gradients/thermal_zero"),
                       ("reciprocal", "gradients/reciprocal")):
        script("bench/" + name, f"bench/{path}.py", MIRCH, build=(MIRCH,))
    script("bench/verify", "bench/verify/check.py")
    script("bench/sta", "bench/sta/test_timing.py")
    script("bench/stability", "bench/noise/stability.py", "--mirch", MIRCH, build=(MIRCH,))
    script("tool/modelcheck", "tools/test_modelcheck.py")
    checks["tool/fuzz"] = Check((sys.executable, "-m", "unittest", "tools.fuzz.test_campaign"),
                                source="tools/fuzz/test_campaign.py")
    script("tool/links", "tools/guide.py", "check")
    script("tool/challenge", "tools/test_challenge.py")
    script("tool/guide", "tools/test_guide.py")
    script("tool/references", "tools/references_test.py")
    script("tool/runner", "tools/test_runner.py")
    return checks


def selectors(checks):
    by_name = {}
    for name, check in checks.items():
        by_name.setdefault(name, set()).add(name)
        if not name.startswith("smoke/"):
            by_name.setdefault(check.source, set()).add(name)
        kind, _, family = name.partition("/")
        if kind in ("unit", "cli"):
            by_name.setdefault(family.split("/")[0], set()).add(name)
        if kind == "gradients":
            by_name.setdefault(kind, set()).add(name)
    by_name["linear"].add("unit/mesh")
    return by_name


def git(*args):
    result = subprocess.run(["git", *args], cwd=ROOT, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if result.returncode:
        raise ValueError(os.fsdecode(result.stderr)[:240].strip() or "Git failed")
    return result.stdout


def snapshot():
    """Catch mid-run edits even if a path was already dirty at selection time."""
    files = git("ls-files", "--cached", "--others", "--exclude-standard", "-z")
    times = {}
    for path in os.fsdecode(files).split("\0"):
        if path:
            try:
                times[path] = (ROOT / path).lstat().st_ctime_ns
            except FileNotFoundError:
                pass
    return times


def verify(before):
    if before is None:
        return
    after = snapshot()
    for path in sorted(before.keys() | after.keys()):
        if before.get(path) != after.get(path):
            raise ValueError(f"{path!r} changed during the run. Rerun to test the current tree.")


def changed(base):
    revision = git("rev-parse", "--verify", "--end-of-options", base + "^{commit}").strip()
    tracked = git("diff", "--name-only", "--no-renames", "-z", revision, "--")
    untracked = git("ls-files", "--others", "--exclude-standard", "-z")
    return sorted(set(os.fsdecode(tracked + untracked).split("\0")) - {""})


# Name the components explicitly. Guessing by the first word once made an
# ac_sensitivity edit look covered even though it skipped cli/gradients/ac.
COMPONENTS = {
    "ac ac_grid ac_linear ac_mesh ac_null ac_ports ac_tree ac_wave_mesh": "ac ac_band tf rf ports magnetics current scoreboard cli/gradients/ac",
    "ac_band ac_band_cli": "ac_band ac noise ports session",
    "ac_sensitivity compact_ac": "cli/gradients/ac cli/gradients ac rf ports",
    "ac_gradient_grid": "ac_band cli/gradients/ac python record",
    "analog regeneration": "transient differential",
    "capacitor_initial dense_cholesky": "transient modal bench/sram",
    "utf8": "json_cli mi outline",
    "analysis_record": "record stream bias noise ports",
    "affine_source hierarchy": "parser hierarchy model_scope mi_wrappers",
    "conditional": "hierarchy parser statistical model_scope",
    "parameter_arithmetic": "calculator parser hierarchy session model_scope",
    "behavior_events": "behavior switch corner transient",
    "bias bias_cli": "bias drain prebias cli/gradients/ac",
    "bipolar bipolar_base bipolar_input": "bipolar prebias cli/gradients/ac",
    "bipolar_drive": "bipolar bdf transient pss",
    "behavioral_rc": "behavior bdf transient",
    "driven_overdrive": "switch magnetics bdf",
    "cascade cascade_input": "ac lab/cascade",
    "cli cli_help": "help terminal frontend",
    "cli_input cli_route": "frontend help record stream terminal pss stb",
    "compiled_plan device_plan physics_ir physics_models physics_simd":
        "compiler device diode magnetics thermal thermistor gradients/analog cli/gradients/ac",
    "physics_partials": "compiler gradients/analog cli/gradients/ac",
    "dc_failure error_cli": "diagnose dc bias ports noise",
    "dc_output": "current_adjoint gradients drain power current scoreboard",
    "native_transient": "native_tran parser prebias trace",
    "native_measure derived_plan": "trig_targ mi_derived import_spice session gradients reductions",
    "native_edit parameter_gradient": "gradients tempco mi_wrappers statistical",
    "parameter_stencil": "gradients line current_adjoint",
    "enclosure": "stability fault tolerance skew",
    "node_groups": "stability noise_samples noise power differential",
    "voltage_reference": "dc power differential transient trace",
    "probe": "current drain power meter settled trace amplifier scoreboard",
    "mos_probe": "ac drain current noise power scoreboard gradients",
    "mos_steps": "drain power transient trace",
    "power": "power current drain trace scoreboard",
    "event_charge": "switch diode prebias corner bipolar",
    "corner": "corner current transient",
    "driven_capacitor": "transient_feedback corner bdf",
    "stability stability_cli": "stability noise noise_samples ac bench/stability",
    "profile": "profile transient trace record",
    "transfer": "tf",
    "dc_grid dc_sweep dc_sweep_cli": "dc stream prebias step",
    "passive": "magnetics transient line meter",
    "switches vswitch": "switch transient corner current",
    "geometry_domain": "mi_device mismatch cli/gradients/ac",
    "dc_balance": "dc bias differential bench/dc-returns cli/gradients/ac",
    "deck_source": "parser hierarchy sections current amplifier trig_targ import_spice",
    "derived": "mi_derived mi_experiment gradients trig_targ",
    "meter": "meter settled current drain power trig_targ trace four",
    "harmonic_meter": "four",
    "disturb disturb_domain disturb_flow disturb_tail": "disturb",
    "experiment_gradient experiment_links gradient_cli sensitivity": "gradients current_adjoint",
    "extraction rc_forest": "extracted spef skew",
    "ac_stars": "ac ac_band tf rf ports magnetics current scoreboard cli/gradients/ac extracted spef",
    "stitch": "spef parser hierarchy",
    "fault fault_bridge fault_net fault_wire": "fault",
    "feedback_graph": "transient_feedback bdf bdf_quality transient",
    "step_budget": "bdf transient profile",
    "winding_kcl": "dc bdf transient magnetics switch",
    "step_curvature prescribed_bridge": "switch diode transient behavior",
    "rc_contact": "bdf bdf_quality current dc spef",
    "bsim_stall contact_scale": "bdf bdf_quality transient model_library mi_device",
    "feed feed_internal feed_replay feed_sweep feed_tape": "feed bench/cell gradients/digital",
    "initial_tangent": "gradients/analog transient",
    "input_files prepared": "session record sections decision",
    "inspect": "terminal diagnose outline record parser compiler thermal",
    "diode": "diode thermal cli/gradients/ac",
    "junction_diode": "diode noise rf cli/gradients/ac",
    "ladder": "ac",
    "level1_bias": "device dc bias cli/gradients/ac",
    "library_section": "sections mi_library",
    "line line_periodic line_phasor line_tail": "line settled cli/gradients/ac",
    "mi mi_ast mi_derived mi_elaborate mi_experiment mi_net_hint mi_outline mi_reader":
        "mi mi_device mi_experiment mi_derived mi_library mi_components mi_wrappers model_scope outline drain",
    "mi_spice": "mi_wrappers model_scope mi_components statistical pdk",
    "magnetics": "magnetics cli/gradients/ac",
    "modes": "modes smoke/modes",
    "multiplicity": "parser hierarchy mi_device",
    "nodal_linear": "dc ac switch ports cli/gradients/ac bench/weak-ac",
    "linear_rounding": "linear diode dc ac switch ports bench/weak-ac",
    "noise noise_cli noise_contour noise_devices compact_noise noise_gain noise_samples": "noise noise_samples stability noise_reference",
    "periodic rf": "rf",
    "polynomial": "transient smoke/modes",
    "port_balance port_reference scattering scattering_cli touchstone_read": "ports touchstone",
    "pulse_load pulse_wave rc_pulse": "pulse",
    "quotient quotient_refine": "quotient",
    "race": "logic",
    "rectifier": "bdf bdf_quality transient magnetics switch",
    "regions regions_trace": "regions",
    "analysis_cli": "ports noise bias stream noise_reference noise_samples",
    "session session_ports": "session cli/gradients/ac cli/logic/session step",
    "step_cli step_input": "step",
    "settling": "settled power",
    "skew skew_response skew_rc": "skew",
    "shooting shooting_cli shooting_krylov": "pss rf transient python",
    "shooting_noise": "pss noise python",
    "sine": "pulse native_tran import_sin mi_rf four behavior",
    "stack_charge": "stack_start dc prebias",
    "stb stb_cli": "stb ac_band ac ports python",
    "sram": "bench/sram",
    "coil storage constitutive commutation": "compiler transient magnetics current corner",
    "trace trajectory": "trace smoke/trace record profile current bdf bdf_quality",
    "passive_input": "tempco thermistor parser",
    "temperature thermal_input": "thermal thermistor diode tempco step pss cli/gradients/ac bench/thermal-zero",
    "output_file": "trace tolerance",
    "tolerance tolerance_bound tolerance_cli tolerance_net tolerance_sign": "tolerance",
}
# These checks exercise parts of a shared interface or an optional setup.
# They are useful early feedback, but always leave a verification obligation.
SHARED = {
    "analysis circuit error mirch result stats system types": "smoke",
    "dc channel_seed": "dc bias prebias differential behavior bench/dc-returns",
    "device stamp": "device compiler diode bipolar magnetics gradients",
    "linear csc contact_schur": "linear ac dc ports session",
    "wide_float": "linear ac dc ports session behavior mi",
    "main model_setup windows_host": "help terminal record frontend trace stability profile",
    "parser": "parser hierarchy sections current drain amplifier trig_targ import_spice model_scope calculator mi_wrappers",
    "query": "meter settled current trig_targ",
    "simulate": "smoke session trace current profile",
    "source": "meter pulse smoke/events behavior",
    "bias_hold differential_charge transient transient_feedback": "transient settled gradients/analog current amplifier profile",
    "bsim bsim_team bsim_workspace compact_team compact_threads osdi osdi_input osdi_descriptor private_nodes geometry_bins geometry_partials":
        "model_library mi_device model_scope",
}


def expand(groups):
    return {key: tuple(checks.split()) for keys, checks in groups.items() for key in keys.split()}


SOURCE_CHECKS = expand(COMPONENTS)
BROAD_CHECKS = expand(SHARED)

# List actual consumers. A sibling script or optional fixture in the same
# directory may need a separate engine or a different command.
INPUTS = expand({
    "tools/import.py": "help import_spice",
    "tests/ac/trillion.cir": "ac bias",
    "tests/bias/mirror.cir": "bias drain",
    "tests/bipolar/cases/amplifier.cir": "rf",
    "tests/cases/asymptote.cir": "smoke meter regions",
    "tests/cases/alias.cir tests/cases/alias-body.cir tests/cases/alias-small.cir tests/cases/alias-pmos.cir": "smoke",
    "tests/behavior/conditional.py": "behavior",
    "tests/pss/feedback_gate.cir": "bdf pss",
    "tests/cases/coupled.cir tests/cases/diode.cir tests/cases/lc.cir": "smoke",
    "tests/cases/polynomial.cir tests/cases/pulse.cir": "smoke",
    "tests/charge/nand.cir tests/charge/read.cir tests/charge/star.cir tests/charge/weak.cir": "charge",
    "tests/comparison/filter.mi": "comparison",
    "tests/current/pad.cir": "current trace",
    "tests/power/driver.cir tests/power/floating.cir": "power trace",
    "tests/power/gate.cir tests/power/overload.cir tests/power/ratings.py": "power",
    "examples/pss/channel.cir": "pss",
    "tests/dc/shunt.cir": "dc",
    "tests/diagnose/last_update.cir tests/diagnose/shunt.cir": "diagnose",
    "tests/differential/cancellation.cir": "differential",
    "tests/decision/launch.cir tests/decision/monitor.cir tests/decision/revisions.mi": "decision",
    "tests/decision/corners/board.mi tests/decision/corners/models.lib tests/decision/corners/pair.mi": "decision",
    "tests/differential/reference.cir tests/differential/shunt.cir tests/differential/followers.cir": "differential",
    "tests/diode/clamp.mi": "diode current",
    "tests/disturb/bank.py tests/disturb/reversal.cir": "disturb",
    "tests/fault/bridge.py tests/fault/wire.py": "fault",
    "tests/four/drive.cir": "four import_spice",
    "tests/frontend/launch.mi": "frontend",
    "tests/gradients/buffered.cir": "gradients/analog",
    "tests/gradients/moving.mi": "cli/gradients",
    "tests/hierarchy/indexed.py": "hierarchy",
    "tests/import_spice/pullup.cir tests/import_spice/pullup-pair.cir": "import_spice",
    "tests/import_spice/pullup-param.cir tests/import_spice/pullup-subckt.cir": "import_spice",
    "tests/import_spice/second.cir tests/import_spice/second-pair.cir tests/import_spice/scoped.cir": "import_spice",
    "tests/line/billion.cir": "line settled profile",
    "tests/line/echo_oracle.py": "line",
    "tests/logic/race.cir": "logic",
    "tests/logic/race.mi": "cli/logic/race",
    "tests/magnetics/three.cir": "magnetics",
    "tests/meter/trip.mi": "meter",
    "tests/mi_derived/rail.mi": "mi_derived",
    "tests/mi_device/bias.mi tests/mi_device/cards/bias.cir": "mi_device record",
    "tests/mi_device/states.mi": "mi_device",
    "tests/mi_device/mirror.mi": "mi_device drain",
    "tests/mi_experiment/filter.mi": "mi_experiment decision session",
    "tests/noise/diode.cir": "noise",
    "tests/ports/line.cir": "ports",
    "tests/prebias/bipolar.cir": "prebias cli/logic/race",
    "tests/pulse/billion.cir": "pulse regions settled",
    "tests/quotient/coupled.py tests/quotient/race.py": "quotient",
    "tests/regions/skew.cir": "regions",
    "tests/rf/lines.py tests/rf/reference.py tests/rf/resonator.cir tests/rf/physics.cir": "rf",
    "tests/rf/cutoff.cir tests/rf/diode.cir tests/rf/mixer.cir tests/rf/switch.cir": "rf",
    "tests/session/ports.py": "session",
    "tests/settled/startup.cir": "settled",
    "tests/skew/overlap.cir tests/skew/ringing.cir": "skew",
    "tests/study/fault_worker.py": "study",
    "tests/touchstone/buffer.cir tests/touchstone/channel.py": "touchstone",
    "tests/transient/bjt-coupling.cir tests/transient/buck.cir": "transient",
    "tools/references.py tools/models.py": "tool/references",
    "tools/modelcheck.py": "tool/modelcheck",
    "tools/challenge.py": "tool/challenge",
    "tools/guide.py": "tool/links tool/guide",
    "tools/test.py tools/mutations.py tools/diagnostics.py": "tool/runner",
    "tests/trig_targ/edges.cir": "trig_targ",
    "tools/plot.py tools/plot.html": "plot",
    "tools/cli_errors.py": "step decision import_spice pdk channel_fit",
    "tools/trace_input.py": "plot vcd",
    "tools/study.py": "study comparison",
    "tools/step.py tests/step/divider.cir": "step",
    "tools/decision.py tools/decision_cli.py": "decision",
    "tools/vcd.py": "vcd",
    "tools/pdk.py tools/pdk_cells.py tools/pdk_local.py bench/asap7/cdl.py": "pdk skyfamily",
    "tools/fuzz/campaign.py tools/fuzz/gen.py tools/fuzz/oracles.py tools/fuzz/runner.py": "tool/fuzz",
    "bench/refpaths.py": "bench/refpaths bench/rc",
    "bench/ac/bus.py": "ac ports",
    "bench/ac/null.py bench/ac/null_mesh.py": "ac session cli/gradients/ac",
    "bench/analog/cancel.cir bench/analog/common.cir bench/analog/latch.cir bench/analog/regen.cir": "transient",
    "bench/analog/osc.cir bench/analog/settle.cir bench/analog/skew.cir": "transient",
    "bench/analog/observe/alias.cir bench/analog/observe/driven.cir bench/analog/observe/hidden.cir": "transient",
    "bench/decision/threshold.py": "threshold",
    "bench/decision/chain.json bench/decision/race.json": "decision",
    "bench/fault/grid.py": "fault",
    "bench/fault/divider.mi": "fault tolerance paired",
    "bench/gradients/main.cpp bench/gradients/centered.hpp": "gradients/analog gradients/digital",
    "bench/gradients/experiment.py": "gradients/digital",
    "bench/linear/build.py": "bench/linear-anchors",
    "bench/linear/generate.py bench/linear/script.py": "cli/linear",
    "bench/noise/divider.cir": "noise noise_samples frontend",
    "bench/noise/bridge.cir bench/noise/tia.cir": "noise",
    "bench/noise/hidden.cir": "stability",
    "bench/sta/timing.py": "bench/sta",
    "bench/noise/filter.cir bench/noise/skew.cir": "noise noise_samples stability noise_reference",
    "bench/pdk/skyhd.py bench/pdk/skyfamily.py bench/pdk/skyanalog.py": "pdk skyfamily",
    "bench/ports/rc_bus.py": "ports",
    "bench/rc/worker.py bench/rc/waveform.py": "bench/rc",
    "bench/session/study.py": "python session study paired",
    "bench/session/after_launch.mi": "settled",
    "bench/session/which_transition.cir bench/session/width.py": "cli/session",
    "bench/sram/reference.cpp bench/sram/deck.py": "bench/sram",
    "bench/tolerance/grid.py bench/tolerance/verify.py": "tolerance",
    "bench/verify/audit.py bench/verify/benchmark.py bench/verify/runner.py": "bench/verify",
    "bench/verify/weak_ac.py": "bench/weak-ac bench/verify",
    "bench/verify/sensor_compare.py bench/verify/sharing.py": "bench/verify",
    "tools/spef.py python/mirch/spef.py python/mirch/_spef_reader.py": "spef",
    "python/mirch/_spef_index.py python/mirch/_spef_stitch.py python/mirch/_spef_terminal.py": "spef",
    "python/mirch/_spef_compact.py python/mirch/_spef_reduce.py python/mirch/_spef_assembly.py": "spef",
    "python/mirch/coupled.py": "coupled",
    "python/mirch/_channel_passivity.py python/mirch/_channel_ladder.py "
    "python/mirch/_channel_loewner.py python/mirch/_channel_storage.py "
    "python/mirch/_channel_states.py python/mirch/_channel_bus.py": "channel_fit",
    "python/mirch/_channel_physical.py python/mirch/_channel_skin.py": "channel_fit",
    "tools/fit_channel.py python/mirch/line_fit.py": "channel_fit",
    "python/mirch/channel.py": "channel_fit coupled",
    "examples/python/channel.py tests/channel_fit/shunt.cir": "channel_fit",
    "examples/filter.mi":
        "mi frontend terminal outline record study gradients noise noise_samples stage_charge bias trace profile",
    "examples/amplifier/amp.inc examples/amplifier/follower.inc": "amplifier",
    "examples/amplifier/gain.cir examples/amplifier/follower.cir": "amplifier",
    "examples/import_spice/sensor.cir": "help",
    "examples/cell/chain.cir": "feed terminal record profile",
    "examples/cell/mirror.cir": "session gradients/analog",
    "examples/import_spice/sweep.py": "import_spice",
    "examples/million.cir": "cli/parser/parallel charge",
    "examples/mi/probe/parts.mi examples/mi/probe/readout.mi": "mi_components",
    "examples/physics/coil.cir": "compiler cli/gradients/ac",
    "examples/physics/thermal.cir examples/physics/inverter.cir examples/physics/motion.cir": "compiler",
    "examples/physics/afterglow.cir": "thermal",
    "examples/physics/thermistor.cir": "thermistor",
})


def mapping(path, by_name):
    """Return selector keys and any reason they cannot stand alone."""
    if not (ROOT / path).is_file():
        return (), "missing or deleted"
    if path.endswith(".md"):
        return ("tool/links",), ""
    if path in INPUTS:
        return INPUTS[path], ""
    if path in by_name:
        return (path,), ""
    if path == "src/meter.hpp":
        return SOURCE_CHECKS["meter"], "shared measurement interface"
    if path.startswith("examples/spef/"):
        return ("spef",), ""
    if path.startswith("python/mirch/"):
        consumers = ("python", "session", "study", "decision", "stream")
        for extra in ("feedback", "comparison", "eye", "mismatch"):
            if extra in by_name or path == f"python/mirch/{extra}.py":
                consumers += (extra,)
        return consumers, ""
    if path == "examples/python/thermostat.py":
        return ("feedback",), ""
    if path in ("tests/python/stages_reference.py", "examples/python/stages.py", "examples/python/stages.mi"):
        return ("python",), "run the affected experiment separately"
    if path.startswith(("examples/python/", "tests/python/")):
        return ("python",), ""
    if path.startswith("tools/import_spice/"):
        return ("import_spice", "import_sin"), ""
    root, _, tail = path.partition("/")
    folder = tail.partition("/")[0]
    if root == "lab":
        if folder == "channel":
            return ("lab/channel", "line"), ""
        if folder in ("charge", "paired"):
            return (folder,), ""
        if "lab/" + folder in by_name:
            return ("lab/" + folder,), ""
    if root == "src" and Path(path).suffix in (".hpp", ".cpp"):
        component = Path(folder).stem
        if component in BROAD_CHECKS:
            keys, reason = BROAD_CHECKS[component], "shared or optional code"
        elif component in SOURCE_CHECKS:
            keys, reason = SOURCE_CHECKS[component], ""
        elif component in by_name:
            keys, reason = (component,), ""
        else:
            return (), "unmapped"
        if component in ("transient", "transient_feedback") and "transient_feedback" in by_name:
            keys += ("transient_feedback",)
        if component in ("affine_source", "parser", "hierarchy", "parameter_arithmetic") and "affine" in by_name:
            keys += ("affine",)
        # Explicit relationships complement a matching newly discovered suite.
        if component in by_name and component not in keys:
            keys += (component,)
        return keys, reason
    # Related checks for experiments cannot validate their driver or data.
    if root in ("bench", "tests") and folder in by_name:
        return (folder,), "run the affected experiment separately"
    if path == "bench/sta/handoff.py":
        return ("bench/sta",), "requires the PDK and timing reader"
    if path in ("tools/scoreboard.py", "tools/boss.py"):
        return ("scoreboard",), ""
    if path == "tools/pdk_module.py":
        return ("pdk",), "requires installed models"
    if path == "tools/models_check.py":
        return ("tool/references", "tool/modelcheck"), "requires installed models"
    return (), "unmapped"


def recommendation(path, by_name):
    """Resolve aliases conservatively even after a check disappears."""
    keys, reason = mapping(path, by_name)
    missing = [key for key in keys if key not in by_name]
    if missing:
        reason = "missing checks " + ", ".join(missing)
    return tuple(k for k in keys if k in by_name), reason


def affected(path, by_name):
    """Selectors usable without --partial."""
    keys, reason = recommendation(path, by_name)
    return keys if not reason else ()


def broader(paths):
    rebuild = any(not (ROOT / p).is_file() or p == "Makefile" for p in paths)
    command = "make -B check" if rebuild else "make check"
    return f"Run {command} and any affected optional suites."


def explain(checks, why, covers):
    by_name = selectors(checks)
    if covers is not None and covers not in checks:
        raise ValueError(f"Unknown check {covers!r}. Use --list.")
    paths = [str(Path(why))] if why is not None else sorted(snapshot())
    for path in paths:
        keys, reason = recommendation(path, by_name)
        ids = {name for key in keys for name in by_name[key]}
        if why is not None:
            print(f"{path}  " + ("related checks only" if reason else "focused checks"))
            for key in keys:
                label = "" if by_name[key] == {key} else key + " -> "
                print("  " + label + " ".join(sorted(by_name[key])))
            if reason:
                print(f"Broader verification needed ({reason}). {broader(paths)}")
        elif covers is not None:
            if covers in ids:
                print(path + ("  (partial)" if reason else ""))
        elif reason:
            print(f"{path}  ({reason})")


def select(checks, names, paths, *, partial=None):
    """Strict by default. Pass a list to collect unresolved paths and keep useful checks."""
    by_name = selectors(checks)
    selected = set()
    for name in names:
        if name not in by_name:
            match = difflib.get_close_matches(name, by_name, n=1)
            hint = f"Did you mean {match[0]!r}?" if match else "Use --list."
            raise ValueError(f"Unknown check {name!r}. {hint}")
        selected.update(by_name[name])
    broad = []
    for path in paths:
        keys, reason = recommendation(path, by_name)
        if reason:
            broad.append(path)
        for key in keys:
            selected.update(by_name[key])
    if broad:
        if partial is None or not selected:
            sample = ", ".join(repr(p) for p in broad[:3])
            extra = f" and {len(broad) - 3} more" if len(broad) > 3 else ""
            hint = " Use --partial for available checks." if selected else ""
            raise ValueError(f"Cannot focus {sample}{extra}. {broader(broad)}{hint}")
        partial.extend(broad)
    if "smoke" in selected:
        selected = {name for name in selected if not name.startswith("smoke/")}
    return [name for name in checks if name in selected]


def run(name, command, replay, args):
    if args.plan:
        print(f"{name}  {shlex.join(command)}")
        return
    directory = ROOT / "out" / "tests"
    directory.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=directory, prefix=name.replace("/", "-") + "-",
                                     suffix=".log", delete=False) as log:
        failed = False
        try:
            start = time.monotonic()
            proc = subprocess.run(command, cwd=ROOT, stdout=log, stderr=subprocess.STDOUT)
            if args.time:
                sys.stderr.write(f"{time.monotonic() - start:.3f}s  {name}\n")
            if proc.returncode:
                failed = True
                raise SystemExit("\n".join([
                    f"{name} failed (exit {proc.returncode})", *brief(log),
                    "Replay with " + shlex.join(["python3", "tools/test.py", *replay]),
                    "Log " + str(Path(log.name).relative_to(ROOT))]))
        finally:
            if not failed:
                Path(log.name).unlink()


def run_checks(checks, chosen, options, args):
    """Only overlap independent CLI drivers. Report failures in plan order."""
    cpus = len(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else os.cpu_count()
    workers = min(args.test_jobs, cpus or 1, 4)
    stopped = Event()

    def check(name):
        if stopped.is_set():
            return
        try:
            run(name, checks[name].command, options + [name], args)
        except (SystemExit, OSError):
            stopped.set()
            raise

    def independent(name):
        return name == "smoke" or name.startswith(("cli/", "smoke/"))

    for parallel, group in groupby(chosen, independent):
        if parallel and workers > 1 and not args.plan:
            # map rethrows in input order. Stop launching new commands after
            # a failure and join active drivers before printing its log.
            with ThreadPoolExecutor(workers) as pool:
                list(pool.map(check, group))
        else:
            for name in group:
                check(name)


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("checks", nargs="*", help="exact ID, test file or component such as feed")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--list", action="store_true", help="show check IDs")
    mode.add_argument("--why", metavar="PATH", help="show focused checks for a repository path")
    mode.add_argument("--covers", metavar="ID", help="list files associated with this check")
    mode.add_argument("--unmapped", action="store_true", help="list files requiring broader verification")
    mode.add_argument("--changed", dest="base", action="store_const", const="HEAD",
                      help="select from tracked and new files since HEAD")
    mode.add_argument("--since", dest="base", metavar="REV", help="compare working tree with REV")
    parser.add_argument("--partial", action="store_true",
                        help="run useful checks even with unresolved paths (exit 2 if incomplete)")
    parser.add_argument("--plan", action="store_true", help="show commands without running them")
    parser.add_argument("--time", action="store_true", help="show elapsed seconds for each command")
    parser.add_argument("--rebuild", action="store_true", help="ask Make to rebuild selected binaries")
    parser.add_argument("-j", metavar="N", type=int, default=4, help="parallel build jobs (default 4)")
    parser.add_argument("--test-jobs", metavar="N", type=int, default=1,
                        help="overlap up to N smoke and CLI checks (default 1, capped at 4 and available CPUs)")
    parser.add_argument("--no-build", action="store_true",
                        help="use existing binaries without consulting Make (used by make cli)")
    args = parser.parse_args()
    if args.test_jobs < 1:
        parser.error("--test-jobs must be positive")
    if args.no_build and args.rebuild:
        parser.error("--no-build conflicts with --rebuild")
    if args.j < 1:
        parser.error("-j must be positive")
    inspect = args.why is not None or args.covers is not None or args.unmapped
    if args.partial and args.base is None:
        parser.error("--partial requires --changed or --since REV")
    if inspect:
        if args.checks:
            parser.error("inspection takes no additional checks")
        explain(catalog(), args.why, args.covers)
        return
    if args.base is None and not (args.checks or args.list):
        parser.error("choose a check, --list, --changed or --since REV")
    if args.list and args.checks:
        parser.error("--list takes no checks")
    before = snapshot() if args.base is not None and not args.plan else None
    checks = catalog()
    if args.list:
        print(textwrap.fill(" ".join(checks), width=96, break_long_words=False))
        return
    paths = changed(args.base) if args.base is not None else []
    unresolved = [] if args.partial else None
    chosen = select(checks, args.checks, paths, partial=unresolved)
    if unresolved:
        print("Partial selection. " + broader(unresolved), file=sys.stderr)
        by_name = selectors(checks)
        for path in unresolved:
            print(f"  {path!r} ({recommendation(path, by_name)[1]})", file=sys.stderr)
    if not chosen:
        verify(before)
        print(f"No changes since {args.base}. No checks selected.", file=sys.stderr)
        return
    if not __debug__ and not args.plan:
        parser.error("Python assertions disabled. Unset PYTHONOPTIMIZE and omit -O.")
    targets = sorted({target for name in chosen for target in checks[name].build})
    options = (["--rebuild"] if args.rebuild else []) + ([f"-j{args.j}"] if args.j != 4 else [])
    if args.no_build:
        if args.base is not None and targets and not args.plan:
            parser.error("--no-build cannot verify binaries for --changed or --since. Omit --no-build.")
        options.append("--no-build")
    elif targets:
        make = ["make", "-s", f"-j{args.j}"] + (["-B"] if args.rebuild else [])
        run("build", make + targets, options + chosen, args)
        verify(before)
    run_checks(checks, chosen, options, args)
    verify(before)
    if unresolved:
        raise SystemExit(2)


if __name__ == "__main__":
    try:
        main()
    except BrokenPipeError:
        sys.exit(1)
    except (OSError, ValueError, SyntaxError) as exc:
        sys.exit(f"test: {exc}")
    except KeyboardInterrupt:
        sys.exit(130)
