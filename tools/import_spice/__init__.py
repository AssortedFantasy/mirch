"""Inspect an ngspice input as data. No file resolution or simulation."""
from dataclasses import dataclass, field
import re

from .gain import Gain, expand
from .hierarchy import Hierarchy
from .models import declare
from .source import Includes, Statement, _code, inventory, lines, looks_like_library
from .standalone import ac_measurement, analysis, fill_pulse, fourier, measurement
from .values import compact, native_value


@dataclass
class Job:
    id: str
    line: int
    analysis: str
    requests: list[int] = field(default_factory=list)
    status: str = "blocked"
    native: str | None = None
    observations: list[str] = field(default_factory=list)


@dataclass
class Plan:
    title: str
    statements: list[Statement]
    jobs: list[Job]
    issues: list[str]
    status: str
    library: bool
    fragment: str | None = None
    warnings: list[str] = field(default_factory=list)

    def native(self, job_id=None):
        """Return a reviewed job or library. Refuse any incomplete plan."""
        if self.status != "ready":
            problem = next((f"line {s.location()} {s.detail}" for s in self.statements
                            if s.status in ("blocked", "unhandled")), None)
            raise ValueError(problem or self.issues[0])
        if self.library:
            if job_id not in (None, "LIB"):
                raise ValueError("use --emit LIB for a library with no analysis")
            return self.fragment
        if job_id in (None, "run") and len(self.jobs) == 1:
            return self.jobs[0].native
        for job in self.jobs:
            if job.id == job_id:
                return job.native
        raise ValueError("choose a job from " + ", ".join(j.id for j in self.jobs))


_CIRCUIT = {"device", "parameter", "instance", "subcircuit", "global"}
_ANALYSES = {".op", ".tran", ".ac", ".dc", ".noise", ".tf", ".pz", ".disto", ".sens", ".sp", ".pss"}
_OUTPUTS = {".print", ".plot", ".save", ".meas", ".measure", ".four", ".probe", ".printbias"}


def _classify(row, hierarchy, jobs, pending, models):
    code = _code(row)
    words = code.split()
    command = words[0].lower()
    if hierarchy.current.name:
        row.scope = f"subckt {hierarchy.current.name}"
    if not command.startswith(".") or command in (".param", ".subckt", ".model", ".tran", ".ac"):
        code = compact(code)
        words = code.split()
    if command in (".include", ".inc", ".lib", ".hdl", ".pre_osdi"):
        row.mark("dependency", "blocked", "External dependency left unopened. Review its contents separately.")
        return
    if hierarchy.classify(row, code, command):
        return
    if command in _ANALYSES:
        job = Job(f"J{len(jobs) + 1}", row.line, command[1:])
        jobs.append(job)
        row.kind = "analysis"
        pending.append((job, row, words))
    elif command == ".step":
        row.mark("directive", "blocked", "For a compatible single-analysis SPICE deck, "
                 "run parameter and temperature cases with mirch step --legacy. See docs/step.md.")
    elif command in _OUTPUTS:
        row.kind = "output"
    elif command == ".model":
        row.kind = "model"
        scope = hierarchy.current
        if scope is hierarchy.root and re.match(r"\.model\s+\S+\s+gain\s*\(", code, re.I):
            key, model = Gain.parse(code, row, scope)
            if key in scope.models:
                raise ValueError(f"duplicate model {key}")
            scope.models[key] = "gain"
            models[key] = model
            row.mark("model", "mapped", model.describe())
        else:
            row.mark("model", "mapped", declare(scope, row, code))
    elif command.startswith("a"):
        row.kind = "device"  # Resolve forward model references after reading the deck.
    elif command.startswith("."):
        row.mark("directive", "blocked", "Resolve this directive and its effect on the circuit before migration.")
    else:
        row.kind = "device"
        scope = hierarchy.current
        row.mark("device", "mapped", scope.circuit.add(row, code, scope))


def _output(row, scope, jobs, specs, warnings):
    words = re.sub(r"\s*=\s*", "=", compact(_code(row))).split()
    directive = words[0].lower()
    if (directive in (".meas", ".measure") and len(words) == 4
            and "." + words[1].lower() not in _ANALYSES and words[3].lower().startswith("at=")):
        # Route native point samples through the same probe and bounds checks.
        words = [directive, "tran", words[1], "find", *words[2:]]
    if directive == ".probe":
        if len(jobs) != 1 or jobs[0].analysis != "ac":
            raise ValueError("bind .probe to one standalone AC job before migration")
        words.insert(1, "ac")
    if len(words) < 3:
        raise ValueError("no explicit scalar request with a matching analysis")
    target = "tran" if directive == ".four" else words[1].lower()
    matches = [j for j in jobs if j.analysis == target]
    if len(matches) != 1:
        raise ValueError("expected one matching standalone analysis")
    job = matches[0]
    job.requests.append(row.line)
    if job.id not in specs:
        raise ValueError("analysis is unsupported")
    if directive == ".four":
        command = fourier(scope, words, specs[job.id][1])
        job.observations.append(command)
        row.mark("output", "mapped", command)
        warnings.append(f"Line {row.location()} uses Mirch's final-period projection through harmonic 9. "
                        "Check the original Fourier settings and interpolation.")
        return
    if job.analysis == "tf":
        raise ValueError(".tf already returns gain, rin and rout. Review additional output requests separately.")
    if job.analysis == "ac" and directive in (".meas", ".measure"):
        translated = [ac_measurement(scope, words, specs[job.id][0])]
        warnings.append(f"Line {row.location()} reduces projected samples by linear interpolation "
                        "in Hz. Check the grid resolution and crossing direction.")
    elif directive in (".meas", ".measure"):
        translated = [measurement(scope, words, specs[job.id][1])]
        if words[3].lower() == "deriv":
            warnings.append(f"Line {row.location()} uses Mirch's sampled DERIV. "
                            "ngspice 47 does not implement this measurement.")
    elif directive == ".print" and job.analysis in ("op", "dc"):
        translated = [f".measure print_{row.line}_{i} {scope.circuit.probe(p)}"
                      for i, p in enumerate(words[2:], start=1)]
    elif directive in (".print", ".plot", ".probe") and job.analysis == "ac":
        translated = []
        for i, expr in enumerate(words[2:], start=1):
            key = f"{directive[1:]}_{row.line}_{i}"
            projection = scope.circuit.ac_projection(expr)
            if projection:
                translated.append(f".measure {key} {projection}")
                continue
            probe = scope.circuit.ac_probe(expr) if directive == ".probe" else scope.circuit.probe(expr)
            for part in ("real", "imag"):
                translated.append(f".measure {key}_{part} {probe} {part}")
        warnings.append(f"Line {row.location()} maps {directive} to AC values. "
                        "Handle plots, display and file output in the caller.")
    else:
        raise ValueError("choose scalar probes explicitly or handle waveform recording and display in Python")
    if job.analysis == "ac" and any(re.search(r"\b[vi]p\(", t, re.I) for t in translated):
        warnings.append(f"Line {row.location()} uses degrees for phase results. Literal phase thresholds "
                        "were read in radians and converted to degrees.")
    taken = {s.split()[1].lower() for s in job.observations if s.startswith(".measure ")}
    for command in translated:
        name = command.split()[1].lower()
        if name in taken:
            raise ValueError(f"duplicate observation {name}")
        taken.add(name)
    job.observations.extend(translated)
    row.mark("output", "mapped", "  ".join(translated))


def _defaults(circuit, job):
    """Use physical names for bias and frequency-domain observations."""
    for key, name in circuit.nodes.items():
        if key == "0":
            continue
        if job.analysis in ("op", "dc"):
            job.observations.append(f".measure node_{name} v({name})")
        if job.analysis == "ac":
            for part in ("real", "imag"):
                job.observations.append(f".measure node_{name}_{part} v({name}) {part}")
    if job.analysis in ("op", "dc"):
        for name in circuit.branches.values():
            job.observations.append(f".measure branch_{name} i({name})")


def plan(text: str, *, library: bool | None = None, includes: dict[str, str] | None = None,
         strip_control: bool = False) -> Plan:
    """Inventory a deck or declaration library, using only supplied text."""
    return _plan(text, library, Includes(includes), strip_control)


def _plan(text, library, inputs, strip_control):
    title, original = lines(text, titled=not library)
    if library is None:
        library = looks_like_library(title, original)
    rows, warnings = [], []
    ended = False
    hierarchy = Hierarchy()
    circuit = hierarchy.root.circuit
    jobs, pending, issues, models = [], [], [], {}
    for row in inventory(original, hierarchy, inputs, issues, strip_control):
        rows.append(row)
        code = _code(row)
        words = code.split()
        command = words[0].lower() if words else ""
        if ended:
            row.scope = "after_end"
            row.mark("trailing", "blocked", "Review content after .end separately.")
        elif row.kind == "control":
            if command == ".control" and row.status == "stripped":
                warnings.append(row.detail)
        elif not code and row.text.strip().startswith((";", "//", "$")):
            row.mark("comment", "metadata", "Comment.")
        elif not code or not row.text.isascii() or any(ord(c) < 32 and c not in "\t\n" for c in row.text):
            row.mark("unknown", "blocked", "Review non-ASCII, control characters or an empty continuation.")
        elif row.source and command in _ANALYSES | _OUTPUTS | {".end"}:
            row.mark("directive", "blocked", "Keep analyses, outputs and .end in the main input.")
        elif code.lower() == ".end":
            ended = True
            row.mark("end", "metadata", "End of input.")
        else:
            try:
                _classify(row, hierarchy, jobs, pending, models)
            except ValueError as exc:
                row.status, row.detail = "blocked", str(exc)
    if inputs.unused:
        issues.append(f"Unused include bindings: {sorted(inputs.unused)!r}. Match literal .include names.")
    if hierarchy.current.name:
        issues.append(f"Expected .ends {hierarchy.current.name} before .end.")
    warnings.extend(hierarchy.validate())
    private = set()
    for row in rows:
        if row.kind == "device" and _code(row).lower().startswith("a"):
            try:
                row.mark("device", "mapped", expand(circuit, _code(row), models, private))
            except ValueError as exc:
                row.status, row.detail = "blocked", str(exc)
    if library:
        if not hierarchy.scopes and not hierarchy.root.models:
            issues.append("A library needs at least one .subckt or .model.")
        if jobs or circuit.devices or models:
            issues.append("Use a standalone deck for top-level devices, analyses and XSPICE gain models.")
    else:
        if not ended:
            issues.append("Expected .end at the end of a complete standalone deck.")
        if not jobs:
            issues.append("No standalone analysis. Add .op, .tran, .dc, .tf or .ac outside .control, "
                          "or use --library for definitions without a title or analysis.")
        if len(jobs) != len({j.analysis for j in jobs}):
            issues.append("Repeated analysis types need explicit job and output bindings.")
        if not circuit.devices:
            issues.append("No directly translatable devices.")
        elif "0" not in circuit.nodes:
            issues.append("No explicit ground 0 in the translated devices.")
    # A sweep can name a source declared later or in a supplied file.
    specs = {}
    for job, row, words in pending:
        try:
            specs[job.id] = analysis(words, hierarchy.root.nominal, rows, circuit)
            row.mark("analysis", "mapped", specs[job.id][0])
            if job.analysis == "tran" and words[1].lower().startswith("to="):
                # No positional TSTEP. Preserve native PULSE defaults.
                warnings.append(f"Line {row.location()} uses native .tran syntax. "
                                "The importer still consumes a title and uses ngspice scales.")
            elif job.analysis == "tran":
                step = native_value(words[1])
                for device in rows:
                    if device.kind == "device" and device.status == "mapped":
                        fill_pulse(device, step)
        except ValueError as exc:
            row.status, row.detail = "blocked", str(exc)
    for row in rows:
        if row.kind == "output":
            try:
                _output(row, hierarchy.root, jobs, specs, warnings)
            except ValueError as exc:
                row.status, row.detail = "unhandled", str(exc)
    for job, row, _ in pending:
        if job.id in specs and job.analysis in ("ac", "dc"):
            if not job.requests:
                _defaults(circuit, job)
            readings = len(job.observations)
            if job.analysis == "ac":
                # FIND WHEN and TRIG/TARG each bind a second sampled probe.
                readings += sum(" trig " in line or " find " in line and " when " in line
                                for line in job.observations)
            if readings * specs[job.id][1] > 1_000_000:
                row.status, row.detail = "blocked", "Reduce the grid or observations to at most 1000000 readings."
    if issues or any(r.status == "blocked" for r in rows):
        status = "blocked"
    elif any(r.status == "unhandled" for r in rows):
        status = "partial"
    else:
        status = "ready"
    result = Plan(title, rows, jobs, issues, status, library, warnings=warnings)
    for job in jobs:
        job.status = status
    if status == "ready":
        cards = [r.detail for r in rows if r.kind in _CIRCUIT
                 or (r.kind == "model" and r.detail.startswith(".model "))]
        if library:
            result.fragment = "\n".join(cards) + "\n"
        for job in jobs:
            if not job.observations:
                _defaults(circuit, job)
            job.native = "\n".join([*cards, specs[job.id][0], *job.observations, ".end"]) + "\n"
    return result
