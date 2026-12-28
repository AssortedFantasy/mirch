"""Inspect an ngspice input as data. No file resolution or simulation."""
from dataclasses import dataclass, field
import re

from .gain import Gain, expand
from .hierarchy import Hierarchy
from .models import declare
from .standalone import analysis, measurement
from .values import compact


@dataclass
class Statement:
    line: int
    end_line: int
    text: str
    scope: str = "deck"
    kind: str = "unknown"
    status: str = "blocked"
    detail: str = ""

    def mark(self, kind, status, detail):
        self.kind, self.status, self.detail = kind, status, detail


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

    def native(self, job_id=None):
        """Return one reviewed standalone recipe. Refuse any incomplete plan."""
        if self.status != "ready":
            problem = next((f"line {s.line} {s.detail}" for s in self.statements
                            if s.status in ("blocked", "unhandled")), None)
            raise ValueError(problem or self.issues[0])
        if job_id is None and len(self.jobs) == 1:
            return self.jobs[0].native
        for job in self.jobs:
            if job.id == job_id:
                return job.native
        raise ValueError("choose a job from " + ", ".join(j.id for j in self.jobs))


def _lines(text):
    rows = text.replace("\r\n", "\n").split("\n")
    title = rows[0]
    statements = []
    i = 1
    while i < len(rows):
        start = i
        code = rows[i].strip(" \t")
        i += 1
        if not code or code.startswith("*"):
            continue
        if not code.startswith((";", "//", "$")):
            while i < len(rows) and rows[i].lstrip(" \t").startswith("+"):
                i += 1
        statements.append(Statement(start + 1, i, "\n".join(rows[start:i])))
    return title, statements


def _code(row):
    # Keep the original lines for review. Strip deck comments before joining
    # continuations. Quoted or dynamic expressions never translate.
    lines = [re.split(r";|//|(?<!\S)\$", line, 1)[0].strip()
             for line in row.text.split("\n")]
    return " ".join([lines[0]] + [s[1:].strip() for s in lines[1:]]).strip()



_ANALYSES = {".op", ".tran", ".ac", ".dc", ".noise", ".tf", ".pz", ".disto", ".sens", ".sp", ".pss"}
_OUTPUTS = {".print", ".plot", ".save", ".meas", ".measure", ".four", ".probe", ".printbias"}


def _classify(row, hierarchy, jobs, specs, models):
    code = _code(row)
    words = code.split()
    command = words[0].lower()
    if not command.startswith(".") or command in (".param", ".subckt", ".model", ".tran", ".ac"):
        code = compact(code)
        words = code.split()
    if hierarchy.classify(row, code, command):
        return
    if command in (".include", ".inc", ".lib", ".hdl", ".pre_osdi"):
        row.mark("dependency", "blocked", "External dependency left unopened. Review its contents separately.")
    elif command in _ANALYSES:
        job = Job(f"J{len(jobs) + 1}", row.line, command[1:])
        jobs.append(job)
        row.kind = "analysis"
        specs[job.id] = analysis(words, hierarchy.root.nominal)
        row.mark("analysis", "mapped", specs[job.id][0])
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


def _output(row, scope, jobs, specs):
    words = re.sub(r"\s*=\s*", "=", compact(_code(row))).split()
    if len(words) < 3:
        raise ValueError("no explicit scalar request with a matching analysis")
    matches = [j for j in jobs if j.analysis == words[1].lower()]
    if len(matches) != 1:
        raise ValueError("expected one matching standalone analysis")
    job = matches[0]
    job.requests.append(row.line)
    if job.id not in specs:
        raise ValueError("analysis is unsupported")
    if words[0].lower() in (".meas", ".measure"):
        translated = [measurement(scope, words, specs[job.id][1])]
    elif words[0].lower() == ".print" and job.analysis == "op":
        translated = [f".measure print_{row.line}_{i} {scope.circuit.probe(p)}"
                      for i, p in enumerate(words[2:], start=1)]
    else:
        raise ValueError("choose scalar probes explicitly or handle waveform recording and display in Python")
    taken = {s.split()[1].lower() for s in job.observations}
    for command in translated:
        name = command.split()[1].lower()
        if name in taken:
            raise ValueError(f"duplicate observation {name}")
        taken.add(name)
    job.observations.extend(translated)
    row.mark("output", "mapped", "  ".join(translated))


def _defaults(circuit, job):
    """Use physical names for bias and single-frequency voltages."""
    for key, name in circuit.nodes.items():
        if key == "0":
            continue
        if job.analysis == "op":
            job.observations.append(f".measure node_{name} v({name})")
        if job.analysis == "ac":
            for part in ("real", "imag"):
                job.observations.append(f".measure node_{name}_{part} v({name}) {part}")
    if job.analysis == "op":
        for name in circuit.branches.values():
            job.observations.append(f".measure branch_{name} i({name})")


def plan(text: str) -> Plan:
    """Inventory one complete file. Never follow includes or enter control code."""
    title, rows = _lines(text)
    control = ended = False
    hierarchy = Hierarchy()
    circuit = hierarchy.root.circuit
    jobs, specs, issues, models = [], {}, [], {}
    for row in rows:
        code = _code(row)
        words = code.split()
        command = words[0].lower() if words else ""
        if ended:
            row.scope = "after_end"
            row.mark("trailing", "blocked", "Review content after .end separately.")
        elif control or command == ".control":
            row.scope = "control"
            row.mark("control", "blocked", "Inert. Move orchestration and reporting into the calling program.")
            control = command != ".endc"
        elif not code and row.text.strip().startswith((";", "//", "$")):
            row.mark("comment", "metadata", "Comment.")
        elif not code or not row.text.isascii() or any(ord(c) < 32 and c not in "\t\n" for c in row.text):
            row.mark("unknown", "blocked", "Review non-ASCII, control characters or an empty continuation.")
        elif code.lower() == ".end":
            ended = True
            row.mark("end", "metadata", "End of standalone deck.")
        else:
            try:
                _classify(row, hierarchy, jobs, specs, models)
            except ValueError as exc:
                row.status, row.detail = "blocked", str(exc)
    if hierarchy.current.name:
        issues.append(f"Expected .ends {hierarchy.current.name} before .end.")
    hierarchy.validate()
    private = set()
    for row in rows:
        if row.kind == "device" and _code(row).lower().startswith("a"):
            try:
                row.mark("device", "mapped", expand(circuit, _code(row), models, private))
            except ValueError as exc:
                row.status, row.detail = "blocked", str(exc)
    if control:
        issues.append("Unclosed .control block.")
    if not ended:
        issues.append("Expected .end at the end of a complete standalone deck.")
    if not jobs:
        issues.append("No standalone analysis. A library or fragment needs a separate experiment.")
    if len(jobs) != len({j.analysis for j in jobs}):
        issues.append("Repeated analysis types need explicit job and output bindings.")
    if not circuit.devices:
        issues.append("No directly translatable devices.")
    elif "0" not in circuit.nodes:
        issues.append("No explicit ground 0 in the translated devices.")
    for row in rows:
        if row.kind == "output":
            try:
                _output(row, hierarchy.root, jobs, specs)
            except ValueError as exc:
                row.status, row.detail = "unhandled", str(exc)
    if issues or any(r.status == "blocked" for r in rows):
        status = "blocked"
    elif any(r.status == "unhandled" for r in rows):
        status = "partial"
    else:
        status = "ready"
    for job in jobs:
        job.status = status
        if status == "ready":
            if not job.observations:
                _defaults(circuit, job)
            cards = [r.detail for r in rows if r.kind in ("device", "parameter", "instance", "subcircuit")
                     or (r.kind == "model" and r.detail.startswith(".model "))]
            cards.extend([specs[job.id][0], *job.observations, ".end"])
            job.native = "\n".join(cards) + "\n"
    return Plan(title, rows, jobs, issues, status)
