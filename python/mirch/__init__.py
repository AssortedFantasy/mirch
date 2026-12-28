"""Ask a running Mirch simulator about one frozen circuit at a time."""

from contextlib import contextmanager
from dataclasses import dataclass, replace
from itertools import islice
from math import isfinite
from os import getpid
from pathlib import Path
from threading import current_thread
from typing import Callable, Iterable, Iterator, Mapping

from . import _analysis
from ._pool import Pool, prepare
from ._worker import WorkerError
from ._corners import ProcessCorners

__all__ = ["study", "ask_many", "Design", "Answer", "CaseError", "WorkerError", "ProcessCorners"]


class CaseError(RuntimeError):
    """Mirch rejected the input (solve='not_run') or failed to solve it ('failed')."""

    def __init__(self, row):
        self.row = row
        self.solve = row["solve"]
        self.code = row["error"]["code"]
        super().__init__(f"{self.code} {row['error']['message']}")


@dataclass(frozen=True)
class Answer:
    """A successful solve. Individual measurements can still be unavailable."""

    row: dict

    @property
    def complete(self) -> bool:
        return self.row["status"] == "ok"

    def sweep(self, unit: str) -> Iterator[tuple[float, "Answer"]]:
        """Iterate over the drive and each point's scalar results in sweep order."""
        axis = self.row.get("sweep")
        if not axis or axis["unit"] != unit:
            raise ValueError(f"Expected a DC sweep in {unit}")
        for point in axis["points"]:
            complete = all(r["status"] == "ok" for r in point["results"].values())
            yield point["value"], Answer(dict(point, solve="ok", status="ok" if complete else "incomplete"))

    def status(self, name: str) -> str:
        if "sweep" in self.row:
            raise ValueError("Read each DC point with answer.sweep(unit)")
        if self.row.get("analysis") == "noise":
            return self.row["results"][name]["input_status"]
        return self.row["results"][name]["status"]

    def s(self, receiver: int, drive: int) -> tuple[tuple[float, complex], ...]:
        """S21 is s(2, 1). Return (Hz, complex power-wave ratio) in request order."""
        size = len(self.row["ports"])
        for index in (receiver, drive):
            if type(index) is not int or not 1 <= index <= size:
                raise ValueError(f"Expected a port index from 1 to {size}")
        return tuple((p["hz"], complex(*p["s"][receiver-1][drive-1])) for p in self.row["points"])

    def value(self, name: str, unit: str) -> float:
        """Require an available measurement in the given SI unit."""
        if "sweep" in self.row:
            raise ValueError("Read each DC point with answer.sweep(unit)")
        if self.row.get("analysis") in ("bias", "noise", "scattering"):
            raise ValueError("This analysis returns a report. Read answer.row for its fields.")
        measurement = self.row["results"][name]
        if measurement["status"] != "ok":
            raise ValueError(f"{name} {measurement['status']}")
        if measurement["unit"] != unit:
            raise ValueError(f"{name} expected {unit}, received {measurement['unit']}")
        return measurement["value"]


@dataclass(frozen=True)
class Design:
    """An immutable set of edits. An ask always starts from the original deck."""

    _submit: Callable
    _checked: bool
    edits: tuple[tuple[str, str], ...] = ()
    _experiment: str = ""
    _analysis: tuple[str, ...] = ()

    def edit(self, field: str, value: str | float) -> "Design":
        """Return a new design with this field set. Later edits replace earlier ones."""
        literal = str(value)
        if not field or "=" in field or not literal:
            raise ValueError("Expected a parameter or device field and a value")

        def key(name):
            return name if self._checked or not name.isascii() else name.lower()

        other = tuple(item for item in self.edits if key(item[0]) != key(field))
        return replace(self, edits=other + ((field, literal),))

    def experiment(self, name: str) -> "Design":
        """Keep the edits and select a different experiment in a .mi file."""
        if not name or not self._checked:
            raise ValueError("Expected a named experiment in a checked .mi file")
        return replace(self, _experiment=name)

    def bias(self, device: str | None = None) -> "Design":
        """Request DC nodes and device details, or only one selected device."""
        if device is not None and (not isinstance(device, str) or not device):
            raise ValueError("Expected a device name")
        return replace(self, _analysis=("--bias",) if device is None else ("--bias", device))

    def ports(self, *ports: str, freq=None, linear=None, band=None) -> "Design":
        """Measure POS,NEG,Z ports in order. Supply frequencies or a (low, high, count) grid."""
        return replace(self, _analysis=_analysis.ports(ports, freq, linear, band))

    def noise(self, source: str | None = None, *, band=None, observe=(), contributors=False,
              sampled=False, kelvin=None, mute=(), inject=(), cross=(), differences=(),
              aperture=None, reference=None, source_resistor=None) -> "Design":
        """Select spectral noise for a drive, or RC sample differences (first, second, lag)."""
        return replace(self, _analysis=_analysis.noise(
            source, band, observe, contributors, sampled, kelvin, mute, inject, cross,
            differences, aperture, reference, source_resistor))

    def ask(self, /, **probes: str) -> Answer:
        """Run once, adding any named measurements to the ones in the deck."""
        answer, = self._submit((self,), probes)
        if isinstance(answer, CaseError):
            raise answer
        return answer


def ask_many(designs: Iterable[Design], *, probes: Mapping[str, str] | None = None,
             chunk_size: int = 32, jobs: int = 1) -> Iterator[Answer | CaseError]:
    """Ask independent designs from one study in order, in bounded chunks.

    A rejected case yields CaseError. A worker failure raises WorkerError.
    Use up to jobs persistent simulator processes (at most one per design).
    Each chunk is fully received and checked before yielding its first item.
    """
    if type(chunk_size) is not int or not 1 <= chunk_size <= 128:
        raise ValueError("Expected a chunk size from 1 to 128")
    if type(jobs) is not int or not 1 <= jobs <= 128:
        raise ValueError("Expected jobs from 1 to 128")
    extra = dict(probes) if probes is not None else {}
    source = iter(designs)
    submit = None
    while chunk := tuple(islice(source, chunk_size)):
        for design in chunk:
            if not isinstance(design, Design):
                raise TypeError("Expected designs from one study")
            if submit is None:
                submit = design._submit
            elif design._submit is not submit:
                raise ValueError("Expected designs from one study")
        yield from submit(chunk, extra, jobs)


def _snapshot(record, deck, generic, module):
    """Capture immutable identities separately from the caller's mutable reply."""
    try:
        request = record["request"]
        inputs = record["inputs"]
        loaded = record.get("osdi", {})
        if module is not None and loaded.get("path") != str(module):
            raise WorkerError("worker recorded a different OSDI module")
        if (record["schema"] != "mirch.record.v1" or inputs[0]["path"] != deck
                or request["strategy"] != ("generic" if generic else "auto")
                or request["dialect"] != ("mi" if deck.endswith(".mi") else "native")
                or request["reuse"] is not True):
            raise WorkerError("unexpected solver or deck in the record")
        return (record["build"]["sha256"], loaded.get("sha256"),
                frozenset((src["path"], src["sha256"]) for src in inputs))
    except (KeyError, IndexError, TypeError, AttributeError) as error:
        raise WorkerError("incomplete solver record") from error


@contextmanager
def study(path: str | Path, *, mirch: str | Path, experiment: str | None = None,
          probes: Mapping[str, str] | None = None, osdi: str | Path | None = None,
          generic: bool = False, record: bool = False, timeout: float = 120) -> Iterator[Design]:
    """Freeze a circuit on the first ask. Reopen to pick up file changes.

    Pass explicit paths to the simulator and any trusted OSDI module. Each
    ask and final shutdown have a timeout in seconds. Catch CaseError inside
    the context to try another edit. A WorkerError ends the study.
    """
    if not (timeout > 0 and isfinite(timeout)):
        raise ValueError("Expected a finite positive timeout in seconds")
    deck = str(Path(path).absolute())
    checked = deck.endswith(".mi")
    shared = dict(probes) if probes is not None else {}
    command = [Path(mirch).absolute()]
    module = None if osdi is None else Path(osdi).absolute()
    if module is not None:
        # A kit launcher supplies its default module unless this comes first.
        command.extend(["--osdi", module])
    command.extend(["--stream", "--reuse"])
    if checked:
        command.append("--mi")
    if generic:
        command.append("--generic")
    if record:
        command.append("--record")

    owner = current_thread()
    pid = getpid()
    pool = Pool(command, timeout, record)
    snapshot = None
    count = 0
    closed = False

    def answer(row, extra):
        nonlocal snapshot
        if record and "record" in row:
            current = _snapshot(row["record"], deck, generic, module)
            if snapshot is None:
                snapshot = current
            # A changed library section may need fewer frozen includes.
            if current[:2] != snapshot[:2] or not current[2] <= snapshot[2]:
                raise WorkerError("solver, module or input changed during a frozen study")
        if row["solve"] == "ok":
            # Noise can select only a subset of bound measurements. Its
            # observations are validated against the analysis request.
            if row.get("analysis") in ("bias", "scattering", "noise"):
                return Answer(row)
            sample = row["sweep"]["points"][0] if "sweep" in row else row
            missing = (shared.keys() | extra.keys()) - sample["results"].keys()
            if missing:
                raise WorkerError(f"missing measurement {min(missing)}")
            return Answer(row)
        return CaseError(row)

    def submit(designs, extra, jobs=1):
        nonlocal count, closed
        if closed:
            raise RuntimeError("Study has closed")
        if getpid() != pid or current_thread() is not owner:
            raise RuntimeError("Use one study per process and thread")
        questions = []
        for group in (shared, extra):
            for name, expression in group.items():
                if not name or any(c.isspace() for c in name):
                    raise ValueError("Expected a measurement name without whitespace")
                text = f"{name} = {expression}" if checked else f"{name} {expression}"
                questions.extend(["--ask", text])

        # Only the first row names the file, even after a bad edit.
        def specification(index, design):
            args = [f"{name}={value}" for name, value in design.edits]
            if design._experiment:
                args.extend(["--experiment", design._experiment])
            args.extend(questions)
            args.extend(design._analysis)
            return str(index + 1), "-" if index else deck, args, design._experiment

        requests = prepare(specification(i, design) for i, design in enumerate(designs, count))
        try:
            rows = pool.ask(requests, jobs)
            answers = [answer(row, extra) for row in rows]
            count += len(rows)
            return answers
        except (OSError, RuntimeError) as error:
            closed = True
            pool.close()
            case = str(count + 1)
            if len(designs) > 1:
                case += "-" + str(count + len(designs))
            raise WorkerError(f"request {case}: {error}") from error
        except BaseException:
            # An interrupted transfer can leave a reply in the pipe.
            closed = True
            pool.close()
            raise

    base = Design(submit, checked)
    try:
        yield base if experiment is None else base.experiment(experiment)
        if getpid() == pid and count and not closed:
            pool.finish()
    finally:
        closed = True
        if getpid() == pid:
            pool.close()
