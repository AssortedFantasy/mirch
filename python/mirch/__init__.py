"""Ask a running Mirch simulator about one frozen circuit at a time."""

from contextlib import contextmanager
from dataclasses import dataclass, replace
from math import isfinite
from os import getpid
from pathlib import Path
from threading import current_thread
from typing import Callable, Iterator, Mapping

from ._worker import Worker, WorkerError
from ._corners import ProcessCorners

__all__ = ["study", "Design", "Answer", "CaseError", "WorkerError", "ProcessCorners"]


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

    def status(self, name: str) -> str:
        return self.row["results"][name]["status"]

    def value(self, name: str, unit: str) -> float:
        """Require an available measurement in the given SI unit."""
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

    def ask(self, /, **probes: str) -> Answer:
        """Run once, adding any named measurements to the ones in the deck."""
        return self._submit(self.edits, self._experiment, probes)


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
    worker = snapshot = None
    count = 0
    closed = False

    def submit(edits, selection, extra):
        nonlocal worker, snapshot, count, closed
        if closed:
            raise RuntimeError("Study has closed")
        if getpid() != pid or current_thread() is not owner:
            raise RuntimeError("Use one study per process and thread")
        args = [f"{name}={value}" for name, value in edits]
        if selection:
            args.extend(["--experiment", selection])
        for group in (shared, extra):
            for name, expression in group.items():
                if not name or any(c.isspace() for c in name):
                    raise ValueError("Expected a measurement name without whitespace")
                text = f"{name} = {expression}" if checked else f"{name} {expression}"
                args.extend(["--ask", text])

        # Never name the file again, even after a bad edit. Doing so could
        # silently compare two versions of a library in a single study.
        case = str(count + 1)
        try:
            if worker is None:
                worker = Worker(command, None)
            row = worker.ask(case, "-" if count else deck, args, selection, timeout, record=record)
            count += 1
            if row["solve"] != "ok" and row["error"]["code"] == "E_INTERNAL":
                raise WorkerError("E_INTERNAL " + row["error"]["message"])
            if record and row["solve"] != "not_run":
                current = _snapshot(row["record"], deck, generic, module)
                if snapshot is None:
                    snapshot = current
                # A changed library section may need fewer frozen includes.
                if current[:2] != snapshot[:2] or not current[2] <= snapshot[2]:
                    raise WorkerError("solver, module or input changed during a frozen study")
            if row["solve"] == "ok":
                missing = (shared.keys() | extra.keys()) - row["results"].keys()
                if missing:
                    raise WorkerError(f"missing measurement {min(missing)}")
                return Answer(row)
        except (OSError, WorkerError) as error:
            closed = True
            if worker is not None:
                worker.close()
                message = worker.diagnostic(error)
            else:
                message = str(error)
            raise WorkerError(f"request {case}: {message}") from error
        except (KeyboardInterrupt, SystemExit):
            # An interrupted transfer can leave a reply in the pipe.
            closed = True
            if worker is not None:
                worker.close()
            raise
        raise CaseError(row)

    base = Design(submit, checked)
    try:
        yield base if experiment is None else base.experiment(experiment)
        if getpid() == pid and worker is not None and count and not closed:
            try:
                worker.finish(timeout)
            except (OSError, WorkerError) as error:
                raise WorkerError(worker.diagnostic(error)) from error
    finally:
        closed = True
        if getpid() == pid and worker is not None:
            worker.close()
