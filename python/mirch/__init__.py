"""Ask a running Mirch simulator about one frozen circuit at a time."""

from contextlib import contextmanager
from dataclasses import dataclass, replace
from itertools import islice
from math import isfinite
from os import getpid
from pathlib import Path
from threading import current_thread
from typing import Callable, Iterable, Iterator, Mapping

from ._worker import Worker, WorkerError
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
        answer, = self._submit((self,), probes)
        if isinstance(answer, CaseError):
            raise answer
        return answer


def ask_many(designs: Iterable[Design], *, probes: Mapping[str, str] | None = None,
             chunk_size: int = 32) -> Iterator[Answer | CaseError]:
    """Ask independent designs from one study in order, in bounded chunks.

    A rejected case yields CaseError. A worker failure raises WorkerError.
    Each chunk is fully received and checked before yielding its first item.
    """
    if type(chunk_size) is not int or not 1 <= chunk_size <= 128:
        raise ValueError("Expected a chunk size from 1 to 128")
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
        yield from submit(chunk, extra)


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

    def answer(row, extra):
        nonlocal snapshot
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
        return CaseError(row)

    def submit(designs, extra):
        nonlocal worker, count, closed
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
            return str(index + 1), "-" if index else deck, args, design._experiment

        case = str(count + 1)
        try:
            if worker is None:
                worker = Worker(command, None)
            if len(designs) == 1:
                rows = [worker.ask(*specification(count, designs[0]), timeout, record=record)]
            else:
                case += "-" + str(count + len(designs))
                specs = (specification(i, design) for i, design in enumerate(designs, count))
                rows = worker.ask_many(specs, timeout, record=record)
            count += len(rows)
            return [answer(row, extra) for row in rows]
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
