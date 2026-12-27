"""One ordinary Python client for Mirch's line protocol. No shell or dependencies."""
from contextlib import contextmanager
from dataclasses import dataclass
import json
from pathlib import Path
import subprocess
from typing import Callable


@dataclass(frozen=True)
class Answer:
    row: dict

    def status(self, name):
        return self.row["results"][name]["status"]

    def value(self, name, unit):
        measurement = self.row["results"][name]
        if measurement["status"] != "ok":
            raise ValueError(f"{name} {measurement['status']}")
        if measurement["unit"] != unit:
            raise ValueError(f"{name} expected {unit}, received {measurement['unit']}")
        return measurement["value"]


@dataclass(frozen=True)
class Design:
    _submit: Callable
    _checked: bool
    edits: tuple = ()

    def edit(self, field, value):
        """Derive a design. The original and all its siblings remain usable."""
        if not field or "=" in field:
            raise ValueError("Expected a parameter or device field")
        def key(name):
            return name if self._checked else name.lower()
        other = tuple((k, v) for k, v in self.edits if key(k) != key(field))
        return Design(self._submit, self._checked, other + ((field, str(value)),))

    def ask(self, **probes):
        """Run with these extra measurements. A new ask may use a new solver."""
        return self._submit(self.edits, probes)


def quoted(text):
    if any(c in text for c in "\r\n\0"):
        raise ValueError("Stream arguments must fit on a single line")
    return '"' + text.replace('\\', '\\\\').replace('"', '\\"') + '"'


@contextmanager
def study(path, *, mirch="out/mirch", experiment=None, **shared):
    """Freeze one deck on the first ask. Reopen it to read file changes."""
    path = str(Path(path).absolute())
    checked = path.endswith(".mi")

    def question(name, probe):
        return f"{name} = {probe}" if checked else f"{name} {probe}"

    command = [mirch, "--stream", "--reuse"]
    if experiment is not None:
        command.extend(["--experiment", experiment])
    for name, probe in shared.items():
        command.extend(["--ask", question(name, probe)])
    worker = None
    count = 0
    incomplete = False
    closed = False

    def submit(edits, probes):
        nonlocal worker, count, incomplete
        if closed:
            raise RuntimeError("Study has closed")
        args = [path if not count else "-"]
        args.extend(f"{key}={value}" for key, value in edits)
        for name, probe in probes.items():
            args.extend(["--ask", question(name, probe)])
        line = " ".join(map(quoted, args))
        if worker is None:
            worker = subprocess.Popen(command, stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                                      text=True, encoding="utf-8")
        count += 1
        worker.stdin.write(f"{count} {line}\n")
        worker.stdin.flush()
        raw = worker.stdout.readline()
        if not raw:
            raise RuntimeError(f"Mirch stopped before answering request {count}")
        row = json.loads(raw)
        if row["case"] != str(count):
            raise RuntimeError(f"Unexpected answer to request {count}")
        incomplete |= row["status"] != "ok"
        if row["solve"] != "ok":
            error = row["error"]
            raise RuntimeError(f"{error['code']} {error['message']}")
        return Answer(row)

    try:
        yield Design(submit, checked)
    finally:
        closed = True
        if worker is not None:
            worker.stdin.close()
            code = worker.wait()
            worker.stdout.close()
    # A missing crossing also sets the aggregate exit status. Other
    # measurements in that answer are still available to the caller.
    if worker is not None and code != int(incomplete):
        raise RuntimeError(f"Mirch exited with status {code}")
