"""Pipe transport for Mirch studies and comparison rounds (Linux)."""
from collections import Counter
from copy import deepcopy
import json
import math
import os
import selectors
import signal
import subprocess
import time

from ._analysis import valid_report


class WorkerError(RuntimeError):
    """The solver stream failed or returned an inconsistent reply."""


class FrozenInputs:
    """Keep the snapshot and the ordered visits for each selected set of sections."""

    def __init__(self, record):
        self.inputs = deepcopy(record["inputs"])
        experiment = record.get("experiment", {})
        self.components = deepcopy(experiment.get("component_imports", {}))
        self.models = deepcopy(experiment.get("model_imports", {}))
        self._defaults = {}
        self.sections = {self._selection(self.models): self.inputs}
        self._sources = {(src["path"], src["sha256"], src.get("bytes")) for src in self.inputs}
        if self.models and not self.accepts(record):
            raise ValueError("Selected model section differs from the request")

    @staticmethod
    def _selection(models):
        return tuple(sorted((name, item.get("section")) for name, item in models.items()))

    def accepts(self, record):
        inputs = record["inputs"]
        if not self.models:
            return inputs == self.inputs
        experiment = record["experiment"]
        models = experiment.get("model_imports", {})
        if (not inputs or inputs[0] != self.inputs[0]
                or experiment.get("component_imports", {}) != self.components
                or models.keys() != self.models.keys()
                or any(item["path"] != self.models[name]["path"] for name, item in models.items())):
            return False
        sections = self._selection(models)
        overrides = dict(edit.split("=", 1) for edit in record["request"]["overrides"])
        for name, section in sections:
            edit = overrides.get(name + ".section")
            if edit is not None:
                if edit.lower() != section:
                    return False
            elif self._defaults.setdefault(name, section) != section:
                return False
        if sections in self.sections:
            return inputs == self.sections[sections]
        # The root and all declared imports must survive, even if several
        # aliases visit the same file. Only nested model includes can vary.
        required = Counter(item["path"] for group in (self.components, self.models)
                           for item in group.values())
        if (record["request"]["dialect"] != "mi"
                or not required <= Counter(src["path"] for src in inputs[1:])
                or any((src["path"], src["sha256"], src.get("bytes")) not in self._sources
                       for src in inputs)):
            return False
        self.sections[sections] = deepcopy(inputs)
        return True


def _decoder():
    def unique(pairs):
        obj = dict(pairs)
        if len(obj) != len(pairs):
            raise ValueError("duplicate JSON field")
        return obj

    def number(s):
        value = float(s)
        if not math.isfinite(value):
            raise ValueError("nonfinite number")
        return value

    return json.JSONDecoder(object_pairs_hook=unique, parse_float=number, parse_constant=number)


def decode(data, decoder=None):
    try:
        return (decoder or _decoder()).decode(data.decode())
    except (ValueError, RecursionError) as error:
        raise WorkerError(f"bad worker JSON ({error})") from error


def verify_request(row, path, args, experiment):
    # A matching ID alone cannot detect a worker that ignored an edit.
    bound = row["record"]["request"]
    fields = iter(args)
    asks, edits, analysis = [], [], []
    for field in fields:
        if field == "--ask":
            asks.append(next(fields))
        elif field == "--experiment":
            experiment = next(fields)
        elif field in ("--noise", "--ports", "--bias"):
            analysis = [field, *fields]
            break
        else:
            edits.append(field)
    if bound.get("analysis", []) != analysis:
        raise WorkerError("worker recorded a different analysis")
    if (bound["path"], bound["experiment"], bound["overrides"], bound["asks"]) != (
            path, experiment, edits, asks):
        raise WorkerError("worker recorded a different request")


def reply(data, case, path, args, experiment, record, decoder=None):
    return validate_reply(decode(data, decoder), case, path, args, experiment, record)


def _units(design):
    if design is None:
        return None
    queries = design["queries"] + design.get("derived", [])
    units = {q["name"]: q["unit"] for q in queries}
    if len(units) != len(queries):
        raise WorkerError("duplicate measurement in the record")
    return units


def _validate_results(results, units):
    if not isinstance(results, dict):
        raise ValueError()
    if units is not None and units != {k: v["unit"] for k, v in results.items()}:
        raise WorkerError("measurement names or units differ from the record or preceding point")
    complete = True
    for result in results.values():
        if not isinstance(result["unit"], str) or not isinstance(result["status"], str):
            raise ValueError()
        if result["status"] == "ok":
            if type(result["value"]) not in (float, int) or not math.isfinite(result["value"]):
                raise ValueError()
        elif "value" in result:
            raise ValueError()
        else:
            complete = False
    return complete


def _validate_sweep(row, design):
    axis = row["sweep"]
    points = axis["points"]
    count, start, stop, step = (axis[key] for key in ("count", "start", "stop", "step"))
    if (row["stats"]["method"] != "dc-sweep" or "results" in row
            or not isinstance(points, list) or row["stats"]["points"] != len(points)
            or not isinstance(axis["source"], str) or axis["unit"] not in ("V", "A")
            or type(count) is not int or not 1 <= count <= 100000 or not step
            or any(type(v) not in (float, int) or not math.isfinite(v) for v in (start, stop, step))):
        raise ValueError()
    if (count == 1) != (start == stop) or (count > 1 and (start < stop) != (step > 0)):
        raise ValueError()
    if design is not None:
        meta = {k: axis[k] for k in ("source", "unit", "start", "stop", "step", "count")}
        if design["analysis"] != "dc" or meta != design["sweep"]:
            raise WorkerError("DC sweep differs from the record")

    def check_value(i, value):
        if type(value) not in (float, int) or not math.isfinite(value):
            raise ValueError()
        # Mirch uses a fused multiply-add for interior points. Allow the
        # extra rounding of the product on Python versions without fma.
        if i == 0 or i == count - 1:
            if value != (start if i == 0 else stop):
                raise ValueError()
        elif abs(value - (start + i*step)) > math.ulp(i*step) + math.ulp(value):
            raise ValueError()
        if i and (value - points[i-1]["value"]) * (1 if step > 0 else -1) <= 0:
            raise ValueError()

    if row["solve"] == "failed":
        if len(points) >= count or axis["failed_point"] != len(points)+1:
            raise ValueError()
        check_value(len(points), axis["failed_value"])
    elif row["solve"] != "ok" or len(points) != count or "failed_value" in axis or "failed_point" in axis:
        raise ValueError()
    complete = True
    units = _units(design)
    seed = "initial"
    for i, point in enumerate(points):
        check_value(i, point["value"])
        if point["seed"] != seed:
            raise ValueError()
        seed = "after_cutoff" if point.get("dc_floating") else "previous"
        if not _validate_results(point["results"], units):
            complete = False
        if units is None:
            units = {k: v["unit"] for k, v in point["results"].items()}
    return complete


def validate_reply(row, case, path, args, experiment, record):
    """Apply the same checks to a decoded live or archived reply."""
    try:
        if row["case"] != case:
            raise WorkerError(f"expected {case}, received {str(row['case'])[:100]}")
        status = row["status"]
        if record and (row["solve"] != "not_run" or "record" in row):
            verify_request(row, path, args, experiment)
        if row["solve"] == "ok" and ("--bias" in args or "--ports" in args or "--noise" in args):
            index = next(i for i, arg in enumerate(args) if arg in ("--bias", "--ports", "--noise"))
            if not valid_report(row, args[index:]):
                raise WorkerError("inconsistent analysis report")
            return row
        if row["solve"] == "ok":
            if not isinstance(row["stats"]["method"], str):
                raise ValueError()
            design = row["record"]["experiment"] if record else None
            if record and not isinstance(design, dict):
                raise ValueError()
            if "sweep" in row:
                complete = _validate_sweep(row, design)
            else:
                if design and design.get("analysis") == "dc":
                    raise WorkerError("missing DC sweep")
                complete = _validate_results(row["results"], _units(design))
            if status == ("ok" if complete else "incomplete"):
                return row
        elif (row["solve"], status) in (("not_run", "invalid"), ("failed", "failed")):
            if "sweep" in row:
                _validate_sweep(row, row["record"]["experiment"] if record else None)
            error = row["error"]
            if isinstance(error["code"], str) and isinstance(error["message"], str):
                return row
    except (KeyError, IndexError, ValueError, TypeError, AttributeError, StopIteration, OverflowError):
        pass
    raise WorkerError("inconsistent solver reply")


def arguments(path, args):
    def quote(field):
        if "\r" in field or "\n" in field or "\0" in field:
            raise ValueError("Stream arguments must fit on a single line")
        return '"' + field.replace('\\', '\\\\').replace('"', '\\"') + '"'
    return " ".join(map(quote, [path, *args]))


def request(case, path, args):
    return (case + " " + arguments(path, args) + "\n").encode()


class Worker:
    """Read both pipes even while sending a large request or awaiting exit."""

    def __init__(self, command, cwd):
        self.proc = subprocess.Popen(command, cwd=cwd, bufsize=0, start_new_session=True,
                                     stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                                     stderr=subprocess.PIPE)
        self.stderr = bytearray()
        self.exit_code = 0
        self.decoder = _decoder()
        # The same two descriptors stay open across all requests. poll
        # handles high descriptor numbers and needs no per-request kernel
        # registration. Only a partial write adds a third descriptor.
        self.ready = selectors.PollSelector()
        self.ready.register(self.proc.stdout, selectors.EVENT_READ)
        self.ready.register(self.proc.stderr, selectors.EVENT_READ)
        os.set_blocking(self.proc.stdin.fileno(), False)

    def _send(self, data):
        try:
            sent = os.write(self.proc.stdin.fileno(), data)
        except BlockingIOError:
            sent = 0
        except BrokenPipeError:
            raise WorkerError("worker closed stdin") from None
        return None if sent == len(data) else memoryview(data)[sent:]

    def _pump(self, line, deadline, replies=1, limit=16 * 1024 * 1024, per_reply=None,
              consume=None):
        proc = self.proc
        ready = self.ready
        if line is None:
            proc.stdin.close()
        else:
            # The usual single-line edit fits in the empty pipe. Try it
            # once before polling, while preserving full-duplex progress
            # when a worker writes diagnostics before consuming a big row.
            unsent = self._send(line)
            if unsent:
                ready.register(proc.stdin, selectors.EVENT_WRITE)
        out = bytearray()
        while ready.get_map():
            remaining = deadline - time.monotonic()
            if remaining <= 0:
                raise WorkerError("worker timed out")
            for event, _ in ready.select(min(remaining, 86400)):
                stream = event.fileobj
                if stream == proc.stdin:
                    unsent = self._send(unsent)
                    if not unsent:
                        ready.unregister(stream)
                    continue
                chunk = os.read(event.fd, 65536)
                if not chunk:
                    ready.unregister(stream)
                    stream.close()
                    if line is not None and stream == proc.stdout:
                        raise WorkerError("worker stopped before a complete reply")
                elif stream == proc.stderr:
                    self.stderr.extend(chunk)
                    del self.stderr[:-8192]
                else:
                    if consume is not None:
                        consume(len(chunk))
                    out.extend(chunk)
                    if limit is not None and len(out) > limit:
                        raise WorkerError("worker output exceeds 16 MiB")
                    if line is not None:
                        received = chunk.count(b"\n")
                        replies -= received
                        if replies > 0:
                            if received and per_reply is not None:
                                deadline = time.monotonic() + per_reply
                            continue
                        if replies < 0 or unsent or not chunk.endswith(b"\n"):
                            raise WorkerError("unsolicited worker output")
                        return out
        return out

    def batch(self, requests, timeout):
        # Compare accepts a complete round of arbitrary size. Keep the
        # study's 16 MiB cap on single-case recovery unchanged.
        if not requests:
            return []
        payload = "".join(requests).encode()
        return self._pump(payload, time.monotonic() + timeout,
                          replies=len(requests), limit=None).splitlines()

    def snapshot(self, data, timeout, consume):
        row = decode(self._pump(data, time.monotonic() + timeout, consume=consume), self.decoder)
        try:
            if (row["case"], row["status"], row["solve"]) != ("snapshot", "ok", "not_run"):
                raise WorkerError("snapshot failed: " + row["error"]["message"])
            record = row["record"]
            if (record["schema"] != "mirch.snapshot.v1"
                    or not isinstance(record["inputs"], list)
                    or not record["build"]["sha256"]
                    or any(not item["path"] or not item["sha256"] for item in record["inputs"])
                    or ("osdi" in record and not record["osdi"]["sha256"])):
                raise WorkerError("invalid snapshot record")
            return record
        except (KeyError, TypeError) as error:
            raise WorkerError("incomplete snapshot record") from error

    def ask_many(self, requests, timeout, *, record, consume=None):
        payload = b"".join(line for line, spec in requests)
        output = self._pump(payload, time.monotonic() + timeout, consume=consume,
                            replies=len(requests), per_reply=timeout)
        rows = []
        # _pump guarantees one newline per request and a final newline.
        lines = output.split(b"\n")
        lines.pop()
        for data, (_, spec) in zip(lines, requests, strict=True):
            row = reply(data, *spec, record, self.decoder)
            if row["solve"] != "ok" and row["error"]["code"] == "E_INTERNAL":
                raise WorkerError("E_INTERNAL " + row["error"]["message"])
            self.exit_code |= int(row["status"] != "ok")
            rows.append(row)
        return rows

    def ask(self, case, path, args, experiment, timeout, *, record=True):
        data = request(case, path, args)
        output = self._pump(data, time.monotonic() + timeout)
        row = reply(output, case, path, args, experiment, record, self.decoder)
        self.exit_code |= int(row["status"] != "ok")
        return row

    def finish(self, timeout, check=False):
        deadline = time.monotonic() + timeout
        output = self._pump(None, deadline)
        try:
            code = self.proc.wait(timeout=max(0, deadline - time.monotonic()))
        except subprocess.TimeoutExpired:
            raise WorkerError("worker did not exit") from None
        if code != self.exit_code:
            raise WorkerError(f"worker exited {code}, expected {self.exit_code}")
        if check:
            return decode(output)
        if output:
            raise WorkerError("extra worker output at exit")

    def diagnostic(self, error):
        # Poll may return a complete stdout reply ahead of ready stderr.
        # Collect the queued tail too, without waiting for another write.
        if not self.proc.stderr.closed:
            try:
                fd = self.proc.stderr.fileno()
                os.set_blocking(fd, False)
                self.stderr.extend(os.read(fd, 65536))
                del self.stderr[:-8192]
            except OSError:
                pass
        tail = self.stderr.decode(errors="replace").strip()
        return str(error) + (f"\nworker stderr tail: {tail}" if tail else "")

    def kill(self):
        if self.proc.returncode is None:
            try:
                os.killpg(self.proc.pid, signal.SIGKILL)
            except ProcessLookupError:
                pass

    def close(self):
        self.ready.close()
        self.kill()
        self.proc.wait()
        for stream in (self.proc.stdin, self.proc.stdout, self.proc.stderr):
            stream.close()
