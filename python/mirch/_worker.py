"""Pipe transport for Mirch studies and comparison rounds."""
from collections import Counter
from copy import deepcopy
from fractions import Fraction
import json
import math
import os
import selectors
import signal
import subprocess
import time

from ._analysis import _name, _number, valid_report


class WorkerError(RuntimeError):
    """The solver stream failed or returned an inconsistent reply."""


def modules(record):
    """Return immutable (path, hash) pairs in the solver's load order."""
    if "osdi" not in record:
        return ()
    value = record["osdi"]
    items = value if isinstance(value, list) else [value]
    if not items or any(not isinstance(item, dict)
                        or not all(isinstance(item.get(k), str) and item[k] for k in ("path", "sha256"))
                        for item in items):
        raise WorkerError("invalid OSDI module record")
    return tuple((item["path"], item["sha256"]) for item in items)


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
        # A SPICE wrapper exposes both models and components from one
        # declaration. Count that alias once, but keep separate visits by
        # different aliases to the same path. Only nested includes can vary.
        declarations = {(alias, item["path"]) for table in (self.components, self.models)
                        for alias, item in table.items()}
        required = Counter(path for _, path in declarations)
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


def startup_error(row):
    return (isinstance(row, dict) and row.get("case") == "default"
            and row.get("status") == "invalid" and row.get("solve") == "not_run"
            and isinstance(row.get("error"), dict) and isinstance(row["error"].get("code"), str)
            and isinstance(row["error"].get("message"), str))


def verify_request(row, path, args, experiment):
    # A matching ID alone cannot detect a worker that ignored an edit.
    bound = row["record"]["request"]
    fields = iter(args)
    asks, edits, analysis = [], [], []
    seed = None
    sampling = "native"
    for field in fields:
        if field == "--ask":
            asks.append(next(fields))
        elif field == "--experiment":
            experiment = next(fields)
        elif field == "--sampling":
            sampling = next(fields)
        elif field == "--seed":
            seed = int(next(fields))
        elif field in ("--noise", "--ports", "--bias", "--sensitivity", "--ac", "--dc", "--stb", "--pss"):
            analysis = [field, *fields]
            break
        else:
            edits.append(field)
    if sampling != bound.get("sampling", "native"):
        raise WorkerError("worker recorded a different sampling policy")
    if seed != bound.get("seed") or seed is not None and type(bound["seed"]) is not int:
        raise WorkerError("worker recorded a different statistical seed")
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


def _validate_gradients(row, args, design):
    fields = row["parameters"]
    if (row["analysis"] != "sensitivity" or not isinstance(row["method"], str)
            or not isinstance(fields, dict) or not fields
            or not all(map(_number, fields.values()))):
        raise ValueError()
    if "--wrt" in args:
        name = args[args.index("--wrt")+1]
        if [_name(row, k) for k in fields] != [_name(row, name)]:
            raise WorkerError("sensitivity parameter differs from the request")
    if "sweep" in row:
        return _validate_sweep(row, design, args)
    if "--ac" in args or design and "sweep" in design:
        raise WorkerError("missing sensitivity sweep")
    complete = _validate_results(row["results"], _units(design))
    _validate_slopes(row["results"], fields)
    return complete


def _validate_slopes(results, fields):
    for result in results.values():
        if result["status"] != "ok":
            if "derivatives" in result:
                raise ValueError()
            continue
        slopes = result["derivatives"]
        if slopes.keys() != fields.keys() or not all(map(_number, slopes.values())):
            raise ValueError()


def _check_axis(axis, ac):
    count, start, stop = (axis[key] for key in ("count", "start", "stop"))
    if (type(count) is not int or not 1 <= count <= 100000
            or not _number(start) or not _number(stop)):
        raise ValueError()
    if ac:
        n, scale = axis["n"], axis["scale"]
        if (axis["source"] != "frequency" or axis["unit"] != "Hz" or not 0 < start <= stop
                or scale not in ("lin", "dec", "oct") or type(n) is not int or not 1 <= n <= 1000000):
            raise ValueError()
        if scale == "lin":
            if count != n or (count == 1) != (start == stop):
                raise ValueError()
        else:
            # The stop is a ceiling on a log grid. An off-grid endpoint
            # is never an extra sample. Allow cancellation in log(hi)-log(lo).
            span = (math.log(stop)-math.log(start))*n/math.log(10 if scale == "dec" else 2)
            if not -1e-6 <= span-(count-1) <= 1+1e-6:
                raise ValueError()
    else:
        step = axis["step"]
        if (not isinstance(axis["source"], str) or axis["unit"] not in ("V", "A")
                or not _number(step) or not step or (count == 1) != (start == stop)
                or count > 1 and (start < stop) != (step > 0)):
            raise ValueError()
        # Only the final step may be short. Check both neighboring
        # multiples, retaining the solver's endpoint roundoff allowance.
        lo, hi, delta = map(Fraction, (float(start), float(stop), abs(float(step))))
        span = abs(hi-lo)
        scale = max(span, abs(lo), abs(hi))
        epsilon = Fraction(math.ulp(1.0))
        tolerance = min(8*epsilon*scale, delta / 1000000)
        # The producer rounds the span and the step multiple in long
        # double, which can be as narrow as binary64. At a snap boundary
        # either count can be legitimate. The point checks still require
        # distinct ordered samples and the exact requested endpoint.
        rounding = 2*epsilon*span
        if (span > (count-1)*delta + tolerance + rounding
                or count > 2 and span <= (count-2)*delta + tolerance - rounding):
            raise ValueError()

    def check(i, value):
        if not _number(value):
            raise ValueError()
        if i == 0:
            if value != start:
                raise ValueError()
        elif ac:
            if scale == "lin":
                expected = stop if i+1 == n else start+(stop-start)*(i/(n-1))
            else:
                # Avoid overflow in (stop/start) across very wide bands.
                expected = math.exp(math.log(start) + math.log(10 if scale == "dec" else 2)*(i/n))
            if not start < value <= stop or not math.isclose(
                    value, expected, rel_tol=1e-12, abs_tol=math.ulp(value)):
                raise ValueError()
        elif i == count - 1:
            if value != stop:
                raise ValueError()
        elif abs(value - (start + i*step)) > math.ulp(i*step) + math.ulp(value):
            # Mirch uses fma for interior points. Allow the extra rounding
            # of the product on Python versions without fma.
            raise ValueError()

    return check


def _validate_sweep(row, design, args):
    axis = row["sweep"]
    points = axis["points"]
    gradient = row.get("analysis") == "sensitivity" and "--sensitivity" in args
    ac = row.get("analysis") == "ac" or gradient
    outer = axis.get("outer")
    if (row["stats"]["method"] != ("ac-sweep" if ac else "dc-sweep")
            or "results" in row and (not ac or gradient or row["solve"] != "ok")
            or not isinstance(points, list) or row["stats"]["points"] != len(points)
            or "--ac" in args and not ac or "--dc" in args and ac
            or "outer" in axis and (ac or not isinstance(outer, dict))):
        raise ValueError()
    check_inner = _check_axis(axis, ac)
    count = width = axis["count"]
    if outer is not None:
        check_outer = _check_axis(outer, False)
        count *= outer["count"]
        if count > 100000:
            raise ValueError()
    if "--dc" in args:
        request = args[args.index("--dc")+1:]
        if len(request) != (8 if outer is not None else 4):
            raise WorkerError("wrong number of DC sources")
    if "--ac" in args:
        scale, n, _, _ = args[args.index("--ac")+1:]
        if scale.lower() != axis["scale"] or n.isdecimal() and axis["n"] != int(n):
            raise WorkerError("AC sweep spacing differs from the request")
    if design is not None:
        meta = {k: v for k, v in axis.items() if k not in (
            "points", "failed_point", "failed_value", "failed_outer_value")}
        if design["analysis"] != ("ac" if ac else "dc") or meta != design["sweep"]:
            raise WorkerError("sweep differs from the record")

    def check_point(i, point, prefix=""):
        y, x = divmod(i, width)
        value = point[prefix+"value"]
        check_inner(x, value)
        if x and (value - points[i-1]["value"]) * (1 if ac or axis["step"] > 0 else -1) <= 0:
            raise ValueError()
        if outer is not None:
            check_outer(y, point[prefix+"outer_value"])
        elif prefix+"outer_value" in point:
            raise ValueError()

    if row["solve"] == "failed":
        if len(points) >= count or axis["failed_point"] != len(points)+1:
            raise ValueError()
        check_point(len(points), axis, "failed_")
    elif (row["solve"] != "ok" or len(points) != count
          or any(k in axis for k in ("failed_value", "failed_outer_value", "failed_point"))):
        raise ValueError()
    complete = True
    units = _units(design)
    # One AC band reduction is distinct from a phasor at every point.
    # Only a completed solve can produce band results.
    band = None
    if ac and not gradient and design is not None:
        band = {q["name"]: units.pop(q["name"]) for q in design["queries"] if "reduction" in q}
        if row["solve"] == "ok" and bool(band) != ("results" in row):
            raise WorkerError("AC band measurements differ from the record")
    if "results" in row:
        if not row["results"] or row["results"].keys() & points[0]["results"].keys():
            raise ValueError()
        complete = _validate_results(row["results"], band)
    for i, point in enumerate(points):
        check_point(i, point)
        if not ac:
            seed = "initial"
            if i:
                new_row = i % width == 0
                source = points[i-width] if new_row else points[i-1]
                seed = "previous_row" if new_row else "previous"
                if source.get("dc_floating"):
                    seed = "after_cutoff"
            if point["seed"] != seed:
                raise ValueError()
        if gradient:
            _validate_slopes(point["results"], row["parameters"])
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
        reports = ("--bias", "--ports", "--noise", "--stb", "--pss")
        index = next((i for i, arg in enumerate(args) if arg in reports), None)
        if row["solve"] == "ok" and index is not None:
            if not valid_report(row, args[index:]):
                raise WorkerError("inconsistent analysis report")
            return row
        if row["solve"] == "ok":
            if "--sensitivity" not in args and not isinstance(row["stats"]["method"], str):
                raise ValueError()
            design = row["record"]["experiment"] if record else None
            if record and not isinstance(design, dict):
                raise ValueError()
            if "--sensitivity" in args:
                complete = _validate_gradients(row, args, design)
            elif "sweep" in row:
                complete = _validate_sweep(row, design, args)
            else:
                if "--ac" in args or "--dc" in args or design and "sweep" in design:
                    raise WorkerError("missing sweep")
                complete = _validate_results(row["results"], _units(design))
            if status == ("ok" if complete else "incomplete"):
                return row
        elif (row["solve"], status) in (("not_run", "invalid"), ("failed", "failed")):
            if "sweep" in row:
                _validate_sweep(row, row["record"]["experiment"] if record else None, args)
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

    def __init__(self, command, cwd, *, env=None):
        self.proc = subprocess.Popen(command, cwd=cwd, env=env, bufsize=0, start_new_session=True,
                                     stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                                     stderr=subprocess.PIPE)
        self.stderr = bytearray()
        self.exit_code = 0
        self.decoder = _decoder()
        if os.name == "nt":
            from ._win_pipes import WindowsPipes
            self.ready = WindowsPipes(self.proc)
            return
        # The same two descriptors stay open across all requests. poll
        # handles high descriptor numbers and needs no per-request kernel
        # registration. Only a partial write adds a third descriptor.
        self.ready = selectors.PollSelector()
        self.ready.register(self.proc.stdout, selectors.EVENT_READ)
        self.ready.register(self.proc.stderr, selectors.EVENT_READ)
        os.set_blocking(self.proc.stdin.fileno(), False)

    def _send(self, data, startup):
        try:
            sent = os.write(self.proc.stdin.fileno(), data)
        except BlockingIOError:
            sent = 0
        except BrokenPipeError:
            # A startup error can already be queued on stdout. Empty bytes
            # stop write polling but keep the request marked as unsent.
            if startup:
                return b""
            raise WorkerError("worker closed stdin") from None
        return None if sent == len(data) else memoryview(data)[sent:]

    def _pump(self, line, deadline, replies=1, limit=16 * 1024 * 1024, per_reply=None,
              consume=None, startup=False):
        proc = self.proc
        ready = self.ready
        unsent = None
        if line is None:
            proc.stdin.close()
        elif os.name == "nt":
            ready.send(line)
        else:
            # The usual single-line edit fits in the empty pipe. Try it
            # once before polling, while preserving full-duplex progress
            # when a worker writes diagnostics before consuming a big row.
            unsent = self._send(line, startup)
            if unsent:
                ready.register(proc.stdin, selectors.EVENT_WRITE)
        out = bytearray()
        while ready.get_map():
            if startup and unsent == b"":
                deadline = min(deadline, time.monotonic() + 5)
            remaining = deadline - time.monotonic()
            if remaining <= 0:
                raise WorkerError("worker timed out")
            for event, data in ready.select(min(remaining, 86400)):
                if os.name == "nt":
                    stream, chunk = event, data
                else:
                    stream = event.fileobj
                    if stream == proc.stdin:
                        unsent = self._send(unsent, startup)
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
                        if replies < 0 or not chunk.endswith(b"\n"):
                            raise WorkerError("unsolicited worker output")
                        if os.name == "nt":
                            # The reply may arrive before the writing thread
                            # gets scheduled again after its final write.
                            if not ready.sent.wait(max(0, deadline - time.monotonic())):
                                raise WorkerError("worker timed out sending input")
                            if ready.write_error:
                                unsent = b""
                        if unsent is not None:
                            if not (startup and startup_error(decode(out))):
                                raise WorkerError("unsolicited worker output")
                            # A rejected partial request must not leave a write
                            # event registered for the subsequent exit drain.
                            if unsent:
                                ready.unregister(proc.stdin)
                        return out
        return out

    def start(self, command, timeout):
        """The first reply may reject the invocation before reading stdin."""
        return decode(self._pump(command.encode(), time.monotonic() + timeout,
                                 limit=None, startup=True), self.decoder)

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
                    or any(not item["path"] or not item["sha256"] for item in record["inputs"])):
                raise WorkerError("invalid snapshot record")
            modules(record)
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
        if os.name != "nt" and not self.proc.stderr.closed:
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
                if os.name == "nt":
                    self.proc.kill()
                else:
                    os.killpg(self.proc.pid, signal.SIGKILL)
            except ProcessLookupError:
                pass
            except PermissionError as denied:
                # On Darwin a dying group may already reject SIGKILL
                # while its leader is closing pipes, before it becomes
                # waitable. Reap that exit so the original worker failure
                # reaches the study. A live worker still surfaces EPERM.
                try:
                    self.proc.wait(timeout=.25)
                except subprocess.TimeoutExpired:
                    raise denied from None

    def close(self):
        self.kill()
        self.proc.wait()
        self.ready.close()
        for stream in (self.proc.stdin, self.proc.stdout, self.proc.stderr):
            stream.close()
