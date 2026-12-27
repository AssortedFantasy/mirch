"""Bounded, one-request-at-a-time transport for Mirch studies (Linux)."""
import json
import math
import os
import selectors
import signal
import subprocess
import time


class WorkerError(Exception):
    """No complete, attributable solver reply. The case remains pending."""


def decode(data):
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

    try:
        return json.loads(data.decode(), object_pairs_hook=unique,
                          parse_float=number, parse_constant=number)
    except (ValueError, RecursionError) as error:
        raise WorkerError(f"bad worker JSON ({error})") from error


def verify_request(row, path, args, experiment):
    # A matching ID alone cannot detect a worker that ignored an edit.
    bound = row["record"]["request"]
    fields = iter(args)
    asks, edits = [], []
    for field in fields:
        if field == "--ask":
            asks.append(next(fields))
        elif field == "--experiment":
            experiment = next(fields)
        else:
            edits.append(field)
    if (bound["path"], bound["experiment"], bound["overrides"], bound["asks"]) != (
            path, experiment, edits, asks):
        raise WorkerError("worker recorded a different request")


def reply(data, case, path, args, experiment):
    row = decode(data)
    try:
        if row["case"] != case:
            raise WorkerError(f"expected {case}, received {str(row['case'])[:100]}")
        status = row["status"]
        if row["solve"] != "not_run":
            verify_request(row, path, args, experiment)
        if row["solve"] == "ok":
            results = row["results"]
            if not isinstance(results, dict) or not isinstance(row["stats"]["method"], str):
                raise ValueError()
            design = row["record"]["experiment"]
            queries = design["queries"] + design.get("derived", [])
            units = {q["name"]: q["unit"] for q in queries}
            if len(units) != len(queries) or units != {k: v["unit"] for k, v in results.items()}:
                raise WorkerError("measurement names or units differ from the record")
            complete = True
            for result in results.values():
                if not isinstance(result["unit"], str) or not isinstance(result["status"], str):
                    raise ValueError()
                if result["status"] == "ok":
                    if type(result["value"]) not in (float, int):
                        raise ValueError()
                elif "value" in result:
                    raise ValueError()
                else:
                    complete = False
            if status == ("ok" if complete else "incomplete"):
                return row
        elif (row["solve"], status) in (("not_run", "invalid"), ("failed", "failed")):
            error = row["error"]
            if isinstance(error["code"], str) and isinstance(error["message"], str):
                if error["code"] in ("E_IO", "E_INTERNAL", "E_SNAPSHOT"):
                    raise WorkerError(f"{error['code']} {error['message'][:500]}")
                return row
    except (KeyError, ValueError, TypeError, AttributeError, StopIteration):
        pass
    raise WorkerError("inconsistent solver reply")


def request(case, path, args):
    def quote(field):
        return '"' + field.replace('\\', '\\\\').replace('"', '\\"') + '"'
    return (case + " " + " ".join(map(quote, [path, *args])) + "\n").encode()


class Worker:
    """Read both pipes even while sending a large request or awaiting exit."""

    def __init__(self, command, cwd):
        self.proc = subprocess.Popen(command, cwd=cwd, bufsize=0, start_new_session=True,
                                     stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                                     stderr=subprocess.PIPE)
        self.stderr = bytearray()
        self.loaded = False
        self.exit_code = 0

    def _pump(self, line, deadline):
        proc = self.proc
        with selectors.DefaultSelector() as ready:
            ready.register(proc.stdout, selectors.EVENT_READ)
            if not proc.stderr.closed:
                ready.register(proc.stderr, selectors.EVENT_READ)
            if line is None:
                proc.stdin.close()
            else:
                ready.register(proc.stdin, selectors.EVENT_WRITE)
                os.set_blocking(proc.stdin.fileno(), False)
                unsent = memoryview(line)
            out = bytearray()
            while ready.get_map():
                remaining = deadline - time.monotonic()
                if remaining <= 0:
                    raise WorkerError("worker timed out")
                for event, _ in ready.select(min(remaining, 86400)):
                    stream = event.fileobj
                    if stream == proc.stdin:
                        try:
                            unsent = unsent[os.write(event.fd, unsent):]
                        except BrokenPipeError:
                            raise WorkerError("worker closed stdin") from None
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
                        out.extend(chunk)
                        if len(out) > 16 * 1024 * 1024:
                            raise WorkerError("worker output exceeds 16 MiB")
                        if line is not None and b"\n" in chunk:
                            if unsent or chunk.index(b"\n") != len(chunk)-1:
                                raise WorkerError("unsolicited worker output")
                            return out
            return out

    def ask(self, case, deck, args, experiment, timeout):
        path = "-" if self.loaded else deck
        data = request(case, path, args)
        row = reply(self._pump(data, time.monotonic() + timeout), case, path, args, experiment)
        self.exit_code |= int(row["status"] != "ok")
        # An invalid first override may have failed before opening the deck.
        self.loaded = row["solve"] == "ok"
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
        tail = self.stderr.decode(errors="replace").strip()
        return str(error) + (f"\nworker stderr tail: {tail}" if tail else "")

    def close(self):
        if self.proc.returncode is None:
            try:
                os.killpg(self.proc.pid, signal.SIGKILL)
            except ProcessLookupError:
                pass
        self.proc.wait()
        for stream in (self.proc.stdin, self.proc.stdout, self.proc.stderr):
            stream.close()
