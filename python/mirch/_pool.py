"""Study-owned Mirch processes. Only pipe I/O runs in background threads."""
from itertools import takewhile
import os
from threading import Lock

from ._worker import Worker, WorkerError, request


LIMIT = 16 * 1024 * 1024


class _Budget:
    """A reply cap shared by all the pipes in one transfer."""

    def __init__(self):
        self.lock = Lock()
        self.remaining = LIMIT

    def __call__(self, size):
        with self.lock:
            self.remaining -= size
            if self.remaining < 0:
                raise WorkerError("worker output exceeds 16 MiB")


def prepare(specs):
    """Validate the whole chunk before any stream advances."""
    requests = []
    size = 0
    for spec in specs:
        line = request(*spec[:3])
        size += len(line)
        if requests and size > LIMIT:
            raise ValueError("Request chunk exceeds 16 MiB")
        requests.append((line, spec))
    return requests


class Pool:
    def __init__(self, command, timeout, record):
        self.command = command
        self.timeout = timeout
        self.record = record
        self.workers = []
        self.executor = None
        self.first = None

    def _map(self, count, action):
        def run(index):
            worker = self.workers[index]
            try:
                return action(index, worker)
            except (OSError, WorkerError) as error:
                raise WorkerError(f"worker {index+1}: {worker.diagnostic(error)}") from error

        if count == 1:
            return [run(0)]
        from concurrent.futures import ThreadPoolExecutor, as_completed
        if self.executor is None:
            # Threads start on demand, at most one per active solver.
            self.executor = ThreadPoolExecutor(max_workers=128, thread_name_prefix="mirch")
        futures = {self.executor.submit(run, i): i for i in range(count)}
        # Notice a dead worker without waiting for an unrelated slow solve.
        results = [None] * count
        for future in as_completed(futures):
            results[futures[future]] = future.result()
        return results

    def ask(self, requests, jobs):
        count = min(jobs, len(requests))
        previous = len(self.workers)
        if not previous:
            # Retain source-selecting edits and experiment, never the
            # potentially large set of one-shot probes or analysis options.
            _, deck, args, experiment = requests[0][1]
            edits = list(takewhile(lambda arg: "=" in arg, args))
            if experiment:
                edits.extend(["--experiment", experiment])
            for flag in ("--sampling", "--seed"):
                if flag in args:
                    edits.extend([flag, args[args.index(flag)+1]])
            self.first = request("snapshot", deck, ["--snapshot", *edits])
        env = None
        original = None
        snapshots = _Budget()
        if count > 1 and "MIRCH_THREADS" not in os.environ:
            env = dict(os.environ, MIRCH_THREADS="1")
            if previous == 1:
                # The first process was started for a solo request. A team
                # owns lane-private caches from binding onward. Reopen with
                # the pool limit and check every copy against its snapshot.
                solo = self.workers[0]
                original = solo.snapshot(request("snapshot", "-", ["--snapshot"]),
                                         self.timeout, snapshots)
                solo.finish(self.timeout)
                solo.close()
                self.workers.clear()
                previous = 0
        for _ in range(previous, count):
            command = self.command
            if not self.record and (count > 1 or "--osdi" in command):
                command = [*command, "--record-module"]
            self.workers.append(Worker(command, None, env=env))

        if count == 1:
            try:
                return self.workers[0].ask_many(requests, self.timeout, record=self.record)
            except (OSError, WorkerError) as error:
                raise WorkerError(self.workers[0].diagnostic(error)) from error

        output = _Budget()

        def exchange(index, worker):
            # Each replica loads precisely the first case, even if its own
            # first edit selects a model section with fewer dependencies.
            snapshot = None
            if index >= previous and (index or original is not None):
                snapshot = worker.snapshot(self.first, self.timeout, snapshots)
            rows = worker.ask_many(requests[index::count], self.timeout, record=self.record,
                                   consume=output)
            if not index and count > previous and original is None:
                snapshot = worker.snapshot(request("snapshot", "-", ["--snapshot"]),
                                           self.timeout, snapshots)
            if snapshot and not snapshot["inputs"] and any(r["solve"] != "not_run" for r in rows):
                raise WorkerError("missing frozen inputs")
            return snapshot, rows

        parts = self._map(count, exchange)
        ordered = [None] * len(requests)
        for index, (snapshot, rows) in enumerate(parts):
            if index >= previous and snapshot != (original or parts[0][0]):
                raise WorkerError(f"worker {index+1}: solver, module or input changed "
                                  "during a frozen study")
            ordered[index::count] = rows
        return ordered

    def finish(self):
        self._map(len(self.workers), lambda i, worker: worker.finish(self.timeout))

    def close(self):
        # A thread can be blocked in poll on another worker. Kill the
        # process groups before joining, then reclaim descriptors and reap.
        for worker in self.workers:
            worker.kill()
        if self.executor:
            self.executor.shutdown(cancel_futures=True)
            self.executor = None
        for worker in self.workers:
            worker.close()
        self.workers.clear()
        self.first = None
