"""Bounded, full-duplex subprocess pipes for Windows, where poll is unavailable."""

import os
from queue import Empty, Full, Queue
from threading import Event, Thread


class WindowsPipes:
    """One blocking thread per pipe, reused across the whole study.

    Never block the calling thread on a pipe. A batch can fill either pipe
    before the other side consumes its input. Killing the solver on timeout
    releases outstanding reads and writes.
    """

    def __init__(self, proc):
        self.readers = {proc.stdout, proc.stderr}
        self.chunks = Queue(maxsize=8)
        self.requests = Queue()
        self.stop = Event()
        self.sent = Event()
        self.threads = [Thread(target=self._read, args=(stream,), daemon=True)
                        for stream in self.readers]
        self.threads.append(Thread(target=self._write, args=(proc.stdin,), daemon=True))
        for thread in self.threads:
            thread.start()

    def _read(self, stream):
        while not self.stop.is_set():
            try:
                data = os.read(stream.fileno(), 65536)
            except OSError as exc:
                data = exc
            while not self.stop.is_set():
                try:
                    self.chunks.put((stream, data), timeout=0.1)
                    break
                except Full:
                    pass
            if not data or isinstance(data, OSError):
                break

    def _write(self, stream):
        while (request := self.requests.get()) is not None:
            data = memoryview(request)
            try:
                while data:
                    n = os.write(stream.fileno(), data)
                    if not n:
                        raise BrokenPipeError()
                    data = data[n:]
            except OSError as exc:
                self.write_error = exc
            finally:
                self.sent.set()

    def send(self, data):
        self.sent.clear()
        self.write_error = None
        self.requests.put(data)

    def get_map(self):
        return self.readers

    def unregister(self, stream):
        self.readers.remove(stream)

    def select(self, timeout):
        try:
            stream, data = self.chunks.get(timeout=timeout)
        except Empty:
            return ()
        if isinstance(data, OSError):
            raise data
        return ((stream, data),)

    def close(self):
        self.stop.set()
        self.requests.put(None)
        for thread in self.threads:
            thread.join(timeout=1)
