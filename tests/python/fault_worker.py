#!/usr/bin/env python3
"""Exercise the live client's session boundaries without solving a circuit."""
import json
import os
from pathlib import Path
import shlex
import sys
import time

if "--generic" in sys.argv:
    # Fill stderr before reading a request larger than the stdin pipe.
    sys.stderr.write("x" * 1_000_000)
    sys.stderr.close()

for line in sys.stdin:
    case, path, *args = shlex.split(line)
    if path != "-":
        deck = path
    mode = Path(deck).name
    if args[:1] == ["--snapshot"]:
        changed = mode == "other-build" and path != "-"
        inputs = [dict(path=deck, sha256="a"*64)]
        record = dict(schema="mirch.snapshot.v1", inputs=inputs,
                      build=dict(sha256=("f" if changed else "0") * 64))
        print(json.dumps(dict(case=case, solve="not_run", status="ok", record=record)), flush=True)
        continue
    if mode == "barrier":
        Path(f"pid-{os.getpid()}").touch()
        while len(list(Path().glob("pid-*"))) < 3:
            time.sleep(.01)
    if mode == "stuck-first":
        if case == "1":
            time.sleep(10)
        if case == "2":
            sys.stderr.write("second stream failed\n")
            case = "1"
    if mode == "large" and case == "1":
        assert args == ["R.r=" + "1" * 160000]
    if mode == "oversized":
        sys.stdout.write(" " * (9 * 1024 * 1024))
    if mode == "foreign-second" and case == "2":
        case = "1"
    if mode == "paced":
        time.sleep(.2)
    if mode == "slow" or (mode == "slow-second" and case == "2"):
        time.sleep(10)
    if mode == "gone":
        sys.exit()
    if mode == "duplicate":
        print('{"case":"1","case":"1"}', flush=True)
        continue

    request = dict(path=path, dialect="native", strategy="auto", reuse=True,
                   experiment="", asks=[], overrides=[])
    identity = case if mode == "drift" else "a"
    record = dict(schema="mirch.record.v1", build=dict(sha256="0" * 64),
                  inputs=[dict(path=deck, sha256=identity * 64)], request=request,
                  experiment=dict(queries=[]))
    if mode in ("module", "modules", "reordered"):
        assert sys.argv[1] == "--osdi"
        record["osdi"] = dict(path=sys.argv[2], sha256="a" * 64)
        if mode != "module":
            assert sys.argv[3] == "--osdi"
            record["osdi"] = [record["osdi"], dict(path=sys.argv[4], sha256="b"*64)]
            if mode == "reordered":
                record["osdi"].reverse()
    row = dict(case="wrong" if mode == "foreign" else case,
               status="ok", solve="ok", results={}, stats=dict(method="fake", pid=os.getpid()), record=record)
    if mode == "threads":
        row["stats"]["threads"] = os.environ.get("MIRCH_THREADS")
    if mode == "internal-second" and case == "2":
        row.update(status="failed", solve="failed", error=dict(code="E_INTERNAL", message="broken"))
    print(json.dumps(row), flush=True)
sys.exit(2 if mode == "exit" else 0)
