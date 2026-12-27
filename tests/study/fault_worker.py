#!/usr/bin/env python3
"""Deliberate transport failures. A marker enables normal answers on resume."""
import hashlib
import json
import os
from pathlib import Path
import shlex
import sys
import time


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def record(deck):
    return dict(inputs=[dict(path=deck, bytes=Path(deck).stat().st_size, sha256=digest(deck))],
                build=dict(sha256=digest(__file__)), request=dict(experiment=""))


if sys.argv[1] == "check":
    print(json.dumps(dict(status="ok", solve="not_run", record=record(sys.argv[2]))))
    sys.exit()

directory = Path(os.environ["STUDY_EVENTS"])
for line in sys.stdin:
    case, path, *args = shlex.split(line)
    if path != "-":
        inputs = record(path)
    with (directory / "events").open("a") as f:
        print(case, os.getpid(), file=f)
    inputs["request"] = dict(path=path, experiment="", asks=[], overrides=args)
    inputs["experiment"] = dict(queries=[dict(name="level", unit="V")])
    row = dict(case=case, solve="ok", status="ok", stats=dict(method="fake"), record=inputs,
               results=dict(level=dict(status="ok", value=1.0, unit="V")))
    if not (directory / "fixed").exists():
        if case == "flood":
            sys.stderr.write("x" * 3_000_000)
        if case == "slow":
            sys.stdout.write(json.dumps(row))
            sys.stdout.flush()
            time.sleep(15)
        if case == "foreign":
            row["case"] = "after"
        if case == "duplicate":
            print('{"case":"other",' + json.dumps(row)[1:], flush=True)
            continue
        if case == "nan":
            row["results"]["level"]["value"] = float("nan")
        if case == "gone":
            sys.exit(1)
        if case == "omitted":
            row["results"].clear()
        if case == "unexpected":
            inputs["request"]["overrides"] = ["r=1"]
        if case == "stale":
            inputs["inputs"][0]["sha256"] = "0" * 64
        if case == "pause":
            while not (directory / "allow").exists():
                time.sleep(.005)
    print(json.dumps(row), flush=True)
    if case == "pause":
        (directory / "sent").touch()
