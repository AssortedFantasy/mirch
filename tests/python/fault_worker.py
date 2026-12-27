#!/usr/bin/env python3
"""Exercise the live client's session boundaries without solving a circuit."""
import json
from pathlib import Path
import shlex
import sys
import time

for line in sys.stdin:
    case, path, *args = shlex.split(line)
    if path != "-":
        deck = path
    mode = Path(deck).name
    if mode == "slow":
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
    if mode == "module":
        assert sys.argv[1] == "--osdi"
        record["osdi"] = dict(path=sys.argv[2], sha256="a" * 64)
    row = dict(case="wrong" if mode == "foreign" else case,
               status="ok", solve="ok", results={}, stats=dict(method="fake"), record=record)
    print(json.dumps(row), flush=True)
sys.exit(2 if mode == "exit" else 0)
