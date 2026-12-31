"""Replay standalone decks from a trusted synthetic corpus without extracting the ZIP."""
import argparse
import collections
import concurrent.futures
import hashlib
import json
import math
import os
from pathlib import Path
import re
import subprocess
import time
import zipfile


def inventory(archive):
    counts = collections.Counter()
    decks = {}
    with zipfile.ZipFile(archive) as sources:
        for member in sources.infolist():
            name = member.filename
            suffix = Path(name).suffix.lower()
            if suffix not in (".cir", ".sp", ".mi"):
                counts["non_deck"] += 1
                continue
            if member.file_size > 1 << 20:
                counts["oversize"] += 1
                continue
            data = sources.read(member)
            if not data.strip() or b"\0" in data:
                counts["empty_or_binary"] += 1
                continue
            # Conservative even in comments. Never follow dependencies on this host.
            if re.search(rb"\.(?:inc(?:lude)?|lib|hdl|control|osdi)\b|\bosdi\b", data, re.I):
                counts["external_or_control"] += 1
                continue
            mi = suffix == ".mi"
            if mi and re.search(rb"\b(?:from|import|include|components|models)\b", data, re.I):
                counts["mi_external"] += 1
                continue
            key = (mi, hashlib.sha256(data).hexdigest())
            if key in decks:
                counts["duplicate"] += 1
                decks[key]["members"].append(name)
                continue
            counts["mi" if mi else "native"] += 1
            decks[key] = dict(mi=mi, sha256=key[1], members=[name], data=data)
    return counts, list(decks.values())


def run(binary, deck, timeout, env):
    cmd = [binary] + (["--mi"] if deck["mi"] else []) + ["--threads", "1", "-"]
    start = time.monotonic()
    try:
        proc = subprocess.run(cmd, input=deck["data"], capture_output=True, timeout=timeout, env=env)
    except subprocess.TimeoutExpired:
        return dict(wall=time.monotonic() - start, issue="timeout")
    result = dict(wall=time.monotonic() - start, exit=proc.returncode)
    try:
        answer = json.loads(proc.stdout)
        if not isinstance(answer, dict) or "status" not in answer:
            raise ValueError
        result["answer"] = answer
    except ValueError:
        result.update(issue="malformed", stdout=proc.stdout[:500].decode(errors="replace"))
    if proc.returncode < 0:
        result["issue"] = "signal"
    if "issue" in result:
        result["stderr"] = proc.stderr[:500].decode(errors="replace")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--candidate", required=True)
    parser.add_argument("--baseline", required=True)
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument("--timeout", type=float, default=2)
    select = parser.add_mutually_exclusive_group()
    select.add_argument("--match", help="regex over member names")
    select.add_argument("--members", type=Path, help="JSON array of exact member names")
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    if args.jobs <= 0 or not math.isfinite(args.timeout) or args.timeout <= 0:
        parser.error("jobs and timeout must be positive and finite")
    counts, decks = inventory(args.archive)
    if args.match:
        decks = [d for d in decks if any(re.search(args.match, n) for n in d["members"])]
    if args.members:
        names = set(json.loads(args.members.read_text()))
        decks = [d for d in decks if names.intersection(d["members"])]
        if names.difference(n for d in decks for n in d["members"]):
            parser.error("some requested members were missing or excluded")
    if not decks:
        parser.error("no matching decks")
    metadata = dict(archive_sha256=hashlib.sha256(args.archive.read_bytes()).hexdigest(),
                    inventory=counts, selected=len(decks), jobs=args.jobs, timeout=args.timeout,
                    match=args.match)
    binaries = dict(baseline=args.baseline, candidate=args.candidate)
    env = os.environ.copy()
    for key in ("MIRCH_BIN", "PYTHONPATH", "PYTHONHOME"):
        env.pop(key, None)

    def version(binary):
        return json.loads(subprocess.check_output([binary, "--version", "--json"], timeout=10, env=env))

    for role, binary in binaries.items():
        metadata[role] = version(binary)

    def compare(indexed):
        index, deck = indexed
        row = {k: v for k, v in deck.items() if k != "data"}
        for role in (reversed(binaries) if index % 2 else binaries):
            row[role] = run(binaries[role], deck, args.timeout, env)
        return row

    print(json.dumps(metadata), flush=True)
    with args.output.open("x") as output, concurrent.futures.ThreadPoolExecutor(args.jobs) as pool:
        print(json.dumps(metadata), file=output)
        jobs = [pool.submit(compare, item) for item in enumerate(decks)]
        for i, job in enumerate(concurrent.futures.as_completed(jobs), 1):
            print(json.dumps(job.result(), separators=(",", ":")), file=output, flush=True)
            if i % 1000 == 0:
                print(i, flush=True)
        for role, binary in binaries.items():
            if version(binary) != metadata[role]:
                raise RuntimeError(f"{role} executable changed during replay. Discard this report.")


if __name__ == "__main__":
    main()
