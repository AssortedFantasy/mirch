"""Freeze and resume an ordered set of Mirch stream requests. See study.md."""
import argparse
from contextlib import closing, contextmanager
import fcntl
import hashlib
import json
import math
import os
from pathlib import Path
import signal
import sqlite3
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))
from mirch import find_mirch
from mirch._worker import FrozenInputs, Worker, WorkerError, modules


SCHEMA = """
CREATE TABLE study (manifest TEXT NOT NULL);
CREATE TABLE sources (path TEXT PRIMARY KEY, content BLOB NOT NULL);
CREATE TABLE cases (
    position INTEGER PRIMARY KEY, id TEXT NOT NULL UNIQUE, args TEXT NOT NULL,
    status TEXT NOT NULL DEFAULT 'pending', reply TEXT, problem TEXT,
    failures INTEGER NOT NULL DEFAULT 0,
    CHECK ((reply IS NULL) = (status = 'pending'))
);
PRAGMA user_version=1;
"""


def check(command, deck, flags, cwd=None):
    with closing(Worker([*command, "check", deck, "--record", *flags], cwd)) as worker:
        try:
            row = worker.finish(120, check=True)
            if row["status"] == "ok" and row["solve"] == "not_run":
                return row["record"]
        except WorkerError as e:
            raise ValueError("cannot validate deck: " + worker.diagnostic(e)) from e
        except (KeyError, TypeError):
            pass
    raise ValueError("expected a valid baseline from 'mirch check DECK --record'")


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        while block := f.read(1024 * 1024):
            h.update(block)
    return h.hexdigest()


def verify_engine(command, record):
    if digest(command[0]) != record["build"]["sha256"]:
        direct = command[0].parent / "bin/solver"
        if command[0].name == "mirch" and direct.is_file():
            raise ValueError(f"Mirch executable differs from the recorded build. "
                             f"For an installed kit use --mirch {direct} and supply --osdi FILE if needed.")
        raise ValueError("Mirch executable differs from the recorded build")
    hashes = [h for _, h in modules(record)]
    # Never take an executable path from the handoff. The public solver
    # verifies its own pinned CMG artifact before loading it on first use.
    if len(command) > 1:
        matches = hashes == [digest(path) for path in command[2::2]]
    else:
        installed = command[0].resolve().parent / "models/ng/bsimcmg.osdi"
        matches = not hashes or installed.is_file() and [digest(installed)] == hashes
    if not matches:
        raise ValueError("supply the study's matching --osdi files in their original order")


def validate_case(fields):
    if not isinstance(fields, list) or not fields or not all(
            isinstance(s, str) and not any(c in s for c in "\r\n\0") for s in fields):
        raise ValueError("expected an array of single-line strings")
    case = fields[0]
    if not case or any(c.isspace() for c in case):
        raise ValueError("expected a nonempty case ID without whitespace")
    for field in fields:
        field.encode()
    return fields


def read_plan(db, file):
    count = 0
    with file.open(encoding="utf-8") as lines:
        for i, line in enumerate(lines, 1):
            try:
                case, *args = validate_case(json.loads(line))
                db.execute("INSERT INTO cases(id,args) VALUES (?,?)", (case, json.dumps(args)))
                count += 1
            except sqlite3.IntegrityError:
                raise ValueError(f"{file}:{i} duplicate case {case}") from None
            except (ValueError, RecursionError) as e:
                raise ValueError(f"{file}:{i} {e}") from e
    if not count:
        raise ValueError(f"{file} contains no cases")


def capture(db, args, command):
    db.executescript(SCHEMA)
    read_plan(db, args.plan)
    flags = ["--experiment", args.experiment] if args.experiment else []
    deck = str(args.deck.absolute())
    if any(c in deck for c in "\r\n"):
        raise ValueError("deck must be a single-line path")
    record = check(command, deck, flags)
    verify_engine(command, record)
    inputs = record["inputs"]
    if not inputs or inputs[0]["path"] != deck:
        raise ValueError("record does not identify the requested deck")
    # Keep relative include paths intact. All sources come from Mirch's own
    # reader, including checked model libraries. No second netlist parser.
    root = os.path.commonpath([os.path.dirname(os.path.normpath(s["path"])) for s in inputs])
    for item in inputs:
        path = Path(item["path"])
        local = os.path.relpath(path, root)
        data = path.read_bytes()
        if hashlib.sha256(data).hexdigest() != item["sha256"]:
            raise ValueError(f"{path} changed during capture")
        db.execute("INSERT OR IGNORE INTO sources VALUES (?, ?)", (local, data))
    manifest = dict(root=root, flags=flags, record=record)
    db.execute("INSERT INTO study VALUES (?)", (json.dumps(manifest),))


def manifest(db):
    if db.execute("PRAGMA user_version").fetchone() != (1,):
        raise ValueError("expected a Mirch study (format 1)")
    return json.loads(db.execute("SELECT manifest FROM study").fetchone()[0])


def source_keys(record, root):
    return [(os.path.relpath(s["path"], root), s["sha256"]) for s in record["inputs"]]


def verify_record(actual, stored):
    if (actual["build"]["sha256"] != stored["build"]["sha256"]
            or [h for _, h in modules(actual)] != [h for _, h in modules(stored)]):
        raise ValueError("worker build or OSDI differs from the study")
    if any(os.path.isabs(s["path"]) for s in actual["inputs"]):
        raise ValueError("worker inputs differ from the study. Use relative includes and model paths")


def restore(db, command, directory):
    info = manifest(db)
    record = info["record"]
    # A handoff file cannot supply CLI options such as model libraries.
    # Rebuild the single permitted binding from the validated experiment.
    experiment = record["request"]["experiment"]
    flags = ["--experiment", experiment] if experiment else []
    if not isinstance(experiment, str) or flags != info["flags"]:
        raise ValueError("unexpected study options")
    verify_engine(command, record)
    expected = source_keys(record, info["root"])
    for name, data in db.execute("SELECT path,content FROM sources"):
        path = Path(name)
        if path.is_absolute() or ".." in path.parts:
            raise ValueError(f"unsafe source path {name}")
        target = directory / "input" / path
        target.parent.mkdir(parents=True, exist_ok=True)
        with target.open("xb") as f:
            f.write(data)
    if ".." in Path(expected[0][0]).parts or any(c in expected[0][0] for c in "\r\n\0"):
        raise ValueError("unsafe deck path")
    deck = "input/" + expected[0][0]
    actual = check(command, deck, flags, directory)
    verify_record(actual, record)
    if source_keys(actual, "input") != expected:
        raise ValueError("staged inputs differ from the study. Use relative includes and model paths")
    frozen = FrozenInputs(actual)
    if any("section" in item for item in frozen.models.values()):
        # The first requested case can be narrower than the unedited
        # capture. Carry its staged names through show, even if interrupted.
        snapshot = dict(inputs=frozen.inputs, request={"overrides": []},
                        experiment=dict(component_imports=frozen.components, model_imports=frozen.models))
        if info.get("snapshot") != snapshot:
            info["snapshot"] = snapshot
            with db:
                db.execute("UPDATE study SET manifest=?", (json.dumps(info),))
    return deck, flags, record, frozen


@contextmanager
def database(path, writing=False):
    # Hold the writer lock across compute, commits and worker restarts. SQLite
    # still lets another engineer inspect completed rows between transactions.
    if writing and sys.platform == "darwin":
        # Darwin shares flock with SQLite's record locks. Even choosing
        # a disjoint byte on the database is unsafe. SQLite can unlock
        # the entire file at commit, permitting a second study writer.
        # Keep one adjacent inode across runs, including after a crash.
        path = path.resolve(strict=True)
        if path.stat().st_nlink > 1:
            raise ValueError("use a single path for the study, without hard links")
        flags = os.O_WRONLY | os.O_CREAT | os.O_NOFOLLOW | os.O_NONBLOCK
        handle = os.fdopen(os.open(str(path) + ".writer", flags, 0o600), "wb")
    else:
        handle = path.open("rb")
    with handle as lock:
        if writing:
            try:
                fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError:
                raise ValueError(f"{path} already has a study writer") from None
        # SQLite may need to recover a hot rollback journal even for a reader.
        mode = "rw" if writing or os.access(path, os.W_OK) else "ro"
        with closing(sqlite3.connect(path.absolute().as_uri() + "?mode=" + mode, uri=True)) as db:
            if writing:
                db.execute("PRAGMA synchronous=EXTRA")
            yield db


def create(path, args, command, directory):
    # Publish a complete plan and snapshot, or leave the destination untouched.
    if path.exists():
        raise ValueError(f"{path} already exists. Use resume or choose a new destination")
    with tempfile.TemporaryDirectory(dir=path.parent) as scratch:
        pending = Path(scratch) / "new.db"
        pending.touch(mode=0o600)
        with database(pending, True) as db:
            with db:
                if args.action == "run":
                    capture(db, args, command)
                else:
                    with database(args.source) as source:
                        manifest(source)
                        source.backup(db)
                    db.execute("UPDATE cases SET status='pending',reply=NULL,problem=NULL,failures=0")
            study = restore(db, command, directory)
        os.link(pending, path)
        return study


def execute(db, command, study, directory, timeout, commit_every):
    deck, flags, record, frozen = study
    worker = None
    position = 0
    reported = False
    uncommitted = 0
    try:
        while True:
            case_row = db.execute("SELECT position,id,args FROM cases WHERE position>? "
                                  "AND reply IS NULL ORDER BY position LIMIT 1", (position,)).fetchone()
            if case_row is None:
                break
            position, case, encoded = case_row
            args = json.loads(encoded)
            if not isinstance(args, list):
                raise ValueError(f"invalid arguments for {case}")
            validate_case([case, *args])
            if worker is None:
                if position > 1:
                    verify_engine(command, record)
                worker = Worker([*command, "--stream", "--reuse", "--record", *flags], directory)
                path = deck
            try:
                row = worker.ask(case, path, args, flags[-1] if flags else "", timeout)
                if row["solve"] != "ok":
                    error = row["error"]
                    if error["code"] in ("E_IO", "E_INTERNAL", "E_SNAPSHOT"):
                        raise WorkerError(f"{error['code']} {error['message'][:500]}")
                if row["solve"] != "not_run" or "record" in row:
                    verify_record(row["record"], record)
                    if not frozen.accepts(row["record"]):
                        raise ValueError(f"{case}: worker inputs differ from the frozen study")
                # A restarted worker's first section may see only part of the
                # captured tree. A named path reopens the staged bytes safely.
                if path == deck:
                    complete = row.get("record", {}).get("inputs") == frozen.inputs
                path = "-" if row["solve"] == "ok" and complete else deck
                status, reply, problem = row["status"], json.dumps(row), None
            except WorkerError as e:
                status, reply, problem = "pending", None, worker.diagnostic(e)
                if not reported:
                    print(f"{case} pending: {problem}", file=sys.stderr)
                    reported = True
                worker.close()
                worker = None
            # A commit acknowledges these IDs. A crash before it can repeat
            # the open group of solves but can never append duplicate rows.
            db.execute("UPDATE cases SET status=?,reply=?,problem=?,failures=failures+? "
                       "WHERE position=? AND reply IS NULL",
                       (status, reply, problem, int(problem is not None), position))
            uncommitted += 1
            if uncommitted == commit_every or problem:
                db.commit()
                uncommitted = 0
        db.commit()
        if worker:
            worker.finish(timeout)
    finally:
        if worker:
            worker.close()


def counts(db):
    return dict(db.execute("SELECT status,count(*) FROM cases GROUP BY status"))


def show(db):
    snapshot = manifest(db).get("snapshot")
    # Do not hold a read lock while a slow consumer blocks on stdout.
    position = 0
    while True:
        row = db.execute("SELECT position,id,args,status,failures,reply,problem FROM cases "
                         "WHERE position>? ORDER BY position LIMIT 1", (position,)).fetchone()
        if row is None:
            break
        position, case, args, status, failures, reply, problem = row
        item = dict(case=case, args=json.loads(args), status=status, failures=failures,
                    reply=json.loads(reply) if reply else None, problem=problem)
        if snapshot:
            item["snapshot"] = snapshot
            snapshot = None
        print(json.dumps(item))


def options():
    cli = argparse.ArgumentParser(description=__doc__)
    actions = cli.add_subparsers(dest="action", required=True)
    for name, help_text in [
            ("run", "freeze DECK and PLAN and start a new study"),
            ("resume", "retry pending requests once using the frozen sources"),
            ("replay", "repeat every request from a study in a new database"),
            ("show", "emit one JSON line per ID in original order"),
            ("info", "print source manifest and status counts as JSON")]:
        p = actions.add_parser(name, help=help_text, description=help_text, allow_abbrev=False)
        if name == "replay":
            p.add_argument("source", type=Path)
        p.add_argument("db", type=Path)
        if name == "run":
            p.add_argument("deck", type=Path)
            p.add_argument("plan", type=Path, help='one JSON array per line, e.g. ["slow","dut.c=3nF"]')
            p.add_argument("--experiment", help="default checked experiment")
        if name in ("run", "resume", "replay"):
            p.add_argument("--mirch", type=Path, help="solver path (default MIRCH_BIN, checkout, then PATH)")
            p.add_argument("--osdi", type=Path, action="append", default=[], help="trusted model library, repeatable")
            p.add_argument("--timeout", type=float, default=120, help="seconds per case (default 120)")
            p.add_argument("--commit-every", metavar="N", type=int, default=1,
                           help="commit up to N cases together (default 1). A crash can repeat the group")
    args = cli.parse_args()
    if hasattr(args, "commit_every") and args.commit_every < 1:
        cli.error("--commit-every must be a positive integer")
    if hasattr(args, "timeout") and not (args.timeout > 0 and math.isfinite(args.timeout)):
        cli.error("--timeout must be a finite positive number")
    return args


def main(args):
    if args.action in ("show", "info"):
        with database(args.db) as db:
            if args.action == "show":
                show(db)
            else:
                print(json.dumps(dict(**manifest(db), counts=counts(db))))
        return 0

    command = [find_mirch(args.mirch)]
    for library in args.osdi:
        command.extend(["--osdi", library.absolute()])
    with tempfile.TemporaryDirectory(prefix="mirch-study-") as temp:
        directory = Path(temp)
        study = None
        if args.action != "resume":
            study = create(args.db, args, command, directory)
        with database(args.db, True) as db:
            if study is None:
                study = restore(db, command, directory)
            execute(db, command, study, directory, args.timeout, args.commit_every)
            summary = counts(db)
            print(json.dumps(summary))
            return 2 if "pending" in summary else int(set(summary) != {"ok"})


if __name__ == "__main__":
    signal.signal(signal.SIGTERM, signal.default_int_handler)
    try:
        sys.exit(main(options()))
    except KeyboardInterrupt:
        sys.exit(130)
    except (OSError, ValueError, sqlite3.Error, WorkerError, KeyError, IndexError, TypeError) as error:
        print(f"study: {error}", file=sys.stderr)
        sys.exit(2)
