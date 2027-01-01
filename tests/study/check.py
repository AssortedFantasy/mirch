"""End-to-end handoff tests for tools/study.py, including lost acknowledgements."""
from collections import Counter
from copy import deepcopy
import json
import math
import os
from pathlib import Path
import signal
import sqlite3
import subprocess
import sys
import tempfile
import time
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[2]
MIRCH = Path(sys.argv[1]).absolute()
FAKE = Path(__file__).with_name("fault_worker.py").absolute()
CLI = [sys.executable, ROOT / "tools/study.py"]
FILTER = ROOT / "examples/filter.mi"
sys.path.insert(0, str(ROOT / "python"))
from mirch._worker import FrozenInputs, Worker


def invoke(*args, code=0):
    proc = subprocess.run([*CLI, *args], text=True, capture_output=True, timeout=15)
    assert proc.returncode == code, (proc.args, proc.returncode, proc.stderr[:500], proc.stdout[:500])
    return proc


def plan(*requests):
    path = Path("cases.jsonl")
    path.write_text("".join(json.dumps(row) + "\n" for row in requests), encoding="utf-8")
    return path


def show(db, *ids):
    rows = [json.loads(s) for s in invoke("show", db).stdout.splitlines()]
    if ids:
        assert [row["case"] for row in rows] == list(ids)
    return rows


def checked():
    db = "checked #1.db"
    cases = plan(["bad", "oops"], ["nominal", "--ask", "early = at(step.v(out), 2us)"],
                 ["units", "dut.c=1s"], ["slow", "dut.c=3nF"],
                 ["tone", "--experiment", "bandwidth"], ["undo"])
    invoke("run", db, FILTER, cases, "--experiment", "charge", "--mirch", MIRCH, code=1)
    before = show(db, "bad", "nominal", "units", "slow", "tone", "undo")
    assert [row["status"] for row in before] == ["invalid", "ok", "invalid", "incomplete", "ok", "ok"]
    bad, nominal, units, slow, tone, undo = [row["reply"] for row in before]
    assert bad["solve"] == "not_run" and bad["error"]["code"] == "E_OVERRIDE"
    assert units["error"]["code"] == "E_UNIT"
    assert math.isclose(nominal["results"]["early"]["value"], 1 - math.exp(-2))
    assert slow["results"]["high"]["status"] == "no_crossing_in_window"
    assert math.isclose(slow["results"]["final"]["value"], 1 - math.exp(-5/3))
    assert tone["record"]["request"]["experiment"] == "bandwidth"
    assert undo["results"]["final"] == nominal["results"]["final"]
    invoke("resume", db, "--mirch", MIRCH, code=1)
    assert show(db) == before
    assert "already exists" in invoke("run", db, FILTER, cases, code=2).stderr
    assert "differs" in invoke("resume", db, "--mirch", FAKE, code=2).stderr
    assert show(db) == before

    Path("conflict").write_text("V1 n 0 1\nV2 n 0 2\n.op\n.measure result v(n)\n")
    invoke("run", "failed", "conflict", plan(["dc"]), "--mirch", MIRCH, code=1)
    dc = show("failed", "dc")[0]["reply"]
    assert dc["status"] == dc["solve"] == "failed" and dc["error"]["code"] == "E_CONFLICT"


def frozen():
    Path("circuits").mkdir()
    Path("models").mkdir()
    source, models, leaf = Path("circuits/µ deck.mi"), Path("models/#1.cir"), Path("models/leaf")
    source.write_text('models process from "../models/#1.cir"\n'
                      'net rail\ndrive = V(rail, 0, 1V)\n'
                      'dut = MOS(d=rail, g=rail, s=0, b=0, model=process.n, w=2um, l=1um)\n'
                      'point = op()\ncurrent = point.i(drive.p)\n')
    models.write_text(".include leaf\n")
    leaf.write_text(".model n nmos (vto=.5 kp=200u)\n")
    args = ["--mirch", MIRCH]
    cases = plan(["entry"])
    invoke("run", "old", source, cases, *args)
    original = show("old", "entry")[0]["reply"]["results"]
    assert math.isclose(original["current"]["value"], -50e-6)
    info = json.loads(invoke("info", "old").stdout)
    assert len(info["record"]["inputs"]) == 3
    old = leaf.stat()
    leaf.write_text(leaf.read_text().replace(".5", ".4"))
    os.utime(leaf, ns=(old.st_atime_ns, old.st_mtime_ns))
    invoke("run", "edited", source, cases, *args)
    assert show("edited")[0]["reply"]["results"] != original
    source.write_text(source.read_text().replace("../models/#1.cir", str(models.absolute())))
    assert "relative" in invoke("run", "absolute", source, cases, *args, code=2).stderr
    assert not Path("absolute").exists()
    for path in (source, cases, leaf, models):
        path.unlink()
    invoke("replay", "old", "again", *args)
    assert show("again", "entry")[0]["reply"]["results"] == original


def mixed_corners():
    # Two declarations read the same section at nominal. The wrapper
    # occurs in both import tables but has only one source entry.
    lib = Path("parts.lib")
    lib.write_text("".join(f""".lib {corner}
.model sheet r rsh={r}
.subckt load p n
R1 p n {r}
.ends load
.endl {corner}
""" for corner,r in [("tt",1000),("ss",2000)]))
    design = Path("tap.mi")
    design.write_text("""models cards from "parts.lib" section tt
components parts from "parts.lib" section tt
net rail, tap
supply = V(rail,0,1V)
top = R(rail,tap,model=cards.sheet,l=1um,w=1um)
bottom = parts.load(p=tap,n=0)
dc = op()
v = dc.v(tap)
""")
    cases = plan(["top","cards.section=ss"],["bottom","parts.section=ss"],
                 ["both","cards.section=ss","parts.section=ss"],["nominal"])
    invoke("run", "switch", design, cases, "--mirch", MIRCH)
    lib.unlink()
    design.unlink()
    invoke("replay", "switch", "again", "--mirch", MIRCH)
    for name in ("switch","again"):
        rows = show(name, "top", "bottom", "both", "nominal")
        for row,value in zip(rows,(1/3,2/3,.5,.5),strict=True):
            assert math.isclose(row["reply"]["results"]["v"]["value"],value),row
    # Losing either visit must still invalidate the record.
    saved = FrozenInputs(rows[-1]["reply"]["record"])
    record = rows[0]["reply"]["record"]
    short = deepcopy(record)
    short["inputs"].pop()
    assert not saved.accepts(short)
    assert saved.accepts(record)


def exiting_worker():
    # Darwin can deny the group signal after pipe EOF but before waitpid
    # reports the exit. Hold the last part of exit until a bounded wait
    # begins. No sleeps or assumptions about scheduler speed.
    worker = Worker([sys.executable, "-c", "import os; os.close(1); os.read(0,1)"], Path.cwd())
    try:
        assert worker.proc.stdout.read() == b""
        assert worker.proc.poll() is None
        wait = worker.proc.wait

        def release(timeout=None):
            assert timeout is not None and 0 < timeout < 1
            worker.proc.stdin.close()
            return wait(timeout=timeout)

        with patch("os.killpg", side_effect=PermissionError), patch.object(worker.proc, "wait", release):
            worker.kill()
            assert worker.proc.returncode == 0
    finally:
        worker.close()


def faults():
    for bad in [(["x"], ["x"]), (["a b"],), (["x", "y\nz"],), (["x", 2],)]:
        invoke("run", "bad", FILTER, plan(*bad), "--mirch", FAKE, code=2)
        assert not Path("bad").exists()
    db = Path("transport.db")
    names = "flood slow after foreign gone nan duplicate omitted unexpected final".split()
    cases = plan(*[[name] for name in names])
    proc = invoke("run", db, FILTER, cases, "--mirch", FAKE, "--timeout", ".5", code=2)
    assert len(proc.stderr) < 9000 and "timed out" in proc.stderr
    rows = show(db, *names)
    failures = {"slow", "foreign", "gone", "nan", "duplicate", "omitted", "unexpected"}
    for row in rows:
        context = (row["case"], row["status"], str(row["problem"])[:200], proc.stderr[-300:])
        if row["case"] in failures:
            assert row["status"] == "pending" and row["reply"] is None and row["problem"], context
        else:
            assert row["status"] == "ok" and row["case"] == row["reply"]["case"], context
    invoke("run", "drift", FILTER, plan(["stale"]), "--mirch", FAKE, code=2)
    assert show("drift", "stale")[0]["status"] == "pending"
    Path("fixed").touch()
    invoke("resume", db, "--mirch", FAKE)
    after = show(db, *names)
    for row, original in zip(after, rows):
        assert row["status"] == "ok" and row["problem"] is None
        if row["case"] in failures:
            assert row["failures"] == 1
        else:
            assert row == original
    calls = Counter(line.split()[0] for line in Path("events").read_text().splitlines())
    assert all(calls[name] == (2 if name in failures else 1) for name in names)

    # A modified archive must never turn additional options into CLI flags.
    connection = sqlite3.connect("drift")
    with connection:
        info = json.loads(connection.execute("SELECT manifest FROM study").fetchone()[0])
        info["flags"] = ["--generic"]
        connection.execute("UPDATE study SET manifest=?", (json.dumps(info),))
    assert "unexpected study options" in invoke("resume", "drift", "--mirch", FAKE, code=2).stderr
    with connection:
        info["flags"] = []
        connection.execute("UPDATE study SET manifest=?", (json.dumps(info),))
        connection.execute("UPDATE cases SET args=?", (json.dumps(["two\nlines"]),))
    connection.close()
    assert "single-line" in invoke("resume", "drift", "--mirch", FAKE, code=2).stderr


def await_condition(condition):
    deadline = time.monotonic() + 5
    while not condition():
        assert time.monotonic() < deadline, "worker did not reach test barrier"
        time.sleep(.005)


def interrupt(grouped=False):
    names = ["first", "pause", "last"]
    if grouped:
        names[1:1] = ["second", "inflight"]
    cases = plan(*[[name] for name in names])
    flags = ["--commit-every", "2"] if grouped else []
    db = "handoff.db"
    events = Path("events")
    with subprocess.Popen([*CLI, "run", db, FILTER, cases, "--mirch", FAKE, *flags]) as proc:
        try:
            await_condition(lambda: events.exists() and "pause " in events.read_text())
            # The host cannot consume this reply. Kill after the worker has
            # flushed a complete result and before a commit can acknowledge it.
            proc.send_signal(signal.SIGSTOP)
            os.waitpid(proc.pid, os.WUNTRACED)
            Path("allow").touch()
            await_condition(Path("sent").exists)
            assert "writer" in invoke("resume", db, "--mirch", FAKE, code=2).stderr
            Path("alias.db").symlink_to(db)
            assert "writer" in invoke("resume", "alias.db", "--mirch", FAKE, code=2).stderr
            first = show(db, *names)
            done = 2 if grouped else 1
            assert [row["status"] for row in first] == ["ok"] * done + ["pending"] * (len(names)-done)
        finally:
            proc.kill()
            proc.wait(timeout=5)
    assert show(db, *names) == first
    invoke("resume", db, "--mirch", FAKE, *flags)
    rows = show(db, *names)
    assert all(row["status"] == "ok" for row in rows) and rows[:done] == first[:done]
    assert [line.split()[0] for line in events.read_text().splitlines()] == names[:-1] + names[done:]


for test in [exiting_worker, mixed_corners, checked, frozen, faults, interrupt, lambda: interrupt(True)]:
    with tempfile.TemporaryDirectory(prefix="mirch study ") as temp:
        os.environ.update(STUDY_EVENTS=temp, TMPDIR=temp)
        os.chdir(temp)
        try:
            test()
        finally:
            os.chdir(ROOT)
