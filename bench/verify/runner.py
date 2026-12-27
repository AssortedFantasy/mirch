"""Subprocess and waveform adapters for the verification scripts."""
from __future__ import annotations

import contextlib
import csv
import hashlib
import json
import math
import os
import re
import signal
import subprocess
import sys
import tempfile
import time
from itertools import pairwise
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
ENV = dict(LC_ALL="C", OMP_NUM_THREADS="1", OMP_THREAD_LIMIT="1",
           OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
# A Python parent can inflate ru_maxrss inherited across fork/exec. Prefer a
# tiny launcher. Memory is unavailable when GNU time isn't installed on Linux.
TIME = Path("/usr/bin/time")
MEASURE_RSS = sys.platform.startswith("linux") and TIME.is_file()


def digest(path):
    hasher = hashlib.sha256()
    with path.open("rb") as source:
        for chunk in iter(lambda: source.read(1 << 20), b""):
            hasher.update(chunk)
    return hasher.hexdigest()


def run_command(cmd, *, stdin_text=None, cwd=None, timeout=120.0, measure=False):
    with contextlib.ExitStack() as stack:
        rss = None
        if measure and MEASURE_RSS:
            path = Path(stack.enter_context(tempfile.TemporaryDirectory())) / "rss"
            cmd = [str(TIME), "-q", "-f", "%M", "-o", str(path), "--", *cmd]
        start = time.perf_counter()
        with subprocess.Popen(cmd, cwd=cwd, text=True, env=os.environ | ENV,
                              stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                              start_new_session=os.name == "posix") as proc:
            try:
                out, err = proc.communicate(stdin_text, timeout=timeout)
            except subprocess.TimeoutExpired:
                if os.name == "posix":
                    with contextlib.suppress(ProcessLookupError):
                        os.killpg(proc.pid, signal.SIGKILL)
                else:
                    proc.kill()
                proc.communicate()
                raise TimeoutError(f"{cmd[0]} exceeded {timeout:g} s") from None
        if measure and MEASURE_RSS and path.exists() and path.read_text().strip().isdigit():
            rss = int(path.read_text())
        return dict(rc=proc.returncode, stdout=out, stderr=err, child_rss_kib=rss,
                    wall_s=time.perf_counter() - start)


def unique_object(items):
    result = dict(items)
    if len(items) != len(result):
        raise ValueError("Duplicate field in simulator JSON")
    return result


def finite_number(text):
    value = float(text)
    if not math.isfinite(value):
        raise ValueError(f"Nonfinite simulator number {text}")
    return value


def parse_rows(output):
    rows = []
    for line in output.splitlines():
        if line.strip():
            row = json.loads(line, object_pairs_hook=unique_object,
                             parse_constant=finite_number, parse_float=finite_number)
            if not isinstance(row, dict):
                raise ValueError(f"Expected a JSON object, got {line[:120]}")
            rows.append(row)
    return rows


def values(row, units=None):
    if row.get("solve") != "ok" or row.get("status") != "ok" or not row.get("results"):
        raise ValueError(f"Expected successful solve and observations, got {str(row)[:320]}")
    if units is not None:
        observed = {name: field.get("unit") for name, field in row["results"].items()}
        if observed != units:
            raise ValueError(f"Expected results {units}, got {observed}")
    result = {}
    for name, field in row["results"].items():
        value = field.get("value")
        if (field.get("status") != "ok" or not field.get("unit") or type(value) not in (int, float)
                or not math.isfinite(value)):
            raise ValueError(f"Invalid observation {name}={field}")
        result[name] = value
    return result


def run_mirch_json(exe, args, *, osdi=None, stdin_text=None, cwd=None, timeout=120.0):
    cmd = [str(exe)]
    if osdi is not None:
        cmd.extend(["--osdi", str(osdi)])
    begin = time.perf_counter()
    res = run_command([*cmd, *args], cwd=cwd, stdin_text=stdin_text, timeout=timeout)
    rows = parse_rows(res["stdout"])
    if not rows:
        raise ValueError(f"Missing Mirch output, exit {res['rc']} {res['stderr'][:240]}")
    if "--batch" not in args and len(rows) != 1:
        raise ValueError(f"Expected one Mirch row, got {len(rows)}")
    return res["rc"], rows, res["stderr"], time.perf_counter()-begin


def checked_wave(header, rows, probes, stop, *, uic=False):
    """Reject partial traces even when the simulator exits successfully."""
    if [h.strip().lower() for h in header] != ["time", *probes]:
        raise ValueError(f"Expected time and {probes}, got {header}")
    if len(rows) < 2:
        raise ValueError("Expected at least two reference samples")
    for i, row in enumerate(rows):
        if len(row) != 1 + len(probes) or not all(map(math.isfinite, row)):
            raise ValueError(f"Missing or nonfinite reference signal on sample {i}")
        if i and row[0] <= rows[i-1][0]:
            raise ValueError(f"Unordered reference time on sample {i}")
    ts = [row[0] for row in rows]
    if ts[0] < 0 or (not uic and ts[0] != 0) or not math.isclose(ts[-1], stop, rel_tol=1e-12):
        raise ValueError(f"Expected reference from 0 to {stop}, got {ts[0]} to {ts[-1]}")
    return ts, {probe: [row[i] for row in rows] for i, probe in enumerate(probes, 1)}


def run_wave(exe, body, probes, *, stop, step, reltol, osdi=None,
             uic=False, method="gear", xyce=False, measure=False, chgtol="1e-18"):
    """Use the same measurement code for both external transient references."""
    with tempfile.TemporaryDirectory() as tmp:
        p = Path(tmp)
        tran = f".tran {step} {stop:.17g} 0 {step}" + (" uic" if uic else "")
        deck = ["* verification", body.strip()]
        if xyce:
            deck += [f".options timeint reltol={reltol} abstol=1e-13 method={method}", tran,
                     ".print tran format=csv precision=16 file=wave.csv " + " ".join(probes)]
            flags = []
            wave = p / "wave.csv"
        else:
            opts = f"method={method} reltol={reltol} abstol=1e-13 vntol=1e-9 chgtol={chgtol}"
            deck += [".options " + opts + (" maxord=2" if method == "gear" else ""), tran, ".control"]
            if osdi:
                (p / "model.osdi").symlink_to(osdi)
                deck.append("pre_osdi model.osdi")
            deck += ["set wr_singlescale", "set wr_vecnames", "set numdgt=17", "run",
                     "wrdata wave.dat " + " ".join(probes), "quit", ".endc"]
            flags = ["-n", "-b"]
            wave = p / "wave.dat"
        (p / "deck.cir").write_text("\n".join([*deck, ".end", ""]))
        res = run_command([str(exe), *flags, "deck.cir"], cwd=p, measure=measure)
        if res["rc"] or not wave.exists():
            raise RuntimeError(f"{exe.name} failed, exit {res['rc']} "
                               f"{res['stderr'][-260:]} {res['stdout'][-260:]}")
        with wave.open(newline="") as f:
            reader = csv.reader(f) if xyce else (line.split() for line in f)
            header = next(reader, [])
            rows = [list(map(float, row)) for row in reader if row]
        ts, data = checked_wave(header, rows, probes, stop, uic=uic)
        return ts, data, res["wall_s"], res["child_rss_kib"]


def wave_crossing(ts, ys, level, direction):
    for (t0, y0), (t1, y1) in pairwise(zip(ts, ys)):
        hit = (y0 < level <= y1) if direction == "rise" else (y0 > level >= y1)
        if hit:
            return t0 + (t1 - t0) * (level - y0) / (y1 - y0)
    raise ValueError(f"Missing reference {direction} crossing of {level}")


def wave_integral(ts, ys):
    return math.fsum(0.5 * (t1 - t0) * (y0 + y1) for (t0, y0), (t1, y1) in pairwise(zip(ts, ys)))


def mirch_to_ngspice_cmg(deck: str) -> str:
    """Translate Mirch level=111 syntax to ngspice OSDI bsimcmg_111 syntax."""
    out_lines = []
    cmg_models: set[str] = set()
    for line in deck.splitlines():
        m = re.match(r"^\.model\s+(\S+)\s+(nmos|pmos)\s*\((.*level=111.*)\)", line, re.I)
        if m:
            mname, kind, body = m.group(1), m.group(2).lower(), m.group(3)
            cmg_models.add(mname.lower())
            body2 = re.sub(r"\blevel=111\b", f"type={1 if kind == 'nmos' else -1}", body, flags=re.I)
            out_lines.append(f".model {mname} bsimcmg_111 ({body2})")
        else:
            out_lines.append(line)
    final_lines = []
    for line in out_lines:
        parts = line.split()
        if parts and parts[0][0].lower() == "m" and len(parts) >= 6 and parts[5].lower() in cmg_models:
            parts[0] = "N" + parts[0][1:]
            final_lines.append(" ".join(parts))
        else:
            final_lines.append(line)
    return "\n".join(final_lines) + "\n"
