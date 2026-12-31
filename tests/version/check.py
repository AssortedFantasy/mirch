"""Check executable identity from an unrelated directory without helper tools."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile


def check(args, cwd):
    command = args.command.resolve()
    solver = command if args.solver is None else args.solver.resolve()
    digest = hashlib.sha256()
    with solver.open("rb") as f:
        while block := f.read(65536):
            digest.update(block)
    # A caller controls argv[0]. Point it at an unrelated file for bare runs.
    (cwd / "decoy").write_text("unrelated")
    argv0 = command if args.solver else "./decoy"

    def call(*options, code=0, error="", **env):
        result = subprocess.run([argv0, *options], executable=command, text=True, cwd=cwd, timeout=10,
                                env={**os.environ, "PATH": "/nonexistent", **env},
                                capture_output=True, stdin=subprocess.DEVNULL)
        if (result.returncode != code or (error and not result.stderr.startswith(error))
                or (not error and result.stderr)):
            raise AssertionError(f"{options} exit {result.returncode} "
                                 f"{result.stderr[:300]} {result.stdout[:300]}")
        if code and "--json" in options:
            row = json.loads(result.stdout)
            assert (row["case"], row["solve"], row["status"]) == ("default", "not_run", "invalid"), row
            detail = row["error"]
            assert detail["code"] == error and detail["message"] and detail["message"] in result.stderr, row
            assert "sha256" not in row and "version" not in row and "schema" not in row, row
        elif code:
            assert not result.stdout, result
        return result.stdout

    report = json.loads(call("--version", "--json"))
    assert report["schema"] == "mirch.version.v1" and report["name"] == "Mirch", report
    assert report["sha256"] == digest.hexdigest(), report
    if not args.solver:
        assert report["profile"] in {"release", "dev", "custom"}, report
        assert len(report["compile_sha256"]) == 64, report
    assert {"stream", "reuse", "mi", "tran", "ac"} <= set(report["features"]), report
    assert {"pss", "pac", "stb", "ac_band", "dc_grid", "seed", "mixed_model_imports"} <= set(report["features"])
    assert {"trace_raw", "trace_npy", "pnoise", "phase_noise", "crossing_noise",
            "idt", "ddt", "nonlinear_charge", "nonlinear_flux"} <= set(report["features"])
    assert len(report["features"]) == len(set(report["features"]))
    models = report["models"]
    bsim4, osdi = args.bsim4, args.osdi
    marker = command.parent / "models/active"
    if not (bsim4 or osdi or args.solver) and command.name == "mirch" and marker.exists():
        active = marker.read_text().strip()
        assert active in {"core", "bsim4", "osdi", "models"}, active
        bsim4, osdi = active in {"bsim4", "models"}, active in {"osdi", "models"}
    assert models["mos1"] and models["bsim4"] is bsim4 and models["osdi"] is osdi, report
    human = call("--version")
    assert human.startswith("Mirch") and digest.hexdigest() in human, human
    assert report["compiler"] and report["compiler"] in human, human
    call("--version", "ignored.cir", code=2, error="E_OPTION")
    call("--version", "--json", "--json", code=2, error="E_OPTION")
    call("--version", "ignored.cir", "--json", code=2, error="E_OPTION")

    # An unusable runtime must fail explicitly, without breaking ordinary solves.
    (cwd / "libcrypto.so.3").touch()
    if sys.platform == "darwin":
        assert json.loads(call("--version", "--json", LD_LIBRARY_PATH=str(cwd))) == report
    else:
        call("--version", LD_LIBRARY_PATH=str(cwd), code=1, error="E_HASH")
        call("--version", "--json", LD_LIBRARY_PATH=str(cwd), code=1, error="E_HASH")
    (cwd / "test.cir").write_text("V1 a 0 1\nR1 a 0 1k\n.op\n.measure v v(a)\n")
    solved = json.loads(call("test.cir", LD_LIBRARY_PATH=str(cwd)))
    assert solved["results"]["v"]["value"] == 1, solved


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("command", type=Path)
    parser.add_argument("--solver", type=Path, help="underlying executable when testing a launcher")
    parser.add_argument("--bsim4", action="store_true")
    parser.add_argument("--osdi", action="store_true")
    with tempfile.TemporaryDirectory(prefix="version µ ") as tmp:
        check(parser.parse_args(), Path(tmp))
