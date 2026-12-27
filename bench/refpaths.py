"""Find optional comparison engines. Do no work for unrequested engines."""

import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile


ROOT = Path(__file__).resolve().parents[1]
NAMES = {"ngspice": "ngspice-47", "xyce": "Xyce-7.10.0"}


def _check(parser, tool, directory=None, *, executable=None, flag="--refs"):
    explicit = executable is not None or directory is not None
    if executable is not None:
        path = executable
    elif directory is not None:
        path = directory / NAMES[tool]
    else:
        path = ROOT / "out/references/bin" / NAMES[tool]
        sibling = ROOT.parent / "mirch-references/bin" / NAMES[tool]
        # A broken local install should never silently switch the comparison.
        if not os.path.lexists(path) and os.path.lexists(sibling):
            path = sibling
    path = path.absolute()
    if not path.is_file() or not os.access(path, os.X_OK):
        parser.error(f"missing or non-executable {path}. Supply {flag} or see docs/references.md")

    # Run outside the measured script, avoiding startup files in the caller's home.
    with tempfile.TemporaryDirectory() as tmp:
        try:
            proc = subprocess.run([path, "-v"], cwd=tmp, env=dict(os.environ, HOME=tmp, LC_ALL="C"),
                                  stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                  timeout=10, text=True, errors="replace")
        except (OSError, subprocess.TimeoutExpired) as exc:
            parser.error(f"could not query {path} -v: {exc}")
    if tool == "ngspice":
        valid = (re.search(r"\bngspice-47(?=\s|:|$)", proc.stdout)
                 and "Compiled with KLU Direct Linear Solver" in proc.stdout)
        expected = "ngspice 47 with KLU"
    else:
        valid = re.search(r"\bXyce Release 7\.10\.0(?=-|\s|$)", proc.stdout)
        expected = "Xyce 7.10.0"
    if proc.returncode or not valid:
        version = " ".join(proc.stdout.split())[:160] or f"exit {proc.returncode} with no output"
        message = f"expected {expected} at {path}, got {version!r}"
        if not explicit:
            parser.error(f"{message}. See docs/references.md or override with {flag}")
        print(f"warning: {message}. Using your explicit {flag} override.", file=sys.stderr)
    return path


def reference_bins(parser, engines, directory, *, flag="--refs"):
    """Return only requested tools, sharing one version check across ngspice modes."""
    aliases = {"ng": "ngspice", "ng-control": "ngspice"}
    selected = {}
    for key in engines:
        tool = aliases.get(key, key)
        if tool in NAMES:
            selected[key] = tool
    paths = {tool: _check(parser, tool, directory, flag=flag) for tool in dict.fromkeys(selected.values())}
    return {key: paths[tool] for key, tool in selected.items()}


def ngspice_executable(parser, executable):
    return _check(parser, "ngspice", executable=executable, flag="--ngspice")


def examples_directory():
    local = ROOT / "out/model-sources/ngspice/examples"
    sibling = ROOT.parent / "mirch-references/ngspice/examples"
    return sibling if not os.path.lexists(local) and sibling.is_dir() else local
