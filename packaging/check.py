"""Smoke-test both archives outside the checkout, with fresh pip and uv environments."""
from pathlib import Path
import json
import math
import os
import subprocess
import sys
import tempfile
import tomllib

ROOT = Path(__file__).resolve().parents[1]
VERSION = tomllib.loads((ROOT / "pyproject.toml").read_text())["project"]["version"]
DIST = Path(sys.argv[1] if len(sys.argv) > 1 else "dist").resolve()
wheel, = DIST.glob("*.whl")
archive, = DIST.glob("*.tar.gz")


def check(work):
    env = {k: v for k, v in os.environ.items() if k not in
           ("MIRCH_BIN", "PYTHONPATH", "PYTHONHOME", "VIRTUAL_ENV", "LD_LIBRARY_PATH")}
    env["UV_CACHE_DIR"] = str(work / "uv-cache")
    env["UV_PYTHON"] = sys.executable

    def run(*args, **overrides):
        return subprocess.check_output(args, cwd=work, env={**env, **overrides}, text=True, timeout=90)

    run("tar", "-xzf", archive)
    kit = work / archive.name.removesuffix(".tar.gz")
    mirror = kit / "examples/mirror.cir"
    rc = kit / "examples/filter.mi"
    run(sys.executable, "-m", "venv", "pip-env")
    python = work / "pip-env/bin/python"
    run(python, "-m", "pip", "install", "--no-index", wheel)
    cli = python.with_name("mirch")
    assert "_runtime" not in run(cli, "--help")
    run(cli, "pdk", "list", PATH=str(work))
    digests = set()
    for command in ((kit / "bin/mirch",), (cli,),
                    ("uvx", "--offline", "--no-index", "--find-links", DIST, "mirch")):
        info = json.loads(run(*command, "--version", "--json"))
        assert info["version"] == VERSION and info["models"]["bsim4"] and info["models"]["osdi"], info
        digests.add(info["sha256"])
        result = json.loads(run(*command, "run", mirror, "--json"))["results"]
        assert math.isclose(result["drain"]["value"], -95.85622e-6, rel_tol=1e-5)
        data = json.loads(run(*command, "run", rc, "--experiment", "charge", "--json",
                              "--trace", "charge.npy"))
        assert math.isclose(data["results"]["rise"]["value"], math.log(9)*1e-6, rel_tol=1e-4)
        run(*command, "plot", "charge.npy", "-o", "plot.html")
        assert (work / "plot.html").stat().st_size > 1000
        for file in ("charge.npy", "plot.html"):
            (work / file).unlink()
        run(*command, "import", ROOT / "examples/import_spice/sensor.cir")
        run(*command, "pdk", "list")
    assert len(digests) == 1
    probe = (kit / "README.md").read_text().split("```python\n")[1].split("```")[0]
    probe += """
import mirch, math
assert mirch.__version__ == VERSION
assert math.isclose(voltage[0], 2/3, rel_tol=1e-10)
assert math.isclose(jacobian[0], -2/9000, rel_tol=1e-10)
with mirch.Differentiable(divider, ["R1.r"], {"v": "V"}) as solver:
    assert math.isclose(solver([1000.])[0][0], 2/3)
"""
    probe = f"VERSION = {VERSION!r}\n" + probe
    run(python, "-I", "-c", probe)
    run(sys.executable, "-s", "-c", probe, PYTHONPATH=str(kit / "python"))


with tempfile.TemporaryDirectory(prefix="Mirch install ") as tmp:
    check(Path(tmp))
