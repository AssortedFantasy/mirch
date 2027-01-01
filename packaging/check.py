"""Exercise both archives outside the checkout, with fresh offline pip and uv environments."""
from pathlib import Path
import hashlib
import json
import math
import os
import shutil
import subprocess
import sys
import tempfile
import tomllib

ROOT = Path(__file__).resolve().parents[1]
VERSION = tomllib.loads((ROOT / "pyproject.toml").read_text())["project"]["version"]
DIST = Path(sys.argv[1] if len(sys.argv) > 1 else "dist").resolve()
wheel, = DIST.glob("*.whl")
windows = sys.platform == "win32"
extension = ".zip" if windows else ".tar.gz"
archive, = DIST.glob("*" + extension)
tag = wheel.name.removeprefix(f"mirch-{VERSION}-py3-none-").removesuffix(".whl")
assert archive.name == f"mirch-{VERSION}-{tag}{extension}", (archive, wheel)
assert (tag == "win_amd64") == windows


def check(work):
    env = {k: v for k, v in os.environ.items() if not k.startswith(
        ("MIRCH_", "PYTHON", "PIP_", "UV_", "LD_", "DYLD_", "XDG_")) and k != "VIRTUAL_ENV"}
    env.update(HOME=str(work), UV_CACHE_DIR=str(work / "uv-cache"), UV_PYTHON=sys.executable,
               PIP_CONFIG_FILE=os.devnull, PIP_NO_INDEX="1")

    def run(*args, stdin=None, status=0, **overrides):
        p = subprocess.run(args, cwd=work, env={**env, **overrides}, input=stdin,
                           capture_output=True, encoding="utf-8", timeout=90)
        if p.returncode != status:
            raise RuntimeError(f"{args} exited {p.returncode}, expected {status}\n{p.stderr}\n{p.stdout[:1000]}")
        return p.stdout

    shutil.unpack_archive(archive, work)
    kit = work / archive.name.removesuffix(extension)
    binary = kit / "bin" / ("mirch.exe" if windows else "mirch")
    if windows:
        assert (kit / "licenses/mingw-w64.txt").is_file()
    modules = []
    if len(sys.argv) == 3:
        # Explicit trusted test module from the cross-build. The package
        # itself ships no compiled Verilog-A or machine-specific PDK.
        assert windows
        module = work / "test device 測試.osdi"
        modules.append(module)
        shutil.copyfile(sys.argv[2], module)
        shutil.copyfile(ROOT / "tests/osdi_generic/flow.cir", work / "flow.cir")
        record = json.loads(run(binary, "run", "flow.cir", "--osdi", module, "--record", "--json"))
        assert record["record"]["osdi"]["sha256"] == hashlib.sha256(module.read_bytes()).hexdigest()
        assert math.isclose(record["results"]["v2"]["value"], 1.75)
        for bad in (module.name, kit / "lib/libmirch.dll"):
            error = json.loads(run(binary, "run", "flow.cir", "--osdi", bad, "--json", status=2))
            assert error["error"]["code"] == "E_OSDI", error
    # A bare model and an X wrapper can select the same source section.
    # Check the local numeric node, geometry and clipped contact on every
    # packaged host without requiring a process download or native plugin.
    (work / "parts.lib").write_text(""".lib tt
.model sheet r rsh=1000
.subckt load p n scale=2
R1 p 1 {500*max(1,scale)}
R2 1 n 1k
.ends load
.endl tt
""")
    (work / "tap.mi").write_text("""models cards from "parts.lib" section tt
components parts from "parts.lib" section tt
net supply, tap
src = V(supply, 0, 1V)
upper = R(supply, tap, model=cards.sheet, w=1um, l=1um)
lower = parts.load(p=tap, n=0)
dc = op()
output = dc.v(tap)
""")
    mirror = kit / "examples/mirror.cir"
    rc = kit / "examples/filter.mi"
    sensor = work / "sensor input.cir"
    shutil.copyfile(ROOT / "examples/import_spice/sensor.cir", sensor)
    readme = (kit / "README.md").read_text(encoding="utf8")
    divider = readme.split("<<'EOF'\n")[1].split("EOF\n")[0]
    digest = hashlib.sha256(binary.read_bytes()).hexdigest()
    run(sys.executable, "-I", "-m", "venv", "pip-env")
    python = work / ("pip-env/Scripts/python.exe" if windows else "pip-env/bin/python")
    run(python, "-I", "-m", "pip", "install", "--no-index", "--no-cache-dir", wheel)
    run(python, "-I", "-m", "pip", "check")
    cli = python.with_name("mirch.exe" if windows else "mirch")
    assert "_runtime" not in run(cli, "--help")
    assert "sky130" in run(cli, "pdk", "list", PATH=str(work))
    for command in ((binary,), (cli,),
                    ("uvx", "--isolated", "--no-config", "--offline", "--no-index", "--find-links", DIST, "mirch")):
        info = json.loads(run(*command, "--version", "--json"))
        assert info["version"] == VERSION and info["models"]["bsim4"] and info["models"]["osdi"], info
        assert info["sha256"] == digest, (command, info)
        result = json.loads(run(*command, "run", mirror, "--json"))["results"]
        assert math.isclose(result["drain"]["value"], -95.85622e-6, rel_tol=1e-5)
        data = json.loads(run(*command, "run", rc, "--experiment", "charge", "--json",
                              "--trace", "charge.npy"))
        assert math.isclose(data["results"]["rise"]["value"], math.log(9)*1e-6, rel_tol=1e-4)
        run(*command, "plot", "charge.npy", "-o", "plot.html")
        assert (work / "plot.html").stat().st_size > 1000
        # Reusing the same trace path must preserve the first result.
        for ext in ("npy", "raw", "csv"):
            name = "charge." + ext
            command_args = (*command, "run", rc, "--experiment", "charge", "--json", "--trace", name)
            if ext != "npy":
                run(*command_args)
            first = (work / name).read_bytes()
            assert first and json.loads(run(*command_args, status=1))["error"]["code"] == "E_IO"
            assert (work / name).read_bytes() == first
        for file in ("charge.npy", "charge.raw", "charge.csv", "plot.html"):
            (work / file).unlink()
        assert "sky130" in run(*command, "pdk", "list")
        missing = json.loads(run(*command, "pdk", "init", "sg13g2", "test-kit", "--r3",
                                 "--cache", "empty-cache", "--json", status=1))
        assert missing["error"]["code"] == "E_PDK" and "--fetch" in missing["error"]["message"], missing
        tap = json.loads(run(*command, "sensitivity", "tap.mi", "--wrt", "lower.scale", "--json"))
        assert math.isclose(tap["results"]["output"]["derivatives"]["lower.scale"], 1/18), tap
        answer = json.loads(run(*command, "run", "-", "--json", stdin=divider))
        assert math.isclose(answer["results"]["v"]["value"], 2/3), answer
        bad = json.loads(run(*command, "run", "-", "--json", status=1,
                             stdin=divider.replace("1k", "bad")))
        assert bad["solve"] == "not_run" and bad["error"]["code"] == "E_NUMBER", bad
        assert "bad" in bad["error"]["message"], bad
        recipe = run(*command, "import", sensor, "--emit", "J1")
        answer = json.loads(run(*command, "run", "-", "--json", stdin=recipe))
        # The 20 ns ramp ends at 120 ns. The remaining voltage deficit
        # is (1 - exp(-rise/tau)) / (rise/tau), with tau = 1 us.
        half = 120e-9 + 1e-6 * math.log(-2 * math.expm1(-0.02) / 0.02)
        assert math.isclose(answer["results"]["half"]["value"], half, rel_tol=1e-5), answer

    # A physical R/C divider and an isolated junction with distinct bottom
    # and perimeter saturation currents. Check dimensions, SI scale and bias.
    cards = """.model foil r rsh=100 w=5u l=10u
.model film c cj=1m defw=4u defl=6u
.model pn d level=3 is=1u jsw=1p n=1.2
V1 in 0 1 ac 1
R1 in out foil
C1 out 0 film
V2 j 0 .5
D1 j 0 pn area=6p pj=10u
"""
    op = json.loads(run(binary, "-", "--json", stdin=cards+".op\n.measure i i(V2)\n"))
    sat = 6e-12 * 1e-6 + 10e-6 * 1e-12
    current = sat * math.expm1(.5 * 1.602176634e-19 / (1.2 * 1.380649e-23 * 300.15))
    assert math.isclose(-op["results"]["i"]["value"], current, rel_tol=1e-8), op
    ac = json.loads(run(binary, "-", "--json", stdin=cards+".ac freq=30G\n.measure v v(out) mag\n"))
    assert math.isclose(ac["results"]["v"]["value"], 1 / math.hypot(1, 2*math.pi*30e9*200*24e-15)), ac

    # Keep arithmetic endpoints closed across platform decimal readers.
    # A rounded binary64 1nF multiplied by 1kOhm can land one ulp late.
    rc_step = """net src, out
drive = V(src, 0, 1V)
feed = R(src, out, 1kOhm)
store = C(out, 0, 1nF)
step = tran(stop=1000ns, start=discharged)
sample = at(step.v(out), 1kOhm * 1nF)
"""
    sample = json.loads(run(binary, "run", "--mi", "-", "--json", stdin=rc_step))["results"]["sample"]
    assert math.isclose(sample["value"], -math.expm1(-1), rel_tol=1e-12), sample

    # Record input bytes exactly, even through CRT text-mode defaults.
    crlf = work / "deck with spaces.cir"
    include = work / "resistors.inc"
    include.write_bytes(b"R1 in out 1k\r\nR2 out 0 2k\r\n")
    crlf.write_bytes(b'V1 in 0 1\r\n.include "resistors.inc"\r\n.op\r\n.measure v v(out)\r\n')
    row = json.loads(run(cli, "run", crlf, "--record", "--json"))
    assert {(f["bytes"], f["sha256"]) for f in row["record"]["inputs"]} == {
        (f.stat().st_size, hashlib.sha256(f.read_bytes()).hexdigest()) for f in (crlf, include)}
    crlf.write_bytes(crlf.read_bytes() + b"\x1a\nRbad\n")
    assert json.loads(run(cli, "run", crlf, "--json", status=1))["solve"] == "not_run"
    crlf.write_text(divider)
    witness = work / "saved witness.json"
    witness.write_bytes(b"existing result")
    error = run(cli, "--tolerance", "0.1", crlf, "--witness", witness, "--json", status=3)
    assert json.loads(error)["error"]["code"] == "E_IO"
    assert witness.read_bytes() == b"existing result"

    # Exercise the installed SPEF helper and its private Python imports.
    pair = kit / "examples"
    for binary in (cli, binary):
        wires = run(binary, "spef", pair / "pair.spef", "--emit", "pair")
        deck = (pair / "pair.cir").read_text().replace('.include "pair.inc"', wires)
        edge = json.loads(run(binary, "run", "-", "--json", stdin=deck))["results"]["edge"]
        assert math.isclose(edge["value"], 149.12964e-12, abs_tol=2e-15), edge
        assert wires == (pair / "pair.inc").read_text()
        stack = ROOT / "examples/spef/stack"
        route = run(binary, "spef", "--assemble", stack / "package.json", "--stitch", "link")
        body = (stack / "stack.cir").read_text().replace('.include "link.inc"', route)
        early = json.loads(run(binary, "run", "-", "opposite=0", "--json", stdin=body))
        assert early["results"]["sample"]["value"] > .8, early
        # A long track equilibrates C. Independent held samples have
        # one-sided baseband density 2 kT / (C fclk) well below Nyquist.
        held = json.loads(run(binary, "pss", pair / "track_hold.cir", "--period", "100n",
                              "--probe", "out", "--pnoise", "@all", "10k", "1024",
                              "--sample-at", "90n", "--json"))["pnoise"]
        expected = 2 * 1.380649e-23 * 300.15 / (1e-12 * 1e7)
        assert math.isclose(held["contribution_v2_per_hz"], expected, rel_tol=.02), held
        run(sys.executable, "-I", ROOT / "bench/qualification/check.py", binary)

    # The BSIM4 private drain can cross Vds=0 on releasing the initial
    # clamp. This has failed on ARM even when x86 passed the same deck.
    run(sys.executable, "-I", ROOT / "tests/ronna/replay.py", cli, "--case", "14")

    probe = work / "check_api.py"
    shutil.copyfile(ROOT / "packaging/check_api.py", probe)
    run(python, "-I", probe, kit, VERSION, digest, "wheel", *modules, PATH=str(work))
    run(sys.executable, "-I", probe, kit, VERSION, digest, "archive", *modules, PATH=str(work))


with tempfile.TemporaryDirectory(prefix="Mirch install ") as tmp:
    check(Path(tmp).resolve())
