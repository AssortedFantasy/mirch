"""Offline entry, diagnostics and isolation from the host's working directory."""
import json
from pathlib import Path
import subprocess
import sys
import tempfile

exe = Path(sys.argv[1]).resolve()


def pdk(*args, error=None):
    proc = subprocess.run([exe, 'pdk', *args], cwd=root, text=True,
                          stdin=subprocess.DEVNULL, capture_output=True, timeout=20)
    if error:
        assert proc.returncode and error in proc.stderr and not proc.stdout, proc
    else:
        assert not proc.returncode and not proc.stderr, proc
    return proc.stdout


with tempfile.TemporaryDirectory(prefix="pdk µ ") as tmp:
    root = Path(tmp)
    # Resolve tools relative to the executable even if the cwd has a decoy.
    (root/'bench').mkdir()
    (root/'bench/__init__.py').write_text("raise AssertionError()")
    names = {item["kit"]: item for item in json.loads(pdk("list", "--json"))}
    assert "nmos_3p3" in names["gf180"]["devices"]
    assert names["freepdk45"]["compatibility"] == names["ptm-22hp"]["compatibility"] == "ngspice47"
    assert "compatibility" not in names["gf180"]
    pdk("init", "freepdk45", "example", "--cache", root, error="requires --ngspice47")
    pdk("init", "ptm-22hp", "example", "--cache", root, error="requires --ngspice47")
    pdk("init", "gf180", "example", "--cache", root, "--ngspice47", error="does not apply")
    pdk("init", "freepdk45", "example", "--cache", root, "--ng", error="unrecognized arguments")
    assert "gf180" in pdk("list") and "BSIM4" in pdk("list")
    pdk("init", "gf180", "example", "--corner", "tx", "--cache", root, error="unknown gf180 corner")
    pdk("init", "gf180", "example", "--cache", root, error="missing")
    pdk("init", "gf180", "example", "--all-corners", "--corner", "tt", "--cache", root,
        error="unknown gf180 corner")
    pdk("init", "asap7", "example", "--all-corners", "--cache", root, error="missing")
    assert not (root/"example").exists()
    pdk("init", "gf180", root, error="already exists")
    (root/"process.json").write_text('{"kit":"../bad"}')
    pdk("verify", root, error="E_PDK")
    (root/"design.ngspice").write_text("edited")
    pdk("init", "gf180", "example", "--cache", root, error="wrong SHA256")
    # Abbreviations of the only network-enabled flag are forbidden.
    pdk("init", "gf180", "example", "--fet", "--cache", root, error="unrecognized arguments")
    pdk("init", "gf180", "example", "--build-module", "--cache", root, error="BSIM4")
    pdk("init", "asap7", "example", "--sources", root, error="requires --build-module")
