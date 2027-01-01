"""Offline entry, diagnostics and isolation from the host's working directory."""
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from unittest.mock import patch
from tools import models, pdk_module
from tools.pdk_cells import component
from bench.pdk import skyhd

exe = Path(sys.argv[1]).resolve()


def pdk(*args, error=None, code=None):
    proc = subprocess.run([exe, 'pdk', *args], cwd=root, text=True,
                          stdin=subprocess.DEVNULL, capture_output=True, timeout=20)
    if error:
        assert proc.returncode and error in proc.stderr, proc
        if "--json" in args:
            row = json.loads(proc.stdout)
            assert row["status"] == "invalid" and row["solve"] == "not_run", row
            assert row["error"]["code"] == (code or "E_PDK") and row["error"]["message"] in proc.stderr
            assert proc.returncode == (2 if code == "E_OPTION" else 1)
        else:
            assert not proc.stdout, proc
    else:
        assert not proc.returncode and not proc.stderr, proc
    return proc.stdout


with tempfile.TemporaryDirectory(prefix="pdk µ ") as tmp:
    root = Path(tmp)
    # Check container and machine without executing any external model.
    pe = bytearray(128)
    pe[:2], pe[60] = b"MZ", 64
    pe[64:70], pe[87], pe[88:90] = b"PE\0\0\x64\x86", 0x20, b"\x0b\x02"
    dll = root / "example.osdi"
    with patch.object(models, "WINDOWS_X64", True):
        from bench.ihp import r3
        assert pdk_module.digest("sg13g2-r3") == r3.WINDOWS
        assert pdk_module.digest("asap7") != pdk_module.digest("sg13g2")
        dll.write_bytes(pe)
        assert models.native_module(dll, sha256(pe).hexdigest()) == pe
        for index in (0, 60, 64, 68, 87, 88):
            wrong = pe.copy()
            wrong[index] = 0
            dll.write_bytes(wrong)
            try:
                models.native_module(dll, sha256(wrong).hexdigest())
            except ValueError as error:
                assert "Windows x64 shared library" in str(error), error
            else:
                raise AssertionError(f"wrong Windows module accepted at {index}")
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
    for args in (["--json", "gf180", "board.sp"], ["gf180", "board.sp", "--json"]):
        pdk(*args, error="does not support --json", code="E_OPTION")
    pdk("verify", "--json", error="directory", code="E_OPTION")
    (root/"design.ngspice").write_text("edited")
    pdk("init", "gf180", "example", "--cache", root, error="wrong SHA256")
    # Abbreviations of the only network-enabled flag are forbidden.
    pdk("init", "gf180", "example", "--fet", "--cache", root, error="unrecognized arguments")
    pdk("init", "gf180", "example", "--junctions", error="requires sky130")
    pdk("init", "gf180", "example", "--analog", error="requires sky130")
    pdk("init", "local", "example", "--analog-only", error="requires sky130")
    pdk("init", "sky130", "example", "--analog", "--analog-only", error="not allowed")
    pdk("init", "sky130", "example", "--r3", error="requires sg13g2")
    pdk("init", "sg13g2", "example", "--analog-only", "--module", dll, error="without a module")
    pdk("init", "sg13g2", "example", "--analog-only", "--corner", "res_bcs", error="unknown sg13g2")
    pdk("init", "sg13g2", "example", "--r3", "--corner", "ff", error="unknown sg13g2")
    pdk("init", "sg13g2", "example", "--analog", "--r3", error="not allowed")
    pdk("init", "sg13g2", "example", "--analog-only", "--cache", root, error="missing")
    pdk("init", "gf180", "example", "--build-module", "--cache", root, error="BSIM4")
    pdk("init", "asap7", "example", "--sources", root, error="requires --build-module")
    pdk("init", "asap7", "example", "--local-build", error="requires --build-module")
    pdk("init", "asap7", "example", "--build-module", "--module", "file", error="not allowed")
    pdk("init", "asap7", "example", "--module-sha256", "0"*64, error="requires --module")
    pdk("init", "asap7", "example", "--module-sha256", "oops", error="hexadecimal SHA-256")
    pdk("init", "gf180", "example", "--module", "file", error="BSIM4")
    pdk("verify", root, "--local-build", "--module-sha256", "0"*64, error="not allowed")
    wrong = root/"wrong.osdi"
    # ELF64 little-endian shared object for a different machine (RISC-V).
    wrong.write_bytes(b"\x7fELF\x02\x01" + bytes(10) + b"\x03\x00\xf3\x00" + bytes(44))
    pdk("init", "asap7", "example", "--module", wrong, error="checksum mismatch")
    pdk("init", "asap7", "example", "--module", wrong, "--module-sha256",
        sha256(wrong.read_bytes()).hexdigest(), error="Windows" if models.WINDOWS_X64 else "Linux")
    assert not (root/"example").exists()
    pdk("verify", root, "--sources", root, error="requires --local-build")
    pdk("cells", root, "--fet", error="unrecognized arguments")
    pdk("cells", root, "--fetch", "--verify", error="not allowed with argument")
    pdk("cells", root, error="E_PDK")

    # Offline example of the translation, including differently cased rails,
    # numeric ports and a distinct internal extraction node. No kit required.
    bodies = {
        "PM_BUF%Y": [".subckt PM_BUF%Y 1 2 vss", "r1 1 3 1000", "r2 3 2 1000",
                     "c3 2 VSS 250f", ".ends"],
        "BUF": [".subckt BUF A Y VSS", "x@1 a y vss PM_BUF%Y", ".ends"],
    }
    counts = Counter()
    deck = root/"check.mi"
    lines = [line for block, name in [("PM_BUF%Y", "PM_BUF_pct_Y"), ("BUF", "BUF")]
             for line in component(bodies, block, name, counts)]
    assert counts == {"x": 1, "r": 2, "c": 1}
    lines.extend(["net input, output", "source = V(input, 0, 1V)",
                  "dut = BUF(Y=output, VSS=0, A=input)",
                  "step = tran(stop=2ns, maxstep=1ps, start=discharged)",
                  "half = crossings(step.v(output), rising=500mV).first"])
    deck.write_text("\n".join(lines)+"\n")
    half = json.loads(subprocess.check_output([exe, deck]))["results"]["half"]
    assert half["unit"] == "s" and abs(half["value"] - 346.57359e-12) < 1e-15, half

    # Encoding the numeric node 3 as n3 must not short it to an existing n3.
    bodies["PM_BUF%Y"].insert(-1, "c4 n3 vss 1e-18")
    try:
        list(component(bodies, "PM_BUF%Y", "RC", Counter()))
    except ValueError as exc:
        assert "collision" in str(exc), exc
    else:
        raise AssertionError("CDL names silently collided")

    # A wrapper length of 150000u receives the global 1 µm geometry scale.
    assert skyhd.dimension('l=150000u', 'l') == '150nm'
    assert skyhd.dimension('w=1e+06u', 'w') == '1000nm'
    try:
        skyhd.dimension('l=150000', 'l')
    except ValueError as exc:
        assert 'suffix' in str(exc)
    else:
        raise AssertionError("ambiguous SKY130 geometry accepted")
    try:
        skyhd.sources(root)
    except ValueError as exc:
        assert 'use pdk cells with --fetch' in str(exc).lower()
    else:
        raise AssertionError("accepted an absent SKY130 HD library")

    from local import check_local
    check_local(exe, root, pdk)
