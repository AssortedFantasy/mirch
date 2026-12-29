"""Check installed model examples, including relocation without a build toolchain."""
from hashlib import sha256
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[1]


def run(where, cmd, error=None, offline=False):
    env = {"PATH": "/nonexistent"} if offline else os.environ
    result = subprocess.run(cmd, cwd=where, text=True, capture_output=True, env=env, timeout=30)
    if error is not None:
        if result.returncode <= 0 or error not in result.stderr:
            raise ValueError(f"expected {error} from {cmd}, got {result.stderr[:300]}")
        return
    if result.returncode or result.stderr:
        raise ValueError(f"{cmd} failed {result.stderr[:300]}")
    return json.loads(result.stdout)


def check(temp, family, param, ps):
    kit = ROOT / "out/models" / family
    copy = temp / (family or "combined")
    manifest = json.loads((kit/"manifest.json").read_text())
    for name,digest in manifest["artifacts"].items():
        (copy/name).parent.mkdir(parents=True,exist_ok=True)
        shutil.copy2(kit/name,copy/name)
        if sha256((copy/name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"artifact hash mismatch for {name}")
    cmd = [sys.executable, ROOT/"tools/models.py"]
    if not family:
        run(temp, [*cmd,"--local-build","--osdi",kit/"bsimcmg.osdi"], error="excludes --osdi")
        run(temp, [*cmd,"--local-build","bsim4"], error="require a build with CMG")
        run(temp, [*cmd,"--fet"], error="unrecognized arguments")
        run(temp, [*cmd,"--sources",temp,"--fetch"], error="not allowed with argument")
    if family:
        cmd.append(family)
    deck = copy/("inverter.cir" if family else "buffer.cir")
    crossing = "fall_time" if family else "driver_fall"
    metadata = run(temp,[copy/"mirch","--inspect" if family else "inspect",deck],offline=True)
    levels = {d["level"] for d in metadata["devices"] if "level" in d}
    expected = {"bsim4": {54}, "cmg": {111}, "": {54,111}}
    if levels != expected[family]:
        raise ValueError(f"mapped {family} to {levels}")
    moved = run(temp,[copy/"mirch"],offline=True)
    # Replaying archived examples must leave the public selection unchanged.
    original = [kit/"mirch", kit/deck.name]
    if (moved["status"] != "ok" or moved["results"] != run(temp,original)["results"]
            or not abs(moved["results"][crossing]["value"]*1e12 - ps) < 0.1):
        raise ValueError(f"wrong {family} crossing {moved}")
    changed = run(temp, [*original,param])["results"]
    if changed == moved["results"] or changed != run(temp,[copy/"mirch",deck,param],
                                                     offline=True)["results"]:
        raise ValueError(f"{family} overrides failed after relocation")
    # Only run the new interface checks on rebuilt, self-contained kits.
    if "mirch_source_sha256" in manifest:
        if run(temp, [copy/"mirch", "--quantity", "1V"], offline=True) != {"unit": "V", "value": 1}:
            raise ValueError("library binding leaked into quantity arguments")
        noise = copy / "noise.cir"
        noise.write_text("V1 in 0 0 ac 1\nR1 in out 1k\nR2 out 0 1k\n.ac freq=1k\n.measure n v(out) mag\n")
        if run(temp, [copy/"mirch", "noise", "--input", "V1", noise], offline=True)["source_count"] != 2:
            raise ValueError("noise after relocation failed")
        if not family:
            switched = run(temp, [copy/"mirch", copy/"buffer.mi", "--experiment", "switching"], offline=True)
            if switched["results"] != moved["results"]:
                raise ValueError("checked buffer differs after relocation")
        if "tools/pdk.py" in manifest["artifacts"]:
            if family != "bsim4":
                explicit = run(temp, [copy/"mirch", "--osdi", copy/"bsimcmg.osdi", deck],
                               offline=True)
                if explicit["results"] != moved["results"]:
                    raise ValueError("explicit module selection failed after relocation")
                wrong = copy / "level107.cir"
                wrong.write_text(".model nf nmos level=107\nVd d 0 1\nM1 d d 0 0 nf l=21n nfin=3\n"
                                 ".op\n.measure current i(Vd)\n")
                run(temp, [copy/"mirch", wrong], error="--osdi FILE", offline=True)
            kits = run(temp, [copy/"mirch", "pdk", "list", "--json"])
            names = {item["kit"] for item in kits}
            if not {"gf180", "freepdk45", "ptm-22hp", "asap7"} <= names:
                raise ValueError("PDK list after relocation failed")
            if "tools/pdk_cells.py" in manifest["artifacts"]:
                run(temp, [copy/"mirch", "pdk", "cells", temp/"absent"], error="process.json")
        decision = run(temp, [copy/"mirch", "compare", ROOT/"examples/filter.mi", "--experiment",
                              "charge", "--vary", "dut.c", "1nF", "2nF", "--minimize", "rise", "1ns", "--json"])
        if decision["winner"] != "dut.c=1nF":
            raise ValueError("compare after relocation failed")
    if family == "bsim4":
        if sys.platform == "darwin":
            run(temp, [sys.executable, ROOT/"tools/models.py", "--rebuild"],
                error="python3 tools/models.py bsim4 --fetch")
        subprocess.run([sys.executable, ROOT/"models/bsim4/portable.py", copy/"mirch"],
                       cwd=temp, check=True, timeout=60)
    if family != "bsim4":
        # A coincidentally matching manifest and module cannot change the
        # executable pin. This checks both release and host-specific builds.
        module = copy/"bsimcmg.osdi"
        module.write_bytes(b"untrusted replacement")
        manifest["artifacts"][module.name] = sha256(module.read_bytes()).hexdigest()
        (copy/"manifest.json").write_text(json.dumps(manifest))
        run(temp, [copy/"mirch"], error="Unexpected installed module SHA-256", offline=True)
    # A failed rebuild must preserve the usable kit.
    run(temp,[*cmd,"--rebuild","--sources",temp/"absent"],"missing")
    if moved["results"] != run(temp,original)["results"]:
        raise ValueError(f"{family} example changed after failed setup")


def check_recovery(temp, exe, active):
    # Exercise the real installer from another directory, without rewriting
    # the user's selected build or recompiling every translation unit.
    root = temp/"isolated checkout"
    kit = root/"out/models"
    ng = kit/"ng"
    shutil.copytree(ROOT/"out/models/ng", ng)
    shutil.copytree(ROOT/"tools", root/"tools", ignore=shutil.ignore_patterns("__pycache__"))
    for name in ("bench", "models", "python", "src", "tests"):
        (root/name).symlink_to(ROOT/name, target_is_directory=True)
    # Only the compile and link steps are stand-ins. Use the actual tested
    # executable for smoke tests, installation, and every subsequent solve.
    shutil.copy2(exe, root/f"out/mirch-{active}")
    (root/"Makefile").write_text(f"{active}: out/mirch-{active}\n"
                                 f"out/mirch: out/mirch-{active}\n\tcp $< $@\n")
    cmd = [sys.executable, root/"tools/models.py", "-j1"]
    if active != "models":
        cmd.append("cmg" if active == "osdi" else "bsim4")
        kit /= cmd[-1]

    def setup(*args, stdin=None):
        result = subprocess.run([*cmd, *args], input=stdin, cwd=temp, text=True,
                                timeout=30, capture_output=True)
        if result.returncode:
            raise ValueError(f"setup {args} failed: {result.stderr[-500:]}")
        return json.loads(result.stdout)

    if active != "bsim4":
        sys.path.insert(0, str(ROOT))
        from tools.models import GENERIC_CMG
        library = ng/"bsimcmg.osdi"
        digest = sha256(library.read_bytes()).hexdigest()
        run(temp, [*cmd, "--osdi-sha256", digest], error="requires --osdi FILE")
        run(temp, [*cmd, "--osdi", library, "--osdi-sha256", "oops"], error="hexadecimal SHA-256")
        run(temp, [*cmd, "--osdi", library, "--osdi-sha256", "0"*64], error="checksum mismatch")
        if digest != GENERIC_CMG:
            # A local output cannot be used as a release input even with its
            # installed solver present. Explicitly pinning trusted bytes works.
            run(temp, [*cmd, "--osdi", library], error="checksum mismatch")
            setup("--rebuild", "--osdi", library, "--osdi-sha256", digest)
            supplied = json.loads((kit/"manifest.json").read_text())
            if supplied.get("cmg_build") != "supplied" or "xyce_commit" in supplied or "openvaf_sha256" in supplied:
                raise ValueError("installer attributed an external build to a pinned compiler")
            return
    first = setup("--rebuild", "--inspect")
    solver = kit/"bin/solver"
    solver.rename(kit/"saved")
    if setup("--inspect") != first or not solver.is_file():
        raise ValueError("missing portable executable was ignored")
    if active != "bsim4":
        (ng/"bsimcmg.osdi").write_bytes(b"incomplete")
    deck = temp/"test deck.mi"
    shutil.copy2(ROOT/"examples/filter.mi", deck)
    selected = setup("--deck", deck.name, "--experiment", "charge")
    stream = setup("--deck", "-", "--experiment", "charge", stdin=deck.read_text())
    if selected["results"] != stream["results"]:
        raise ValueError("stdin disagrees with the named checked deck")
    if active != "bsim4" and (ng/"bsimcmg.osdi").read_bytes() != (kit/"bsimcmg.osdi").read_bytes():
        raise ValueError("damaged default module was not repaired")
    if active != "osdi":
        header = next((ng/"src/src/include").rglob("*.h"))
        header.write_bytes(b"incomplete")
        run(temp, cmd, error="expected unmodified ngspice")
    (kit/"manifest.json").rename(kit/"interrupted")
    run(temp, cmd, error="--rebuild")
    (kit/"interrupted").rename(kit/"manifest.json")
    example = kit/("buffer.cir" if active == "models" else "inverter.cir")
    example.write_text("edited")
    run(temp, cmd, error="Save any edits")
    if example.read_text() != "edited":
        raise ValueError("setup overwrote an edited example")


def check_public(temp):
    sys.path.insert(0, str(ROOT/"python"))
    from mirch import study

    exe = ROOT/"out/mirch"
    marker = ROOT/"out/models/active"
    active = marker.read_text().strip() if marker.is_file() else "core"
    version = run(temp, [exe, "--version", "--json"], offline=True)
    expected = {"bsim4": active in ("models", "bsim4"), "osdi": active in ("models", "osdi")}
    if any(version["models"][k] != v for k, v in expected.items()):
        raise ValueError(f"{active} differs from installed solver {version['models']}")
    if version["sha256"] != sha256(exe.read_bytes()).hexdigest():
        raise ValueError("public executable differs from running solver")
    if active == "core":
        return
    check_recovery(temp, exe, active)
    example = "mixed/buffer.cir" if active == "models" else f"{active}/inverter.cir"
    deck = ROOT/"models"/example
    decoy = temp/"models/ng/bsimcmg.osdi"
    decoy.parent.mkdir(parents=True)
    decoy.write_bytes(b"untrusted working directory")
    actual = run(temp, [exe, deck, "--record"], offline=True)
    with study(deck, mirch=exe, record=True) as design:
        reply = design.ask().row
        if (reply["results"] != actual["results"] or reply["record"]["build"] != version
                or reply["record"].get("osdi") != actual["record"].get("osdi")):
            raise ValueError("Python and CLI used different models or builds")
    plan = temp/"cases.jsonl"
    plan.write_text('["base"]\n')
    study_cli = [sys.executable, ROOT/"tools/study.py"]
    run(temp, [*study_cli, "run", "study.db", deck, plan, "--mirch", exe])
    run(temp, [*study_cli, "replay", "study.db", "replay.db", "--mirch", exe])
    if expected["osdi"]:
        library = ROOT/"out/models/ng/bsimcmg.osdi"
        if actual["record"]["osdi"] != dict(path=str(library), sha256=sha256(library.read_bytes()).hexdigest()):
            raise ValueError("wrong default CMG module")
        # Moving the executable next to an unrelated library must fail
        # before dlopen. Ordinary decks and explicit bindings still work.
        copy = temp/"mirch"
        shutil.copy2(exe, copy)
        run(temp, [copy, deck], error="Unexpected installed module SHA-256", offline=True)
        run(temp, [copy, ROOT/"examples/filter.mi", "--experiment", "charge"], offline=True)
        if run(temp, [copy, "--osdi", library, deck], offline=True)["results"] != actual["results"]:
            raise ValueError("explicit module selection failed")


if __name__ == "__main__":
    try:
        with TemporaryDirectory(prefix="model examples ") as directory:
            examples = [("", "Mfp.nfin=7", 192.821), ("bsim4", "Mp.w=4u", 575.047),
                        ("cmg", "Mp.nfin=9", 114.437)]
            installed = [ex for ex in examples if (ROOT/"out/models"/ex[0]/"mirch").exists()]
            if not installed:
                raise ValueError("Run python3 tools/models.py first")
            for example in installed:
                check(Path(directory), *example)
            check_public(Path(directory))
    except (OSError, ValueError, KeyError, subprocess.SubprocessError) as e:
        sys.exit(f"Model example check failed. {e}")
