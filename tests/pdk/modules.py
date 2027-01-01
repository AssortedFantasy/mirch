"""Install a verified or locally compiled module, then catch changes to it offline."""
import argparse
from hashlib import sha256
import json
import math
import os
import shlex
import shutil
from pathlib import Path
import subprocess
import tempfile


def sweep(run, root, lock):
    """Independent cold processes across corners, temperature and output loading."""
    supply = {"asap7": 0.7, "sg13g2": 1.2}[lock["kit"]]
    points = []
    for section in lock["sections"]:
        for temp in (248.15, 298.15, 373.15):
            previous = None
            for load in (2, 5, 15):
                cmd = run + [f"process.section={section}", f"load.value={load}fF",
                             f"step.temperature={temp}K"]
                reply = json.loads(subprocess.check_output(cmd, cwd=root, timeout=30))
                record = reply["record"]
                assert reply["status"] == "ok" and record["osdi"]["sha256"] == lock["module_sha256"]
                assert record["experiment"]["model_imports"]["process"]["section"] == section
                result = {k: v["value"] for k, v in reply["results"].items()}
                # At the final samples the output should have reached the rails.
                assert abs(result["low"]) < 0.001 and abs(result["high"] - supply) < 0.001, cmd
                assert math.isclose(result["energy"], -supply * result["charge"], rel_tol=1e-12), cmd
                # The larger capacitor should take longer to slew and cost more energy here.
                for key in ("rise_delay", "fall_delay", "energy"):
                    assert result[key] > (previous[key] if previous else 0), (cmd, key)
                points.append(dict(section=section, temperature_K=temp, load_fF=load,
                                   rise_s=result["rise_delay"], fall_s=result["fall_delay"],
                                   energy_J=result["energy"], low_V=result["low"], high_V=result["high"]))
                previous = result
    print(json.dumps(dict(kit=lock["kit"], library_sha256=lock["library_sha256"],
                          module_sha256=lock["module_sha256"], solver=record["build"], points=points)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("exe", type=Path)
    parser.add_argument("kit", choices=("asap7", "sg13g2"))
    parser.add_argument("cache", type=Path)
    parser.add_argument("sources", type=Path, nargs="?")
    parser.add_argument("--module", type=Path)
    parser.add_argument("--module-sha256")
    parser.add_argument("--sweep", action="store_true",
                        help="check corner, temperature and load changes, printing measurements as JSON")
    parser.add_argument("--local-build", action="store_true", help="also recompile on verification")
    args = parser.parse_args()
    if args.module and (args.local_build or args.sources):
        parser.error("supply either --module or build sources")
    if not args.module and (args.module_sha256 or not args.sources):
        parser.error("supply --module FILE or build sources")
    with tempfile.TemporaryDirectory(prefix="process module µ ") as tmp:
        root = Path(tmp)
        dst = root/"design"
        program = [args.exe.resolve()]
        pdk = program + ["pdk"]
        options = ["--cache", args.cache.resolve(), "--json"]
        make = pdk+["init", args.kit]
        if args.module:
            pin = ["--module-sha256", args.module_sha256] if args.module_sha256 else []
            build = ["--module", args.module.resolve()] + pin
            replay = options + pin
        else:
            sources = ["--sources", args.sources.resolve()]
            local = ["--local-build"] if args.local_build else []
            build = ["--build-module"] + sources + local
            replay = options + (local + sources if args.local_build else [])
        hint = subprocess.check_output(make+[root/"cards", "--cache", args.cache.resolve()],
                                       cwd=root, text=True)
        assert "--osdi PATH_TO_MATCHING_MODULE run" in hint.replace("'", "")
        single = root/"single"
        message = subprocess.check_output(make+[single]+build+options[:-1], cwd=root, text=True)
        command = shlex.split(message.splitlines()[-1])
        if os.name == "nt":
            assert command.pop(0) == "&"
        assert Path(command[0]).is_absolute() and command[1:] == [
            "--osdi", str(single/"process.osdi"), "run", str(single/"inverter.mi")]
        subprocess.run(command, check=True, cwd=root, capture_output=True, timeout=30)
        single_lock = json.loads((single/"process.json").read_bytes())
        assert "sections" not in single_lock and (single/"process.inc").is_file()
        assert single_lock == json.loads(subprocess.check_output(pdk+["verify", single]+replay, cwd=root))
        result = subprocess.check_output(make+[dst, "--all-corners"]+build+options, cwd=root)
        assert json.loads(result)["sections"] and (dst/"process.lib").is_file()
        assert single_lock["module_sha256"] == json.loads(result)["module_sha256"]
        verify = pdk + ["verify", dst] + replay
        assert json.loads(result) == json.loads(subprocess.check_output(verify, cwd=root))
        module = dst/"process.osdi"
        run = program + ["--osdi", module, "run", dst/"inverter.mi", "--record"]
        row = json.loads(subprocess.check_output(run, cwd=root))
        assert row["status"] == "ok" and row["results"]["energy"]["value"] > 0
        assert json.loads(result)["module_sha256"] in json.dumps(row["record"])
        lock = json.loads(result)
        if args.sweep:
            sweep(run, root, lock)
        del lock["module_sha256"]
        (dst/"process.json").write_text(json.dumps(lock))
        failed = subprocess.run(verify, cwd=root, capture_output=True)
        assert failed.returncode and b"process.json differs" in failed.stderr
        module.write_bytes(b"changed")
        lock["module_sha256"] = sha256(module.read_bytes()).hexdigest()
        (dst/"process.json").write_text(json.dumps(lock))
        failed = subprocess.run(verify, cwd=root, capture_output=True)
        expected = b"differs from the local build" if args.local_build else b"differs from the pinned"
        assert failed.returncode and expected in failed.stderr
        if args.module:
            # Neither a changed lockfile nor the project's own module supplies trust.
            trial = subprocess.run(make+[root/"new", "--module", module]+replay, cwd=root, capture_output=True)
            assert trial.returncode and b"checksum mismatch" in trial.stderr and not (root/"new").exists()
            return
        broken = root/"broken"
        broken.mkdir()
        (broken/"openvaf.tgz").write_bytes(b"wrong compiler")
        trial = subprocess.run(pdk+["init", args.kit, root/"new", "--build-module", "--sources",
                               broken]+options+local, capture_output=True, cwd=root)
        assert trial.returncode and b"checksum mismatch" in trial.stderr and not (root/"new").exists()
        if args.kit == "asap7":
            # Local output pinning must never relax a source digest.
            altered = root/"altered"
            code = Path("Xyce/utils/ADMS/examples/bsimcmg_107.0.0/code")
            shutil.copytree(args.sources/code, altered/code)
            (altered/"openvaf.tgz").symlink_to(args.sources.resolve()/"openvaf.tgz")
            (altered/code/"bsimcmg.va").write_bytes(b"changed")
            trial = subprocess.run(make+[root/"new", "--build-module", "--sources", altered]+options+local,
                                   capture_output=True, cwd=root)
            assert trial.returncode and b"checksum mismatch" in trial.stderr and not (root/"new").exists()


if __name__ == "__main__":
    main()
