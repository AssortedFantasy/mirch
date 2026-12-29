"""Build a verified module from local sources, then catch changes to it offline."""
import argparse
from hashlib import sha256
import json
import shlex
import shutil
from pathlib import Path
import subprocess
import tempfile


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("exe", type=Path)
    parser.add_argument("kit", choices=("asap7", "sg13g2"))
    parser.add_argument("cache", type=Path)
    parser.add_argument("sources", type=Path)
    parser.add_argument("--local-build", action="store_true", help="also recompile on verification")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="process module µ ") as tmp:
        root = Path(tmp)
        dst = root/"design"
        program = [args.exe.resolve()]
        pdk = program + ["pdk"]
        options = ["--cache", args.cache.resolve(), "--json"]
        make = pdk+["init", args.kit]
        sources = ["--sources", args.sources.resolve()]
        local = ["--local-build"] if args.local_build else []
        build = ["--build-module"] + sources + local
        replay = options + (local + sources if args.local_build else [])
        hint = subprocess.check_output(make+[root/"cards", "--cache", args.cache.resolve()],
                                       cwd=root, text=True)
        assert "--osdi PATH_TO_MATCHING_MODULE run" in hint
        single = root/"single"
        message = subprocess.check_output(make+[single]+build+options[:-1], cwd=root, text=True)
        command = shlex.split(message.splitlines()[-1])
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
