"""Build the pinned UC Berkeley BSIM-CMG 107.0.0 as a trusted local OSDI module."""
import argparse
from hashlib import sha256
from pathlib import Path
import re
import subprocess
import sys
import tempfile


if not __package__:
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from tools.models import ARM64_MODULES, LINUX_ARM64, compiled_digest, compiler as verified_compiler


MODULE = (ARM64_MODULES["bsimcmg_107.osdi"] if LINUX_ARM64 else
          "8dd6b3fa5ea0a044ea2bfc934833311c201c69f652d478cf9e1c343f572c5536")
SOURCE = Path("utils/ADMS/examples/bsimcmg_107.0.0/code")
DIGESTS = {
    "bsimcmg.va": "85e0e6bc432486fc276cafad8b0b2797fc5b8252582713c3c911bdc118fdf519",
    "bsimcmg_main.va": "b92e064d9cba8a3916ddd61de36311557fce62133a988e1a5dbe25df4bdc6454",
    "bsimcmg_binning_parameters.include": "f38270b9871735436a23e2f35c895475a123fed3447d282193f7de7c7037f502",
    "bsimcmg_body.include": "69e259439419d1a61eb72994c5b932249f891c619f258ab3b3cd941b5b781dee",
    "bsimcmg_cfringe.include": "0d53a65affa781cf36e4d7c256efa76414fbfd03033333be7576fc6aff74b717",
    "bsimcmg_quasi_static_cv.include": "000639b0a46c8c1d4e53d6d6aa53fb3e201357cadf647a7df3464559ee9ea89c",
    "bsimcmg_rdsmod.include": "f657a19fea0da38be51adaeb2bdd16ca9807d44a06460d7935a58301b63f720f",
    "common_defs.include": "dfe1b8923b01e0040d85c9deaf66c82de9df9f47e93d8526df50f206da9fab69",
}


def adapt(name, source):
    """Translate ADMS syntax in a temporary copy. Keep all physical equations."""
    if name == "bsimcmg_main.va":
        source = re.sub(r"module bsimcmg\((.*?)\) `attr\(xyceModelGroup=.*?\);",
                        r"module bsimcmg_107(\1);", source)
        source = source.replace("electrical di, si;", "electrical di, si, ddrop, sdrop;")
    elif name == "bsimcmg_body.include":
        def declaration(match):
            # OpenVAF takes the scope before the parameter declaration.
            prefix = '(* type="instance" *) ' if 'type="instance"' in match[2] else ''
            return prefix + match[1] + ";"

        source = re.sub(r"^(parameter .+?)\s*`attr\((.*)\);", declaration, source, flags=re.M)
        if "`attr" in source:
            raise ValueError("unexpected Xyce parameter declaration")
        # Engineering suffix multiplication rounds 0.1 * 1e-9 one ulp above
        # ASAP7's 1e-10. Spell the same inclusive bound in one conversion.
        source = re.sub(r"(parameter real EOTACC .*?from \[)0\.1n:", r"\g<1>1e-10:", source)
        # Preserve even a 1 mOhm contact. Give its voltage drop a separate
        # unknown so a sub-ulp change in it survives on a high common mode.
        # Each auxiliary KCL enforces (V(internal,external) + drop) / 1 ohm = 0.
        for pin, resistance in (("d", "Rdrain"), ("s", "Rsource")):
            pair, drop = f"{pin}, {pin}i", f"{pin}drop"
            before = f"I({pair})  <+  V({pair}) / {resistance};"
            after = (f"I({pair})  <+  V({drop}) / {resistance};\n"
                     f"\tI({drop})  <+  V({pin}i, {pin}) + V({drop});")
            if source.count(before) != 1:
                raise ValueError(f"unexpected CMG 107 {resistance} stamp")
            source = source.replace(before, after)
    return source


def build(xyce, compiler, output, *, local_build=False, target=()):
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=output.parent) as temp:
        root = Path(temp).resolve()
        for name, digest in DIGESTS.items():
            original = (xyce / SOURCE / name).read_bytes()
            if sha256(original).hexdigest() != digest:
                raise ValueError(f"wrong BSIM-CMG 107.0.0 source checksum for {name}")
            (root / name).write_text(adapt(name, original.decode()))
        artifact = root / "bsimcmg_107.osdi"
        executable = verified_compiler(compiler, root)
        subprocess.run([executable, *target, "--target_cpu", "generic", "bsimcmg.va",
                        "-o", artifact], cwd=root, check=True)
        digest = compiled_digest(artifact, MODULE, local_build)
        artifact.replace(output)
        return digest


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("xyce", type=Path, help="source checkout of Xyce 7.10.0")
    parser.add_argument("compiler", type=Path, help="OpenVAF Reloaded v24.0.3mob archive or executable")
    parser.add_argument("output", type=Path, help="output .osdi library")
    parser.add_argument("--local-build", action="store_true",
                        help="trust this build host and report the actual output SHA256")
    args = parser.parse_args()
    try:
        digest = build(args.xyce, args.compiler, args.output, local_build=args.local_build)
        if args.local_build:
            print(f"{digest}  {args.output}")
    except (ValueError, OSError, subprocess.SubprocessError) as e:
        raise SystemExit(f"BSIM-CMG 107 build failed: {e}")
