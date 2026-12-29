"""Compile pinned BSIM-CMG 111.2.1 with an explicitly supplied OpenVAF compiler."""
import argparse
from hashlib import sha256
from pathlib import Path
import re
import subprocess
import tempfile


SOURCE = Path("utils/ADMS/examples/BSIM-CMG_111.2.1_06062022/code")
DIGESTS = {
    "bsimcmg.va": "10a72348f15bde984bbf0bf3d8f90c0e740a1c254b296e0bc944b3ae5e7199ba",
    "bsimcmg_body.include": "e6ac7cd52a7a18bdad8f6608a3ba920aa7bb7a51886a370e808712bc1650d64c",
    "bsimcmg_checking.include": "65f6d187f84b541639d1c0c8dd112553633bfa8f0d06a44352d48d5461e8f978",
    "bsimcmg_initialization.include": "a8bbdc68cff202c75a2f58fe0d4222167fb78111801c5f912beb306b66ee8a0d",
    "bsimcmg_macros.include": "f4eeb521253bb78aba7489d046cb001cc40be07c12f6ea4dd67b8e926bc4a419",
    "bsimcmg_noise.include": "6cba02abc7bc3be43d620f67c532e0ab9b61ee1bf710f6ec2b97657566ba9664",
    "bsimcmg_parameters.include": "1009884efae0acc6c9838bf9d59ec77a0ab6c42d62d05f7d40fed363f3f26952",
    "bsimcmg_variables.include": "ff947babdf32aec7fc9e47826441b101a151946378bc24eaf11acdef327f1b1a",
}


def build(xyce, compiler, output, *, target=()):
    source = xyce / SOURCE
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=output.parent) as tmp:
        root = Path(tmp).resolve()
        for name, digest in DIGESTS.items():
            original = (source / name).read_bytes()
            if sha256(original).hexdigest() != digest:
                raise ValueError(f"wrong BSIM-CMG 111.2.1 source checksum for {name}")
            # Xyce places ADMS attributes between the module terminal list
            # and its semicolon. OpenVAF expects a semicolon immediately.
            if name.endswith(".va"):
                original, n = re.subn(rb' \(\* xyceModelGroup=.*?\*\)(?=;)', b'', original)
                if n != 1:
                    raise ValueError("unexpected Xyce module declaration")
            (root / name).write_bytes(original)
        artifact = root / "bsimcmg.osdi"
        subprocess.run([compiler.resolve(), *target, "--target_cpu", "generic", "bsimcmg.va",
                        "-o", artifact], cwd=root, check=True)
        artifact.replace(output)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("xyce", type=Path, help="source checkout of Xyce 7.10.0")
    parser.add_argument("compiler", type=Path, help="trusted OpenVAF Reloaded v24.0.3mob executable")
    parser.add_argument("output", type=Path, help="output .osdi library")
    args = parser.parse_args()
    try:
        build(args.xyce, args.compiler, args.output)
    except (ValueError, OSError, subprocess.SubprocessError) as e:
        raise SystemExit(f"BSIM-CMG build failed: {e}")
