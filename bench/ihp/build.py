"""Build the pinned IHP PSP modules and generate fixed-geometry LV model cards."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from urllib.request import urlopen

if not __package__:
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from bench.ihp.sg13 import CORNERS, FILES, compile_lv

REVISION = "e73adb4045731ddec21634146d536380057f6a26"
SOURCE = "IHP-GmbH/IHP-Open-PDK"
SOURCES = {SOURCE: REVISION}
BASE = f"https://raw.githubusercontent.com/{SOURCE}/{REVISION}/"
TECH = Path("ihp-sg13g2/libs.tech")
MODELS = TECH / "ngspice/models"
PSP = TECH / "verilog-a/psp103"
DEVICES = ("sg13_lv_nmos", "sg13_lv_pmos")
VA = {
    "Common103_macrodefs.include": "14fb6781da0b440a7627aa605c3c59fbf9f755c8eca2b641765bb8d6248029e7",
    "JUNCAP200_InitModel.include": "335c2b2e8d1ffc9a9c7d820cbe82308e4a91894455f6bbae0e62cdfa9049c690",
    "JUNCAP200_macrodefs.include": "00d5153fe0a5f1da6523e67354e05c1ae08db2196bf711534fe44b65fb907b65",
    "JUNCAP200_parlist.include": "d4350de852c966098f74adbd24f70b3e2ed8fec87c7f7d3569ee18168ece5901",
    "JUNCAP200_varlist.include": "ee30317a2f4a03bfb6bdca471d72feacfa02d5f7cce664fe6ede99482fed37e7",
    "PSP103_macrodefs.include": "fcb3d0830353c28710645cd28c9caf7610ebc0a05ed1ef89e0ef3e0799581d2b",
    "PSP103_module.include": "1a37803aea033a823a472d13c9a4fcd98fd8c0e069d8b95474e01a49647cc069",
    "PSP103_nqs_macrodefs.include": "d4e44d3c8634ce08502f9b25b4f6a56fbe75ce5b8a7d7be987af535b83f16746",
    "PSP103_parlist.include": "7adbc8e7010fdc6b9c906dace441f2a443c4079693733387dad0d3e3a737ec6f",
    "PSP103_scaling.include": "1a560ceffd722940f3aa67d64bcfc8f7925d4aa55a0c2caf0c933cf7a47dd54b",
    "psp103.va": "9bab5086f8e203a820043538ede898d0812d07371b1aa6f081d806aaad95cd50",
    "psp103_nqs.va": "084ca6b4932a7db2717e7143345c9a9ff1bd62a1fb0db9af3100f7428aba91dd",
}
MODULES = {
    "psp103.osdi": "5fac5635c287afe2e23d4925508a6a17c085706429e43b77f5fe18b4931d7195",
    "psp103_nqs.osdi": "69c917058f19ffef5ea4dc65c6f856a4a284e08df0f14244a9bf3d137573e694",
}

# ngspice reads includes in inactive .lib sections too.
EXTRA_FILES = {
    "sg13g2_moslv_mismatch.lib": "2d3251e2d42eadb0f8af152a4915fdc60a68bceb95a2d17a52f90cfb34b7e63e",
    "sg13g2_moslv_mod_mismatch.lib": "fac66b4344da4e31dece9a95c32d7af5aac7b40a60b4e029201e1904fb4e8acd",
    "sg13g2_moslv_stat.lib": "8d807e0ae41be381e655bf51f0eecf72269c8eaa022a2da59a1c90b0772e229a",
}


def checked(path: Path, digest: str) -> bytes:
    data = path.read_bytes()
    if sha256(data).hexdigest() != digest:
        raise ValueError(f"checksum mismatch for {path}. Expected SHA256 {digest}")
    return data


def _install(path, data):
    """Publish a complete file only if absent. Verify a concurrent install."""
    if path.exists():
        checked(path, sha256(data).hexdigest())
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=path.parent) as tmp:
        candidate = Path(tmp) / path.name
        candidate.write_bytes(data)
        try:
            path.hardlink_to(candidate)
        except FileExistsError:
            checked(path, sha256(data).hexdigest())


def files(root: Path, fetch=False) -> dict[str, str]:
    """Verify the full input manifest, downloading missing sources only on request."""
    pins = {str(MODELS / k): v for k, v in (FILES | EXTRA_FILES).items()}
    pins.update({str(PSP / k): v for k, v in VA.items()})
    return ensure_files(root, pins, fetch)


def ensure_files(root, pins, fetch):
    """Acquire only the selected manifests from the same pinned revision."""
    def verify(name):
        path, digest = root / name, pins[name]
        if path.exists():
            checked(path, digest)
            return
        if not fetch:
            raise ValueError(f"missing {path}. Supply the pinned PDK or pass --fetch")
        with urlopen(BASE + name, timeout=45) as response:
            data = response.read()
        if sha256(data).hexdigest() != digest:
            raise ValueError(f"checksum mismatch for {BASE + name}. Expected SHA256 {digest}")
        _install(path, data)

    with ThreadPoolExecutor(max_workers=4) as pool:
        list(pool.map(verify, pins))
    return pins


def library(root: Path, corner: str) -> str:
    lines = []
    for device, polarity, width in zip(DEVICES, "np", (1e-6, 2e-6), strict=True):
        name, card, _ = compile_lv(root / MODELS, corner, polarity, width, 130e-9)
        lines.append(card.replace(f".model {name} ", f".model {device} ", 1))
    return "\n".join(lines) + "\n"


def verify_modules(folder):
    for name, digest in MODULES.items():
        checked(Path(folder) / name, digest)


def compile_verified(root, openvaf, work, names, *, target=()):
    """Compile in a fresh private directory. The caller checks the output digests."""
    from tools.models import compiler
    exe = compiler(openvaf, work)
    for name, digest in VA.items():
        (work / name).write_bytes(checked(root / PSP / name, digest))
    for name in names:
        source = Path(name).with_suffix(".va")
        subprocess.run([exe, "-D__NGSPICE__", *target, "--target_cpu", "generic",
                        "-o", name, source], cwd=work, check=True, timeout=120)


def compile_modules(root: Path, openvaf: Path, output_dir: Path):
    """Build both modules from a snapshot of the verified Verilog-A inputs."""
    missing = []
    for name, digest in MODULES.items():
        path = output_dir / name
        if path.exists():
            checked(path, digest)
        else:
            missing.append(name)
    if not missing:
        return

    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        compile_verified(root, openvaf, work, MODULES)
        verify_modules(work)
        for name in missing:
            _install(output_dir / name, checked(work / name, MODULES[name]))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, metavar="ROOT", help="directory containing ihp-sg13g2")
    parser.add_argument("openvaf", type=Path, metavar="OPENVAF", help="pinned archive or executable")
    parser.add_argument("out", type=Path, metavar="OUT")
    parser.add_argument("--fetch", action="store_true", help="download missing pinned inputs")
    parser.add_argument("--corner", choices=CORNERS, default="tt")
    args = parser.parse_args()
    files(args.root, args.fetch)
    process = args.out / "process.inc"
    data = library(args.root, args.corner).encode()
    if process.exists():
        checked(process, sha256(data).hexdigest())
    compile_modules(args.root, args.openvaf, args.out)
    _install(process, data)


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError, subprocess.SubprocessError) as e:
        sys.exit(f"SG13G2 build failed: {e}")
