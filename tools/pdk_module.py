"""Explicit, pinned OSDI preparation for the two supported public VA processes."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory
from urllib.request import urlopen

from models.osdi import build107
from tools import models

XYCE = "a592a42ae7472151d1c8e3bca0ca62d27476f2f3"
OPENVAF = ("https://github.com/OpenVAF/OpenVAF-Reloaded/releases/download/"
           f"v24.0.3mob/{models.RELEASE}.tar.gz")


def digest(name):
    if models.WINDOWS_X64 and name in models.WINDOWS_X64_MODULES:
        return models.WINDOWS_X64_MODULES[name]
    if name == "sg13g2-r3":
        from bench.ihp import r3
        return r3.WINDOWS if models.WINDOWS_X64 else r3.ARM64 if models.LINUX_ARM64 else r3.MODULE
    if name == "sg13g2":
        from bench.ihp.build import MODULES
        if models.LINUX_ARM64:
            return models.ARM64_MODULES["psp103.osdi"]
        return MODULES["psp103.osdi"]
    if name == "asap7":
        return build107.MODULE
    raise ValueError(f"{name} uses the BSIM4 build and needs no OSDI module")


def ensure(path, sha, url, fetch):
    if not path.exists():
        if not fetch:
            raise ValueError(f"missing {path}. Supply --sources DIR or allow --fetch.")
        path.parent.mkdir(parents=True, exist_ok=True)
        with TemporaryDirectory(dir=path.parent) as tmp:
            file = Path(tmp)/"download"
            with urlopen(url, timeout=90) as response:
                data = response.read(120_000_001)
            if len(data) > 120_000_000:
                raise ValueError(f"unexpected file size for {url}")
            file.write_bytes(data)
            models.checked(file, sha)
            try:
                path.hardlink_to(file)
            except FileExistsError:
                pass
    models.checked(path, sha)


def xyce_sources(sources, model, fetch):
    """Acquire only the files consumed by the requested pinned VA model."""
    def get(item):
        filename, sha = item
        rel = model.SOURCE/filename
        url = f"https://raw.githubusercontent.com/Xyce/Xyce/{XYCE}/{rel}"
        ensure(sources/"Xyce"/rel, sha, url, fetch)

    with ThreadPoolExecutor(max_workers=4) as pool:
        list(pool.map(get, model.DIGESTS.items()))


def build(name, cache, sources, fetch, *, local_build=False):
    """Return bytes only after checking source, compiler and final module hashes."""
    expected = digest(name)
    models.require_compiler("pass --module FILE to pdk init")
    # Never write to an existing source checkout. Missing files are fetched
    # only into our own build cache when no source directory was supplied.
    acquire = sources is None and fetch
    sources = sources if sources is not None else cache/"module-sources"
    compiler = sources/"openvaf.tgz"
    ensure(compiler, models.ARCHIVE, OPENVAF, acquire)
    with TemporaryDirectory() as tmp:
        out = Path(tmp)/"process.osdi"
        if name == "asap7":
            xyce_sources(sources, build107, acquire)
            pin = build107.build(sources/"Xyce", compiler, out, local_build=local_build)
        elif name == "sg13g2-r3":
            from bench.ihp import r3
            r3.compile_verified(cache, compiler, Path(tmp))
            out = Path(tmp)/"r3_cmc.osdi"
            pin = models.compiled_digest(out,expected,local_build)
        else:
            from bench.ihp.build import compile_modules, compile_verified
            out = Path(tmp)/"psp103.osdi"
            if local_build:
                compile_verified(cache, compiler, Path(tmp), [out.name])
                pin = models.compiled_digest(out, expected, local_build)
            else:
                compile_modules(cache, compiler, Path(tmp))
                pin = expected
        return models.checked(out, pin)
