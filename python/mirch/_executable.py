"""Locate the solver independently of the input deck's directory."""
from os import X_OK, access, environ
from pathlib import Path
from shutil import which


def find_mirch(mirch: str | Path | None = None) -> Path:
    """Return the absolute simulator path used by study().

    An explicit path or MIRCH_BIN must be executable. Otherwise try the
    checkout containing this package, then the caller's PATH.
    """
    if mirch is not None or environ.get("MIRCH_BIN"):
        source = "mirch=" if mirch is not None else "MIRCH_BIN"
        path = Path(mirch if mirch is not None else environ["MIRCH_BIN"]).expanduser().absolute()
        if not path.is_file() or not access(path, X_OK):
            raise FileNotFoundError(f"{source} must point to an executable file, received {path}")
        return path

    # Never look next to a deck or in an arbitrary working directory.
    package = Path(__file__).resolve().parent
    local = package.parents[1] / "out/mirch"
    if package.parent.name == "python" and local.is_file() and access(local, X_OK):
        return local
    found = which("mirch")
    if found:
        return Path(found).absolute()
    raise FileNotFoundError("Mirch executable missing. Run make in the Mirch checkout, "
                            "set MIRCH_BIN, add mirch to PATH or pass mirch=path.")
