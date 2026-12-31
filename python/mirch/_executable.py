"""Locate the solver independently of the input deck's directory."""
from os import X_OK, access, environ, get_exec_path
from pathlib import Path
import sys

_BINARY = "mirch.exe" if sys.platform == "win32" else "mirch"
BUNDLED_ENGINE = Path(__file__).resolve().parent / "_runtime/bin" / _BINARY


def _engine(path: Path) -> bool:
    if not path.is_file() or not access(path, X_OK):
        return False
    # pip and uv put their own console script first on PATH. Skip any
    # such wrappers, even through symlinks or multiple active environments.
    try:
        with path.open("rb") as file:
            return not (file.read(2) == b"#!" and b"mirch._cli" in file.read(4096))
    except OSError:
        return True  # An execute-only native binary is still usable.


def find_mirch(mirch: str | Path | None = None) -> Path:
    """Return the absolute simulator path used by study().

    An explicit path or MIRCH_BIN must be executable. Otherwise try the
    packaged engine or the checkout containing this package, then PATH.
    """
    if mirch is not None or environ.get("MIRCH_BIN"):
        source = "mirch=" if mirch is not None else "MIRCH_BIN"
        path = Path(mirch if mirch is not None else environ["MIRCH_BIN"]).expanduser().absolute()
        if not _engine(path):
            raise FileNotFoundError(f"{source} must point to the simulator executable, received {path}")
        return path

    # Never look next to a deck or in an arbitrary working directory.
    package = Path(__file__).resolve().parent
    if _engine(BUNDLED_ENGINE):
        return BUNDLED_ENGINE
    local = package.parents[1] / "out" / _BINARY
    if package.parent.name == "python" and _engine(local):
        return local
    portable = package.parents[1] / "bin" / _BINARY
    if package.parent.name == "python" and _engine(portable):
        return portable
    for directory in get_exec_path():
        if directory and _engine(candidate := Path(directory) / _BINARY):
            return candidate.absolute()
    raise FileNotFoundError("Mirch executable missing. Run make in the Mirch checkout, then "
                            'export MIRCH_BIN="$PWD/out/mirch" or put the native executable on PATH.')
