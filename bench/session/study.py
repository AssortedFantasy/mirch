"""Keep the original benchmark imports and shared probe syntax working."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "python"))
try:
    from mirch import Answer, Design, study as _study
finally:
    sys.path.pop(0)


def study(path, *, mirch="out/mirch", experiment=None, **shared):
    return _study(path, mirch=mirch, experiment=experiment, probes=shared)
