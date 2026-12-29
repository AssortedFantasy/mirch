"""Prepare checked device sources for a fresh release build, without a PDK or compiler for Verilog-A."""
from pathlib import Path
import sys

root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(root))
from tools import models


def main():
    sources = root / "out/model-sources"
    if "--fetch" in sys.argv:
        models.fetch_inputs(sources, False, None, None)
    ng = sources / "ngspice"
    models.bsim_sources(ng, models.KITS)
    header = Path("src/osdi/osdi.h")
    dest = models.KITS / "ng" / header
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_bytes(models.checked(ng / header, models.OSDI_HEADER))


if __name__ == "__main__":
    main()
