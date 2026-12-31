"""Prepare checked device sources for a fresh release build, without a PDK or compiler for Verilog-A."""
from pathlib import Path
import argparse
import sys

root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(root))
from tools import models


def main():
    sources = root / "out/model-sources"
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--windows", action="store_true")
    parser.add_argument("--fetch", action="store_true")
    parser.add_argument("--ngspice", type=Path, default=sources / "ngspice")
    args = parser.parse_args()
    if args.fetch:
        models.fetch_inputs(sources, False, None, None)
    ng = args.ngspice
    if args.windows:
        models.bsim_sources(ng, root / "out/windows", windows=True)
        return
    models.bsim_sources(ng, models.KITS)
    header = Path("src/osdi/osdi.h")
    dest = models.KITS / "ng" / header
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_bytes(models.checked(ng / header, models.OSDI_HEADER))


if __name__ == "__main__":
    main()
