"""Entry point for the installation-relative 'mirch import' command."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from tools.import_spice.__main__ import main

if __name__ == "__main__":
    sys.argv[0] = "mirch import"
    sys.exit(main())
