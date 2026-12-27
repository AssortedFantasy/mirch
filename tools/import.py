"""Entry point for the installation-relative 'mirch import' command."""
import sys

from import_spice.__main__ import main

if __name__ == "__main__":
    sys.argv[0] = "mirch import"
    sys.exit(main())
