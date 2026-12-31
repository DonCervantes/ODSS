"""Permitir ``python -m odss``."""

import sys

from odss.cli import main

if __name__ == "__main__":
    sys.exit(main())
