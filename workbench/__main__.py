"""Module entry point for `py -m workbench`."""

import sys

from workbench.cli import main

if __name__ == "__main__":
    raise SystemExit(main())
