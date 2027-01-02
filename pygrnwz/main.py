"""Show the installed version and the available native solvers."""

import argparse
from pathlib import Path

from . import __version__
from .wrappers import SOLVERS, _get_binary_path


def main():
    parser = argparse.ArgumentParser(prog="pygrnwz", description=__doc__)
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    parser.add_argument("--list", action="store_true", help="show the three executable paths")
    args = parser.parse_args()
    if not args.list:
        parser.print_help()
        return
    missing = False
    for name in SOLVERS:
        path = Path(_get_binary_path(name))
        installed = path.is_file()
        missing |= not installed
        print(f"{name}  {path}" + ("" if installed else " (missing)"))
    return int(missing)


if __name__ == "__main__":
    raise SystemExit(main())
