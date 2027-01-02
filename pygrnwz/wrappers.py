"""Console entry points for the native backends bundled with pygrnwz."""

import os
from pathlib import Path
import subprocess
import sys

# Use the executable shipped with each writer so its input records and
# binary output layout agree with the corresponding Python reader.
SOLVERS = ("edstat2027", "qseis2027", "qssp2027")


def _get_binary_path(name):
    """Use this package's binary even if another solver is present on PATH."""
    if name not in SOLVERS:
        raise ValueError(f"Unknown backend {name!r}. Choose from {', '.join(SOLVERS)}.")
    suffix = ".exe" if os.name == "nt" else ".bin"
    return str(Path(__file__).resolve().parent / "exec" / (name + suffix))


def _run(name):
    # Forward the native input stream and command-line options unchanged.
    executable = _get_binary_path(name)
    if not os.path.isfile(executable):
        raise SystemExit(f"Missing {executable}. Reinstall pygrnwz with gfortran available.")
    return subprocess.call([executable, *sys.argv[1:]])


def run_edstat2027():
    return _run("edstat2027")


def run_qseis2027():
    return _run("qseis2027")


def run_qssp2027():
    return _run("qssp2027")
