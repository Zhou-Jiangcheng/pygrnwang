"""Compile the three native programs for regular and editable installs."""

import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

from setuptools import Distribution, setup
from setuptools.command.build_py import build_py

ROOT = Path(__file__).resolve().parent
SOLVERS = ("edstat2027", "qseis2027", "qssp2027")


class BinaryDistribution(Distribution):
    def has_ext_modules(self):
        # The wheel contains native executables and must be platform-specific.
        return True


def compile_solver(name, source, output):
    compiler = shutil.which("gfortran")
    if compiler is None:
        raise RuntimeError("Install gfortran and put it on PATH before building pygrnwz.")
    # qpalloc defines the QSSP module used by the other compilation units.
    units = sorted(source.glob("*.f"), key=lambda p: (p.name != "qpalloc.f", p.name))
    flags = ["-O3", "-std=legacy"]
    if name != "edstat2027":
        flags.append("-ffixed-line-length-none")
    flags.extend(["-static-libgfortran", "-static-libgcc"] if sys.platform == "darwin"
                 else ["-static"])
    flags.extend(os.getenv("PYGRNWZ_FFLAGS", "").split())
    executable = output / (name + (".exe" if os.name == "nt" else ".bin"))
    # Keep generated Fortran modules out of the source and package directories.
    with tempfile.TemporaryDirectory() as work:
        subprocess.run([compiler, *units, *flags, "-o", executable], cwd=work, check=True)


class BuildSolvers(build_py):
    def run(self):
        super().run()
        target = (ROOT if self.editable_mode else Path(self.build_lib).resolve()) / "pygrnwz"
        output = target / "exec"
        output.mkdir(parents=True, exist_ok=True)
        for name in SOLVERS:
            source = ROOT / "fortran_src_codes" / (name + "_src")
            compile_solver(name, source, output)
            if self.editable_mode:
                continue
            # Distribute buildable sources, example inputs and component licenses.
            bundled = target / "fortran_src_codes" / source.name
            bundled.mkdir(parents=True, exist_ok=True)
            for item in sorted(source.iterdir()):
                if item.name in {"Makefile", "LICENSE"} or item.suffix in {".f", ".h", ".inp"}:
                    self.copy_file(str(item), str(bundled / item.name))


setup(cmdclass={"build_py": BuildSolvers}, distclass=BinaryDistribution)
