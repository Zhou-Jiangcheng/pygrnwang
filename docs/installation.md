# Install from source

Use Python 3.9 or newer and GNU Fortran (`gfortran`). Installing from source compiles all three solvers. Use a separate environment for pygrnwz because other packages can install commands with the same names.

| System | Compiler setup |
| --- | --- |
| Windows x86-64 | Use a 64-bit MinGW-w64 toolchain and put the directory containing `gfortran.exe` on `PATH`. |
| Linux x86-64 | Install GNU Fortran and the static runtime libraries required by the linker. |
| macOS Apple silicon | Use an arm64 Python interpreter and a matching GNU Fortran compiler. Check that the compiler is available as `gfortran`. |

Clone the [source repository](https://github.com/Zhou-Jiangcheng/pygrnwz) and create a virtual environment. If you already have an isolated Python environment, skip the virtual environment commands.

```console
git clone https://github.com/Zhou-Jiangcheng/pygrnwz.git
cd pygrnwz
python -m venv .venv
```

Activate it with `.\.venv\Scripts\Activate.ps1` in PowerShell or `source .venv/bin/activate` in Bash or Zsh. Run the following commands from the directory containing `pyproject.toml`.

```console
gfortran --version
python -m pip install .
pygrnwz --version
pygrnwz --list
```

To edit the Python code in place, use `python -m pip install -e .` instead. For the [regional examples](quickstart.md), install plotting support with `python -m pip install -e ".[plot]"`. For [MPI builds](guides/parallel.md), install `python -m pip install -e ".[mpi]"` and a compatible MPI runtime. Reinstall the package after editing Fortran.

## Check the installation

`pygrnwz --help` lists the package options. The `--list` output should show the three executables inside `pygrnwz/exec`. The Python builders use those binaries directly. A separate installation of a solver elsewhere on `PATH` cannot supply a missing executable.

Run this Python check from outside the source directory for a regular installation. It prints the imported package location and version.

```python
import pygrnwz

print(pygrnwz.__file__)
print(pygrnwz.__version__)
```

[TauP](guides/taup.md) can use the bundled Java archive with a JDK or use ObsPy. For a first calculation, run the [static example](backends/edstat2027.md) or build a [small dynamic library](first-library.md).

## Reuse a 2027 library from pygrnwang

For scripts using EDSTAT2027, QSEIS2027 or QSSP2027 in pygrnwang 4.0.0, change the import prefix from `pygrnwang` to `pygrnwz`. Keep each [library directory](guides/storage.md) intact, including the JSON metadata and arrival tables. You can use the same paths and arguments when reading these libraries.

```python
from pygrnwz.edstat2027 import seek_edstat2027
from pygrnwz.read_syn import read_syn
from pygrnwz.finite_fault import synthesize_finite_fault
```

Only the three 2027 solvers are included. In a QSSP2027 library, `basis_mode="spgrn"` selects a compact set of records. This mode runs entirely within QSSP2027. Keep an environment with the original package for libraries built with other solvers.

## Run a solver directly

Create a fresh working directory for each calculation. Check the output paths in the input file before running. The dynamic programs read a filename on standard input. The static program also accepts a filename as an argument. Use the appropriate command below with a copy of the corresponding `.inp` file from `fortran_src_codes/<solver>_src/`.

```console
edstat2027 edstat2027.inp
echo qseis_multi.inp | qseis2027
echo qssp_multi.inp | qssp2027
```

For native binary waveforms, append `--binary` to the dynamic solver command. The [QSEIS2027](backends/qseis2027.md) and [QSSP2027](backends/qssp2027.md) manuals describe the compiler commands for standalone use, grids and output filenames.
