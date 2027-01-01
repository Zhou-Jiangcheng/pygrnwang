# Install from source

Use Python 3.9 or newer and GNU Fortran (`gfortran`). Work in a dedicated environment so that commands with the same names from other distributions cannot shadow the three installed commands. Start with the source directory containing `pyproject.toml`.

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

## Run a solver directly

Create a fresh working directory for each calculation. Check the output paths in the input file before running. The dynamic programs read a filename on standard input. The static program also accepts a filename as an argument. Use the appropriate command below with a copy of the corresponding `.inp` file from `fortran_src_codes/<solver>_src/`.

```console
edstat2027 edstat2027.inp
echo qseis_multi.inp | qseis2027
echo qssp_multi.inp | qssp2027
```

For native binary waveforms, append `--binary` to the dynamic solver command. The [QSEIS2027](backends/qseis2027.md) and [QSSP2027](backends/qssp2027.md) manuals describe the compiler commands for standalone use, grids and output filenames.
