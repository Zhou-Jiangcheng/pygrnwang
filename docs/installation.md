# Installation

## Choose an installation route

The QSEIS2027 and QSSP2027 tutorials require pygrnwang 4.0.0 or later. To use the version documented here, [install from the repository](#run-the-examples-from-this-repository).

| Route | Python | Fortran compiler | Java | MPI |
|---|---|---|---|---|
| Install a matching wheel | 3.9+ | Not needed for pygrnwang | Optional JDK for TauP | Optional, for multi-node workflows |
| Build from source | 3.9+ | `gfortran` on PATH | Optional JDK for TauP | Optional |

Check for a wheel matching your Python version and platform. The main platforms are Linux x86-64, Windows x86-64 and macOS Apple Silicon. If no wheel matches, use the source installation below.

## Install from PyPI

Check that the published version supports the solver you need. In an activated environment, run the following commands to install the latest published release.

```bash
python -m pip install --upgrade pip
python -m pip install --upgrade "pygrnwang>=4.0.0"
python -c "import pygrnwang; print(pygrnwang.__version__)"
```

To require a wheel for pygrnwang and fail immediately if none is available, add `--only-binary=pygrnwang`. Otherwise pip may attempt a source build, which needs `gfortran`.

The Python dependencies are NumPy, SciPy, pandas, ObsPy and tqdm. Matplotlib is used by the example plots. MPI needs both `mpi4py` and a working MPI runtime.

```{important}
On Linux and macOS, the QSEIS2027 and QSSP2027 builders look for
`<solver>.bin` in the active environment's `bin` directory first, then in
`pygrnwang/exec` inside the package. If a backend cannot find its
executable, see [troubleshooting](guides/troubleshooting.md).
```

## Run the examples from this repository

The example scripts live in the Git repository. Check out the revision matching the package you want to use. To use the current documentation and source together:

```bash
git clone https://github.com/Zhou-Jiangcheng/pygrnwang.git
cd pygrnwang
conda create -n pygrnwang -c conda-forge python=3.12 numpy scipy pandas obspy tqdm matplotlib
conda activate pygrnwang
```

Install the compiler for your platform. On **Windows**, use the toolchain build
validated for this tutorial:

```powershell
conda install -c conda-forge "gfortran=15.2.0=hf1b5d6d_19"
```

On **Linux or macOS**:

```bash
conda install -c conda-forge gfortran
```

Then install the checkout in the same activated environment:

```bash
python -m pip install -e .
```

If the linker cannot find `crt2.o` or `default-manifest.o` with Conda
gfortran 16.2.0 build 4 on Windows, use the 15.2.0 build above and reinstall
the checkout.

`setuptools>=77` is required for source builds; pip installs the build requirements in its isolated build environment. The setup hook compiles ten Fortran executables, including EDSTAT2027, QSEIS2027 and QSSP2027. An editable installation makes Python source changes visible without reinstalling; changes to Fortran still require rebuilding.

On Windows, keep the Conda environment activated when running Python. For a non-interactive import check, run

```powershell
conda run -n pygrnwang python -c "from pygrnwang import create_qseis2027_bulk, create_qssp2027_bulk"
```

The active environment supplies compiler and numerical-library DLL directories. A bare path to an inactive Conda environment's `python.exe` does not provide this setup.

## Source-build prerequisites by platform

- **Linux:** install GCC/gfortran through the system package manager or Conda. The current setup requests static linking; the corresponding static runtime libraries must be available.
- **Windows:** use the activated Conda environment above or a compatible MinGW-w64 toolchain. Confirm `gfortran --version` works in the same terminal as the build command.
- **macOS:** install GCC/gfortran through Homebrew or Conda. Build for your machine's architecture and ensure the resulting Fortran runtime libraries are available.

Compilation flags can be extended through `PYGRNWANG_FFLAGS`. Prefer the release wheels when available; compiler versions and static-library availability affect source builds.

## Optional Java travel times

Install a **JDK** and make both `java` and `javac` available on PATH:

```bash
java -version
javac -version
```

The bundled TauP version is 2.6.1. Its small bridge is compiled on the first query and cached for the current Python process. JPype is not used. If the JDK or JAR cannot be found at module import, the general arrival-time functions use ObsPy. An explicitly requested `taup_time_java` call requires the Java backend.

Wheels retain `TauP.jar` in the package's `exec` directory and install another copy in the environment's `Scripts` directory on Windows or `bin` on Unix. Lookup prefers the package copy. See the [TauP guide](guides/taup.md) for custom models and batching.

## Optional MPI

For multi-node work, install `mpi4py` against your cluster's MPI implementation. Verify the same environment, solver binaries and shared paths on all nodes. Use the site-provided job launcher; a workstation installation of `mpi4py` alone does not configure a cluster. See the [parallel execution guide](guides/parallel.md).

## Confirm the installation

The `pygrnwang` command checks the console entry point. To verify the
solvers, run either example from the repository root after installing the
checkout.

```bash
python examples/qseis2027.py
python examples/qssp2027.py
```

See the [command-line guide](cli.md) for output directories and reuse, or
build the [first library](first-library.md) step by step. If a solver,
compiler or model is missing, see [troubleshooting](guides/troubleshooting.md).
