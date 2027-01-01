# Command-line entry points

The package registers the following commands during installation:

| Command | Behavior |
|---|---|
| `pygrnwang` | Print an installation-success message |
| [`qseis2027`](backends/qseis2027.md) **Recommended** | Dynamic response in a layered half-space |
| [`qssp2027`](backends/qssp2027.md) **Recommended** | Dynamic response in a spherical Earth |
| [`edgrn2`](backends/edgrn_edcmp.md) **Recommended** | Build static Green’s functions in a layered elastic half-space |
| [`edcmp2`](backends/edgrn_edcmp.md) **Recommended** | Compute static dislocation responses using the EDGRN tables |
| `qseis06` **(deprecated)** **Not recommended** | Launch the packaged QSEIS06 executable |
| `qseis2025` **Not recommended** | Launch the packaged QSEIS2025 executable |
| `spgrn2012` **(deprecated)** **Not recommended** | Launch the packaged SPGRN2012 executable |
| `spgrn2020` **Not recommended** | Launch the packaged SPGRN2020 executable |
| `qssp2020` **Not recommended** | Launch the packaged QSSP2020 executable |

The solver commands are thin wrappers. They pass command-line arguments through, inherit the current working directory and standard input/output, and return the solver's exit status. They do not provide a common argparse interface or generate input files. Do not assume all of them implement `--help` or accept an input filename as a positional argument.

The Fortran programs prompt for their input filename on standard input. From the directory containing a prepared input file, launch the relevant command and enter that filename at its prompt. Relative paths inside the input file are interpreted by the solver from its working directory. The Python preprocessing and execution functions manage these paths for the supported workflows.

On Windows the wrappers add the active environment's `Library/bin` to PATH if present. On Unix they ensure the packaged binary is executable. A missing binary produces an error and exit status 1; verify a matching wheel or successful source compilation.

The `qseis2027` and `qssp2027` commands read the input path from standard input. Add `--binary` to write headerless float32 waveforms or `--text` for the default text tables. QSEIS2027 requires text for arbitrary-source synthesis and replay. The [Python builders](api/builders.md) default to binary.

## Static deformation

To run the [EDGRN/EDCMP example](backends/edgrn_edcmp.md) from the repository root, use

```bash
python examples/edgrn_edcmp.py
```

## Reproducing earlier dynamic examples

The example scripts expose their own documented options:

```bash
python examples/qseis2025.py --help
python examples/qseis2025.py --output-dir examples/output/qseis2025
python examples/qseis2025.py --observables all --output-dir examples/output/qseis2025-all
```

All six backend scripts accept `--output-dir` and `--reuse`. `--observables` belongs to the QSEIS2025 tutorial. For new dynamic libraries, see the [Python API](api/index.md) and the 2027 manuals.
