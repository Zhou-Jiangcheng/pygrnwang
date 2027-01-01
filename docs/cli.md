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

When prompted, enter the path to the input file. For a QSEIS2027 task,
start `qseis2027` in the directory containing `grn.inp` and enter that
filename. For QSSP2027, start `qssp2027` at the library root and enter
the path to `qssp2027.inp` under `GreenSpec`. The solver resolves relative
paths from its working directory. Check the output paths before rerunning
a task to avoid overwriting existing results.

On Windows the wrappers add the active environment's `Library/bin` to PATH if present. On Unix they ensure the packaged binary is executable. A missing binary produces an error and exit status 1; verify a matching wheel or successful source compilation.

The `qseis2027` and `qssp2027` commands read the input path from standard input. Add `--binary` to write headerless float32 waveforms or `--text` for the default text tables. QSEIS2027 requires text for arbitrary-source synthesis and replay. The [Python builders](api/builders.md) default to binary.

## Static deformation

To run the [EDGRN/EDCMP example](backends/edgrn_edcmp.md) from the repository root, use

```bash
python examples/edgrn_edcmp.py
```

## Dynamic libraries

Run either tutorial from the repository root in the environment used for
[installation](installation.md). The scripts build a library, read it and
save displacement, strain and stress under the selected directory. Both
use the same regional stations. See the [waveform comparison](guides/backend-comparison.md)
for the source, time window and processing.

```bash
python examples/qseis2027.py --output-dir examples/output/qseis2027
python examples/qssp2027.py --output-dir examples/output/qssp2027
```

To read a completed library again, keep the same directory and settings.

```bash
python examples/qseis2027.py --output-dir examples/output/qseis2027 --reuse
python examples/qssp2027.py --output-dir examples/output/qssp2027 --reuse
```

For an interrupted run, see [resuming a calculation](guides/parallel.md#resuming-a-calculation).
The [first library](first-library.md) shows the underlying Python calls.
