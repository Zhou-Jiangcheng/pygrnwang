# Troubleshooting and known limitations

Start by running the smallest tutorial for the relevant backend in a fresh
output directory. Retain the generated input, model, metadata and executable
output when reporting a failure.

## Installation or executable failures

A compatible wheel avoids a local Fortran build. A source installation
requires gfortran; compiled executables also need their platform runtime
libraries. A successful `import pygrnwang` alone does not demonstrate that
a backend executable can run.

On Linux and macOS, check `<environment>/bin/<solver>.bin` first. The QSEIS2027
and QSSP2027 builders also look in `pygrnwang/exec/` if the
environment copy is missing. An older executable in the environment takes
precedence, so check its version after upgrading. For other backends, a
working command-line wrapper alone does not guarantee that the builder can
find the binary. If the file is missing, follow the
[source installation instructions](../installation.md).

Check the active Python environment, package version and backend command.
On Windows use an activated environment or `conda run -n ENV python ...`;
launching an environment's `python.exe` directly may omit DLL directories.
Use short, local, writable paths if a legacy Fortran path-length or input
filename issue is suspected. For QSEIS, inspect `grn.inp`. QSSP2027
uses paths relative to the library root in `qssp2027.inp`. Run a generated
input from that root.

Some backend calls change working directory. Resolve model/output paths
before the first call and avoid assuming the caller's working directory
remains unchanged.

## Java or model failures

Both `java` and `javac` are required for Java mode. Missing tools or JAR
select ObsPy when `pytaup` is imported. A selected Java backend that fails
to compile or load a model raises an error; it is not silently retried
with ObsPy. Start a new Python process after changing `PATH`.

For custom models, check numeric column count, velocity discontinuities,
boundary names, model extent and model-directory write access. ObsPy may
need to create an adjacent `.npz`. Match the travel-time model to the
wave-propagation model and regenerate tables after a change.

## Missing files, reshape errors or zero results

| Symptom | Checks |
| --- | --- |
| Missing `green_lib_info.json` | Run preprocessing for this backend in the correct root |
| Missing requested observable | Confirm its build-time output flag was enabled |
| Missing or incompatible QSSP spectra | Use `cal_spec=True` for the first build and after changing spectral inputs. For QSSP2027, preserve the receiver batches and their order when reusing spectra. |
| QSSP2027 reports `harmonic tolerance unmet` | Inspect the affected frequencies in `GreenSpec/<source>/<first receiver>/qssp2027.log`. Check the degree ceiling and path filter, then compare waveforms after refinement. The solver keeps the output. |
| Coincident point-source warning | Keep the zero-distance node at the source depth out of the interpolation. Its truncated value depends on the cutoff. |
| Missing `tp_table.bin` or `ts_table.bin` | Check the depth pair under the library root for QSEIS2027 or under `GreenFunc` for QSSP2027. Verify the model and distance grid before [rebuilding the tables](taup.md). |
| Unexpected array size/reshape error | Check native sampling, actual distance grid, matching metadata and completed conversion |
| No signal in selected time window | Check native start time, phase arrival, source mechanism, output band and component |
| Non-finite or implausible result | Inspect executable logs, model material, source normalization and numerical convergence |

A completed process or `.finished` marker is not a substitute for finite
values and scientifically plausible output. A component may be physically
zero for a particular mechanism/azimuth; inspect all components and a
second mechanism before concluding a solver failed.

QSSP2027 checks separate signatures for spectra and waveforms on restart.
QSEIS2027 checks waveform format and completeness. For the required steps
after a change to the model or solver, see [resuming a calculation](parallel.md#resuming-a-calculation).

## Arrival and waveform alignment

`first_p`/`first_s` equal `None` when a reader did not request a new
travel-time calculation (`shift=False`). This is expected. A TauP first
arrival of `NaN` means the phase query did not supply a usable arrival.

In the [first library](../first-library.md), sample zero is the source
origin for QSEIS2027 (`time_reduction_velo=0`) and eight seconds before it
for QSSP2027 (`time_reduction=-8`). Check the [time origin](../conventions.md#time-origin-reduction-and-arrivals)
before comparing records.
Avoid combining `before_p` and `pad_zeros`. Validate `shift=True` against
a direct computation before using its piecewise resampling for scientific
measurements.

Short or sharply truncated traces can show filter-padding errors or edge
ringing. Keep the frequency band below Nyquist, retain time margins, and
inspect the unfiltered trace and source-time function.

When comparing two records, use the overlap of their physical time windows.
Check the full waveform before applying a shift. Adjacent samples can have
nearly identical amplitudes around a broad peak.

## Known implementation limitations

**Tensor orientation and file names.** For [QSEIS2027](../backends/qseis2027.md),
enable the third output group for strain (`e*`) or the fourth for stress
(`s*`). Use `rotate=True` in both 2027 readers and check the six-component
order and units in the [reading guide](reading.md). For legacy QSEIS06
finite-difference libraries, check offset samples and rotation signs
separately. The derivative reader uses `-az_deg` and the QSEIS2025 direct
reader uses `+az_deg`.

**EDGRN source-depth sampling.** The backend requires at least two source
depth samples; the static tutorial builds 10 and 11 km while demonstrating
a query at 10 km. A single-depth request does not make that Fortran
constraint disappear.

**MPI postprocessing.** Wait for all ranks to finish before starting a
second stage or converting outputs. See [parallel runs](parallel.md) for task
group sizing, retries and the limits of local validation.

**QSSP2027 sampling.** The waveform reader keeps `time_reduction` as the
native start time. For a record with `time_window=124` and
`sampling_interval=4`, expect 32 samples including both endpoints.
When the window spans an exact half-integer number of intervals, the
solver rounds the interval count up before adding the last sample.

**Boundary queries and reuse.** Query inside the computed grid. Readers
handle out-of-range requests differently. QSSP2027 checks signatures for
spectra and waveforms. For QSEIS2027, a completion marker and the expected
file sizes cannot establish that the model and parameters still match.
Use a new directory when changing the physical model.

## Report a reproducible issue

Include the package/commit version, operating system, Python version,
installation method, relevant compiler/JDK/MPI versions, backend name,
smallest driver, model, `green_lib_info.json` and executable error output.
State the expected physical quantity, component order, source amplitude
and time reference. Attach the smallest failing data subset or describe
how to generate it; a screenshot alone cannot establish a numerical
problem.
