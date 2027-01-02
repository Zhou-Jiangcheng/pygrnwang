# Troubleshooting and known limitations

Start by running the smallest tutorial for the relevant backend in a fresh
output directory. Retain the generated input, model, metadata and executable
output when reporting a failure.

## Installation or executable failures

Use `pygrnwz --list` in the environment that runs your scripts. Check that all three paths exist and the compiler runtime is available. If a file is missing, repeat the [source installation](../installation.md) with `gfortran` available. Start QSSP2027 from its library root when replaying a generated input so that relative paths resolve.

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
| Missing `edstat2027.json` | Point `seek_edstat2027` to a FULL library with its six `.npy` files. SHEAR and OKADA do not create this manifest. |
| Dynamic library missing `green_lib_info.json` | Run preprocessing for this backend in the correct root |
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

In the [quickstart](../quickstart.md), sample zero is the source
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
order and units in the [reading guide](reading.md).

**Static depth grid.** [EDSTAT2027](../backends/edstat2027.md) requires at least two source-depth nodes for layered tables. Include all source depths and horizontal distances in the grid. An interpolation cell that gives positive weight to a coincident point source is singular in FULL mode.
