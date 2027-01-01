# Tutorial validation record

The September 2026 examples cover static deformation and five older dynamic
backends. For static calculations, use [EDGRN/EDCMP](backends/edgrn_edcmp.md).
For new dynamic calculations, follow the convergence checks for
[QSEIS2027](backends/qseis2027.md) or [QSSP2027](backends/qssp2027.md).

The tutorial figures use Windows calculations from 14 September 2026.
Separate tests ran these six workflows on Linux, Windows and macOS.
The spherical examples were recalculated after checking the harmonic
cutoff. Additional regional QSEIS tests used distances of 300, 600 and 900 km.

(fresh-2-hz-displacement-and-stress-comparison)=
## 2 Hz displacement and stress comparison

On 15 September 2026, all five dynamic backends and two Gaussian smoothing
controls completed new calculations at source depth 10 km, receiver depth
1 km and distances 300/600/900 km. The shared AK135-FC model, 0.25 s sampling,
2 Hz maximum and 1.25 s sin² source differ from the lightweight tutorials
below. See the [comparison report](guides/backend-comparison.md) and
[public validation summary](_static/comparisons/2026-09-15/result-summary.json).

| Calculation | Complete processed displacement shape | Runtime | Recorded output size, decimal |
| --- | --- | ---: | ---: |
| QSEIS06, native 0.05 smoothing | `(3, 3, 2048)` | 971 s | 2.3 MB |
| QSEIS2025, 0.05 smoothing control | `(3, 3, 2048)` | 983 s | 5.0 MB |
| QSEIS06, isolated point-source control, eight frequency tasks | `(3, 3, 2048)` | 609 s | 24.9 MB |
| QSEIS2025, point source, eight frequency tasks | `(3, 3, 2048)` | 689 s | 52.8 MB |
| SPGRN2012 | `(3, 3, 2048)` | 1419 s | 1.207 GB |
| SPGRN2020 | `(3, 3, 2048)` | 1542 s | 2.777 GB |
| QSSP2020, new spectra and six basis-source syntheses | `(3, 3, 2048)` | 1908 s | 11.715 GB |

QSEIS2025 and QSSP2020 stress arrays have shape `(3, 6, 2048)` and units Pa.
The public comparison arrays contain 1601 samples on 0–400 s. Complete
native records, finite values, source area/centroid/spectrum, executable
hashes and QSSP's native rate/direct-output integration identity were checked.
All 636 published metric rows were independently recomputed from the public
arrays, with a maximum discrepancy of `1.42e-14` percentage points.

Matched-radius QSEIS versions were bit-identical in displacement at both
ratios 0.05 and 0. The latter QSEIS06 result requires an isolated control
build; it is not the released default. The isolated QSEIS builds increase
layer capacity to 2048, and the point calculations sum eight disjoint
frequency ranges with validated linear superposition. Their source diffs
and executable hashes are included in the public data record. No installed
solver or package default was changed by these controls.

These are **Windows 11** measurements using Python 3.12.13, NumPy 2.3.5,
SciPy 1.18.0, Matplotlib 3.11.0 and ObsPy 1.5.0. Some calculations overlapped,
so their elapsed times are not a controlled performance benchmark. Sizes
include each result directory's retained data and exclude later website
assets. The 2 Hz comparison was tested on Windows only.

The {download}`portable plotting script <../examples/plot_documented_comparison.py>`
replots the bundled comparison arrays with NumPy and Matplotlib. It does
not recompute a native Green's library.

## Environment and results for the lightweight tutorials

The tutorials ran on Windows 11 build 26200 with 64-bit CPython 3.12.13, NumPy
2.3.5, SciPy 1.18.0, pandas 3.0.0, Matplotlib 3.11.0 and ObsPy 1.5.0. Native
executables were installed in the same Conda environment. To reproduce a run,
replace `YOUR_ENV` and `<script>` in `conda run -n YOUR_ENV python examples/<script>.py`.
Paths in the example JSON records are relative to the repository root.

Times below measure preparation, solver execution, output reading, checks and
plotting after imports; they exclude interpreter startup and package installation.
Sizes include the retained solver ASCII files, binary files, spectra and figures.
They are measurements for these small examples, not performance guarantees.

| Workflow | Command argument | Validated output shape | Time | Output size | Machine-readable record |
|---|---|---|---:|---:|---|
| QSEIS2025 introduction | `--observables all` | displacement `(3, 3, 201)`; strain/stress `(3, 6, 201)` | 13.3 s | 1.21 MiB | [JSON](_static/examples/qseis2025.json) |
| QSEIS06 introduction | default | `(3, 3, 256)` | 10.0 s | 0.38 MiB | [JSON](_static/examples/qseis06.json) |
| SPGRN2012 | default, impulse + source-matched library | `(3, 3, 256)` | 40.5 s | 203.39 MiB | [JSON](_static/examples/spgrn2012.json) |
| SPGRN2020 | default, complete wavefield | `(3, 3, 256)` | 62.5 s | 266.14 MiB | [JSON](_static/examples/spgrn2020.json) |
| QSSP2020 | default, harmonics 2000/8000 | `(3, 3, 256)` | 86.3 s | 657.98 MiB | [JSON](_static/examples/qssp2020.json) |
| EDGRN2 → EDCMP2 | default, including both solvers | `(3, 3)` | 3.1 s | 0.17 MiB | [JSON](_static/examples/edgrn_edcmp.json) |
| QSEIS2025 regional | `--regional --observables all` | displacement `(3, 3, 256)`; strain/stress `(3, 6, 256)` | 175.9 s | 3.66 MiB | [JSON](_static/examples/qseis2025-regional.json) |
| QSEIS06 regional | `--regional` | `(3, 3, 256)` | 175.1 s | 1.19 MiB | [JSON](_static/examples/qseis06-regional.json) |

The dynamic array axes are distance, component and sample. The static axes are
distance and component. The default displacement-only QSEIS2025 command was also
executed independently in a fresh output directory.
For the QSEIS06 introduction and the two regional QSEIS examples,
directly reading the observables and explicitly integrating their rates
gave differences below `6e-16` of each peak. The SPGRN2012 displacement
difference was `2.3e-7` in relative L2 norm. Its source-matched Green’s
functions are stored as float32.

The QSEIS2025 introduction exports 201 samples from 0 to 100 s at 0.5 s
intervals. The native library contains 256 samples over 127.5 s. In the JSON
summary, compare `output_time_range_s` with `time_window_s` to distinguish
the exported interval from the native window.

## Matched frequency band, mechanism and temporal source

All five regional scripts were run in fresh directories with 4 s sampling,
1024 native FFT samples, frequency spacing 1/4096 Hz and a 0.125 Hz maximum.
Native spectrum headers (SPGRN/QSSP) and input/output grids (QSEIS) were checked:
512 nonnegative bins are computed through 511/4096 Hz, and Nyquist is zero.
The three old spherical libraries were rejected because their native headers
retained only 257 bins, even before checking the declared JSON settings.

Every script uses the same strike/dip/rake (30/45/90 degrees), azimuth
(30 degrees), scalar moment (10^15 N m), source depth (10 km), receiver depth
(0 km), and effective normalized 64 s sin-squared moment-rate pulse.
SPGRN2012 now uses full-wavefield spectra and the native zero-duration impulse
branch. Each complete 1024-point impulse Green function is convolved forward
with the analytic source at the native complex frequencies and written to a
source-matched library. Reading that library with `output_type="disp"`
integrates once before the script crops to 256 samples. Quadrature
independently verified the full-band source transform with relative L2 error
1.75e-15. Input, native-velocity, matched Green-function and NPZ hashes were
unchanged by compatible reuse. The old positive-duration library was rejected.

QSEIS retains its compensated custom source. Its independent spectral check
now covers 0–0.125 Hz. Both QSEIS native calculations completed normally;
their displacement samples were identical and their exported tensor arrays
were finite. QSEIS2025's original short example still exports 0–100 s.

The [earlier 64 s comparison](guides/backend-comparison-64s.md) uses the common native
origin-time intervals [3,500], [40,500] and [78,500] s, interpolated to 1 s without
amplitude or time-shift fitting. Relative ENU L2 differences from SPGRN2020 are:

| Backend | 300 km | 600 km | 900 km |
|---|---:|---:|---:|
| SPGRN2012 | 1.2266% | 0.0739% | 0.0535% |
| QSSP2020 | 1.2772% | 0.4085% | 2.3022% |
| QSEIS06 / QSEIS2025, default spatial smoothing | 12.7410% | 19.5740% | 22.7979% |
| QSEIS2025, point-source control | 11.4926% | 17.0758% | 19.7176% |

The point-source control only changes QSEIS2025's Gaussian spatial-source ratio
from 0.05 to zero; its model and temporal source samples are unchanged. That
additional Windows run took 615.795 s and retained 1,005,168 bytes in 27 files;
its `(3,3,256)` displacement was finite. See the
[point-source record](_static/examples/qseis2025-point-source.json).
Removing Gaussian smoothing explains only part of the discrepancy.
QSEIS06 uses a fixed ratio of 0.05.

The reported times cover fresh calculations and exclude subsequent reads
of the same libraries. For additional comparisons of bandwidth, harmonic
cutoff and source time function, see the
[earlier calculations](guides/backend-comparison-history.md).

## Initial cross-platform installation and execution

The cross-platform comparison used editable source installations with
Python 3.12.14 on Linux x86-64, Windows x86-64 and macOS arm64. Windows
used `gfortran=15.2.0=hf1b5d6d_19`. The QSEIS2025 results here contain
256 samples per trace, while the 0–100 s tutorial above exports 201.

Each cell below gives calculation time / retained output size. The timing
boundary matches the Windows tutorial table and excludes compiler installation
and compilation. QSEIS2025 includes displacement, strain and stress.

| Workflow | Linux | Windows | macOS |
|---|---:|---:|---:|
| QSEIS2025 | 15.4 s / 1.19 MiB | 23.2 s / 1.21 MiB | 9.1 s / 1.19 MiB |
| QSEIS06 | 14.2 s / 0.37 MiB | 19.9 s / 0.37 MiB | 8.3 s / 0.37 MiB |
| SPGRN2012 | 17.3 s / 12.54 MiB | 18.5 s / 12.54 MiB | 9.8 s / 12.54 MiB |
| SPGRN2020 | 17.4 s / 17.09 MiB | 19.2 s / 17.10 MiB | 9.7 s / 17.09 MiB |
| QSSP2020 | 25.4 s / 63.72 MiB | 27.9 s / 63.73 MiB | 19.1 s / 63.72 MiB |
| EDGRN2 → EDCMP2 | 0.3 s / 0.16 MiB | 1.6 s / 0.17 MiB | 0.3 s / 0.16 MiB |

The [cross-platform results](_static/examples/ci-validation.json) give
the platform, dependency versions, array shapes, component names, units,
amplitudes and file sizes for all 18 runs. These timings apply to the
listed configurations. Check convergence separately for your own model.

## What was checked

- Every dynamic example returned three-component displacement at three distances,
  with finite values and a nonzero waveform. The QSEIS2025 introduction exports
  201 samples over 0–100 s; its regional variant and other dynamic examples
  export 256 samples. QSEIS2025 strain and stress have six components on the
  same exported distance/time grid as displacement in each mode.
- EDGRN generated the layered kernels; EDCMP used those kernels for all five
  mechanism bases at both source depths. ASCII-to-binary conversion produced
  the bulk shape `(2, 1, 5, 5, 3)`, and the three queried displacements were finite.
- Component labels and time axes were checked against the readers. Vector figures
  use east, north, up; QSEIS2025 tensors use EE, EN, EU, NN, NU, UU. SPGRN2012
  uses its distance-dependent native start time, and the revised SPGRN2020
  example uses the origin-time starts stored in its native binary headers.
- The static material lookup uses four-column `noQ.nd`, avoiding an invalid
  six-column material reshape. Its result is explicitly multiplied by seismic
  moment after EDCMP's unit-moment normalization.
- The spherical examples use a longer spectral window than output window to
  reduce periodic end-of-window contamination.

## Reproduce and interpret the record

Run the commands in the [backend tutorials](backends/index.md). Each script writes
its own `summary.json`, with the environment, elapsed time, array dimensions,
maximum absolute value and output size. `--reuse` repeats the reader/plot checks
without native recomputation and writes `summary-reuse.json`.

The tutorial model uses the bundled AK135 elastic structure with constant
Qp = 600 and Qs = 300. Regional examples truncate it at 809.5 km. Spherical
examples retain the full structure. Differences in discretization, source
time function and solver approximations can affect the results. Check
convergence in spectral window, bandwidth, spatial sampling, harmonic or
wavenumber settings and model resolution for the scientific problem of interest.

EDGRN requires two source depths. Static queries are kept within the distance
table because EDCMP finite source corners can cross a table edge. Multi-node MPI
and large production calculations were outside the scope of these tests.
