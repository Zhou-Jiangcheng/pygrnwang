# Executable tutorials

For **static deformation**, use [EDGRN/EDCMP](https://zhou-jiangcheng.github.io/pygrnwang/backends/edgrn_edcmp.html).
Run `python examples/edgrn_edcmp.py` from the repository root to compute static displacement at three stations.

For **dynamic calculations**, follow the [QSEIS2027 and QSSP2027 tutorial](https://zhou-jiangcheng.github.io/pygrnwang/first-library.html)
for layered half-space and spherical Earth models, respectively.
In the QSSP2027 example, set `max_slowness=0`, `min_harmonic=0` and
`max_harmonic=0` to estimate the spectral bounds and refine the cutoff
at each frequency. With any automatic bound, `harmonic_tolerance` defaults
to `1e-4`. The tutorial's positive bounds keep the original fixed schedule.

The five older dynamic backends are **not recommended for new calculations**.
Their scripts reproduce earlier results. QSEIS06 and SPGRN2012
are deprecated. When migrating, rebuild the library and verify the solver
settings and time origin.

The [single-depth comparison dated 2026-09-15](https://zhou-jiangcheng.github.io/pygrnwang/guides/backend-comparison.html)
records a separate five-backend displacement calculation and a
QSEIS2025/QSSP2020 stress comparison. It uses 0.25 s sampling, a 2 Hz
Nyquist limit, a 1.25 s effective source pulse and receivers 1 km deep.
The regional tutorials below use surface receivers, a 4 s sampling interval
and a 64 s source pulse. Compare their results with the
[64 s comparison archive](https://zhou-jiangcheng.github.io/pygrnwang/guides/backend-comparison-64s.html).
The 2026-09-15 comparison uses a separate set of inputs.

The single-depth comparison also isolates the frequency-dependent wavenumber
Gaussian smoothing: stock QSEIS06 and ratio-0.05 QSEIS2025 have bit-identical
native displacement arrays for that run, as do their point-source controls.
The QSEIS06 point result requires an isolated native build with hard-coded
`rd2r=0.05` changed to zero. It is not the released QSEIS06 default or a new
example-script option. The comparison guide records this control separately.

Install `pygrnwang` into the Python environment first, including its native
executables. Run these commands from the repository root:

```sh
python examples/qseis2025.py
python examples/qseis2025.py --observables all --output-dir examples/output/qseis2025-all
python examples/qseis06.py
python examples/qseis2025.py --regional --observables all
python examples/qseis06.py --regional
python examples/spgrn2012.py
python examples/spgrn2020.py
python examples/qssp2020.py
python examples/edgrn_edcmp.py
python examples/compare_backends.py
```

On Windows with Conda, activate the environment first or prefix each command
with `conda run -n YOUR_ENV`. Do not invoke an environment's Python executable
without activation. Each script has a `__main__` guard and uses the serial
builder. No MPI launcher is required.

`--output-dir PATH` changes the output root; relative paths are resolved against
the directory from which the script is started. The default is
`examples/output/<backend>` next to the scripts. Output paths are made absolute
before calling library functions that change the working directory.

Each run writes `ak135_tutorial.nd`, `library/`, `disp.npz`, `disp.png` and
`summary.json`. QSEIS2025 `--observables all` also writes strain and stress arrays
and figures. The arrays contain physical values for M0 = 10^15 N m. They record
the components, units, distance grid and (for dynamic outputs) each trace's time
axis. The default QSEIS2025 introduction crops displacement, strain and stress to 0–100 s inclusive
before saving NPZ arrays and figures; every plot uses a fixed 0–100 s x-axis.
At 0.5 s spacing, its saved displacement has shape `(3, 3, 201)` and its
saved tensor outputs have shape `(3, 6, 201)`. Figures use Matplotlib's
noninteractive Agg backend.

`--regional` selects 300, 600 and 900 km for QSEIS06/QSEIS2025, with 4 s
sampling, the 0.125 Hz Nyquist band, a 4092 s native window, a 64 s
effective moment-rate pulse and the flat-Earth transformation enabled. It saves 0–1020 s inclusive: displacement `(3, 3, 256)` and QSEIS2025
tensors `(3, 6, 256)`. These distances need a longer window because their main
arrivals extend beyond 100 s. The default output directories are
`examples/output/qseis06-regional` and `examples/output/qseis2025-regional`.

Regional QSEIS uses a custom, normalized 64 s sin-squared moment-rate function
(`wavelet_type=0`). `source_time_function.py` writes 1024 input nodes with the
numerical damping precompensated, so the effective physical pulse matches
SPGRN2020/QSSP and the source-matched SPGRN2012 example. The input samples
must not be normalized again: their area is about 0.964709, while the effective
physical pulse has unit area and a 32 s centroid. The scripts request
`disp`, `strain` or `stress` directly; the readers treat type 0 as a
moment-rate function and integrate its rate kernels once.
The helper archives the source samples and numerical checks in
`source_time_function.npz/json`; reuse verifies these and the generated input.

SPGRN2012 uses a native zero-duration impulse and forward-convolves every
complete 4092 s Green-function record (1024 samples) with the analytic 64 s
physical source at the native complex frequencies.
`spherical_source_time_function.py` writes these to
`library-source-matched/`; the script reads it with `output_type="disp"`,
so the reader integrates once before the script crops to 256 samples. It also
saves `source_time_function.npz/json`.
Native input records and spectrum headers, the analytic transform and pulse
samples, and input/output hashes are checked. Thus the current example no
longer retains the approximately 3.67% source-area bias of SPGRN2012's
positive-duration native wavelet implementation; the public API is unchanged.

The standard regional QSEIS pair uses Gaussian spatial smoothing with
`source_radius_ratio=0.05`, while the spherical examples use point sources.
To isolate this difference, optionally run QSEIS2025 with ratio zero and
include that separate directory in the comparison:

```sh
python examples/qseis2025.py --regional --point-source --output-dir examples/output/qseis2025-regional-point-source
python examples/compare_backends.py --qseis2025-point-source examples/output/qseis2025-regional-point-source
```

`--point-source` requires `--regional`; its default directory is already
`examples/output/qseis2025-regional-point-source`. The extra comparison
produces `source-radius-comparison.png` and a `source_radius_control` entry
in `comparison.json`. The point-source control reduces part of the residual;
it does not establish equality with the spherical solutions. The standard
QSEIS06/QSEIS2025 consistency check still compares their common ratio of 0.05.

After the five dynamic workflows above, `compare_backends.py` reads their NPZ
files, aligns source-origin time and plots 0–500 s in
`examples/output/backend-comparison/`. It checks the paired QSEIS results and
records cross-backend differences without fitting time shifts or amplitudes.
Its path options accept independently calculated libraries. See the
[64 s comparison archive](https://zhou-jiangcheng.github.io/pygrnwang/guides/backend-comparison-64s.html) for physical limits.

Use `--reuse` only with the same script and observables as a successful earlier
run. It reads and plots the existing library without rebuilding it and saves
its verification report as `summary-reuse.json`. Old 0.0625 Hz libraries and
SPGRN2012 libraries with a native 64 s source or cropped velocity are rejected.
Run a different parameter set
in a fresh output directory; a fresh run rejects an existing library because binary components could belong
to earlier solver settings.

## Model and numerical choices

`common.py` writes the bundled `pygrnwang.ak135fc.s` elastic structure with
illustrative constant Qp = 600 and Qs = 300 appended to the numeric rows.
These constants are not the published AK135-F attenuation profile. Fluid-layer
Qs is unused where Vs is zero. Discontinuity labels are retained for TauP.

QSEIS and EDGRN use the first 24 numeric rows (down to 809.5 km) as a regional
layered half-space approximation; the spherical solvers use the full model.
The default QSEIS introductions use 0.5 s sampling and a native 127.5 s window
(256 samples). QSEIS2025 then crops its introductory outputs to 0–100 s
(201 samples); QSEIS06 retains all 256 samples. The regional options instead
use the longer native and exported windows described above.
All five regional dynamic tutorials use 4 s sampling and a requested
0.125 Hz maximum frequency, with a common effective 64 s normalized
sin-squared moment-rate pulse. The source duration and temporal shape are
separate from the numerical cutoff: `1/64` Hz is a characteristic pulse frequency,
not a hard spectral limit. The native 1024-point transforms span a 4096 s
FFT period and zero their Nyquist bin, so the highest computed frequency
is `511/4096 = 0.124755859375` Hz. Native headers or QSEIS input/output
records verify those settings; summaries preserve the results.

The spherical spectral window is 4092 s and the saved displacement spans
1020 s on each trace's native origin-time axis. SPGRN2012 additionally
retains the entire native velocity period for source convolution before
cropping. The longer spectral window reduces periodic contamination in the
shorter export. SPGRN2012 and SPGRN2020 both use `max_slowness=0` to select
their complete-wavefield branches. QSSP uses
`min_harmonic=2000, max_harmonic=8000`; those settings affect low-frequency
content and spatial summation and require renewed convergence checks for
other source depths, distances or bands. SPGRN2020 plots the actual native
origin-time starts, including their integer-second rounding. See the
[64 s comparison archive](https://zhou-jiangcheng.github.io/pygrnwang/guides/backend-comparison-64s.html) for the tutorial
cross-backend and harmonic-cutoff measurements.

EDGRN requires at least two source depths, so the static library uses 10 and
11 km while the plotted query uses 10 km. Its distance grid spans 0–120 km,
with queries at 30, 60 and 90 km kept away from the table boundaries. EDCMP's
finite source corners can exceed a boundary even when the reference point
lies on it. The material lookup uses the generated four-column `library/noQ.nd`.

Each dynamic output is checked for three distances, the requested component
count, finite values and a nonzero signal at each distance. QSEIS2025's
default saved outputs contain exactly 201 samples over 0–100 s inclusive;
its regional outputs and the other dynamic tutorials retain 256 samples.
Static output is checked for shape `(3, 3)`, finite values and a nonzero result.
A successful tutorial checks installation and data flow; research calculations
also require physical validation and parameter convergence tests.
