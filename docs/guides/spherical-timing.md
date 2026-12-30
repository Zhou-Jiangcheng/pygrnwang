# Do QSSP and SPGRN differ by one sample?

A peak can move to the next sample without a shift of the whole trace.
Start with a section containing the main arrivals. Compare the original
traces, then compare again with QSSP one sample earlier and later.
Keep the same SPGRN samples in all three tests.

## Set a common clock

1. Use the same model, source duration in seconds, moment tensor, receiver,
   output sample interval and frequency band. Request displacement and
   velocity in QSSP with `output_observables=[1, 1] + [0] * 9`.
2. Choose `spec_time_window=(n - 1) * dt` with a power-of-two `n` to match
   the internal FFT grids. Read a stored distance and depth without
   interpolation. Start with the unfiltered records.
3. In both library readers, use `pad_zeros=True`, `before_p=None` and
   `shift=False`. Compare only times actually recorded by both solvers.
   SPGRN rounds its start time to a whole second and saves it in each
   record. The reader uses this value. The QSSP library starts at
   `time_reduction` seconds relative to the source.
4. If you use `read_by_qssp` directly, set `center_source=False` to keep
   the native timing. By default this function advances the trace by
   half the source duration, rounded to whole native samples. With a
   1 s source and 0.5 s sampling, this is exactly one sample.

For two equal-length, nonzero components on the same grid, the following
function reports the relative error at each offset. A minimum at +1 means
that QSSP matches best when sampled one step later.

```python
import numpy as np

def sample_errors(qssp, spgrn):
    ref = spgrn[1:-1]
    return {
        k: np.linalg.norm(qssp[1+k:len(qssp)-1+k] - ref) / np.linalg.norm(ref)
        for k in (-1, 0, 1)
    }
```

## A peak at 300 km

We computed fresh QSSP2020 and SPGRN2020 libraries with the
[AK135-FC model](../_static/comparisons/2026-09-15/model-ak135fc.nd).
A 10 km deep point source had a moment of 3.112616 × 10¹⁶ N m,
strike/dip/rake 223°/47°/131° and a 5 s sin² moment-rate pulse.
Receivers were 1 km deep at 100, 200 and 300 km along azimuth 20°.
Both solvers used a 0.5 Hz cutoff, both wave types and a free surface,
with gravity and physical dispersion disabled.

The vertical displacement at 300 km had the following absolute peaks.
The errors compare QSSP at the indicated offset with SPGRN over 1–144 s.
No amplitude fitting, filtering or time correction was applied.

| Step | QSSP peak | SPGRN peak | −1 sample | Same sample | +1 sample |
| --- | --- | --- | --- | --- | --- |
| 0.10 s | 101.00 s | 100.90 s | 8.239% | **0.239%** | 7.916% |
| 0.25 s | 101.00 s | 100.75 s | 20.322% | **0.235%** | 20.000% |

At 101 s the vertical velocities have opposite signs but are both close
to zero. Linear interpolation of the velocity zero crossings gives a
difference of about 2.5 ms. That small difference reverses the order of
the two nearly equal displacement samples. Shifting the whole trace
makes the fit worse.

All 36 comparisons (three distances, three components, two observables,
two intervals) had the largest correlation and smallest relative L2 error
at zero lag within ±1 s. This checks timing for this setup. At 100 km,
the vertical displacement still differs by up to 5.25% in relative L2
over the comparison window. Small velocity differences accumulate in
the late displacement.

Download the {download}`per-component metrics <../_static/comparisons/2026-12-30/metrics.csv>`.

```{figure} ../_static/comparisons/2026-12-30/disp_a.png
:alt: East, north and up displacement at three distances, sampled every 0.10 s.
```

```{figure} ../_static/comparisons/2026-12-30/velo_a.png
:alt: Velocity at the same stations. The traces overlap closely.
```

```{figure} ../_static/comparisons/2026-12-30/peak_check.png
:alt: Adjacent displacement minima at 300 km and the corresponding velocity zero crossings.
```

```{figure} ../_static/comparisons/2026-12-30/lag_errors.png
:alt: The relative error is smallest at zero lag for all 36 traces.
```

## Should I rebuild an existing library?

**QSSP time series generated with an older executable.** Older versions
could write the second velocity sample under the first time label.
Floating-point remainders could also skip samples at intervals such as
0.1 s. A single shift cannot restore missing values. Displacement starts
at zero and uses right-endpoint integration, so its timing cannot be
inferred by shifting the velocity correction onto the displacement.

Back up the library before running the following call. It replaces the
time-domain files. Reuse spectra only if the original model, spectral
settings, paths, inputs and job groups still match. If in doubt, prepare
a separate library and calculate new spectra.

```python
from pygrnwang.create_qssp2020_bulk import create_grnlib_qssp2020_sequential

create_grnlib_qssp2020_sequential(
    path_green, cal_spec=False, check_finished=False,
    convert_pd2bin=True, remove_pd=False,
)
```

**SPGRN.** If only the record alignment was affected, read the existing
library again and refresh any exported traces. Check the actual
`dist_list` and sample count before reuse. Rebuild if the distance grid
is unsuitable or a custom coarse output step extended the record past
the last FFT sample.
