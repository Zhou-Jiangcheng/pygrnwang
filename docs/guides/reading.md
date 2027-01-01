# Read, interpolate and process results

A Green's library stores basis responses on a depth/distance grid. A reader
selects or interpolates those responses, combines them for a focal mechanism,
rotates components and applies requested time/signal processing.

## Read a three-component record

Build the QSEIS2027 [first library](../first-library.md) and run this block in
the same directory. `read_syn(method="qseis2027", ...)` and
`seek_qseis2027` use the same waveform conventions.

```python
from pathlib import Path

import numpy as np
from pygrnwang.read_qseis2027 import seek_qseis2027

library = Path("qseis-demo").resolve()
query = dict(
    path_green=str(library),
    event_depth_km=10.0,
    receiver_depth_km=3.0,
    dist_km=30.0,
    az_deg=37.0,
    focal_mechanism=[1e15, 30.0, 45.0, 90.0],
    srate=2.0,
    output_type="disp",
    rotate=True,
)
wave, table, first_p, first_s, zs, zr, distance = seek_qseis2027(
    **query, only_seismograms=False
)
assert wave.shape == (3, 64) and np.isfinite(wave).all()
assert wave.dtype == np.float32
t = np.arange(wave.shape[-1]) / query["srate"]
print(zs, zr, distance, t[0], t[-1])
```

The example has zero time reduction, so the 64 samples span 0–31.5 s after
source origin. The rows are east, north and up displacement in metres.

## Choose an observable

[QSEIS2027](../backends/qseis2027.md) uses five flags for motion, volume
change, strain, stress and rotation. The reader can derive displacement,
velocity and acceleration from motion and compute rates for enabled
strain, stress and rotation outputs. [QSSP2027](../backends/qssp2027.md)
uses eleven flags and stores each selected quantity separately. Enable
stress and stress rate independently if you need both.

The QSSP2027 [first library](../first-library.md) includes both displacement
and stress. Here the six stress components are in Pa. The 32 samples run
from −8 to 116 s relative to the earthquake origin.

```python
from pathlib import Path

import numpy as np
from pygrnwang.read_qssp2027 import seek_qssp2027

stress = seek_qssp2027(
    path_green=str(Path("qssp-demo").resolve()),
    event_depth_km=10.0, receiver_depth_km=3.0, dist_km=300.0, az_deg=37.0,
    focal_mechanism=[1e15, 30.0, 45.0, 90.0],
    srate=0.25, output_type="stress", rotate=True,
)
assert stress.shape == (6, 32) and stress.dtype == np.float32
assert np.isfinite(stress).all()
time_s = -8.0 + np.arange(stress.shape[-1]) / 0.25
print(time_s[[0, -1]])
```

The dynamic readers' default `only_seismograms=True` returns an array.
Use `False` to obtain the seven-element tuple described in
[scientific conventions](../conventions.md#time-origin-reduction-and-arrivals).
Do not unpack the default return as if it included metadata.
EDCMP returns static component vectors and has no time samples.

## Select a grid point

The single-query readers default to nearest-neighbor selection
(`interpolate_type=0`). QSEIS2027 and QSSP2027 accept
`interpolate_type=1` for linear interpolation across source depth, receiver
depth and distance. A one-element depth dimension simply contributes that
one node.

For a point halfway between 15 and 30 km in the example above, use

```python
between = {**query, "dist_km": 22.5}
wave_mid = seek_qseis2027(**between, interpolate_type=1)
```

For a QSSP2027 point source, keep the coincident node (zero distance at the
source depth) out of the interpolation. Even a positive-distance request
can give that singular node a positive weight. A `RuntimeWarning` reports
the affected node without changing the interpolation weights.

Use sorted depth grids and query within the computed distance/depth extent.
Some interpolation branches clamp endpoints, but this is not uniform
validation across all readers and nearest-distance lookup can attempt to read
beyond the last file. Do not rely on out-of-range extrapolation.

The interpolation blends basis waveforms before source synthesis.
Phase arrivals can still differ. Wide grid spacing
can smear arrivals or create artifacts, especially across interfaces or
phase-branch changes. Compare an interpolated waveform with an explicitly
calculated intermediate point to select a useful grid spacing.

Metadata still identifies nearest nodes when interpolation is enabled;
it is not a report of every contributing node or interpolation weight.
Travel-time metadata likewise comes from the selected library table rather
than a weighted average of all neighboring times.

For many static queries, `seek_edcmp2_bulk` accepts matching arrays of query
parameters and returns `(n_queries, n_components)` using nearest grid nodes.
It needs the combined binary grids from `convert_pd2bin_edcmp2_all` and
does not expose the dynamic readers' `interpolate_type` option. Supply one
mechanism row per query and follow its API array-shape contract.

## Rotate components

Use `rotate=True` to obtain ENZ vectors or tensors in the documented ENZ
six-component order. `rotate=False` is suitable when a radial/transverse
vector is desired, but the unrotated tensor convention differs by backend.
See the [component tables](../conventions.md#six-component-tensors).

The lower-level `rotate_rtz_to_enz` takes an azimuth in degrees.
`rotate_symmetric_tensor_series` takes a rotation angle in radians and
expects `(n_samples, 6)`, whereas reader output is `(6, n_samples)`.
It implements `R.T @ tensor @ R`. Transpose explicitly and verify the axis
convention if using it outside a reader. A tensor cannot be rotated by
treating its six entries as independent vector channels.

## Time axis and optional arrival adjustment

For an unshifted trace, construct the time axis from its native start time
and requested `srate`. `np.arange(n_samples) / srate` alone is time since
the array start. For QSEIS2027, a positive `time_reduction_velo` sets the
start to the solver distance divided by that speed. Otherwise the start
is zero. QSSP2027 uses `time_reduction` in seconds. The two examples use
different distances and bandwidths. See [backend comparison](backend-comparison.md)
for the conditions needed to compare the same station.

With `before_p=20`, the library P onset is approximately 20 s from array
start, subject to integer-sample rounding. For a plot relative to library P,
use `np.arange(n_samples) / srate - 20`. With `shift=False`,
`first_p`/`first_s` remain `None`; when requested, use the onsets in
`tpts_table` instead.

With `shift=True`, the reader recomputes P and S using the library's
`noQ.nd` when present and `ak135` otherwise. Set `model_name` explicitly to
override this choice. The reader keeps the window origin fixed, translates
the signal before P and after S, and interpolates between the new arrivals.
Both P times must be finite. If the S arrival is missing or either P–S
interval is unresolved, the whole trace follows the P shift. Check the
result against a direct calculation for phase-sensitive work.

## Filtering and resampling

Reader filter arguments are:

| Argument | Meaning |
| --- | --- |
| `freq_band=None` or `[None, None]` | No filter |
| `[low, high]` | Bandpass corners in Hz |
| `[low, None]` | Highpass |
| `[None, high]` | Lowpass |
| `butter_order` | Butterworth order, default 4 |
| `zero_phase=False` | One-pass causal filtering |
| `zero_phase=True` | Forward/backward filtering |

Choose positive corners with `low < high` and the upper corner below the
native Nyquist frequency. The lower-level helper has special behavior at
or above Nyquist, so invalid corner choices should be corrected by the
caller rather than used as an implicit filter-selection mechanism.
Forward/backward filtering changes the effective response and needs a
trace long enough for padding.

Readers filter at the library sampling rate, then perform optional time
adjustments and resample to `srate`. Integer old/new rates use polyphase
resampling; other rates use the signal-processing helper. QSEIS2027
integrates or differentiates the selected quantity after resampling.
Do not manually differentiate velocity a second time when requesting
`output_type="acce"`.

The low-level `resample` and `taper` helpers operate on one trace at a time;
`filter_butter` can act on arrays along their last axis. Taper a working
copy if filtering a sharply truncated trace. Retain enough time before and
after the useful window to inspect edge effects.

Resampling cannot recover frequencies absent from the computed Green's
functions. When reducing sample rate, keep the useful band below the new
Nyquist frequency and validate amplitudes in that band.

## Export with meaning

The examples save arrays and component labels in `.npz`, plots in `.png`
and run metadata in `summary.json`. For a downstream format such as SAC,
MiniSEED or an application-specific tensor table, also export units, source
moment, coordinates, channel order, sample rate, absolute/relative start
time, backend version and processing parameters. A generic channel label
such as "Z" alone does not encode the physical quantity or its normalization.
