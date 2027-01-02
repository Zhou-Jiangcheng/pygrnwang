# Read static fields and waveforms

Run the corresponding [quickstart](../quickstart.md) build first. Use the directory containing the [library metadata](storage.md) as `path_green`. Changing a mechanism or adding a station within the grid only requires a new query.

| Library | Point-source reader | Result |
| --- | --- | --- |
| {ref}`EDSTAT2027 FULL <quick-edstat>` | `seek_edstat2027` | Four arrays, each ordered by station and then component |
| {ref}`QSEIS2027 <quick-qseis>` | `seek_qseis2027` | One observable, components by time sample |
| {ref}`QSSP2027 <quick-qssp>` | `seek_qssp2027` | One observable, components by time sample |

`read_syn` dispatches to either dynamic reader. For distributed slip, [`synthesize_finite_fault`](../backends/finite-fault.md) accepts all three libraries. That interface uses positions in km and returns east, north, up (ENU) components. The native static reader below uses metres and north, east, down (NED).

## EDSTAT2027 · Static response at several stations

The surface library `edstat-example` covers source depths of 5900–6300 m and horizontal distances of 0–10000 m. This query places a moment halfway between two depth nodes and adds an upward force. Each station receives the **sum** of the two sources.

```python
import numpy as np
from pygrnwz.edstat2027 import seek_edstat2027

sources = [
    {"position_m": (0, 0, 6050), "moment_tensor_nm": (0, 1e15, 0, 0, 0, 0)},
    {"position_m": (0, 0, 6100), "force_n": (0, 0, -1e11)},
]
stations = [(0, 0), (3000, 4000), (0, 10000)]
fields = seek_edstat2027("edstat-example", sources, stations)
for name, width in (("disp", 3), ("strain", 6), ("stress", 6), ("tilt", 2)):
    data = fields[name]
    assert data.shape == (len(stations), width)
    assert data.dtype == np.float32 and np.isfinite(data).all()
print(fields["stress"][1])
```

Each location in `position_m` gives north, east and depth. Each station is a north/east pair in the same coordinate system. The fixed receiver depth comes from the library. The same source may carry `moment_tensor_nm` in **NN, NE, ND, EE, ED, DD** order (N m), `force_n` in **N, E, D** order (N), or both.

| Key | Columns of one station row | Unit |
| --- | --- | --- |
| `disp` | N, E, D | m |
| `strain` | NN, EE, DD, NE, ED, DN | Dimensionless tensor strain |
| `stress` | NN, EE, DD, NE, ED, DN | Pa |
| `tilt` | N, E | rad |

`seek_edstat2027` memory-maps the six FULL arrays, interpolates in source depth and horizontal distance, rotates and sums contributions in double precision, then returns `float32`. The first radial interval uses a quadratic limit for the order-two vertical displacement when the grid starts at zero. The other entries use bilinear interpolation. See the [EDSTAT2027 derivation](../backends/edstat2027-derivation.md).

Keep **every** source–station pair in range. Zero horizontal distance is valid for different depths. The reader rejects coincidence and any interpolation that uses a coincident point with nonzero weight. For a different receiver depth, build a separate library. Static fields have no time axis, travel-time correction or filtering step.

## QSEIS2027 · Displacement and grid metadata

Use the `qseis-demo` library to read a station 30 km from the source at azimuth 37° clockwise from north. The 64 samples span 0–31.5 s after the origin. The rows are east, north and up displacement in metres.

```python
from pathlib import Path

import numpy as np
from pygrnwz.read_qseis2027 import seek_qseis2027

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

Both dynamic readers default to `only_seismograms=True` and return a `float32` array, including a single row for a scalar. Set it to `False` for the seven values above.

| Value | Meaning |
| --- | --- |
| `wave` | Processed series at the requested `srate` in Hz |
| `table` | Nearest-node `p_onset` and `s_onset` in seconds, loaded only for `before_p`, `pad_zeros` or `shift` |
| `first_p`, `first_s` | Recomputed arrivals at the requested location, or `None` when `shift=False` |
| `zs`, `zr`, `distance` | Nearest source depth, receiver depth and distance in km, even for interpolation |

[QSEIS2027](../backends/qseis2027.md) enables motion, volume change, strain, stress and rotation with five flags. From the enabled records the reader can obtain displacement, velocity, acceleration and the rates of strain, stress and rotation.

## QSSP2027 · Stress at one station

[QSSP2027](../backends/qssp2027.md) stores each of its eleven observables separately. Enable stress and stress rate independently if both are needed. The `qssp-demo` library contains displacement and stress. This query returns six stress components in Pa at 300 km. The 32 samples cover −8 to 116 s relative to the origin.

```python
from pathlib import Path

import numpy as np
from pygrnwz.read_qssp2027 import seek_qssp2027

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

The two short examples use different distances and bandwidths. Use the [regional comparison](backend-comparison.md) to compare the same stations with matched source time functions.

## Interpolate dynamic records

The two single-station readers default to the nearest node (`interpolate_type=0`). Set `interpolate_type=1` to interpolate basis waveforms across source depth, receiver depth and distance before applying the mechanism. A dimension with one node contributes that node. Arrival metadata still comes from the nearest node.

Reuse `query` from the QSEIS2027 example to interpolate halfway between 15 and 30 km.

```python
between = {**query, "dist_km": 22.5}
wave_mid = seek_qseis2027(**between, interpolate_type=1)
```

Use sorted depth grids and stay inside the sampled range. Endpoint handling differs between readers. For QSSP2027, exclude coincident point-source nodes even at a positive requested distance. A `RuntimeWarning` flags a singular contributor and the weights remain unchanged.

Wide spacing can smear arrivals across interfaces or phase-branch changes. Compare the interpolated series with an independent calculation at 22.5 km before adopting that spacing for the required band.

## Mechanisms and component rotation

`focal_mechanism=[M0, strike, dip, rake]` uses N m and degrees. Three angles alone give a unit moment. Six NED tensor components preserve the supplied amplitude. Prefixing those six values with `M0` normalizes a nonzero tensor and scales it to `M0`. See [source and tensor conventions](../conventions.md).

With `rotate=True`, vectors use E, N, U and symmetric tensors use EE, EN, EU, NN, NU, UU. The label Z also denotes up. With `rotate=False`, vectors use R, T, Z. At azimuth zero R is north and T is west. Unrotated tensors use the north-reference basis.

`rotate_rtz_to_enz` takes degrees. `rotate_symmetric_tensor_series` takes radians and an array of shape `(samples, 6)`. Transpose a reader's `(6, samples)` array before applying this helper. It rotates both tensor indices with `R.T @ tensor @ R`.

## Time origin and arrival adjustments

For an unshifted trace, sample `i` occurs at `t_start + i / srate` seconds after the origin. Start the index at zero.

| Backend | Native `t_start` |
| --- | --- |
| QSEIS2027 | Solver distance divided by a positive `time_reduction_velo`, otherwise zero. With flattening the distance is `grn_dist * (6371 - zr) / 6371` for depth `zr` in km. |
| QSSP2027 | `time_reduction` in seconds. Negative values start before the event. |

- `before_p=20` places the library P onset approximately 20 s from the start, rounded to whole samples. Plot relative to P with `np.arange(n) / srate - 20`.
- `pad_zeros=True` aligns to the origin with zero fill. QSEIS2027 rounds the shift to samples. QSSP2027 linearly interpolates fractional shifts. Choose either `before_p` or `pad_zeros`. Both preserve the native sample count and may truncate the opposite end.
- `shift=True` recomputes P and S at the requested location using `model_name`, or the library's `noQ.nd` with `ak135` as fallback. It keeps the window fixed, translates the signal before P and after S, and interpolates between the new arrivals. Both P times must be finite. If S is missing or either P–S interval is unresolved, the entire trace uses the P shift.

Check arrival adjustments against a direct calculation for phase-sensitive work. A recomputed `NaN` denotes an unavailable arrival. See [travel times](taup.md).

## Filtering and resampling

| Argument | Effect |
| --- | --- |
| `freq_band=None` or `[None, None]` | No filter |
| `[low, high]` | Bandpass corners in Hz |
| `[low, None]` or `[None, high]` | Highpass or lowpass |
| `butter_order=4` | Fourth-order Butterworth filter |
| `zero_phase=False` or `True` | One causal pass or forward/backward filtering |

For the QSEIS2027 query above, keep 0.05–0.35 Hz and return one sample per second.

```python
filtered = seek_qseis2027(
    **{**query, "srate": 1.0},
    freq_band=[0.05, 0.35],
    butter_order=4,
    zero_phase=True,
)
```

The readers filter at the native rate, apply timing adjustments, then resample. When both rates are integers they use polyphase resampling. QSEIS2027 integrates or differentiates the requested quantity after resampling. Request `acce` directly for acceleration.

Choose positive ordered corners below both Nyquist frequencies. Upsampling cannot restore missing frequencies. Forward/backward filtering changes the effective response and needs space for padding. Inspect the edges of short records. The low-level `resample` and `taper` operate on one trace at a time. `filter_butter` can act along the last axis of an array.

## Export results

Keep units, mechanism, source moment, station coordinates, component order, model and solver version with the arrays. For waveforms include sampling rate, time reference, start time and processing parameters. The {ref}`regional examples <quick-regional>` save arrays, figures and `summary.json`.
