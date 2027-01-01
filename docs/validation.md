# Checking a calculation

## Check the regional examples

For dynamic calculations use [QSEIS2027](backends/qseis2027.md) for a layered half-space or [QSSP2027](backends/qssp2027.md) for a spherical Earth. The [regional examples](quickstart.md) provide a common test. For each solver, inspect `summary.json` and the station coordinates before comparing amplitudes.

| Observable | Saved shape | Unit | Component order |
| --- | --- | --- | --- |
| Displacement | (3, 3, 256) | m | E, N, U |
| Strain | (3, 6, 256) | dimensionless | EE, EN, EU, NN, NU, UU |
| Stress | (3, 6, 256) | Pa | EE, EN, EU, NN, NU, UU |

To reproduce the 600 km column of the [comparison](guides/backend-comparison.md), download the {download}`waveforms <_static/comparisons/2027/waves.npz>` and run this code in the same directory. The saved arrays have float32 precision. Convert to double precision for the sums.

```python
import numpy as np

with np.load("waves.npz") as data:
    assert data["distance_km"][1] == 600
    np.testing.assert_array_equal(data["time_s"], np.arange(256) * 2)
    for kind in ("disp", "strain", "stress"):
        a = data["qseis2027_" + kind][1].astype(float)
        b = data["qssp2027_" + kind][1].astype(float)
        assert np.isfinite(a).all() and np.isfinite(b).all()
        difference = 100 * np.linalg.norm(a - b) / np.linalg.norm(b)
        print(kind, f"{difference:.4f}%")
```

Expected relative differences at 600 km are 11.8885%, 8.2508% and 7.5627%, respectively. Compare a new run against the matching solver, model and time window. The difference between the two Earth models is unsuitable as a tolerance for a regression test.

## Check a new model

1. Verify sample interval, source time, time reduction, distance units and the order and sign of tensor components. Compare samples inside the common valid time window.
2. Start with one source and a few stations on library grid nodes. Check for missing traces and nonfinite values. Verify a multi-depth run against a single-depth run using converged integration settings.
3. Check stability of arrival times, peaks and full waveforms when increasing wavenumber sampling in QSEIS2027 or tightening the harmonic tolerance in QSSP2027. Repeat for each observable.

## Check a static calculation

For static calculations we recommend [EDGRN/EDCMP](backends/edgrn_edcmp.md). The example yields a (3, 3) displacement array with no time axis. Check fault area, slip, the extent of the interpolation table and the reference point on the fault. Test the sensitivity to table spacing and subfault size away from singular edges.
