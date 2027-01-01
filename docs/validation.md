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

To check [EDSTAT2027](backends/edstat2027.md), compare the nine individual moment and force responses with a homogeneous half-space. Compare the native and binary results separately. For [dynamic faults](backends/finite-fault.md), first use exactly the same points, mechanisms, rupture times and source functions in the independent sum. Then refine the fault cells to estimate spatial quadrature error.

For static calculations we recommend [EDGRN/EDCMP](backends/edgrn_edcmp.md). The example yields a (3, 3) displacement array with no time axis. Check fault area, slip, the extent of the interpolation table and the reference point on the fault. Test the sensitivity to table spacing and subfault size away from singular edges.

### Two checks for a layered static model

With gfortran and the Python dependencies installed, run the following command from the source tree. The tests compile both backends in a temporary directory with floating-point traps enabled.

```console
python -m unittest discover -s tests -p test_edcmp_layered.py -v
```

**Split a homogeneous layer.** Set $V_P=6000$ m/s, $V_S=3464$ m/s and density 2700 kg/m³. Use a 1 km receiver depth and source depths of 6.0, 6.1 and 6.2 km. Sample 0–10 km every 100 m and set the wavenumber sampling rate to 16. Insert interfaces at 3500, 3501, 7500 and 7501 m, with the same properties on each side. These 1 m steps test propagation in both directions. Compare each column of the strike-slip, dip-slip and CLVD tables with the unsplit solution. The test allows a relative norm difference of $10^{-5}$ for a nonzero column and requires an identically zero reference column to remain zero.

**Test tilt on the axis.** Place a point source 6 km below a surface receiver in the same medium. For unit potency, a horizontal plane and strike 0°, rakes 0° and 90° give northward and westward tilts, respectively. The [unsmoothed solution](backends/edcmp-derivation.md) has magnitude $2.21049\times10^{-12}$ rad. With the grid above, the computed magnitude is about $2.20537\times10^{-12}$ rad. Gaussian smoothing and finite wavenumber integration account for the difference. For a buried receiver, check both horizontal components against the interpolated shear strain and vertical-displacement derivative.
