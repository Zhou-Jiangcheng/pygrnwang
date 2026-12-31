# Quickstart: QSEIS2025

**Not recommended** for new calculations. Use [QSEIS2027](backends/qseis2027.md) for layered half-spaces. This QSEIS2025 guide remains available for reproducibility.

Build a QSEIS2025 library and plot east, north and up displacement at three surface stations. The regional calculation takes a few minutes on a single computer. For a quick installation check, [run the short example](#shorter-introductory-calculation) first.

## 1. Prepare the environment

Follow [installation](installation.md), including cloning the repository to obtain `examples/`. Run the following commands from the repository root in the activated environment.

## 2. Calculate displacement

```bash
python examples/qseis2025.py --regional --output-dir examples/output/qseis2025-regional
```

On Windows with Conda, the equivalent non-interactive command is:

```powershell
conda run -n pygrnwang python examples/qseis2025.py --regional --output-dir examples/output/qseis2025-regional
```

Use an empty output directory for the first run. The script prepares a layered model, runs QSEIS2025, converts the results to binary and synthesizes displacement with `output_type="disp"`.

| Setting | Regional example |
| --- | --- |
| Model | First 24 numeric rows of AK135 down to 809.5 km, with the flat-Earth transformation. The example uses constant Qp = 600 and Qs = 300. |
| Source | Depth 10 km, strike 30°, dip 45°, rake 90°, moment 10¹⁵ N m, 64 s squared half-sine moment-rate pulse. |
| Receivers | At the surface, 300, 600 and 900 km from the epicentre. |
| Sampling | 4 s per sample, Nyquist frequency 0.125 Hz. The library retains all 1024 samples from 0 to 4092 s. |

## 3. Inspect the result

Open `disp.png` to see the traces. The `library/` directory holds the Green's functions. See `summary.json` for the run time and array dimensions and `source_time_function.json` for the source pulse.

Run this check from the repository root. If you changed `--output-dir`, adjust the path to `disp.npz` first.

```python
import numpy as np

with np.load("examples/output/qseis2025-regional/disp.npz") as data:
    values, time_s = data["values"], data["time_s"]
    assert values.shape == (3, 3, 256)
    np.testing.assert_array_equal(data["distance_km"], [300, 600, 900])
    np.testing.assert_array_equal(data["components"], ["E", "N", "U"])
    assert time_s.shape == (3, 256)
    assert np.all(time_s == np.arange(256) * 4.0)
    assert np.isfinite(values).all()
    assert np.any(values != 0, axis=(1, 2)).all()
    print(np.max(np.abs(values[1, 2])), data["unit"].item())
```

The axes of `values` are distance, component and time. The final line prints the peak absolute vertical displacement at 600 km in metres. Plot `values[1, 2]` against `time_s[1]` for that station.

```{figure} _static/examples/qseis2025-regional.png
:alt: QSEIS2025 example displacement traces at 300, 600 and 900 km from a small AK135 Green's-function library.
:width: 100%

Validated QSEIS2025 displacement at 300, 600 and 900 km over 0–1020 s since source origin. Its model, mechanism and numerical choices are shown in the script below.
```

The vector reader uses **east, north, up** when `rotate=True`. Displacement is reported in metres for the moment specified by the script. The plotting time axis must be interpreted with the example's reduction and sampling settings; it is not automatically a P-relative axis. See [scientific conventions](conventions.md) before changing these settings.

The source uses `wavelet_type=0` with 1024 custom moment-rate samples. The helper precompensates QSEIS's numerical damping, so the effective pulse has unit area and a 32 s centroid; see the [regional tutorial](backends/qseis2025.md#regional-waveforms-at-300-600-and-900-km). The library stores rate kernels, and the reader integrates them once for `output_type="disp"`.

## 4. Add strain and stress

Use a separate directory because the output flags change the computed library:

```bash
python examples/qseis2025.py --regional --observables all --output-dir examples/output/qseis2025-regional-tensors
```

The script requests displacement, strain and stress directly from the reader and saves 0–1020 s of each. The saved strain/stress arrays have shape `(3, 6, 256)`. With geographic rotation enabled, symmetric tensors are stored as `[EE, EN, EU, NN, NU, UU]`; U is the same upward vertical component called Z elsewhere in the code. Strain is dimensionless and stress is in pascals for the chosen source moment. These curves are a small workflow example, not a convergence study.

## 5. Reuse a finished example

For the same model, geometry and output flags:

```bash
python examples/qseis2025.py --regional --output-dir examples/output/qseis2025-regional --reuse
```

Use a fresh output directory after changing calculation parameters. Reuse reloads the existing model and data and writes `summary-reuse.json`; it does not prove that existing files match newly selected scientific settings.

## The complete script

Run `examples/qseis2025.py` from the repository root. Keep `common.py`,
`source_time_function.py` and `spectral_settings.py` alongside it. Use
`--regional` for the 300, 600 and 900 km stations shown above. For a quick
installation check, omit that flag and use the shorter calculation below.

```{literalinclude} ../examples/qseis2025.py
:language: python
:linenos:
```

## Shorter introductory calculation

Without `--regional`, the same script runs a lighter calculation at 30, 60 and 90 km with 0.5 s sampling. It exports 0–100 s, giving 201 samples, from a 256-sample native library and completes in seconds:

```console
python examples/qseis2025.py --output-dir examples/output/qseis2025
```

See the [QSEIS2025 tutorial](backends/qseis2025.md) for its figures and the [backend comparison](guides/backend-comparison.md) for cross-backend results and limitations.

## Continue

- [QSEIS2025 details](backends/qseis2025.md): time functions, observables and numerical settings.
- [Read and process a library](guides/reading.md): interpolation, rotation, filtering and resampling.
- [Choose another backend](backends/index.md): static deformation and spherical Earth calculations.
- [Validation record](validation.md): measured example results and platform coverage.
