# Regional waveforms with QSEIS2027 and QSSP2027

Use the [small library examples](first-library.md) to check an installation.
The regional calculation below places both receivers and sources at the same coordinates in the two models. It saves displacement, strain and stress at three distances.

## Build the libraries

Install [pygrnwang from source](installation.md) with the native programs and Matplotlib.
Run the following commands from the repository root. Each calculation can run independently.

```console
python examples/qseis2027.py
python examples/qssp2027.py
```

QSEIS2027 flattens the upper part of AK135 into a layered half-space.
QSSP2027 uses the full spherical model. Allow several GB of free space for the spherical spectra.
The scripts use a source at 10 km depth, a receiver at 3 km depth and distances of 300, 600 and 900 km.

## Read the waveforms

Each solver writes a library under `examples/output/<backend>/library/`.
The parent directory contains the model, `summary.json` and a PNG and NPZ for each of `disp`, `strain` and `stress`.
For the east–east stress at the middle station, read distance index 1 and component index 0.

```python
import numpy as np

for name in ("qseis2027", "qssp2027"):
    with np.load(f"examples/output/{name}/stress.npz") as data:
        assert data["distance_km"][1] == 600
        assert data["components"][0] == "EE"
        t, stress = data["time_s"][1], data["values"][1, 0]
        i = np.argmax(np.abs(stress))
        print(name, t[i], stress[i], data["unit"].item())
```

The printed value retains its sign at the time of maximum absolute stress.
The output covers 0–510 s at 2 s intervals. Times are relative to the earthquake origin.

## Compare or reuse the results

```console
python examples/compare_backends.py
```

Open `examples/output/backend-comparison/disp.png`, `strain.png` and `stress.png`.
The [waveform comparison](guides/backend-comparison.md) explains how the source pulses and time grids are matched.
To synthesize the same records again, append `--reuse` to the corresponding build command.
Use a fresh `--output-dir` for different input parameters.

For static displacement, follow [EDGRN and EDCMP](backends/edgrn_edcmp.md).
