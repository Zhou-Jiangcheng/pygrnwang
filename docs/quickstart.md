# Quickstart for static and dynamic libraries

[Install pygrnwz](installation.md) and choose one calculation. For each example, save the build and read blocks as separate Python scripts. Run them from the same empty working directory, starting with the build. To change the source mechanism within the grid, run only the read script again.

| Calculation | Library | Result |
| --- | --- | --- |
| [EDSTAT2027](#quick-edstat) | `edstat-example/` | Static stress at three surface receivers |
| [QSEIS2027](#quick-qseis) | `qseis-demo/` | Six stress traces at 30 km |
| [QSSP2027](#quick-qssp) | `qssp-demo/` | Three displacement traces at 300 km |

The two dynamic examples share a [velocity model](#quick-model) but use different grids and time windows. To compare waveforms at the same stations with a common source pulse, use the [regional example](#quick-regional).

(quick-edstat)=
## EDSTAT2027 for static deformation

### Build the six FULL tables

Each model row gives depth (m), P and S speeds (m/s) and density (kg/m³). The repeated depth at 4,000 m defines a material interface. Each grid tuple gives the number of nodes, minimum and maximum. This library covers source depths of 5,900–6,300 m and horizontal distances of 0–10,000 m for receivers at the surface.

```python
from pathlib import Path
from pygrnwz.edstat2027 import run_edstat2027

root = Path("edstat-example")
root.mkdir()
model = [
    (0,     5200, 3000, 2500),
    (4000,  5200, 3000, 2500),
    (4000,  6000, 3464, 2700),
    (12000, 6000, 3464, 2700),
]
run_edstat2027(
    root, basis="full", model=model, receiver_depth_m=0,
    distances_m=(101, 0, 10000), source_depths_m=(5, 5900, 6300),
)
assert (root / "edstat2027.json").is_file()
```

Omitting both sources and receivers builds the library without synthesizing a field. Keep `edstat2027.json` and the six `.npy` files together. To sample another receiver depth, build a separate library in a new directory.

### Sum a moment tensor and a single force

`seek_edstat2027` reads the tables directly. Positions use north, east and down (NED) in metres. Receiver pairs give north and east only. The moment tensor is in `NN, NE, ND, EE, ED, DD` order (N·m). The force vector uses NED (N).

```python
import numpy as np
from pygrnwz.edstat2027 import seek_edstat2027

sources = [
    {"position_m": (0, 0, 6000),
     "moment_tensor_nm": (1e15, -4e15, -3e15, 2e15, 5e15, 1e15)},
    {"position_m": (0, 0, 6100), "force_n": (-1e11, 3e11, -1e11)},
]
receivers = [(0, 0), (3000, 4000), (0, 10000)]
fields = seek_edstat2027("edstat-example", sources, receivers)
stress = fields["stress"]
assert stress.shape == (3, 6) and stress.dtype == np.float32
assert np.isfinite(stress).all()
print(stress[1])
```

The second row gives stress at 5 km horizontal distance in Pa. The **output** order is `NN, EE, DD, NE, ED, DN`. Each row is one station, with no time axis. The same dictionary contains `disp` in metres, `strain` (dimensionless) and `tilt` in radians. See [EDSTAT2027](backends/edstat2027.md) for the equivalent standalone calculation.

At the 5 km station, `stress[1]` should be close to `[-770, -3445, 0, 884, 0, 0]` Pa. The last two shear components and the vertical normal stress vanish at a free surface.

(quick-model)=
## Prepare the model for either dynamic solver

Run this block **once** in the working directory before either dynamic build. It creates `ak135-demo.nd` from the bundled AK135-FC velocities and densities with constant `Qp=600` and `Qs=300`. The short windows and coarse grids make these examples suitable for checking the workflow. Test convergence in your frequency band before interpreting amplitudes.

```python
from pathlib import Path
from pygrnwz.ak135fc import s as ak135

with Path("ak135-demo.nd").open("x", encoding="ascii") as model:
    for line in ak135.splitlines():
        q = " 600 300" if len(line.split()) > 1 else ""
        model.write(line + q + "\n")
```

Both libraries store displacement and stress for a source at 10 km depth. Distances and depths are in **km**. Depth increases downward. In `read_syn`, `[1e15, 30, 45, 90]` gives scalar moment (N·m), strike, dip and rake (degrees). `az_deg=37` sets the source-to-receiver azimuth clockwise from north. A six-component source uses the same NED input order as EDSTAT2027.

(quick-qseis)=
## QSEIS2027 for a layered half-space

### Build at three receiver depths

Use the first 24 numeric rows of the [shared model](#quick-model). The last retained row defines the half-space. `multi` computes receiver depths of 0, 3 and 7 km together at distances of 15, 30 and 45 km. The final check scans the stored samples for invalid values.

```python
from pathlib import Path
from pygrnwz.create_qseis2027_bulk import (
    pre_process_qseis2027,
    create_grnlib_qseis2027_sequential,
    check_grnlib_qseis2027,
)

if __name__ == "__main__":
    root = Path("qseis-demo").resolve()
    root.mkdir()
    pre_process_qseis2027(
        path_green=str(root), path_nd=str(Path("ak135-demo.nd").resolve()),
        processes_num=1, earth_model_layer_num=24,
        event_depth_list=[10], receiver_depth_list=[0, 3, 7],
        receiver_depth_mode="multi",
        dist_range=[15, 45], delta_dist=15, N_each_group=3,
        time_window=31.5, sampling_interval=0.5, time_reduction_velo=0,
        wavelet_type=2, wavelet_duration=4,
        output_observables=[1, 0, 0, 1, 0],
    )
    create_grnlib_qseis2027_sequential(str(root))
    problems = check_grnlib_qseis2027(str(root), check_values=True)
    assert not problems, problems
```

### Read and synthesize stress

In `10.00/3.00/0_0` the first two directories give the source and receiver depths. The last selects a distance group. Within that group, `start_count=1` selects the second distance, 30 km. Inspect the basis responses, then use `read_syn` to apply the source mechanism and rotate the output.

```python
from pathlib import Path
import numpy as np
from pygrnwz.read_qseis2027 import read_time_series_qseis2027_bin
from pygrnwz.read_syn import read_syn

root = Path("qseis-demo").resolve()
group = root / "10.00" / "3.00" / "0_0"
psv, sh, kernels = read_time_series_qseis2027_bin(
    group, start_count=1, output_type="stress", sampling_num=64,
)
print(psv + sh, [k.shape for k in kernels])

stress = read_syn(
    method="qseis2027", path_green=str(root),
    event_depth_km=10, receiver_depth_km=3, dist_km=30, az_deg=37,
    focal_mechanism=[1e15, 30, 45, 90], srate=2,
    output_type="stress", rotate=True,
)
time_s = np.arange(stress.shape[1]) * 0.5
assert stress.shape == (6, 64) and stress.dtype == np.float32
assert np.isfinite(stress).all()
print(stress.shape, stress.dtype, time_s[[0, -1]])
```

The result is a `(6, 64) float32` array in Pa, ordered `EE, EN, EU, NN, NU, UU`. The 2 Hz record spans 0 to 31.5 s. Set `output_type="disp"` in `read_syn` for three displacement components.

With these settings `np.max(np.abs(stress[3]))` is about 123 Pa for the north–north component. The [QSEIS2027 guide](backends/qseis2027.md) extends the calculation to six receiver depths and two distance groups.

For zero epicentral distance, choose a receiver depth different from the source depth. The {ref}`axial limit <qseis-axis>` gives the strain and stress at this geometry.

(quick-qssp)=
## QSSP2027 for a spherical Earth

### Build spectra and waveforms

Use the complete [shared model](#quick-model) for receiver depths of 0, 3, 10 and 15 km at 300, 600 and 900 km. The example fixes the harmonic degree parameters at 60 and 800 to limit the calculation. `GreenSpec` holds the spectra and `GreenFunc` holds the waveforms.

```python
from pathlib import Path
from pygrnwz.create_qssp2027_bulk import (
    pre_process_qssp2027,
    create_grnlib_qssp2027_sequential,
    check_grnlib_qssp2027,
)

if __name__ == "__main__":
    root = Path("qssp-demo").resolve()
    root.mkdir()
    pre_process_qssp2027(
        path_green=str(root), path_nd=str(Path("ak135-demo.nd").resolve()),
        processes_num=1, basis_mode="spgrn",
        event_depth_list=[10], receiver_depth_list=[0, 3, 10, 15],
        dist_range=[300, 900], delta_dist=300,
        spec_time_window=252, time_window=124, sampling_interval=4,
        time_reduction=-8, max_frequency=0.0625, max_slowness=0.3,
        anti_alias=0.01, turning_point_filter=0,
        turning_point_d1=0, turning_point_d2=6371, free_surface_filter=1,
        gravity_fc=0, gravity_harmonic=0, cal_sph=1, cal_tor=1,
        min_harmonic=60, max_harmonic=800,
        source_radius=0, source_duration=16,
        output_observables=[1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0],
    )
    create_grnlib_qssp2027_sequential(str(root), cal_spec=True)
    problems = check_grnlib_qssp2027(str(root), check_values=True)
    assert not problems, problems
```

For [automatic degree selection](backends/qssp2027.md), set `max_slowness=0`, `min_harmonic=0` and `max_harmonic=0`. The default tolerance is then `harmonic_tolerance=1e-4`. Rebuild the spectra after changing these settings. Use `cal_spec=False` only for matching spectral inputs. At the source depth use a positive distance to avoid the point-source singularity.

### Read and synthesize displacement

Read ten independent basis traces for a receiver at 3 km depth and 300 km distance. To model another earthquake at the same source depth, change `focal_mechanism` and call `read_syn` again.

```python
from pathlib import Path
import numpy as np
from pygrnwz.read_qssp2027 import seek_basis_qssp2027
from pygrnwz.read_syn import read_syn

root = Path("qssp-demo").resolve()
basis = seek_basis_qssp2027(
    str(root), event_depth=10, receiver_depth=3, dist=300, output_type="disp",
)
assert basis.shape == (10, 32)
print(basis.shape)

disp = read_syn(
    method="qssp2027", path_green=str(root),
    event_depth_km=10, receiver_depth_km=3, dist_km=300, az_deg=37,
    focal_mechanism=[1e15, 30, 45, 90], srate=0.25,
    output_type="disp", rotate=True,
)
time_s = -8 + np.arange(disp.shape[1]) * 4
assert disp.shape == (3, 32) and disp.dtype == np.float32
assert np.isfinite(disp).all()
print(disp.shape, disp.dtype, time_s[[0, -1]])
```

Expect `basis.shape == (10, 32)`. Displacement is a `(3, 32) float32` array in metres, ordered east, north, up. The 0.25 Hz record spans −8 to 116 s. Set `output_type="stress"` in `read_syn` for six stress components.

The peak absolute east displacement `np.max(np.abs(disp[0]))` is about $6.14\times10^{-8}$ m. The [QSSP2027 guide](backends/qssp2027.md) reuses this library to synthesize stress and to query cached responses.

(quick-regional)=
## Compare regional waveforms at the same stations

The [example scripts](https://github.com/Zhou-Jiangcheng/pygrnwz/tree/main/examples) build two new libraries at 300, 600 and 900 km. Both use a source at 10 km depth, receivers at 3 km depth and an azimuth of 30°. The scripts match a 32 s moment-rate pulse before saving displacement, strain and stress. QSEIS2027 flattens the upper model and QSSP2027 uses the full sphere with automatic degree selection.

Run these commands from the repository root with [Matplotlib installed](installation.md). Allow several GB for spherical spectra. Either solver can run independently. The comparison requires both outputs.

```console
python examples/qseis2027.py
python examples/qssp2027.py
python examples/compare_backends.py
```

Each solver writes a library under `examples/output/<backend>/library/`. The parent directory holds `summary.json` and PNG and NPZ files for each observable. Read the signed east–east stress at its largest absolute amplitude at the 600 km station.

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

The exported series span 0–510 s after origin at 2 s intervals. The [waveform comparison](guides/backend-comparison.md) explains how to interpret the overlays in `examples/output/backend-comparison/`. Add `--reuse` to either solver command to repeat synthesis from unchanged libraries. Use a new `--output-dir` for different build settings.

## Next steps

Check [units and component order](conventions.md) before changing the source, see [reader options](guides/reading.md) for interpolation and timing, or [sum a finite fault](backends/finite-fault.md) using the static or regional libraries.
