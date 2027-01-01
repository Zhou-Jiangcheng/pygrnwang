# Build and read a Green’s function library

[Install pygrnwz](installation.md) before starting. You can run either example independently.

For static displacement, stress and tilt, see the [EDSTAT2027 example](backends/edstat2027.md).

## Prepare a shared model

Run this block once in an empty working directory. Choose either solver and save its build and read blocks as separate Python scripts in the same directory. Run the build script first. To reuse a matching library, set `root` in the read script and skip the creation steps.

The examples use AK135-FC velocities and densities with constant `Qp=600` and `Qs=300`. The short records and coarse grids keep the examples small. Check convergence over your target frequency band before interpreting waveforms.

```python
from pathlib import Path
from pygrnwz.ak135fc import s as ak135

with Path("ak135-demo.nd").open("x", encoding="ascii") as model:
    for line in ak135.splitlines():
        q = " 600 300" if len(line.split()) > 1 else ""
        model.write(line + q + "\n")
```

Both libraries contain displacement and stress. Depths increase downward. Depths and distances are in kilometres. The source `[1e15, 30, 45, 90]` gives scalar moment (N·m), strike, dip and rake (degrees). The azimuth is 37° clockwise from north. For a moment tensor, use north–east–down components in the order `[Mnn, Mne, Mnd, Mee, Med, Mdd]`.

## QSEIS2027

### Build a layered half-space library

Use the first 24 numeric rows of the model. The last retained row defines the half-space. Compute all three receiver depths (0, 3 and 7 km) at distances of 15, 30 and 45 km, then check the stored samples.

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

### QSEIS2027 at zero epicentral distance

Use $r=0$ only for distinct source and receiver depths. Let $d$ be their absolute depth difference in metres after any Earth flattening, $k$ the wavenumber and $p_d$ the difference order set by `slowness_int_algorithm` (default 0). The [axial strain and stress formulas](backends/qseis2027-derivation.md) in Eq. (47) use the following weight and Bessel function limit.

- For $p_d=0$, the geometric weight is $g(0)=1$.
- For $p_d>0$ and $d>0$, the weight is $g(0)=d^{-2p_d}$.
- In both cases, $\lim_{r\to 0}\frac{J_1(kr)}{r}=\frac{k}{2}$.

If an older solver omitted $g(0)$, rebuild the distance groups containing $r=0$ before using horizontal strain or stress with $p_d>0$. The volumetric term already contains the factor, so a single multiplier cannot correct the entire stress tensor.

## QSSP2027

### Build a spherical Earth library

Use the full model for four receiver depths (0, 3, 10 and 15 km) at distances of 300, 600 and 900 km. QSSP2027 stores spectra in `GreenSpec` and waveforms in `GreenFunc`. Use `cal_spec=False` to reuse spectra only when the spectral inputs match.

**The fixed degree settings of 60 and 800 keep this example small.** To let QSSP2027 estimate the slowness and harmonic degrees, set `max_slowness=0`, `min_harmonic=0` and `max_harmonic=0` in the call below. This enables adaptive truncation with `harmonic_tolerance=1e-4` by default. Recompute spectra after changing these settings. Check convergence separately for displacement and stress at the distances and frequencies of interest.

For receivers at the source depth, use positive distances for point-source calculations. At zero distance, the point-source response is singular. The [builder and reader](backends/qssp2027.md) retain its truncated value and issue a warning.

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

## Next steps

See the [QSEIS2027](backends/qseis2027.md) and [QSSP2027](backends/qssp2027.md) manuals for solver settings and other observables. Review [component and time conventions](conventions.md) and [reader options](guides/reading.md) when changing the source.
