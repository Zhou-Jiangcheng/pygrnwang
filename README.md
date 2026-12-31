# pygrnwang

**English** · [简体中文](README.zh-CN.md) · [Documentation](https://zhou-jiangcheng.github.io/pygrnwang/) · [Release notes](docs/changelog.md)

Build seismic Green’s function libraries in Python and reuse them to synthesize waveforms for different source mechanisms and azimuths. The Fortran solvers are based on Rongjiang Wang’s programs. Both 2027 backends compute several receiver depths in a single run.

| Recommended backend | Earth model | Worked example | Standalone solver |
| --- | --- | --- | --- |
| [QSEIS2027](docs/backends/qseis2027.md) | Layered half-space | Six stress components at 30 km | [Source](fortran_src_codes/qseis2027_src) · [Manual (PDF)](docs/_static/manuals/QSEIS2027-en.pdf) |
| [QSSP2027](docs/backends/qssp2027.md) | Spherical Earth | Three displacement components at 300 km | [Source](fortran_src_codes/qssp2027_src) · [Manual (PDF)](docs/_static/manuals/QSSP2027-en.pdf) |

**Not recommended for new calculations** — QSEIS06, QSEIS2025, SPGRN2012, SPGRN2020, QSSP2020 and EDGRN/EDCMP. Their [examples](examples) remain available for reproducibility. EDGRN/EDCMP handles a separate static deformation problem.

## Install

Use Python 3.9 or later. These examples target **pygrnwang 4.0.0**. If a matching wheel is available, install it in your active environment.

```bash
python -m pip install "pygrnwang>=4.0.0"
python -c "import pygrnwang; print(pygrnwang.__version__)"
```

For bulk calculations on Linux and macOS, use an editable installation so the runners can locate the solver executables. From the repository root, with `gfortran` on your path, run `python -m pip install -e .`. See the [installation guide](docs/installation.md) for compilers and platform details. Travel times use Java TauP when `java` and `javac` are available, with ObsPy as a fallback.

<!-- examples-start -->

## Prepare the model once

Run the following block in a new working directory. Choose either backend below and run its build and read blocks as separate Python scripts in that directory. The scripts create new files and directories and stop if they already exist. To reuse a matching library, skip setup and building and set `root` in the read script.

The model uses the bundled AK135-FC velocities and densities with **constant** `Qp=600` and `Qs=300`. These short windows and coarse grids demonstrate the workflow. Check the model, frequency band and numerical convergence for your application.

```python
from pathlib import Path
from pygrnwang.ak135fc import s as ak135

with Path("ak135-demo.nd").open("x", encoding="ascii") as model:
    for line in ak135.splitlines():
        q = " 600 300" if len(line.split()) > 1 else ""
        model.write(line + q + "\n")
```

Both examples use a 10 km source depth and store displacement and stress. Depths increase downward. Distances and depths are in kilometres. In `read_syn`, `[1e15, 30, 45, 90]` specifies scalar moment (N·m), strike, dip and rake (degrees). The source-to-receiver azimuth is 37° clockwise from north. A six-component moment tensor uses the north–east–down order `[Mnn, Mne, Mnd, Mee, Med, Mdd]`.

## QSEIS2027

### Build a layered half-space library

Keep the first 24 numeric rows of the model, skipping interface labels. The last retained row defines the half-space in the input model. Receiver depths are 0, 3 and 7 km and distances are 15, 30 and 45 km. The final check inspects the stored samples.

```python
from pathlib import Path
from pygrnwang.create_qseis2027_bulk import (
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

### Read stress kernels and synthesize stress

The directory `10.00/3.00/0_0` selects the source depth, receiver depth and distance group. Within that group, `start_count=1` selects the second distance (30 km). The low-level reader returns component names and basis responses. `read_syn` applies the source mechanism and rotates the result.

```python
from pathlib import Path
import numpy as np
from pygrnwang.read_qseis2027 import read_time_series_qseis2027_bin
from pygrnwang.read_syn import read_syn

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
assert stress.shape == (6, 64) and np.isfinite(stress).all()
print(stress.shape, stress.dtype, time_s[[0, -1]])
```

Expect `(6, 64) float32` in pascals, ordered `EE, EN, EU, NN, NU, UU`. The 64 samples span 0 to 31.5 s at 2 Hz. For displacement, set `output_type="disp"` in `read_syn` and expect three rows.

## QSSP2027

### Build a spherical Earth library

Use the full model for receiver depths of 0, 3, 10 and 15 km and distances of 300, 600 and 900 km. The first run computes the spectra in `GreenSpec` and writes time series in `GreenFunc`. Reuse spectra with `cal_spec=False` only when the spectral inputs match.

```python
from pathlib import Path
from pygrnwang.create_qssp2027_bulk import (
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

### Read ten basis traces and synthesize displacement

At a receiver depth of 3 km and a distance of 300 km, `seek_basis_qssp2027` returns ten independent displacement traces. The same library can be queried for other source mechanisms without rerunning the solver.

```python
from pathlib import Path
import numpy as np
from pygrnwang.read_qssp2027 import seek_basis_qssp2027
from pygrnwang.read_syn import read_syn

root = Path("qssp-demo").resolve()
basis = seek_basis_qssp2027(
    str(root), event_depth=10, receiver_depth=3, dist=300, output_type="disp",
)
print(basis.shape)

disp = read_syn(
    method="qssp2027", path_green=str(root),
    event_depth_km=10, receiver_depth_km=3, dist_km=300, az_deg=37,
    focal_mechanism=[1e15, 30, 45, 90], srate=0.25,
    output_type="disp", rotate=True,
)
time_s = -8 + np.arange(disp.shape[1]) * 4
assert disp.shape == (3, 32) and np.isfinite(disp).all()
print(disp.shape, disp.dtype, time_s[[0, -1]])
```

Expect `basis.shape == (10, 32)` and `(3, 32) float32` displacement in metres, ordered east, north, up. The 32 samples span −8 to 116 s at 0.25 Hz. For stress, set `output_type="stress"` in `read_syn` and expect six rows.

<!-- examples-end -->

## Keep and reuse a library

- Keep `green_lib_info.json` with the depth and distance directories. Both builders write `float32` binary waveforms directly from Fortran. Readers and synthesis return `float32`. Propagation and gravity integration use double precision.
- For [text output](docs/api/builders.md), set `convert_pd2bin=False`. To keep text alongside binary files, leave conversion enabled and set `remove_pd=False`. The standalone solvers default to text and accept `--binary`.
- QSSP2027 supports all 11 observable families. Its default `basis_mode="spgrn"` stores 10 traces per motion quantity, 20 per symmetric tensor, 8 per rotation quantity and 4 for the gravimeter response. Use `basis_mode="full"` for the full basis.
- Regenerate older four-significant-digit QSEIS2027 waveforms to recover precision. For QSSP2027 spectra built before the linear-density gravity correction, recompute with `cal_spec=True`.

See [component and time conventions](docs/conventions.md), [parallel builds](docs/guides/parallel.md), [library readers](docs/guides/reading.md) and [validation](docs/validation.md).

## References

Cite the methods used in your calculation and record the package version, model and numerical settings. See the [citation guide](docs/references.md) for travel times and other dependencies.

### QSEIS2027

- Wang, R. (1999). [A simple orthonormalization method for stable and efficient computation of Green’s functions](https://doi.org/10.1785/BSSA0890030733). *Bulletin of the Seismological Society of America*, 89(3), 733–741.
- Zhou, J., Wang, R., & Zhang, Y. (2026). [DynCFS: a program for modeling dynamic coulomb failure stress changes in layered elastic media](https://doi.org/10.1093/gji/ggaf534). *Geophysical Journal International*, ggaf534.

### QSSP2027

- Wang, R., Heimann, S., Zhang, Y., Wang, H., & Dahm, T. (2017). [Complete synthetic seismograms based on a spherical self-gravitating earth model with an atmosphere–ocean–mantle–core structure](https://doi.org/10.1093/gji/ggx259). *Geophysical Journal International*, 210(3), 1739–1764.

### QSEIS / QSSP

- Wang, R., & Wang, H. (2007). [A fast converging and anti-aliasing algorithm for Green’s functions in terms of spherical or cylindrical harmonics](https://doi.org/10.1111/j.1365-246X.2007.03385.x). *Geophysical Journal International*, 170(1), 239–248.

### EDGRN / EDCMP

- Wang, R. (2003). [Computation of deformation induced by earthquakes in a multi-layered elastic crust—FORTRAN programs EDGRN/EDCMP](https://doi.org/10.1016/S0098-3004%2802%2900111-5). *Computers & Geosciences*, 29(2), 195–207.
