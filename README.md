<p align="center">
  <a href="https://zhou-jiangcheng.github.io/pygrnwang/"><img src="https://zhou-jiangcheng.github.io/pygrnwang/_static/pygrnwang.svg" alt="pygrnwang" width="380" /></a>
</p>

<p align="center">
  <a href="https://github.com/Zhou-Jiangcheng/pygrnwang"><img alt="Code size" src="https://img.shields.io/github/languages/code-size/Zhou-Jiangcheng/pygrnwang" /></a>
  <a href="https://github.com/Zhou-Jiangcheng/pygrnwang/actions/workflows/docs.yml"><img alt="Documentation" src="https://img.shields.io/github/actions/workflow/status/Zhou-Jiangcheng/pygrnwang/docs.yml?label=docs" /></a>
  <a href="https://zhou-jiangcheng.github.io/pygrnwang/installation.html"><img alt="Python 3.9+" src="https://img.shields.io/badge/Python-3.9%2B-3776AB" /></a>
  <a href="https://github.com/Zhou-Jiangcheng/pygrnwang/blob/main/LICENSE"><img alt="License" src="https://img.shields.io/github/license/Zhou-Jiangcheng/pygrnwang" /></a>
</p>

<h2 align="center">
  <a href="https://github.com/Zhou-Jiangcheng/pygrnwang">pygrnwang</a> &mdash; Seismic Green’s functions in Python<br />for static deformation, seismograms and stress histories
</h2>

<p align="center">
  <strong>English</strong> · <a href="https://github.com/Zhou-Jiangcheng/pygrnwang/blob/main/README.zh-CN.md">简体中文</a><br />
  <a href="https://zhou-jiangcheng.github.io/pygrnwang/">English documentation</a> ·
  <a href="https://zhou-jiangcheng.github.io/pygrnwang/zh/">中文手册</a> ·
  <a href="https://zhou-jiangcheng.github.io/pygrnwang/changelog.html">Changelog</a>
</p>

## Features

Use **EDSTAT2027 or EDGRN/EDCMP for static deformation** and **QSEIS2027 or QSSP2027 for dynamic calculations**. [Finite faults](https://zhou-jiangcheng.github.io/pygrnwang/backends/finite-fault.html) share one synthesis interface across EDSTAT2027, QSEIS2027 and QSSP2027. For a given Earth model, source depth and receiver grid, reuse the library to change the focal mechanism or azimuth.

| Recommended solver | Earth model | Worked example | Standalone Fortran |
| --- | --- | --- | --- |
| [EDSTAT2027](https://zhou-jiangcheng.github.io/pygrnwang/backends/edstat2027.html) | Static elastic half-space | [Full moments and forces](https://github.com/Zhou-Jiangcheng/pygrnwang/blob/main/examples/edstat2027.py) | [Fortran](https://github.com/Zhou-Jiangcheng/pygrnwang/tree/main/fortran_src_codes/edstat2027_src) |
| [EDGRN/EDCMP](https://zhou-jiangcheng.github.io/pygrnwang/backends/edgrn_edcmp.html) | Layered elastic half-space | [Static displacement at three stations](https://github.com/Zhou-Jiangcheng/pygrnwang/blob/main/examples/edgrn_edcmp.py) | [EDGRN](https://github.com/Zhou-Jiangcheng/pygrnwang/tree/main/fortran_src_codes/edgrn2.0_src) · [EDCMP](https://github.com/Zhou-Jiangcheng/pygrnwang/tree/main/fortran_src_codes/edcmp2.0_src) |
| [QSEIS2027](https://zhou-jiangcheng.github.io/pygrnwang/backends/qseis2027.html) · [Derivation](https://zhou-jiangcheng.github.io/pygrnwang/backends/qseis2027-derivation.html) | Layered half-space | Stress at 30 km, six components | [Repository](https://github.com/Zhou-Jiangcheng/qseis2027) · [PDF](https://zhou-jiangcheng.github.io/pygrnwang/_static/manuals/QSEIS2027-en.pdf) |
| [QSSP2027](https://zhou-jiangcheng.github.io/pygrnwang/backends/qssp2027.html) · [Derivation](https://zhou-jiangcheng.github.io/pygrnwang/backends/qssp2027-derivation.html) | Spherical Earth | Displacement at 300 km, three components | [Repository](https://github.com/Zhou-Jiangcheng/qssp2027) · [PDF](https://zhou-jiangcheng.github.io/pygrnwang/_static/manuals/QSSP2027-en.pdf) |

- **Static deformation.** EDGRN computes static Green’s functions. EDCMP uses them to calculate displacement, strain, stress and tilt from fault slip.
- **Multiple receiver depths.** QSEIS2027 and QSSP2027 share propagation calculations across receiver depths. Run jobs sequentially or [in parallel with multiprocessing or MPI](https://zhou-jiangcheng.github.io/pygrnwang/guides/parallel.html).
- **Waveform synthesis.** Supply a moment tensor or a double couple to [`read_syn`](https://zhou-jiangcheng.github.io/pygrnwang/guides/reading.html). QSSP2027 supports 11 observable families. Its compact basis stores 10 traces for displacement and 20 for stress.
- **Binary libraries.** QSEIS2027 and QSSP2027 write `float32` waveforms directly. Readers and synthesis return `float32` arrays. Propagation and gravity integration use double precision.

These backends build on Rongjiang Wang’s Fortran programs. QSEIS06, QSEIS2025, SPGRN2012, SPGRN2020 and QSSP2020 are **not recommended for new dynamic calculations**. The [regional examples](https://github.com/Zhou-Jiangcheng/pygrnwang/blob/main/examples/README.md) compare [QSEIS2027 and QSSP2027](https://zhou-jiangcheng.github.io/pygrnwang/guides/backend-comparison.html) at the same stations.

## Quick install

To install the release used in these examples, activate a Python 3.9+ environment and run

```bash
python -m pip install "pygrnwang==4.0.0"
```

A matching wheel includes the compiled solvers. If pip selects the source distribution, you need `gfortran`. To work with the examples in a Git checkout, install from source instead.

```bash
git clone https://github.com/Zhou-Jiangcheng/pygrnwang.git
cd pygrnwang
python -m pip install -e .
python -c "import pygrnwang; print(pygrnwang.__version__)"
```

If you previously installed QSSP2027, check for `QSSP2027 spectral revision 3` in `qssp2027.log` after building a library. On Linux and macOS, the builders look for the solver in the active environment’s `bin` directory before checking the package. The builders compute travel times with Java TauP when both `java` and `javac` are available, otherwise with ObsPy. See the [installation guide](https://zhou-jiangcheng.github.io/pygrnwang/installation.html).

### Build and read your first library

Both examples build a library for a source at 10 km and multiple receiver depths, then read the waveforms at 3 km depth. Start with the [step-by-step guide](https://zhou-jiangcheng.github.io/pygrnwang/first-library.html) or expand the scripts below.

<details>
<summary><strong>Run the QSEIS2027 stress and QSSP2027 displacement examples</strong></summary>

<!-- examples-start -->

## Prepare a shared model

Run this block once in an empty working directory. Choose either solver and save its build and read blocks as separate Python scripts in the same directory. Run the build script first. To reuse a matching library, set `root` in the read script and skip the creation steps.

The examples use AK135-FC velocities and densities with constant `Qp=600` and `Qs=300`. The short records and coarse grids keep the examples small. Check convergence over your target frequency band before interpreting waveforms.

```python
from pathlib import Path
from pygrnwang.ak135fc import s as ak135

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

### Read and synthesize stress

In `10.00/3.00/0_0` the first two directories give the source and receiver depths. The last selects a distance group. Within that group, `start_count=1` selects the second distance, 30 km. Inspect the basis responses, then use `read_syn` to apply the source mechanism and rotate the output.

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
assert stress.shape == (6, 64) and stress.dtype == np.float32
assert np.isfinite(stress).all()
print(stress.shape, stress.dtype, time_s[[0, -1]])
```

The result is a `(6, 64) float32` array in Pa, ordered `EE, EN, EU, NN, NU, UU`. The 2 Hz record spans 0 to 31.5 s. Set `output_type="disp"` in `read_syn` for three displacement components.

### QSEIS2027 at zero epicentral distance

Use $r=0$ only for distinct source and receiver depths. Let $d$ be their absolute depth difference in metres after any Earth flattening, $k$ the wavenumber and $p_d$ the difference order set by `slowness_int_algorithm` (default 0). The [axial strain and stress formulas](https://zhou-jiangcheng.github.io/pygrnwang/backends/qseis2027-derivation.html) in Eq. (47) use the following weight and Bessel function limit.

- For $p_d=0$, the geometric weight is $g(0)=1$.
- For $p_d>0$ and $d>0$, the weight is $g(0)=d^{-2p_d}$.
- In both cases, $\lim_{r\to 0}\frac{J_1(kr)}{r}=\frac{k}{2}$.

If an older solver omitted $g(0)$, rebuild the distance groups containing $r=0$ before using horizontal strain or stress with $p_d>0$. The volumetric term already contains the factor, so a single multiplier cannot correct the entire stress tensor.

## QSSP2027

### Build a spherical Earth library

Use the full model for four receiver depths (0, 3, 10 and 15 km) at distances of 300, 600 and 900 km. QSSP2027 stores spectra in `GreenSpec` and waveforms in `GreenFunc`. Use `cal_spec=False` to reuse spectra only when the spectral inputs match.

**The fixed degree settings of 60 and 800 keep this example small.** To let QSSP2027 estimate the slowness and harmonic degrees, set `max_slowness=0`, `min_harmonic=0` and `max_harmonic=0` in the call below. This enables adaptive truncation with `harmonic_tolerance=1e-4` by default. Recompute spectra after changing these settings. Check convergence separately for displacement and stress at the distances and frequencies of interest.

For receivers at the source depth, use positive distances for point-source calculations. At zero distance, the point-source response is singular. The [builder and reader](https://zhou-jiangcheng.github.io/pygrnwang/api/builders.html) retain its truncated value and issue a warning.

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

### Read and synthesize displacement

Read ten independent basis traces for a receiver at 3 km depth and 300 km distance. To model another earthquake at the same source depth, change `focal_mechanism` and call `read_syn` again.

```python
from pathlib import Path
import numpy as np
from pygrnwang.read_qssp2027 import seek_basis_qssp2027
from pygrnwang.read_syn import read_syn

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

<!-- examples-end -->

</details>

<details>
<summary><strong>Storage, output formats and upgrading a library</strong></summary>

- Keep `green_lib_info.json` with the depth and distance directories. Check [components, units and time](https://zhou-jiangcheng.github.io/pygrnwang/conventions.html) before comparing traces.
- For [text output](https://zhou-jiangcheng.github.io/pygrnwang/api/builders.html), set `convert_pd2bin=False`. To keep both formats, use `convert_pd2bin=True, remove_pd=False`. Standalone runs default to text and accept `--binary`.
- The default QSSP2027 `basis_mode="spgrn"` stores 10 traces per motion quantity, 20 per symmetric tensor, 8 per rotation quantity and 4 for the gravimeter response. Use `basis_mode="full"` for the full basis.
- Rebuild older four-significant-digit QSEIS2027 waveforms to recover precision. For QSSP2027 spectra built before the linear-density gravity correction, recompute with `cal_spec=True`.

</details>

### QSSP2027 at zero distance and adaptive summation

When the source and receiver differ in depth, both `spgrn` and `full` support `dist_km=0`. In a fixed east–north–up frame, changing the azimuth at zero distance should leave the synthesized waveforms unchanged to rounding precision. A point source and a receiver at the same physical location are singular.

For full wavefields, QSSP2027 estimates truncation error at each frequency from two cutoffs and uses it to select the difference orders (0, 1 or 2). When a point-source reference passes a held-out spectral test, the solver sums it analytically and applies differencing to the residual. Both storage modes use this same algorithm and preserve the along-profile direction across 90° on the reference meridian. Check `Kummer fits` and the degrees actually computed in the solver log.

At equal depth and positive distance, the fitted reference is evaluated in the Abel limit. With a mixed grid the solver processes the coincident node separately.

After upgrading to spectral revision 3, rerun preprocessing. For automatic bounds or adaptive truncation, recompute spectra with `cal_spec=True`. With fixed bounds and zero tolerance, resynthesize same-depth point-source traces and any traces predating the zero-distance and adaptive summation updates. Use `cal_spec=False, check_finished=False` only with compatible radial spectra. See [Sections 7 and 9–10 of the derivation](https://zhou-jiangcheng.github.io/pygrnwang/backends/qssp2027-derivation.html) for the numerical methods and [Section 18 of the manual](https://zhou-jiangcheng.github.io/pygrnwang/backends/qssp2027.html) for library upgrades.

## Licenses

See the [Python package license](https://github.com/Zhou-Jiangcheng/pygrnwang/blob/main/LICENSE) and the licenses included with [QSEIS2027](https://github.com/Zhou-Jiangcheng/pygrnwang/blob/main/fortran_src_codes/qseis2027_src/LICENSE) and [QSSP2027](https://github.com/Zhou-Jiangcheng/pygrnwang/blob/main/fortran_src_codes/qssp2027_src/LICENSE).

## Contact

Report a problem or suggest a change through [GitHub Issues](https://github.com/Zhou-Jiangcheng/pygrnwang/issues). For numerical questions, include the package version, solver, model, input settings and a minimal example.

## Citation

Cite the methods you used and record the software version. The [citation guide](https://zhou-jiangcheng.github.io/pygrnwang/references.html) covers travel times and other dependencies.

### QSEIS2027 references

- Wang, R. (1999). [A simple orthonormalization method for stable and efficient computation of Green’s functions](https://doi.org/10.1785/BSSA0890030733). *Bulletin of the Seismological Society of America*, 89(3), 733–741.
- Zhou, J., Wang, R., & Zhang, Y. (2026). [DynCFS: a program for modelling dynamic Coulomb failure stress changes in layered elastic media](https://doi.org/10.1093/gji/ggaf534). *Geophysical Journal International*, 244(3), ggaf534.

### QSSP2027 references

- Wang, R., Heimann, S., Zhang, Y., Wang, H., & Dahm, T. (2017). [Complete synthetic seismograms based on a spherical self-gravitating Earth model with an atmosphere–ocean–mantle–core structure](https://doi.org/10.1093/gji/ggx259). *Geophysical Journal International*, 210(3), 1739–1764.

### QSEIS / QSSP

- Wang, R., & Wang, H. (2007). [A fast converging and anti-aliasing algorithm for Green’s functions in terms of spherical or cylindrical harmonics](https://doi.org/10.1111/j.1365-246X.2007.03385.x). *Geophysical Journal International*, 170(1), 239–248.

### EDGRN / EDCMP

See the mathematical derivations for [EDGRN](https://zhou-jiangcheng.github.io/pygrnwang/backends/edgrn-derivation.html) and [EDCMP](https://zhou-jiangcheng.github.io/pygrnwang/backends/edcmp-derivation.html).

- Wang, R., Lorenzo-Martín, F., & Roth, F. (2003). [Computation of deformation induced by earthquakes in a multi-layered elastic crust—FORTRAN programs EDGRN/EDCMP](https://doi.org/10.1016/S0098-3004%2802%2900111-5). *Computers & Geosciences*, 29(2), 195–207.
