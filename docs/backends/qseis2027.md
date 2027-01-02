# QSEIS2027 · Waves in a layered half-space

Use QSEIS2027 for time series in a horizontally layered half-space. At each source depth a batch can share wave propagation across receivers while retaining each receiver's local material, distance and stress.

{ref}`Quickstart <quick-qseis>` · [Python](#qseis-python) · [Standalone Fortran](#qseis-fortran) · [Mathematical derivation](qseis2027-derivation.md) · [Finite faults](finite-fault.md)

```{toctree}
:hidden:
:maxdepth: 2

Mathematical derivation <qseis2027-derivation>
```

(qseis-mode)=
## Choose a receiver-depth mode

**multi** is the default for new libraries. For each source depth and distance group it takes the deepest required model and finest wavenumber spacing. A batch can span receivers above, below and level with the source. Test numerical convergence before comparing different batch definitions.

**grouped** keeps each receiver’s original truncation and grid. It shares propagation only across compatible profiles. Use it to check an existing single-depth library. One invocation can contain many solves if all grids differ.

**single** runs the original inputs separately. Use this mode when depths require different wavelets or models. Older libraries without a mode field retain this scheduling policy.

(qseis-python)=
## Build and read a library in Python

Run this example from a pygrnwz checkout with its QSEIS2027 interface installed. Use a fresh output directory. The six-column Earth model is in that checkout. Each distance group runs once for all six depths.

```python
from pathlib import Path
import numpy as np
from pygrnwz.create_qseis2027_bulk import (
    pre_process_qseis2027, create_grnlib_qseis2027_sequential,
    check_grnlib_qseis2027,
)
from pygrnwz.read_qseis2027 import seek_qseis2027

if __name__ == "__main__":
    root = Path.cwd()
    model = root / "docs/_static/models/model-ak135fc.nd"
    out = root / "examples/output/qseis2027_depth_demo"
    assert model.is_file() and not out.exists()
    lib = str(out)
    pre_process_qseis2027(
        processes_num=2, path_green=lib, path_nd=str(model),
        event_depth_list=[10], receiver_depth_list=[0, 3, 7, 13, 20, 24],
        receiver_depth_mode="multi", receiver_depth_batch_size=None,
        dist_range=[15, 45], delta_dist=15, N_each_group=2,
        time_window=31.5, sampling_interval=0.5,
        output_observables=[1, 1, 1, 1, 1],
        flat_earth_transform=True, earth_model_layer_num=24,
        wavelet_type=2, wavelet_duration=4, time_reduction_velo=8.0,
        source_radius_ratio=0.05, wavenumber_sampling_rate=12,
        eps_estimate_wavenumber=1e-6,
    )
    create_grnlib_qseis2027_sequential(lib, remove_pd=True)
    assert check_grnlib_qseis2027(lib, check_values=True) == []
    stress = seek_qseis2027(
        path_green=lib, event_depth_km=10, receiver_depth_km=7,
        az_deg=37, dist_km=30, srate=2, output_type="stress",
        focal_mechanism=[1e16, 2e16, 3e16, 4e16, 5e16, 6e16],
        rotate=True, pad_zeros=True,
    )
    assert stress.shape == (6, 64) and np.isfinite(stress).all()
    print(stress.shape, np.max(np.abs(stress), axis=1))
```

The result has six rows in EE, EN, EU, NN, NU, UU order and 64 samples in Pa. With pad_zeros=True the reduction shift is rounded to samples and padded with zeros.

For an existing library, set `lib` to its root and start at the `seek_qseis2027` call. For stress rate set `output_type="stress_rate"`. Each requested observable must have been enabled during construction.

### Source shape

For a disk library, replace the radius ratio argument in the example above with `source_shape="disk", source_radius=2.0`. Use `source_shape="gaussian", source_radius=2.0` for a Gaussian or `source_shape="point"` for unsmoothed point bases. Both `pre_process_qseis2027` and `create_inp_qseis2027` accept these keywords. Omission retains the adaptive ratio of 0.05. An explicit shape sets the effective ratio to zero. The library metadata records the chosen shape and scale, and resumed runs compare the input of the entire depth batch. To sum point responses over a finite fault later, start with a point library to avoid smoothing the same area twice.

(qseis-fortran)=
## Run the standalone Fortran program

The commands below use the default `--text` mode. Append `--binary` to the executable for direct [binary Green’s function output](../guides/storage.md). The example writes `grn_z0002_szz.bin` for the second depth with shape `(3, 6, 128)` in NumPy. Use text for arbitrary-source synthesis and replay. The Python builder selects four moment sources and writes binary waveforms by default.

Run the following commands from the pygrnwz source root. Standalone Fortran runs do not require Python.

### Build and launch

On Linux and Windows, install GNU Fortran and GNU Make, then run `make -C fortran_src_codes/qseis2027_src` from the repository root. The program reads the input path from standard input and writes into its working directory. Keep paths within 160 characters and use a fresh directory.

```bash
make -C fortran_src_codes/qseis2027_src
mkdir run_depths && cd run_depths &&
  echo ../fortran_src_codes/qseis2027_src/qseis_multi.inp | ../fortran_src_codes/qseis2027_src/qseis2027.bin
```

```powershell
# PowerShell
make -C fortran_src_codes/qseis2027_src
$src = (Resolve-Path .\fortran_src_codes/qseis2027_src).Path
$inp = (Resolve-Path .\fortran_src_codes/qseis2027_src\qseis_multi.inp).Path
New-Item -ItemType Directory -Path .\run_depths -ErrorAction Stop
Set-Location -LiteralPath .\run_depths
$inp | & (Join-Path $src "qseis2027.exe")
```

### Receiver depth and distance records

The first data record in `qseis_multi.inp` is a 10 km source depth. The next five records appear below. For a scalar run replace the first two lines below with a single numeric depth and retain the distance records.

```text
MULTI 6
0 3 7 13 20 24
0 1
3
10 45 80
```

`MULTI 6` requests six depths. The allowed count is 1–500. The list can span lines without intervening comments. The pair `0 1` means irregular distances in km, followed by a trace count of 3. For uniform spacing use `1 1` and supply endpoints. A second switch of 0 selects degrees.

The replacement block below preserves individual grids. The multi-depth option `2 1` selects uniform km profiles. After the common trace count provide one pair of endpoints per depth. For one trace repeat its distance.

```text
GROUPED 2
0 7
2 1
3
15.000000 45.000000
14.983519 44.950557
```

In the default `--text` mode the example writes 558 waveform files and `layered_model.dat`. Depth indices follow input order. For example, `ss_z0002.szz` is at 3 km and `ss_z0005.szz` at 20 km.

### Input records and outputs

Supply the following records after receiver distances. Copy `qseis_multi.inp` and edit its values. Keep the placeholder records for empty zero and pole lists. The `getdata` routine skips comment lines starting with a hash. Keep comments out of lists read directly as numbers.

**01  Time.** `0 63.5 128` gives start, window in seconds and sample count. In `1 0` the second entry is reduction speed in km/s. A nonpositive value disables reduction. With first entry 0 the second is in seconds per degree. Use 1–101 traces and at least two samples. The padded FFT length must fit a signed 32-bit integer.

**02  Wavenumber.** Enter the difference order 0–4, then tolerance and radius ratio, four slowness corners, sampling factor and anti-alias factor. Use `0 0 0 0` for automatic search. Setting `source_radius_ratio=0` removes smoothing and calls for new high-wavenumber convergence checks.

**03  Boundary and filters.** Surface mode 0 keeps reflections, 1 removes them and 2 adds amplitude correction for surface receivers only. Enter path switch and depth, then the number of partial-wave intervals and their bounds and removal codes. Codes 1–4 suppress upgoing P, downgoing P, upgoing SV and downgoing SV respectively.

**04  Source spectrum and instrument.** Enter duration and type, followed by count and samples for type 0. Supply complex gain, zero count and complex list, then pole count and list. Keep each count at or below 10.

**05  Basis sources.** Six switches and six stems follow the {ref}`six source bases <qseis-sources>`. The five observable switches select motion, volumetric strain, strain, stress and rotation. Use `0 0 0 1 0` for stress alone. This gives stress rate for type 1 and stress for type 2.

**06  Optional synthesis.** Select 0 for none. For 1 give six moment entries and a stem. For 2 give isotropic, CLVD and double-couple moments, strike, dip, rake and stem. For 3 give north, east and down forces in N and a stem. Then enter azimuth switch and angles in degrees. Switch 0 uses one angle, otherwise give one per trace. For selectors 1–3 with all six bases off, the solver reads existing ASCII bases. Selector 4 instead integrates the patches described in the {ref}`finite-source derivation <qseis-finite>`. Preserve names, distances and depth order.

**07  Model.** Give the flattening switch, three resolutions and row count. Each row contains index, depth, P speed, S speed, density, $Q_P,Q_S$. End with the receiver model count. Zero reuses the main structure, otherwise provide rows in the same format.

### Source windows and rectangular faults

For adaptive smoothing give the cutoff tolerance and radius ratio in the wavenumber record. For a fixed source shape, replace that pair with **one** of these lines. The last field is a distance in km.

```text
1e-6 0 point 0
1e-6 0 gaussian 2
1e-6 0 disk 2
```

The second entry must be zero. A Gaussian has infinite support, so a width of 2 km and a disk radius of 2 km give different fields. For source and receiver at equal depth check convergence against the slowness band and the wavenumber step. A finite cutoff alone does not resolve a source singularity.

Run `fortran_src_codes/qseis2027_src/qseis_fault.inp` with `--text` as in the standalone example above. In section 6 of the input deck set the six basis flags to zero and retain their stems. In section 7 use the following lines before the azimuth switch.

```text
4 2 'fault'
-2 0 8 4 2 20 42 75 1e16 0 2 2 2.5 1 0.5
4 -3 9 2 1 35 56 -10 3e15 1.3 1 1 0 0 0
```

Selector 4 takes the number of patches and the output stem. Each patch occupies one line of at most 180 characters. The 15 fields in order are

```text
north east depth L W strike dip rake M0 t0 Nx Ny Vr ah bh
```

Lengths and depths are in km, angles in degrees, $M_0$ in N m, $t_0$ in s and $V_r$ in km/s. The example gives the first patch four quadrature points and starts the second at 1.3 s. Rows may have different mechanisms and moments. A single row represents a uniform patch. A point row uses $L=W=0$ and $N_x=N_y=1$. Timing, scalar moments and rupture speeds are nonnegative, and dip lies between 0° and 90°.

The initial source depth is a placeholder. Use a flat model, solid source cells, one shared receiver range list in km, zero reduction velocity, no separate receiver model, no path or phase filters and surface mode 0 or 1. Stations may use different reference azimuths. Keep receivers away from the quadrature points. For multiple depths, `MULTI` shares a grid within each memory batch and `GROUPED` processes depths separately. The example writes `fault_z0002.szz` for vertical normal stress at 3 km.

(qseis-storage)=
## Output components, storage and memory

### File extensions and Python output names

The list follows the Fortran component index. A direction suffix `t` denotes transverse, and motion file `tt` stores transverse motion. File `tv` stores volumetric strain or its rate. The `volume` reader returns volumetric strain. There is no separate `volume_rate` reader option.

```text
 1- 3   tz   tr   tt                   disp / velo / acce
 4      tv                             volume
 5-10   ezz  ezr  ezt  ett  err  ert   strain / strain_rate
11-16   szz  szr  szt  stt  srr  srt   stress / stress_rate
17-19   oz   or   ot                   rota / rota_rate
```

After synthesis, displacement, velocity and acceleration use m, m/s and m/s². Volumetric strain and strain are dimensionless. Stress uses Pa and rotation rad. Rates divide these units by seconds. The four moment sources give $12\times4+7\times2=62$ files per depth. The two force sources add 31, for $6\times93=558$ waveform files across six depths with full output.

Preprocessing retains per-depth `grn.inp`, `group_list.pkl`, `green_lib_info.json`, `noQ.nd` and each depth pair’s `tp_table.bin` and `ts_table.bin`. Supply increasing depth nodes distinct after rounding to two decimals. One stress file in the Python example is `10.00/7.00/0_0/grn_szz.bin`.

### Record layout and resumption

For zero-based distance index $i$, the group is $\lfloor i/N_g\rfloor$ and the local trace is $u=i\bmod N_g$, with $N_g=$ `N_each_group`. Each float32 component file is ordered by distance, basis and time. Sample $n$ of basis $b$ has byte offset

$$
\operatorname{offset}=4[(u n_b+b)n_t+n],\quad n_b=\begin{cases}2&\text{ss, ds}\\4&\text{ex, ss, ds, cl}.\end{cases}\tag{44}
$$

With per-depth inputs ready, the low-level call `call_qseis2027(10, [0, 3, 7], 0, lib)` writes ASCII for distance group 0 only. Custom samples for `wavelet_type=0` must agree across all depths in a batch.

New libraries set `waveform_dtype` to `float32`. Waveforms, arrival tables and synthesized traces use four bytes per sample. A replay reads the stored float32 bases, so it can differ slightly from direct synthesis. Rebuild old four-digit libraries in a fresh directory.

The transverse group in the {ref}`source synthesis <qseis-rotation>` uses two bases. Readers prefer binary per component and fall back to ASCII. With `interpolate_type=1` trilinear interpolation in source depth, receiver depth and distance precedes synthesis and rotation. Grid metadata still refers to the nearest point. Rate conversion follows resampling.

Replace the sequential runner by `create_grnlib_qseis2027_parallel` for local workers. For MPI preprocess once and run `create_grnlib_qseis2027_parallel_multi_nodes` on all ranks. Temporary indexed files are checked before publication. With `check_finished=True`, complete batches are skipped. Partial batches rerun on the original grid and publish only incomplete depths. Rebuild after model or batch changes. Markers do not validate input provenance.

### Memory per process

Let $n_c$ count retained source–component pairs, $B$ the internal batch size and $n_r$ traces. At 16 bytes per complex double, the main array sizes in bytes and the batch bound are

$$
\begin{aligned}M_{\rm bank}&=16n_fn_r n_c B,\quad B_{\max}=\max(1,\lfloor2^{26}/(n_fn_r n_c)\rfloor),\\ M_{\rm field}&=16(6)(6)B(512+2p_d),\quad M_{\rm FFT}=32n_fn_r+24n_f,\\ M_{\rm grns}&=112n_fn_r I_s,\quad M_t=4n_t I_r.\end{aligned}\tag{45}
$$

FFT and wavelet buffers follow the grid. Library runs transform the packed spectra directly. Set $I_s=1$ for mechanism synthesis and $I_r=1$ for waveform replay, zero otherwise. Replay skips propagation and FFT. A single depth may exceed the 1 GiB target. Allow up to 256 MiB for Bessel values plus model and other work arrays. The setting `memory_per_job_gb=1.4` is advisory. Each worker needs its own memory. Reduce workers, batch size or traces per group as needed.

(qseis-checks)=
## Accuracy, performance and diagnostics

Build a reference by running each receiver depth separately. Compare MULTI and GROUPED with that reference using the same model, distances, sampling and compiler options.

### Error metrics

For each observable, combine components, traces, depths and samples in matching order. Compute unit-moment and unit-force errors separately in float64. Use absolute error for a zero reference.

$$
E_{\rm rel}=\frac{\|G_{\rm test}-G_{\rm ref}\|_2}{\|G_{\rm ref}\|_2},\qquad S=\frac{\operatorname{median}(t_{\rm ref})}{\operatorname{median}(t_{\rm test})}.\tag{46}
$$

```python
import numpy as np

def relative_l2(reference, candidate):
    a = np.asarray(reference, dtype=np.float64).ravel()
    b = np.asarray(candidate, dtype=np.float64).ravel()
    assert a.shape == b.shape and np.isfinite([a, b]).all()
    if np.linalg.norm(a) == 0:
        raise ValueError("Zero reference, use an absolute error")
    return np.linalg.norm(b - a) / np.linalg.norm(a)
```

### Speed and repeatability

Alternate the two configurations. Use the median of at least three elapsed times, including process startup and output.

Let $P$ denote shared propagation cost and $C$ the per-depth integration, transform and output cost. For $B$ depths the ideal speedup is $B(P+C)/(P+BC)$. Additional nodes, higher cutoffs, memory limits and disk throughput affect actual timings.

### Zero distance and interfaces

At zero distance use distinct source and receiver depths. To check the {ref}`axial limit <qseis-axis>`, compare with nearby positive distances at the same difference order. For an interface stress, also calculate the limits from above and below.

### Where to look first

**Speed.** Inspect `Depth batch` in `.finished`. Path or partial-wave filters, a separate receiver structure, surface correction mode 2 and reuse of existing bases use single profiles. `GROUPED` can also yield singletons if all grids differ.

**Waveforms.** Check tensor order, flattened distances, reduction origin, wavelet type and units. Verify nearly zero surface traction, volumetric strain equal to the strain trace and no transverse response for an axisymmetric source. Vary wavenumber sampling, cutoff tolerance, window and source radius separately. The radius also changes physical smoothing.

**Interrupted jobs.** Inspect `.failed`, source-match warnings and file integrity. Retain the same grid for a retry. The limits `lmax=500` and `nbsjmax=80000` bound homogeneous layers and wavenumbers. Recompile after changes to `qsglobal.h`.
