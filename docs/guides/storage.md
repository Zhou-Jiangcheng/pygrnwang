# Library files and data formats

Give every backend, Earth model and numerical configuration a separate library root. The [quickstart](../quickstart.md) uses these paths relative to the working directory.

| Backend | Root | Metadata | Data read by Python |
| --- | --- | --- | --- |
| {ref}`EDSTAT2027 FULL <quick-edstat>` | `edstat-example/` | `edstat2027.json` | Six `.npy` tables |
| {ref}`QSEIS2027 <quick-qseis>` | `qseis-demo/` | `green_lib_info.json` | A waveform file per component and distance group |
| {ref}`QSSP2027 <quick-qssp>` | `qssp-demo/` | `green_lib_info.json` | A waveform file per retained moment basis and component |

## EDSTAT2027 · Static tables

Rebuild older EDSTAT2027 static libraries with the updated solver. New FULL libraries include `"quadrature_revision": 2` in `edstat2027.json`. Editing the header alone cannot correct far-field errors in the stored values.

Each FULL build fixes one receiver depth. `run_edstat2027` writes `edstat2027.inp`, runs Fortran and packs the six `edgrn.*` text tables into little-endian `float32` NumPy arrays. The metadata is written after all six tables pass the packing checks. `seek_edstat2027` uses the JSON and arrays. Keep the text tables for independent Fortran synthesis.

The nine grid entries give the radial count and bounds, source-depth count and bounds, receiver depth, and receiver-layer Lamé constants. Lengths are in metres and moduli in Pa. Arrays are indexed by **source depth, distance, field**.

| Tables | Source family | Fields per node |
| --- | --- | ---: |
| `mss.npy`, `mds.npy` | Horizontal and vertical shear moments | 10 |
| `mcl.npy`, `iso.npy` | Compensated vertical dipole and isotropic moment | 7 |
| `fz.npy` | Vertical force | 7 |
| `fx.npy` | Horizontal force | 10 |

```python
from pathlib import Path
import json
import numpy as np

root = Path("edstat-example")
meta = json.loads((root / "edstat2027.json").read_text(encoding="utf-8"))
assert meta["format"] == "EDSTAT2027-FULL-1"
nr, r0, r1, nz, z0, z1, zr, lam, mu = meta["grid"]
assert (nr, r0, r1, nz, z0, z1, zr) == (101, 0, 10000, 5, 5900, 6300, 0)
widths = {"mss": 10, "mds": 10, "mcl": 7, "iso": 7, "fz": 7, "fx": 10}
for name, width in widths.items():
    a = np.load(root / f"{name}.npy", mmap_mode="r", allow_pickle=False)
    assert a.shape == (nz, nr, width) and a.dtype == np.dtype("<f4")
    assert np.isfinite(a).all()
    print(name, a.shape, a.nbytes)
```

The six arrays contain `5 × 101 × 51 × 4 = 103020` bytes of values plus their NumPy headers. A `.npy` header carries the shape and dtype, so use `np.load`. A full scan for nonfinite entries can be expensive for large tables. The [static derivation](../backends/edstat2027-derivation.md) explains the radial fields and their azimuthal weights.

SHEAR uses three text tables (`edgrn.ss`, `edgrn.ds` and `edgrn.cl`) for dislocations. OKADA evaluates an analytical solution without a grid. Use [`run_edstat2027`](../backends/edstat2027.md) for these modes.

## QSEIS2027 · Distance groups

Dynamic depth directories use km with two decimals. Choose depths that remain distinct at this precision. In both dynamic libraries, use the recorded sampling interval and actual grid. A final distance may exceed the requested upper bound when the step does not divide the interval exactly.

QSEIS2027 writes `group_list.pkl` at the root. Beneath each `<source>/<receiver>/` pair, `0_0/` is the first distance group. Each group contains `grn.inp` and `grn_<component>.bin`. The last group may contain fewer distances than `N_each_group`.

The default dynamic waveform files are headerless native-endian `float32` streams in C order. For QSEIS2027 the axes are **distance, basis, time**. The basis order is `ex, ss, ds, cl` for P–SV and `ss, ds` for SH. In the small example, three distances and 64 samples give 3072 bytes for `grn_tr.bin` and 1536 bytes for `grn_tt.bin`.

```python
import json
from pathlib import Path

from pygrnwz.create_qseis2027_bulk import check_grnlib_qseis2027

root = Path("qseis-demo").resolve()
info = json.loads((root / "green_lib_info.json").read_text(encoding="utf-8"))
print(info["sampling_num"], info["time_window"], info["N_dist"])
print((root / "10.00" / "3.00" / "0_0" / "grn_tr.bin").stat().st_size)
problems = check_grnlib_qseis2027(str(root), check_values=True)
if problems:
    raise RuntimeError("\n".join(problems))
```

The sample count includes both endpoints. Use `time_window / (sampling_num - 1)` for the actual spacing. The builder stores this in `sampling_interval` and keeps the original request in `requested_sampling_interval`.

## QSSP2027 · Spectra and waveforms

- `qssp2027_model.dat` holds the propagation model. `green_lib_info.json` records the receiver batches.
- `GreenSpec/<source>/<receiver>/` holds the double-precision complex spectra. The first receiver directory of each batch also contains `qssp2027.inp` and the job log.
- `GreenFunc/<source>/<receiver>/<basis>/` holds waveform files ordered by **distance, time**. Each sample occupies four bytes. The native start time is `time_reduction` in seconds.

The default `basis_mode="spgrn"` omits symmetry zeros. For displacement, `mrr`, `mtt`, `mpp` and `mrt` each retain N and Z, while `mrp` and `mtp` each retain E. The [reader](reading.md) transforms these ten records into the independent basis. Mode `"full"` retains all 18 displacement records. Libraries without a mode field are read as full. Changing the mode replaces the previous waveforms.

The solver rounds `time_window / sampling_interval` to the nearest integer with ties rounded up, then adds one. The small example has three distances and 32 samples per trace, giving 384 bytes per displacement file. Inspect the north component of `mrr` before applying a source mechanism.

```python
from pathlib import Path
import numpy as np

folder = Path("qssp-demo/GreenFunc/10.00/3.00")
north = np.fromfile(folder / "mrr" / "_disp_n.bin", dtype=np.float32)
north = north.reshape(3, 32)
assert np.isfinite(north).all()
print(north.shape, north.nbytes)
```

## Dynamic travel times and output formats

Both dynamic libraries keep `noQ.nd` for [travel times](taup.md). Each `tp_table.bin` and `ts_table.bin` contains one `float32` arrival time in seconds per sampled distance. QSEIS2027 stores these under `<source>/<receiver>/` and QSSP2027 under `GreenFunc/<source>/<receiver>/`.

| Dynamic builder options | Waveforms |
| --- | --- |
| `convert_pd2bin=True, remove_pd=True` (default) | Fortran writes binary records directly |
| `convert_pd2bin=True, remove_pd=False` | Retain text and convert to binary |
| `convert_pd2bin=False` | Text only |

QSEIS2027 text files such as `ex.tr` contain a time column followed by the stations. The reader prefers binary per component and uses text when the corresponding binary file is absent. Check record sizes, finite values and representative waveforms before removing intermediate files.

## Archive and reuse

Keep the model, solver inputs, metadata, tables, basis responses, package version and processing scripts together. Check absolute paths before [resuming a moved library](parallel.md). Load task lists only from trusted libraries because pickle can execute Python code.

The {ref}`regional examples <quick-regional>` use `examples/output/qseis2027/library/` and `examples/output/qssp2027/library/` by default. Their grids and sampling differ from the small examples. The scripts write synthesized arrays, figures and `summary.json` beside the library. Use `--output-dir` to change the destination or `--reuse` to read a completed build and write `summary-reuse.json`. Keep the original library to model a new source.
