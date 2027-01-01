# Library layout and data formats

Keep each backend and numerical configuration in a separate library root.
`green_lib_info.json` describes the grid, sample interval, time window and
other parameters required by the corresponding reader. It is part of the
data, not a disposable cache.

## Recommended 2027 layouts

The [2027 builders](../api/builders.md) write native-endian `float32` waveform streams directly. There are no record markers, time columns or headers. Keep the timing and geometry metadata with the library. For `numpy.fromfile`, reshape in C order.

| Backend | File within a job | Shape |
| --- | --- | --- |
| QSEIS2027 | `grn_<component>.bin` | `(distances, bases, samples)`. The basis order is `ex, ss, ds, cl` for P–SV or `ss, ds` for SH. |
| QSSP2027 | One `.bin` per retained moment and component | `(distances, samples)`. The native Green spectra keep their own double-precision complex format. |

[QSEIS2027](../backends/qseis2027.md) groups distances within each pair of source and receiver depths. Its time sample count is dynamic. [QSSP2027](../backends/qssp2027.md) retains `GreenSpec` and `GreenFunc` with six RTP directories per depth pair. The default `basis_mode="spgrn"` stores only the independent components, while `"full"` retains all components. An unmarked library is full. Keep the JSON file with the data so the reader can distinguish structural zeros from missing traces.

For each polar vector the four directories mrr, mtt, mpp and mrt contain N and Z. The other two, mrp and mtp, contain E only. This gives ten records per distance. Each stored record has the original `time_reduction` and float32 sample order. The ten SPGRN basis rows are formed when reading. Rebuilding with a different basis replaces the existing waveforms.

## Backend directories

| Backend | Important paths beneath its library root |
| --- | --- |
| QSEIS2027 | `<source:.2f>/<receiver:.2f>/<group>_<offset>/grn.inp` and basis output files |
| QSSP2027 | `GreenSpec/<source:.2f>/<receiver:.2f>/` contains the spectra. The first receiver folder of each batch holds `qssp2027.inp` and the job log. `GreenFunc/<source:.2f>/<receiver:.2f>/<tensor-source>/` contains waveforms. |
| EDGRN | `edgrn2/<receiver:.2f>/`, including `edgrn.ss`, `edgrn.ds` and `edgrn.cl` |
| EDCMP | `edcmp2/<source:.2f>/<receiver:.2f>/<basis-index>/`, with five basis indices |
| Library metadata | `green_lib_info.json` describes the grid. QSEIS2027 also writes `group_list.pkl`. QSSP2027 stores the receiver batches in the JSON file and writes `qssp2027_model.dat`. Both retain `noQ.nd` for travel times. |

Depth directory names have two decimal places. Choose depths that remain
distinct after this formatting; otherwise separate requested depths can
refer to the same directory. QSEIS distances are grouped to limit one
backend job's receiver count. The first group is `0_0`.

The actual sampled distance grid can extend beyond an input upper bound
when the interval does not divide the range exactly. Query the computed
grid recorded in metadata rather than inferring a different grid with an
unmatched `linspace`.

## Check a binary record

In the QSEIS2027 [first library](../first-library.md), `grn_tr.bin` holds
three distances, four basis sources and 64 samples, or 3,072 bytes. The
tangential file `grn_tt.bin` holds two basis sources and uses 1,536 bytes.

```python
import json
from pathlib import Path

from pygrnwang.create_qseis2027_bulk import check_grnlib_qseis2027

root = Path("qseis-demo").resolve()
info = json.loads((root / "green_lib_info.json").read_text(encoding="utf-8"))
print(info["sampling_num"], info["time_window"], info["N_dist"])
print((root / "10.00" / "3.00" / "0_0" / "grn_tr.bin").stat().st_size)
problems = check_grnlib_qseis2027(str(root), check_values=True)
if problems:
    raise RuntimeError("\n".join(problems))
```

In the QSSP2027 example, each displacement file contains three distances
and 32 samples, or 384 bytes. Inspect the north component of the `mrr`
basis before [synthesizing a waveform](reading.md) for a specific source.

```python
from pathlib import Path
import numpy as np

folder = Path("qssp-demo/GreenFunc/10.00/3.00")
north = np.fromfile(folder / "mrr" / "_disp_n.bin", dtype=np.float32)
north = north.reshape(3, 32)
assert np.isfinite(north).all()
print(north.shape, north.nbytes)
```

## ASCII and binary

QSEIS ASCII files use source-type prefixes such as `ex`, `ss`, `ds`, `cl`
and observable extensions. Conversion writes `grn_<component>.bin`.
These binary arrays use `float32`, grouped by distance, basis source and
time as expected by the matching reader.

In full mode, QSSP2027 writes each selected component for
all six spherical moment bases, `mrr, mtt, mpp, mrt, mrp, mtp`. In compact
mode QSSP2027 omits the symmetry zeros. Text conversion removes the time
column and writes receiver-major `float32` data.

EDCMP `hs.disp`, `hs.strain`, `hs.stress` and `hs.tilt` are static output
tables. Conversion writes `float32` component arrays and, where the bulk
converter is used, combined grids for efficient bulk lookup. The main
reader can read the per-basis data.

Use the matching package converter and reader. Raw `numpy.fromfile`
without the exact layout can silently produce plausible but incorrectly
ordered data. Binary files are not self-describing, and native Fortran
record structure/byte order can depend on how a backend was built. Keep
the executable/package version and metadata with archived data.

## Conversion and cleanup

For QSEIS2027 and QSSP2027, `convert_pd2bin=True, remove_pd=True` selects
direct binary output. To retain both formats, set `remove_pd=False` and
leave conversion enabled. Use `convert_pd2bin=False` for text only.

EDCMP sequential creation does not perform the bulk conversion automatically;
call `convert_pd2bin_edcmp2_all` explicitly if it is required. Its tutorial
shows the complete sequence.

Before removing ASCII, confirm that the binary reader reproduces the expected
array shape, finite values and representative traces. Do not move only the
`.bin` files while leaving the metadata or required travel-time tables behind.

## Travel-time files and trusted libraries

Python-created `tp_table.bin`/`ts_table.bin` store one `float32` time per
distance. Look under `<source:.2f>/<receiver:.2f>/` for QSEIS2027 and
`GreenFunc/<source:.2f>/<receiver:.2f>/` for QSSP2027. SPGRN2020 `tptable.dat`/`tstable.dat` instead contain native
Fortran onset/takeoff/slowness records; use their designated reader.

The task-group `.pkl` files are internal serialized Python task lists.
Only run preprocessing/creation against libraries you created or trust,
because loading pickle can execute Python code. For sharing scientific
results, include neutral arrays, model text and JSON metadata alongside
the full library when practical.

## Tutorial artifacts

The [command-line examples](../cli.md) use `examples/output/qseis2027/`
and `examples/output/qssp2027/` by default. Each directory contains the
`library/` subdirectory, saved arrays, PNG figures and `summary.json`.
Use `--output-dir` to select a separate location and `--reuse` to read a
completed tutorial run. Reuse writes `summary-reuse.json` and preserves
the original construction report. Figures show the saved arrays; the summary
reports shape, finite-value checks, elapsed time and output size.

The shorter [first-library examples](../first-library.md) use the roots
`qseis-demo/` and `qssp-demo/` directly. Their distance grids and sampling
intervals differ from those of the command-line examples.
