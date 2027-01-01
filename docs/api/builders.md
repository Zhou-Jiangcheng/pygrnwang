# Library preparation and execution

For static calculations in a layered elastic half-space, we recommend [EDGRN and EDCMP](../backends/edgrn_edcmp.md). For dynamic calculations, we recommend [QSEIS2027](../backends/qseis2027.md) for a layered half-space and [QSSP2027](../backends/qssp2027.md) for a spherical Earth.

QSEIS06, QSEIS2025, SPGRN2012, SPGRN2020 and QSSP2020 are **not recommended** for new dynamic calculations. Their interfaces remain available for existing libraries.

Prepare inputs first, run a matching executor, then read the outputs. All paths passed to executors should be absolute. Use the backend tutorials to select numerical parameters and to understand model and spectrum reuse.

Resolve library paths before starting a build. Inspect the result files and solver logs after execution. For MPI, install `mpi4py` and follow the [parallel execution guide](../guides/parallel.md) to choose the rank count.

## 2027 builders

Import the QSEIS2027 functions from `pygrnwang.create_qseis2027_bulk`
and the QSSP2027 functions from `pygrnwang.create_qssp2027_bulk`.

| Step | QSEIS2027 | QSSP2027 |
| --- | --- | --- |
| Prepare the grid | `pre_process_qseis2027` | `pre_process_qssp2027` |
| Build sequentially | `create_grnlib_qseis2027_sequential` | `create_grnlib_qssp2027_sequential` |
| Build with local workers | `create_grnlib_qseis2027_parallel` | `create_grnlib_qssp2027_parallel` |
| Build with MPI | `create_grnlib_qseis2027_parallel_multi_nodes` | `create_grnlib_qssp2027_parallel_multi_nodes` |
| Check the result | `check_grnlib_qseis2027` | `check_grnlib_qssp2027` |

Choose one build method per library. The [first library](../first-library.md)
uses `receiver_depth_mode="multi"` for QSEIS2027 and `basis_mode="spgrn"`
for QSSP2027. The [regional comparison](../guides/backend-comparison.md)
uses the same stations in both solvers. Pass `check_values=True` to the
checker to scan binary samples for non-finite values. An empty list means
all file and sample checks passed.

| Builder options | Waveform files |
| --- | --- |
| `convert_pd2bin=True, remove_pd=True` (default) | Fortran writes `float32` binaries directly, without an intermediate waveform table. |
| `convert_pd2bin=False` | Write text only. |
| `convert_pd2bin=True, remove_pd=False` | Write text, then convert it and retain both copies. |

These options apply to the sequential, multiprocessing and MPI builders, including the QSSP waveform stage. Standalone programs default to `--text`. Use `--binary` at the command line or `binary=True` with `call_qseis2027` and `call_qssp2027`. Rebuild older executables before using the direct path. Use `check_finished=True` only with unchanged inputs and receiver batches. See [storage layouts](../guides/storage.md).

### QSSP2027 harmonic truncation

In `pre_process_qssp2027`, zero selects automatic estimation for each of the first three parameters independently.

| Parameter | Zero | Positive value |
| --- | --- | --- |
| `max_slowness` | Estimate from the velocity model and depth geometry | Specify slowness in s/km |
| `min_harmonic` | Estimate the low-frequency degree | Set the low-frequency baseline parameter. The sum still starts at degree zero. |
| `max_harmonic` | Let the solver choose the upper degree | Enforce a hard ceiling of at least 12 and at least `min_harmonic` |
| `harmonic_tolerance` | Disable adaptive refinement | Refine using a relative spectral tolerance below one |

Omitting `harmonic_tolerance` or passing `None` selects `1e-4` when any of the first three settings is zero. Three positive settings retain the original fixed schedule. The tolerance controls the radial spectrum. Verify waveform accuracy separately, especially for near-source stress.

Recompile QSSP2027 before building a library. The builder records the resolved tolerance and `spectral_revision=3` in `green_lib_info.json`. Automatic bounds, adaptive truncation and point sources with a receiver at the source depth require `QSSP2027 spectral revision 3` in the solver log. The builder rejects an older executable for these jobs.

- For automatic or adaptive jobs, rerun preprocessing and use `cal_spec=True` after upgrading or changing the bounds or tolerance.
- With fixed bounds and zero tolerance, resynthesize same-depth point-source traces. Use `cal_spec=False, check_finished=False` if the radial spectra are compatible.
- For a point source at the receiver depth, the full-wave solver can sum the fitted high-degree reference at positive epicentral distances using its Abel limit. At **zero distance and equal depth** the point-source response is singular. The builder and reader issue a `RuntimeWarning` and retain the truncated value. Check which nodes enter interpolation, even for a request at positive distance. See the [QSSP2027 tutorial](../backends/qssp2027.md).

If any frequency bins reach the degree ceiling or the path filter before meeting the tolerance, Python emits one `RuntimeWarning` per affected batch and retains the results. Inspect the individual bins in `GreenSpec/<source>/<first receiver>/qssp2027.log`. A separate `qssp2027-reuse.log` records synthesis from automatic or adaptive spectra so that the original convergence report remains available. A completed batch may still require a finer calculation.

### Rebuilding a library after the precision update

In text mode both 2027 backends write nine significant digits for time and waveform columns. Binary waveforms use four bytes per sample. New metadata records `waveform_dtype="float32"` and `waveform_digits=9`. The solver uses double precision for propagation and gravity. QSSP intermediate spectra retain their native complex double format.

For QSEIS2027, repeat preprocessing with the original model and grid and rebuild affected waveforms. The runner checks output precision in the solver log. Converting four-digit text to binary cannot restore the missing precision.

For QSSP2027, use `cal_spec=True` if the spectra predate the gravity integration correction for linear density layers or the spectrum settings have changed. With separate MPI stages, run the spectrum stage first. If only the waveform basis or angular summation method changed, reuse compatible spectra with `cal_spec=False, check_finished=False`.

### QSEIS2027 builder signatures

Import these functions from `pygrnwang.create_qseis2027_bulk`. The [first library](../first-library.md) provides a complete set of arguments for a three-depth calculation. The preprocessor returns the per-depth job groups. Each builder writes the library to disk.

```{eval-rst}
.. autofunction:: pygrnwang.create_qseis2027_bulk.pre_process_qseis2027

.. autofunction:: pygrnwang.create_qseis2027_bulk.create_grnlib_qseis2027_sequential

.. autofunction:: pygrnwang.create_qseis2027_bulk.create_grnlib_qseis2027_parallel

.. autofunction:: pygrnwang.create_qseis2027_bulk.create_grnlib_qseis2027_parallel_multi_nodes

.. py:function:: pygrnwang.create_qseis2027_bulk.check_grnlib_qseis2027(path_green, check_values=False)

   Check the travel-time tables and selected waveforms in a QSEIS2027 library.
   Pass the library root as ``path_green``. Set ``check_values=True`` to scan the
   binary waveforms for non-finite samples. The result is a list of problems,
   empty if all checks pass. This function shares its implementation with
   :func:`pygrnwang.create_qseis2025_bulk.check_grnlib_qseis2025`.
```

### QSSP2027 builder signatures

Import these functions from `pygrnwang.create_qssp2027_bulk`. The preprocessor writes the model, depth batches, input files and travel-time tables. Each builder writes to the prepared library root. For the two-stage MPI workflow, compute the spectra first and then synthesize the waveforms.

```{eval-rst}
.. autofunction:: pygrnwang.create_qssp2027_bulk.pre_process_qssp2027

.. autofunction:: pygrnwang.create_qssp2027_bulk.create_grnlib_qssp2027_sequential

.. autofunction:: pygrnwang.create_qssp2027_bulk.create_grnlib_qssp2027_parallel

.. autofunction:: pygrnwang.create_qssp2027_bulk.create_grnlib_qssp2027_parallel_multi_nodes

.. autofunction:: pygrnwang.create_qssp2027_bulk.create_grnlib_qssp2027_spec_parallel_multi_nodes

.. autofunction:: pygrnwang.create_qssp2027_bulk.create_grnlib_qssp2027_func_parallel_multi_nodes

.. autofunction:: pygrnwang.create_qssp2027_bulk.check_grnlib_qssp2027
```

## EDSTAT2027

Build a static library and optionally evaluate all sources in one call. See [EDSTAT2027](../backends/edstat2027.md) for the input conventions.

```{eval-rst}
.. autofunction:: pygrnwang.edstat2027.run_edstat2027
```

## create_edgrn_bulk

```{eval-rst}
.. autofunction:: pygrnwang.create_edgrn_bulk.pre_process_edgrn2
```

```{eval-rst}
.. autofunction:: pygrnwang.create_edgrn_bulk.create_grnlib_edgrn2_sequential
```

```{eval-rst}
.. autofunction:: pygrnwang.create_edgrn_bulk.create_grnlib_edgrn2_parallel
```

```{eval-rst}
.. autofunction:: pygrnwang.create_edgrn_bulk.create_grnlib_edgrn2_parallel_multi_nodes
```

```{eval-rst}
.. autofunction:: pygrnwang.create_edgrn_bulk.check_grnlib_edgrn2
```

## create_edcmp_bulk

```{eval-rst}
.. autofunction:: pygrnwang.create_edcmp_bulk.pre_process_edcmp2
```

```{eval-rst}
.. autofunction:: pygrnwang.create_edcmp_bulk.create_grnlib_edcmp2_sequential
```

```{eval-rst}
.. autofunction:: pygrnwang.create_edcmp_bulk.create_grnlib_edcmp2_parallel
```

```{eval-rst}
.. autofunction:: pygrnwang.create_edcmp_bulk.create_grnlib_edcmp2_parallel_multi_nodes
```

```{eval-rst}
.. autofunction:: pygrnwang.create_edcmp_bulk.convert_pd2bin_edcmp2_all
```

```{eval-rst}
.. autofunction:: pygrnwang.create_edcmp_bulk.check_grnlib_edcmp2
```

## create_qseis06_bulk

**Deprecated backend: QSEIS06.** Use QSEIS2027 for new calculations. Rebuild the Green library and revalidate numerical settings, source and time conventions, and results when migrating.

```{eval-rst}
.. autofunction:: pygrnwang.create_qseis06_bulk.pre_process_qseis06
```

```{eval-rst}
.. autofunction:: pygrnwang.create_qseis06_bulk.pre_process_qseis06_strain_rate
```

```{eval-rst}
.. autofunction:: pygrnwang.create_qseis06_bulk.create_grnlib_qseis06_sequential
```

```{eval-rst}
.. autofunction:: pygrnwang.create_qseis06_bulk.create_grnlib_qseis06_parallel
```

```{eval-rst}
.. autofunction:: pygrnwang.create_qseis06_bulk.create_grnlib_qseis06_parallel_multi_nodes
```

```{eval-rst}
.. autofunction:: pygrnwang.create_qseis06_bulk.convert_pd2bin_qseis06_all
```

```{eval-rst}
.. autofunction:: pygrnwang.create_qseis06_bulk.check_grnlib_qseis06
```

## create_qseis2025_bulk

```{eval-rst}
.. autofunction:: pygrnwang.create_qseis2025_bulk.pre_process_qseis2025
```

```{eval-rst}
.. autofunction:: pygrnwang.create_qseis2025_bulk.create_grnlib_qseis2025_sequential
```

```{eval-rst}
.. autofunction:: pygrnwang.create_qseis2025_bulk.create_grnlib_qseis2025_parallel
```

```{eval-rst}
.. autofunction:: pygrnwang.create_qseis2025_bulk.create_grnlib_qseis2025_parallel_multi_nodes
```

```{eval-rst}
.. autofunction:: pygrnwang.create_qseis2025_bulk.convert_pd2bin_qseis2025_all
```

```{eval-rst}
.. autofunction:: pygrnwang.create_qseis2025_bulk.check_grnlib_qseis2025
```

## create_spgrn2012_bulk

**Deprecated backend: SPGRN2012.** Use QSSP2027 for new calculations. Rebuild the Green library and revalidate numerical settings, source and time conventions, and results when migrating.

```{eval-rst}
.. autofunction:: pygrnwang.create_spgrn2012_bulk.pre_process_spgrn2012
```

```{eval-rst}
.. autofunction:: pygrnwang.create_spgrn2012_bulk.create_grnlib_spgrn2012_sequential
```

```{eval-rst}
.. autofunction:: pygrnwang.create_spgrn2012_bulk.create_grnlib_spgrn2012_parallel
```

```{eval-rst}
.. autofunction:: pygrnwang.create_spgrn2012_bulk.create_grnlib_spgrn2012_parallel_multi_nodes
```

```{eval-rst}
.. autofunction:: pygrnwang.create_spgrn2012_bulk.check_grnlib_spgrn2012
```

## create_spgrn2020_bulk

```{eval-rst}
.. autofunction:: pygrnwang.create_spgrn2020_bulk.pre_process_spgrn2020
```

```{eval-rst}
.. autofunction:: pygrnwang.create_spgrn2020_bulk.create_grnlib_spgrn2020_sequential
```

```{eval-rst}
.. autofunction:: pygrnwang.create_spgrn2020_bulk.create_grnlib_spgrn2020_parallel
```

```{eval-rst}
.. autofunction:: pygrnwang.create_spgrn2020_bulk.create_grnlib_spgrn2020_parallel_multi_nodes
```

```{eval-rst}
.. autofunction:: pygrnwang.create_spgrn2020_bulk.check_grnlib_spgrn2020
```

## create_qssp2020_bulk

```{eval-rst}
.. autofunction:: pygrnwang.create_qssp2020_bulk.pre_process_qssp2020
```

```{eval-rst}
.. autofunction:: pygrnwang.create_qssp2020_bulk.create_grnlib_qssp2020_sequential
```

```{eval-rst}
.. autofunction:: pygrnwang.create_qssp2020_bulk.create_grnlib_qssp2020_parallel
```

```{eval-rst}
.. autofunction:: pygrnwang.create_qssp2020_bulk.create_grnlib_qssp2020_spec_parallel_multi_nodes
```

```{eval-rst}
.. autofunction:: pygrnwang.create_qssp2020_bulk.create_grnlib_qssp2020_func_parallel_multi_nodes
```

```{eval-rst}
.. autofunction:: pygrnwang.create_qssp2020_bulk.convert_pd2bin_qssp2020_all
```

```{eval-rst}
.. autofunction:: pygrnwang.create_qssp2020_bulk.check_grnlib_qssp2020
```
