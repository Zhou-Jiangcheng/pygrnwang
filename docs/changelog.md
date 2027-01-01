# Changelog

## 4.0.0

- [EDSTAT2027](backends/edstat2027.md) combines static Green functions and source synthesis. Its six FULL tables support all symmetric moments and forces. Existing five-mechanism libraries retain their original reader.
- [Finite faults](backends/finite-fault.md) share one interface across EDSTAT2027, QSEIS2027 and QSSP2027, including batched static fields at one receiver depth. QSEIS2027 and QSSP2027 also accept rectangular faults and fixed disk or Gaussian source windows.

- [EDGRN and EDCMP](backends/edgrn_edcmp.md) correct the P–SV propagator for short propagation steps and the two tilt components at zero horizontal distance for distinct depths. Recompile both programs and regenerate affected libraries. On systems without native executables in the environment's binary directory, the Python runners can use the bundled EDGRN and EDCMP executables.

- [QSEIS2027](backends/qseis2027.md) and [QSSP2027](backends/qssp2027.md)
  correct the zero-distance limits for sources and receivers at different
  depths. Rebuild affected QSEIS2027 libraries.
- QSSP2027 can estimate slowness and spherical harmonic degrees and refine
  the cutoff at each frequency. Set `max_slowness=0`, `min_harmonic=0`
  and `max_harmonic=0` for automatic bounds. The default relative tolerance
  is then `1e-4`. Recompile QSSP2027 and recompute spectra when switching
  to these [new settings](api/builders.md).
- QSSP2027 updates the adaptive cutoff and the synthesis of point-source
  traces at equal depth and nonzero distance. Recompute automatic or adaptive
  spectra and resynthesize affected fixed-degree traces. See the
  [revision 3 migration instructions](api/builders.md). The reader warns
  when a sample at the source itself enters the result.
- QSSP2027 now estimates truncation error to select the difference order
  and uses a Kummer reference when the high-degree spectrum passes a
  validation check. Resynthesize older waveforms. Compatible radial spectra
  can be reused with `cal_spec=False, check_finished=False`. See the
  [rebuilding guide](api/builders.md) for when to recompute spectra.

- QSEIS2027 and QSSP2027 now write `float32` waveform libraries directly from
  Fortran. The default builders skip intermediate text files and conversion.
  Existing binary layouts, readers and station start times are unchanged.
- When upgrading a source checkout, rebuild both executables before building
  libraries. Standalone runs still default to `--text`. Pass `--binary` for
  direct binary output.
- For [Python builds](api/builders.md), use `convert_pd2bin=False` for text
  only or `convert_pd2bin=True, remove_pd=False` to keep both formats.
  This also applies to the separate QSSP2027 MPI waveform stage.

## 3.2.0

### Building and reading Green's function libraries

- For static deformation, use [EDGRN/EDCMP](backends/edgrn_edcmp.md) in a layered elastic half-space.
- For dynamic calculations, use [QSEIS2027](backends/qseis2027.md) for a layered
  half-space or [QSSP2027](backends/qssp2027.md) for a spherical Earth.
  Both solvers share propagation across receiver depths. The package includes
  their standalone Fortran sources, Makefiles, example inputs and licenses.
  Run them with `qseis2027` or `qssp2027` and consult the bilingual manuals.
- The [Python builders](api/builders.md) support sequential, multiprocessing
  and MPI execution. Use [`read_syn`](api/readers.md) to synthesize waveforms
  with either dynamic backend.
- QSEIS06, QSEIS2025, SPGRN2012, SPGRN2020 and QSSP2020 are **not recommended**
  for new dynamic calculations. Their interfaces remain available for
  reproducibility. QSEIS2025 also gains
  [multi-depth support](backends/qseis2025-multidepth.md).
- QSEIS2027 allocates FFT arrays dynamically, removing the 8,192-sample limit.
  The default `multi` mode shares a wavenumber grid. Use `grouped` to preserve
  each depth's integration grid or `single` to run each depth separately.
- QSSP2027 defaults to `basis_mode="spgrn"`. Each displacement, velocity
  or acceleration field needs only 10 traces per source depth, receiver
  depth and distance. All 11 observables together use 140 traces instead of
  258. The `GreenSpec` and `GreenFunc` directories and record start times
  are unchanged. Use `basis_mode="full"` for the full basis or
  `GridGFCache` to reuse traces across moment tensors.

### Precision and existing libraries

- Both 2027 solvers write time and waveform values with nine significant
  digits. Waveform storage, reading and synthesis use `float32`. Propagation
  and gravity calculations retain double precision.
- QSSP2027 now integrates linear density across each spherical shell using
  both endpoint densities. The correction applies to solid and fluid layers,
  degree zero and interfaces.
- **Rebuild earlier 2027 libraries.** Recompute QSEIS2027 traces written with
  four significant digits. Converting those files cannot recover lost digits.
  For QSSP2027, regenerate spectra with `cal_spec=True` before rebuilding
  waveforms. Changing only the waveform basis allows reuse of compatible
  spectra computed with the corrected integral.
  See the [rebuild instructions](api/builders.md#rebuilding-a-library-after-the-precision-update).

## 3.1.1

- Fixed a NumPy 2.5 error in `mt2plane` that could interrupt EDCMP displacement
  calculations when converting a moment tensor to a double couple.
  You can reuse Green's function libraries built with 3.1.0.
- The English and Chinese manuals now have separate navigation and search.
  The quickstart shows how to check the time axis, component order and
  units of the saved waveforms.

## 3.1.0

### Check existing libraries before reusing them

- QSSP2020 now samples rates from the start of the record. A rounding
  error could also skip individual samples, including in integrated traces.
  Regenerate affected time series from
  compatible spectra. Remove any manual one-sample compensation.
- SPGRN reads the stored start of each record before interpolating between
  nodes. Existing files can be read again. Check the stored distance grid
  if you need uniform spacing. Rebuild libraries with a missing or invalid
  final sample on a custom coarse output grid.
- For layered EDCMP, rebuild both stages if sources at the deepest
  requested depth were ignored. EDGRN now supplies the extra interpolation
  layer. Both programs accept paths containing spaces.
- Check any QSEIS library whose input rounded a small integration tolerance
  to zero. The reader uses the actual step from the window and sample count,
  including for older metadata.

### Reading and synthesis

- Set `center_source=False` in `read_by_qssp` for native timing. The default
  keeps the half-duration advance. Direct synthesis now uses the supplied
  source location and checks its inputs and outputs before reusing files.
- Dynamic readers use the library's `noQ.nd` for arrival corrections when
  available. Missing S arrivals fall back to a P shift. The P–S interval
  can stretch without stretching the coda.
- QSEIS handles mixed ASCII and binary components and recovers reduced time
  at the receiver depth. QSEIS06 finite differences now use the correct
  central samples and azimuthal derivatives. Unsupported vector observables
  raise an error.
- Model readers validate row widths. CRUST1 and AK135 meet on the mantle
  side of the Moho. Rebuilding a TauP model invalidates cached ObsPy data.
- Moment calculations avoid integer overflow. Rotations and tapers retain
  fractional values. Geographic offsets use the short route across the
  antimeridian. Static batch queries validate slip and area lengths.

## 3.0.2

### QSEIS2025 library check with custom wavelets, 26 September 2026

- The QSEIS2025 library check reads the `output_observables` flags from the
  `OUTPUT FILES FOR GREEN'S FUNCTIONS` section of `grn.inp` instead of a fixed
  line. In 3.0.1, custom `wavelet_type=0` samples inserted into `grn.inp`
  moved the flags down, so a finished library was reported as unreadable, its
  jobs were computed twice more and the build raised `RuntimeError`.

## 3.0.1

### Installation and travel times

Version 3.0.1 supports Python 3.9+ and requires setuptools 77+ for source builds.
The TauP bridge uses a Java subprocess and compiles on demand. When a JDK is
unavailable, travel times use ObsPy. JPype is no longer a dependency. Wheels
include `TauP.jar` in the package and in the environment scripts directory.

### Memory checks, retries and library checks for every backend, 25 September 2026

- Every backend run writes `.finished` only when the executable exits with
  code 0 and without a Fortran `STOP` error message; otherwise its log goes to
  `.failed`. Previously a process killed for lack of memory, or one that
  stopped on an input error (gfortran then exits with code 0), was still
  marked finished and skipped by `check_finished=True`.
- The parallel and MPI builders of QSEIS06, QSEIS2025, EDGRN2 and EDCMP2 warn
  before any job starts when the processes running at once (per node for MPI)
  may need more than the available memory (`memory_per_job_gb`;
  Slurm/container cgroup limits count). The run goes on; jobs that run out of
  memory are computed again (below). QSSP2020 and SPGRN accept the same
  argument; their warning is off by default because their memory depends on
  the input.
- A failed job no longer stops or hangs a build. All builders run the
  remaining jobs, compute the failed ones again up to `max_retries=2` times,
  check the library and raise `RuntimeError` listing what is still missing.
  MPI builders share the failed jobs among all ranks. Ctrl+C stops a build at
  once and kills the running backend processes.
- New `check_grnlib_qseis06`, `check_grnlib_qseis2025`, `check_grnlib_qssp2020`,
  `check_grnlib_spgrn2012`, `check_grnlib_spgrn2020`, `check_grnlib_edgrn2`
  and `check_grnlib_edcmp2` check any library. A job that runs again first
  deletes its earlier output.
- Conversions skip incomplete jobs, write binary files atomically and delete
  ASCII output only after its binary file exists; they used to delete partial
  output. QSSP2020 conversion now reads strain and rotation files under their
  real names (the flag order was swapped in `output_type_list`).
- Preprocessors reject paths longer than the 160 characters the executables
  read, QSEIS `N_each_group` above 101, and EDGRN grids beyond its limits.
- SPGRN2012 sequential and MPI builders now write the travel-time tables, as
  the parallel builder did; SPGRN MPI builders update the metadata from rank 0
  only, and QSSP MPI builders no longer fail on a short last group.

### Displacement requested directly from readers, 15 September 2026

- `seek_qseis06` and `seek_qseis2025` now treat custom `wavelet_type=0`
  samples as a moment-rate function, like type 1. Non-rate outputs such as
  `disp`, `strain` and `stress` are integrated once, and `acce` is
  differentiated. Previously type 0 returned the stored rate kernels for
  every requested output type.
- The regional QSEIS examples request `disp`, `strain` and `stress` directly.
  SPGRN2012 applies the analytic 64 s source to every Green function in
  `library-source-matched/` and reads `disp` from it; rebuild outputs of the
  previous SPGRN2012 example before reuse. Reruns matched the earlier QSEIS
  arrays to roundoff; SPGRN2012 differed by relative L2 `2.3e-7`, changing its
  900 km comparison value from 0.0534% to 0.0535%.
- The Quickstart now presents the 300/600/900 km QSEIS2025 calculation.
  Figure legends and titles identify QSEIS06 and SPGRN2012 as deprecated.

### Fresh displacement and stress comparison, 15 September 2026

- Added a new five-backend displacement comparison and QSEIS2025/QSSP2020
  six-component stress at 300/600/900 km, with fresh AK135-FC libraries,
  source/receiver depths 10/1 km, 0.25 s sampling, a common 2 Hz Nyquist band
  and a normalized 1.25 s source. Added full-window and strong-wave plots,
  downloadable arrays/metrics/model and a portable replotting script.
- Documented the isolated QSEIS06 zero-smoothing control and matched-radius
  equality with QSEIS2025. Distinguished Gaussian wavenumber smoothing from
  the temporal STF, common continuous integration from native direct outputs,
  and timing diagnostics from the unshifted comparison metrics.
- Added a Chinese result summary and preserved the previous 64 s comparison
  separately. Standard tutorial parameters and QSEIS2025's introductory
  100 s crop remain unchanged; the new scientific record is Windows-only.

### Earlier tutorial documentation

- Unified all five regional examples at a 0.125 Hz Nyquist limit, with verified
  native frequency grids, the same mechanism, moment and physical 64 s source.
  SPGRN2012 now uses its native impulse branch and an analytic forward source
  convolution over the complete FFT period before integration and cropping.
- Added a QSEIS2025 `--regional --point-source` control to quantify its default
  frequency-dependent Gaussian spatial smoothing. Matched frequency limits and
  temporal sources alone did not remove the regional QSEIS/spherical residuals;
  the new comparison records both the remaining error and the spatial-source test.

- Recalculated SPGRN2020 with its complete-wavefield option and QSSP2020 with
  harmonic settings 2000/8000 after identifying insufficient low-frequency
  cutoffs in the initial examples. Added convergence evidence, corrected
  harmonic-parameter documentation and plotted SPGRN2020 on its native
  source-origin time axis.
- Added QSEIS06/QSEIS2025 `--regional` calculations at 300/600/900 km, with a
  4092 s native window and 0–1020 s exports. The default QSEIS2025 introduction
  retains its 0–100 s crop. Added a reproducible five-backend comparison.
- Matched regional QSEIS's effective source time function to SPGRN2020 using
  1024 custom moment-rate nodes with numerical damping precompensated. Kept
  the source's unit area and 32 s centroid, read rate kernels explicitly, and
  integrated them once in the examples before updating the comparison.
  Recorded that the remaining QSEIS/SPGRN2020 differences increased to about
  12.7–23.0%, ruling out the previous STF mismatch as their main explanation.

- Marked QSEIS06 and SPGRN2012 as deprecated in pygrnwang. This release directed users to QSEIS2025 and SPGRN2020 respectively. See [backend selection](backends/index.md) for current guidance. Existing interfaces and tutorials remain available. Migration requires rebuilding libraries and validating the replacement backend's settings and output conventions.

- Added an English user guide and API reference, with Chinese installation and QSEIS2025 quickstart pages.
- Added small executable tutorials for QSEIS2025, QSEIS06, SPGRN2012, SPGRN2020, QSSP2020 and EDGRN/EDCMP.
- Cropped the default QSEIS2025 introductory displacement, strain and stress arrays and figures to 0–100 s inclusive (201 samples at 0.5 s). The native 127.5 s, 256-sample Green's library and other backend examples retain their original windows.
- Documented coordinate/component order, source normalization, time reduction, waveform units and solver-specific limitations.
- Added strict documentation checks and example validation.

## 3.0.0

Version 3.0.0 required Python 3.11+ and setuptools 68+ for source builds.
The Java TauP interface used JPype.

For earlier versions, see the [repository history](https://github.com/Zhou-Jiangcheng/pygrnwang/commits/main/).
