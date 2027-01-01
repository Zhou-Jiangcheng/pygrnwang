# Migrating from QSEIS2025 to QSEIS2027

**QSEIS2025 is not recommended for new calculations.** [QSEIS2027](qseis2027.md) retains the layered half-space formulation, supports multiple receiver depths and writes float32 waveforms directly when building a binary library.

## Identify the stored quantities

Use `seek_qseis2025` or `read_syn(method="qseis2025", ...)` for an existing library. The five `output_observables` flags select motion, volume strain, strain, stress and rotation, in that order. The reader can only synthesize families stored in the library.

- `wavelet_type=0` uses a supplied moment-rate function. Type 1 uses the built-in pulse. Both store rates, which the reader integrates when asked for displacement, strain or stress.
- Type 2 uses a smoothed step and stores integrated quantities. `wavelet_duration` counts native sampling intervals. Nonpositive values select two intervals.
- With `rotate=True` the symmetric tensor order is EE, EN, EU, NN, NU, UU. Stress is in Pa. Off-diagonal strains are tensor shear strains.

## Rebuild and compare

1. Check the actual sample interval `time_window / (sampling_num - 1)`, time reduction and flattening. The original input file records the wavelet, free surface, source-radius ratio and wavenumber controls. Check whether a small `eps_estimate_wavenumber` was rounded to zero in an older input.
2. Use `pre_process_qseis2027` and [build in a new directory](../first-library.md). Match the [depth groups](qseis2025-multidepth.md) before changing the sampling or receiver set. The 2025 solver has an 8192-sample limit. The 2027 solver sizes its time arrays at run time.
3. Use `seek_qseis2027` or `read_syn(method="qseis2027", ...)` on the new library. Check unshifted traces at common nodes first. Then test `interpolate_type=1` for trilinear interpolation if needed.

For zero epicentral distance, use distinct source and receiver depths. Recompute axial strain and stress with the [QSEIS2027 axis limits](qseis2027-derivation.md) before using them in a new analysis.
