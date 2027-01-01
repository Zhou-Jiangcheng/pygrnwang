# Migrating from QSEIS06 to QSEIS2027

**Deprecated and not recommended for new calculations.** Use [QSEIS2027](qseis2027.md) for a layered half-space. Keep the original library intact and [build a new library](../first-library.md) in a separate directory.

## Read the existing library

`seek_qseis06` reads `disp`, `velo` or `acce` at the nearest source depth, receiver depth and distance. It has no `interpolate_type` argument. QSEIS06 has a separate reader outside `read_syn`. With `rotate=True` the rows are east, north and up. Use `only_seismograms=False` to check which node was selected.

A vector library contains no offset traces for spatial differentiation. If the library was built with `pre_process_qseis06_strain_rate`, retain the offset groups and `noQ.nd` for the finite-difference readers. Spatial velocity gradients give strain rates and, through the constitutive law, stress rates. Applying the same operations to displacement gives strain and stress. The radial step `k_dr` times distance vanishes on the axis. Depth offsets can cross a material interface.

## Match the old calculation

- Translate `free_surface=True` to `free_surface=0` in QSEIS2027. Both include the free surface.
- The bundled QSEIS06 fixes the Gaussian source-radius ratio at 0.05. Set `source_radius_ratio=0.05` for a comparison. Setting it to zero changes the spatial source.
- Recover the sampling rate from `(sampling_num - 1) / time_window`. With positive `time_reduction_velo`, use the distance on the receiver radius when Earth flattening is active.
- Check the native wavelet. Type 1 stores rates, type 2 stores integrated quantities and type 0 requires the original custom samples.

First compare the same three motion components at a stored node. For strain or stress, enable direct tensor output in QSEIS2027. Check shear signs and compare like units before attributing a difference to the solver. See [component conventions](../conventions.md).
