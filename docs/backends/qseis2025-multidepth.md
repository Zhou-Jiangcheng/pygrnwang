# Migrating QSEIS2025 libraries with multiple receiver depths

**QSEIS2025 is not recommended for new calculations.** When [moving to QSEIS2027](qseis2025.md), preserve the receiver list, its order, the distance groups and the batch size for the first comparison. A receiver at depth has its own displacement and traction. Changing a depth label on a surface record cannot supply that response.

For earlier runs, see the [QSEIS2025 multi-depth equations and file conventions](https://github.com/Zhou-Jiangcheng/pygrnwang/blob/0cdb7b8b27ab2739993a2ef5eb542c7a46cf75f8/docs/backends/qseis2025-multidepth.md).

## Recover the original depth groups

Inspect `receiver_depth_mode` and `receiver_depth_batch_size` in `green_lib_info.json`. Each depth has its own input and output folder even when propagation was shared. Check `Depth batch` in the run log for the number of receivers actually processed together.

- `single` solves each depth separately. A library without a mode field follows this convention. It also accommodates different models or source functions by depth.
- `grouped` preserves each depth's model cutoff and wavenumber spacing. Only compatible grids share propagation. Start here when comparing against separate solves.
- `multi` uses the deepest required cutoff and the finest spacing in each batch. The source matching and propagation can then be shared. The integration limit, smoothing radius, distance correction and time reduction still depend on the receiver.

## Verify the new library

In the [QSEIS2027 builder](../first-library.md), keep the old grid and select the corresponding mode. Check source and receiver depths above and below each interface. Distances are divided into groups of `N_each_group`, with at most 101 traces per group. Use `check_grnlib_qseis2027` to check the output and compare individual stored nodes at the same sampling rate.

A smaller batch reduces memory use but can change the common grid in `multi`. Recheck convergence after changing the receiver set or batch size. A completion marker indicates that output was produced under the earlier settings. Rebuild in a separate directory when the settings change.

See the [QSEIS2027 derivation](qseis2027-derivation.md) for source matching, depth recovery and axial limits, and the [solver manual](qseis2027.md) for independent Fortran use.
