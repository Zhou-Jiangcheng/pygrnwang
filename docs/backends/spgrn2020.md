# Migrating from SPGRN2020 to QSSP2027

**SPGRN2020 is not recommended for new calculations.** [QSSP2027](qssp2027.md) can store ten independent records for each polar vector using `basis_mode="spgrn"`. This setting selects the moment-tensor basis. Each solver keeps its own files and time convention.

## Recover the P-referenced window

In SPGRN2020, `green_before_p` is the requested lead time $t_{\rm lead}$ before direct P. The solver rounds $t_P-t_{\rm lead}$ to the nearest second. Use the start written in each trace header and the actual `dist_list` and `samples_num` in `green_lib_info.json`. The travel-time tables `tptable.dat` and `tstable.dat` have Fortran record markers. Their slowness is in s/m.

`seek_spgrn2020` returns the native window by default. `before_p` requests a new window at read time. `pad_zeros=True` places the first sample at the earthquake origin. These two options are mutually exclusive. `shift=True` corrects travel times for the requested geometry. Leave it off when checking the original time axis.

## Compare equivalent quantities

Ten velocity responses generate the three components. The reader integrates resampled velocity for `disp` and takes a backward difference for `acce`. QSSP2027 stores the selected physical quantities separately. For a comparison of velocity, enable `velo` at build time. Use `rotate=True` for east, north and up in both readers.

[Rebuild with QSSP2027](../first-library.md) using `cal_spec=True` and a common `time_reduction` and `time_window` wide enough for all stations. Match the source duration and radius, attenuation, bandwidth, gravity and mode switches. SPGRN2020 uses `max_slowness=0` for a full wavefield. QSSP2027 can estimate the slowness and harmonic degrees when all three bounds are zero. Check [truncation and convergence](qssp2027-derivation.md) for the new grid.

Compare the common physical time span before requesting P-relative windows. For repeated synthesis, use `GridGFCache` and `synthesize_from_cache` from the module matching each library. Recreate the cache after rebuilding.
