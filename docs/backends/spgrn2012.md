# Migrating from SPGRN2012 to QSSP2027

**Deprecated and not recommended for new calculations.** Use [QSSP2027](qssp2027.md) for a spherical Earth. Reconstruct the physical time axis and effective source function of the SPGRN2012 library before comparing it with a new calculation.

## Recover each trace's start time

SPGRN2012 uses a distance-dependent reduced time. For distance $r$ in km and reduction velocity $v_0$ in km/s, the stored start is $t_0+r/v_0$ rounded to the nearest second. Read the actual header and form $t_i=t_{\rm start}+i\Delta t$. Use the saved `dist_list` for the station distances.

`seek_spgrn2012` needs `tp_table.bin` and `ts_table.bin` for each depth pair under `GreenFunc`, even with `shift=False`. If these tables are missing, use `create_tpts_table` with the same model, depths and actual distances. See [TauP travel times](../guides/taup.md).

## Match the source and output

The native records are velocity responses. `source_duration=0` produces an impulse response. Check whether a moment-rate pulse was applied after the solve. For an impulse library, convolve the complete velocity record with the intended source function before integrating and cropping. Applying that source twice changes both timing and amplitude.

The old reader returns velocity with `output_type="velo"`, integrates for `"disp"` and uses a backward difference for `"acce"`. Match the stored velocity first to separate source and timing differences from integration effects.

## Move to QSSP2027

[Build a new library](../first-library.md) with `cal_spec=True` and enable velocity in `output_observables`. Choose `time_reduction` and `time_window` to cover the old traces at all distances. QSSP2027 uses a common time origin, including in `basis_mode="spgrn"`. Compare the overlapping time interval at common nodes before enabling arrival corrections or interpolation.
