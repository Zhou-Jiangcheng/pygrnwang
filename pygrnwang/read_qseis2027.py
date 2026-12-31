"""Read QSEIS2027 float32 records with the shared QSEIS time and unit conventions."""

import numpy as np

from .read_qseis2025 import (
    get_outfile_name_list,
    read_time_series_qseis2025_ascii as read_time_series_qseis2027_ascii,
    read_time_series_qseis2025_bin as read_time_series_qseis2027_bin,
    seek_qseis2025,
)


def seek_qseis2027(
    path_green, event_depth_km, receiver_depth_km, az_deg, dist_km,
    focal_mechanism, srate, output_type="disp", rotate=True, before_p=None,
    pad_zeros=False, shift=False, only_seismograms=True, model_name=None,
    green_info=None, interpolate_type=0, freq_band=None, butter_order=4,
    zero_phase=False,
):
    """Return float32 waveforms, retaining arrival and grid metadata when requested."""
    result = seek_qseis2025(
        path_green, event_depth_km, receiver_depth_km, az_deg, dist_km, focal_mechanism, srate,
        output_type, rotate, before_p, pad_zeros, shift, only_seismograms, model_name,
        green_info, interpolate_type, freq_band, butter_order, zero_phase,
    )
    if only_seismograms:
        return result.astype(np.float32, copy=False)
    return (result[0].astype(np.float32, copy=False), *result[1:])
