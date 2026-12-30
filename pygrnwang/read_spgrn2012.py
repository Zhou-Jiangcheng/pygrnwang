import os
import json
from typing import Union

import numpy as np
from scipy import signal

from .utils import resolve_shift_model, shift_green2real_tpts, read_tpts_table
from .geo import rotate_rtz_to_enz
from .signal_process import _shift_window, resample, filter_butter
from .read_spgrn2020 import (
    _check_spgrn_output_type,
    _spgrn_timing,
    GridGFCache,
    synthesize_spgrn,
)


def seek_spgrn2012(
    path_green: str,
    event_depth_km: float,
    receiver_depth_km: float,
    az_deg: float,
    dist_km: float,
    focal_mechanism: Union[np.ndarray, list],
    srate: float,
    output_type: str = "disp",
    rotate: bool = True,
    before_p: Union[float, None] = None,
    pad_zeros: bool = False,
    shift: bool = False,
    only_seismograms: bool = True,
    model_name: Union[str, None] = None,
    green_info: Union[dict, None] = None,
    interpolate_type: int = 0,
    freq_band=None,
    butter_order: int = 4,
    zero_phase: bool = False,
):
    """Synthesize SPGRN2012 waveforms from a precomputed Green library.

    .. warning::

        SPGRN2012 is deprecated. Use SPGRN2020 for new calculations.
        Rebuild the Green library with the replacement backend and revalidate
        numerical settings, source and time conventions, and results; existing
        libraries and parameter choices are not guaranteed to be interchangeable.

    Parameters
    ----------
    path_green : str
        Absolute library root containing green_lib_info.json and backend subdirectories.
    event_depth_km : float
        Requested source depth in km, positive down.
    receiver_depth_km : float
        Requested receiver depth in km, positive down.
    az_deg : float
        Source-to-receiver azimuth in degrees clockwise from north.
    dist_km : float
        Epicentral distance in km; query within the stored distance grid.
    focal_mechanism : array_like
        Either [strike, dip, rake] in degrees; [M0, strike, dip, rake]; six NED components [Mnn, Mne, Mnd, Mee, Med, Mdd]; or [M0, six components]. Three angles imply unit moment; seven entries normalize the six-component shape to M0. Moments are in N m.
    srate : float
        Positive output sampling rate in Hz.
    output_type : str, optional
        Choose 'disp' (m), 'velo' (m/s) or 'acce' (m/s^2).
    rotate : bool, optional
        Return east, north, up if True or radial, transverse, up if False.
        Positive transverse points counterclockwise from radial viewed from above.
    before_p : float or None, optional
        Requested lead in seconds before the nearest node's P arrival.
        The reader rounds the window shift to the nearest native sample.
        Leave this unset to keep the native start or use pad_zeros.
    pad_zeros : bool, optional
        Set the first sample to the source origin. Fractional offsets use
        linear interpolation. Use this option only when before_p is None.
    shift : bool, optional
        Adjust arrivals to the requested geometry with TauP while keeping
        the selected window fixed. The correction uses P alone if the
        stored or recomputed S arrival is unavailable.
    only_seismograms : bool, optional
        Return just the waveform array when True; False returns the array and six metadata fields. Default: True.
    model_name : str or None, optional
        TauP name or model path for shift=True. None uses the library's
        noQ.nd when available and the built-in ak135 otherwise.
    green_info : dict or None, optional
        Preloaded green_lib_info.json mapping; None loads it from path_green. Default: None.
    interpolate_type : int, optional
        Use 0 for the nearest node or 1 for trilinear interpolation in
        source depth, receiver depth and distance. Arrival metadata always
        comes from the nearest node.
    freq_band : sequence of float or None, optional
        Optional Butterworth cutoffs [low, high] in Hz at the native rate.
        Use None for either cutoff to omit that side of the band.
    butter_order : int, optional
        Butterworth filter order. Default: 4.
    zero_phase : bool, optional
        Apply the optional filter forward and backward if True or causally
        if False. Resampling is independent of this setting.

    Returns
    -------
    seismograms : numpy.ndarray
        Three components by N time samples at the requested rate.
    metadata : tuple, conditional
        If only_seismograms=False, returns the seven-tuple
        (seismograms, tpts_table, first_p, first_s, grn_dep_source,
        grn_dep_receiver, grn_dist). The last three fields describe the nearest
        stored node in km, including when waveforms are interpolated.
        first_p and first_s are None unless shift=True. Recomputed arrival
        times are in seconds from the source origin. A missing S arrival
        may be NaN.
        tpts_table contains the nearest node's p_onset and s_onset in
        seconds from the source origin.

    Raises
    ------
    OSError
        Metadata, selected observables or travel-time files are missing.
    ValueError
        Time options conflict, filter or output parameters are invalid,
        or shift=True requires a missing P arrival.
    KeyError
        Library metadata lacks keys required by this backend.

    Notes
    -----
    The Fortran header gives the first sample time in seconds from the
    source origin. Each grid node can start at a different time. For
    interpolation, the reader aligns the contributing records to the
    nearest node's time grid or to time zero if pad_zeros=True. Window
    shifts preserve the sample count and fill uncovered times with zeros.

    The reader resamples velocity before converting it to displacement or
    acceleration. The cumulative sum includes the first velocity sample.
    The backward difference assumes zero velocity before the first sample.
    Moments retain the scale supplied to check_convert_fm.
    """
    _check_spgrn_output_type(output_type)
    if green_info is None:
        with open(os.path.join(path_green, "green_lib_info.json"), "r") as fr:
            green_info = json.load(fr)
    srate_grn = 1 / green_info["sampling_interval"]
    sampling_num = green_info["samples_num"]
    grn_dep_list = green_info["event_depth_list"]
    grn_receiver_list = green_info["receiver_depth_list"]
    dist_list = green_info["dist_list"]

    # Keep arrival times and reported coordinates tied to the same node.
    if not isinstance(grn_dep_list, list):
        grn_dep_source = grn_dep_list
    else:
        grn_dep_source = grn_dep_list[
            np.argmin(np.abs(event_depth_km - np.array(grn_dep_list)))
        ]
    if not isinstance(grn_receiver_list, list):
        grn_dep_receiver = grn_receiver_list
    else:
        grn_dep_receiver = grn_receiver_list[
            np.argmin(np.abs(receiver_depth_km - np.array(grn_receiver_list)))
        ]

    nearest_dist_idx = np.argmin(np.abs(np.array(dist_list) - dist_km))
    grn_dist = dist_list[nearest_dist_idx]

    # Read the actual start time from each record's Fortran header.
    cache = GridGFCache(path_green, green_info)
    if interpolate_type == 0:
        time_series, record_start = cache._get_record(
            grn_dep_source, grn_dep_receiver, nearest_dist_idx
        )
    else:
        time_series, record_start = cache._interpolate(
            event_depth_km, receiver_depth_km, dist_km, pad_zeros=pad_zeros
        )

    seismograms = synthesize_spgrn(
        az_in_deg=az_deg, time_series=time_series, focal_mechanism=focal_mechanism
    )
    if rotate:
        seismograms = rotate_rtz_to_enz(
            az_in_deg=az_deg, r=seismograms[0], t=seismograms[1], z=seismograms[2]
        )[:]

    tp, ts = read_tpts_table(
        path_green=os.path.join(path_green, "GreenFunc"),
        event_depth_km=grn_dep_source,
        receiver_depth_km=grn_dep_receiver,
        ind=nearest_dist_idx,
    )
    tpts_table = {}
    tpts_table["p_onset"] = tp
    tpts_table["s_onset"] = ts

    # Filter at the native rate before moving the requested window.
    if freq_band is not None and (freq_band[0] is not None or freq_band[1] is not None):
        seismograms = filter_butter(
            seismograms, srate_grn, freq_band, butter_order, zero_phase
        )

    ts_count, green_before_p = _spgrn_timing(
        record_start, tpts_table["p_onset"], srate_grn, before_p, pad_zeros
    )
    seismograms = _shift_window(seismograms, ts_count)

    first_p = None
    first_s = None
    if shift:
        seismograms, first_p, first_s = shift_green2real_tpts(
            seismograms=seismograms,
            tpts_table=tpts_table,
            srate=srate_grn,
            # Measure the P lead from the first sample of the selected window.
            green_before_p=green_before_p - ts_count / srate_grn,
            event_depth_km=event_depth_km,
            dist_in_km=dist_km,
            receiver_depth_km=receiver_depth_km,
            model_name=resolve_shift_model(path_green, model_name),
        )

    len_after_resample = round(sampling_num * srate / srate_grn)
    # Trim the polyphase result to the same rounded length as the FFT path.
    if float(srate_grn).is_integer() and float(srate).is_integer():
        gcd = np.gcd(int(srate), int(srate_grn))
        p = int(srate) // gcd
        q = int(srate_grn) // gcd
        seismograms_resample = signal.resample_poly(seismograms, p, q, axis=1)[
            :, :len_after_resample
        ]
    else:
        seismograms_resample = np.zeros((3, len_after_resample))
        for i in range(3):
            seismograms_resample[i] = resample(
                seismograms[i], srate_old=srate_grn, srate_new=srate, zero_phase=True
            )[:len_after_resample]

    if output_type == "disp":
        seismograms_resample = np.cumsum(seismograms_resample, axis=1) / srate
    elif output_type == "acce":
        seismograms_resample = (
            signal.convolve(
                seismograms_resample.T,
                np.array([1, -1])[:, None],
                mode="same",
                method="auto",
            ).T
            * srate
        )

    if only_seismograms:
        return seismograms_resample
    else:
        return (
            seismograms_resample,
            tpts_table,
            first_p,
            first_s,
            grn_dep_source,
            grn_dep_receiver,
            grn_dist,
        )


if __name__ == "__main__":
    pass
