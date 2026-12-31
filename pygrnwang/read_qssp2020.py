import os
import json
from typing import Union

import numpy as np
import pandas as pd
from scipy import signal as signal

from .create_qssp2020 import mt_com_list, qssp_sampling_num
from .utils import (
    resolve_shift_model,
    shift_green2real_tpts,
    create_rotate_z_mat,
    rotate_symmetric_tensor_series,
    read_tpts_table,
)
from .focal_mechanism import (
    convert_mt_axis,
    tensor2full_tensor_matrix,
    check_convert_fm,
)
from .geo import rotate_rtz_to_enz
from .signal_process import _shift_window, resample, filter_butter

# Define output type lists
one_com_list = ["gravimeter"]
three_com_list = ["disp", "velo", "acce", "rota", "rota_rate", "gravitation"]
six_com_list = ["strain", "strain_rate", "stress", "stress_rate"]


def read_time_series_qssp2020(path_bin, ind, sampling_num):
    fr = open(path_bin, "rb")
    time_series = np.fromfile(
        file=fr, dtype=np.float32, count=sampling_num, offset=ind * sampling_num * 4
    )
    fr.close()
    return time_series


def seek_raw_qssp2020(
    path_green,
    event_depth,
    receiver_depth,
    dist,
    output_type="disp",
    green_info=None,
):
    """Read the six RTP source responses for a station due north of the source.

    Rows follow the native time grid starting at time_reduction. Columns
    group the local components by source basis in mt_com_list order.
    """
    if green_info is None:
        with open(os.path.join(path_green, "green_lib_info.json"), "r") as fr:
            green_info = json.load(fr)
    nt_cut = qssp_sampling_num(green_info["time_window"], green_info["sampling_interval"])
    ind = round((dist - green_info["grn_dist_range"][0]) / green_info["grn_delta_dist"])
    return _read_qssp_node(path_green, event_depth, receiver_depth, ind, output_type, nt_cut)


def _read_qssp_node(path_green, event_depth, receiver_depth, ind, output_type, nt_cut,
                    groups=None, *, dtype=np.float64):
    """Read a native six-basis block by zero-based distance index."""
    if output_type == "gravimeter":
        enz_list = [""]
        data_all = np.zeros((nt_cut, 6), dtype=dtype)
    elif output_type in ["disp", "velo", "acce", "rota", "rota_rate", "gravitation"]:
        enz_list = ["_e", "_n", "_z"]
        data_all = np.zeros((nt_cut, 18), dtype=dtype)
    elif output_type in ["stress", "stress_rate", "strain", "strain_rate"]:
        enz_list = ["_ee", "_en", "_ez", "_nn", "_nz", "_zz"]
        data_all = np.zeros((nt_cut, 36), dtype=dtype)
    else:
        raise ValueError(
            "output_type must in  disp | velo | acce | strain | strain_rate | "
            "stress | stress_rate | rotation | rotation_rate | gravitation | gravimeter"
        )

    for i_rtp in range(6):
        path_func = str(
            os.path.join(
                path_green,
                "GreenFunc",
                "%.2f" % event_depth,
                "%.2f" % receiver_depth,
                mt_com_list[i_rtp],
                "",
            )
        )
        # Meridional QSSP2027 libraries omit only symmetry-forbidden entries.
        indices = range(len(enz_list)) if groups is None else groups[i_rtp >= 4]
        for i_enz in indices:
            path_bin = os.path.join(
                path_func, "_%s%s.bin" % (output_type, enz_list[i_enz])
            )
            if os.path.exists(path_bin):
                data_enz = read_time_series_qssp2020(
                    path_bin=path_bin, ind=ind, sampling_num=nt_cut
                )
                data_all[:, i_enz + len(enz_list) * i_rtp] = data_enz
            else:
                data_enz = pd.read_csv(
                    os.path.join(
                        path_func, "_%s%s.dat" % (output_type, enz_list[i_enz])
                    ),
                    sep="\\s+",
                ).to_numpy()[:, 1:]
                data_all[:, i_enz + len(enz_list) * i_rtp] = data_enz[:, ind]
    return data_all


def get_sorted_grid_params(target, grid_list):
    """
    Helper to find neighbors and weight for 1D interpolation on a sorted list.
    Returns: val_low, val_high, weight_high
    """
    arr = np.array(grid_list)
    if len(arr) == 0:
        raise ValueError("Grid list is empty")
    if len(arr) == 1:
        return arr[0], arr[0], 0.0

    # Handle out of bounds by clamping
    if target <= arr[0]:
        return arr[0], arr[0], 0.0
    if target >= arr[-1]:
        return arr[-1], arr[-1], 0.0

    idx = np.searchsorted(arr, target)
    # arr[idx-1] <= target <= arr[idx]
    val_low = arr[idx - 1]
    val_high = arr[idx]
    weight = (target - val_low) / (val_high - val_low)
    return val_low, val_high, weight


def seek_qssp2020(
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
    """Synthesize QSSP2020 waveforms from a precomputed Green library.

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
        Select an observable enabled when the library was built. See Notes
        for supported quantities and units.
    rotate : bool, optional
        Return vectors in east, north, up if True or radial, transverse, up
        if False. See Notes for the tensor convention.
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
        Shape (C, N): components by resampled time samples. C is 3 for vectors,
        6 for tensors and 1 for scalar outputs.
    metadata : tuple, conditional
        If only_seismograms=False, returns the seven-tuple
        (seismograms, tpts_table, first_p, first_s, grn_dep_source,
        grn_dep_receiver, grn_dist). The last three fields describe the nearest
        stored node in km, including when waveforms are interpolated.
        first_p and first_s are None unless shift=True. Recomputed arrival
        times are in seconds from the source origin. A missing S arrival
        may be NaN.
        tpts_table contains the nearest node's p_onset and s_onset in
        seconds from the source origin. It is None when before_p is unset
        and both shift and pad_zeros are False.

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
    Native sample i occurs at time_reduction + i * sampling_interval in
    seconds from the source origin, with i starting at zero. All stations
    share this time grid. Window shifts keep the sample count fixed and
    fill uncovered times with zeros. Each observable is read directly
    from the library before filtering and resampling.

    Available outputs are disp (m), velo (m/s), acce (m/s^2), strain,
    strain_rate (1/s), stress (Pa), stress_rate (Pa/s), rota (rad),
    rota_rate (rad/s), gravitation (m/s^2) and gravimeter (m/s^2).
    Moments retain the scale supplied to check_convert_fm.

    Positive transverse points counterclockwise from radial viewed from
    above. Tensor rows are [ee, en, eu, nn, nu, uu]. With rotate=False,
    tensors use the local axes of a station due north of the source.
    """
    if green_info is None:
        with open(os.path.join(path_green, "green_lib_info.json"), "r") as fr:
            green_info = json.load(fr)
    srate_grn = 1 / green_info["sampling_interval"]
    dist_range = green_info["grn_dist_range"]
    delta_dist = green_info["grn_delta_dist"]
    time_reduction = green_info["time_reduction"]
    grn_dep_list = green_info["event_depth_list"]
    grn_receiver_list = green_info["receiver_depth_list"]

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

    dist_min = dist_range[0]
    float_ind = (dist_km - dist_min) / delta_dist
    nearest_indice = round(float_ind)
    grn_dist = dist_range[0] + nearest_indice * delta_dist

    if interpolate_type == 0:
        raw_final = seek_raw_qssp2020(
            path_green,
            grn_dep_source,
            grn_dep_receiver,
            grn_dist,
            output_type,
            green_info,
        )

    else:
        # All nodes share time_reduction, so equal sample indices align.
        if not isinstance(grn_dep_list, list):
            d_src_low, d_src_high, w_src = grn_dep_list, grn_dep_list, 0.0
        else:
            d_src_low, d_src_high, w_src = get_sorted_grid_params(
                event_depth_km, grn_dep_list
            )

        if not isinstance(grn_receiver_list, list):
            d_rec_low, d_rec_high, w_rec = grn_receiver_list, grn_receiver_list, 0.0
        else:
            d_rec_low, d_rec_high, w_rec = get_sorted_grid_params(
                receiver_depth_km, grn_receiver_list
            )

        ind_low = int(np.floor(float_ind))
        if ind_low < 0:
            ind_low = 0
        w_dist = float_ind - ind_low
        if w_dist < 1e-4:
            w_dist = 0.0

        dist_low_km = dist_min + ind_low * delta_dist
        dist_high_km = dist_min + (ind_low + 1) * delta_dist

        def fetch_raw(d_src, d_rec, d_dist):
            return seek_raw_qssp2020(
                path_green, d_src, d_rec, d_dist, output_type, green_info
            )

        def get_dist_interp_data(src_depth, rec_depth):
            raw_d0 = fetch_raw(src_depth, rec_depth, dist_low_km)
            if w_dist > 0:
                raw_d1 = fetch_raw(src_depth, rec_depth, dist_high_km)
                return (1 - w_dist) * raw_d0 + w_dist * raw_d1
            else:
                return raw_d0

        def get_rec_interp_data(src_depth):
            data_r0 = get_dist_interp_data(src_depth, d_rec_low)
            if w_rec > 1e-4 and d_rec_high != d_rec_low:
                data_r1 = get_dist_interp_data(src_depth, d_rec_high)
                return (1 - w_rec) * data_r0 + w_rec * data_r1
            else:
                return data_r0

        data_low_src = get_rec_interp_data(d_src_low)
        if w_src > 1e-4 and d_src_high != d_src_low:
            data_high_src = get_rec_interp_data(d_src_high)
            raw_final = (1 - w_src) * data_low_src + w_src * data_high_src
        else:
            raw_final = data_low_src

    # The native window needs no arrival lookup.
    tpts_table = None
    if (before_p is not None) or shift or pad_zeros:
        grn_first_p, grn_first_s = read_tpts_table(
            path_green=os.path.join(path_green, "GreenFunc"),
            event_depth_km=grn_dep_source,
            receiver_depth_km=grn_dep_receiver,
            ind=nearest_indice,
        )
        tpts_table = {"p_onset": grn_first_p, "s_onset": grn_first_s}

    seismograms_resample, first_p, first_s = _synthesize_qssp(
        raw_final, path_green, event_depth_km, receiver_depth_km, az_deg, dist_km,
        focal_mechanism, srate, output_type, rotate, before_p, pad_zeros, shift,
        model_name, freq_band, butter_order, zero_phase, srate_grn, time_reduction, tpts_table,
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


def _synthesize_qssp(
    raw_final, path_green, event_depth_km, receiver_depth_km, az_deg, dist_km,
    focal_mechanism, srate, output_type, rotate, before_p, pad_zeros, shift,
    model_name, freq_band, butter_order, zero_phase, srate_grn, time_reduction, tpts_table,
):
    """Rotate and process one QSSP basis block on its aligned time grid."""
    sampling_num = raw_final.shape[0]
    # Rotate the source into the reference geometry used by the library.
    gamma = np.deg2rad(az_deg)
    A_rotate = create_rotate_z_mat(gamma=gamma)
    focal_mechanism = check_convert_fm(focal_mechanism)
    mt_ned_full = tensor2full_tensor_matrix(mt=focal_mechanism, flag="ned")
    mt_rotate = A_rotate.T @ mt_ned_full @ A_rotate
    mt_list = np.array(
        [
            mt_rotate[0, 0],
            mt_rotate[0, 1],
            mt_rotate[0, 2],
            mt_rotate[1, 1],
            mt_rotate[1, 2],
            mt_rotate[2, 2],
        ]
    )
    mt_rtp = convert_mt_axis(mt_list, "ned2rtp")

    if output_type in one_com_list:
        u = raw_final
        u_enz_green_north = np.zeros((sampling_num, 1))
        for i_rtp in range(6):
            u_enz_green_north[:, 0] += mt_rtp[i_rtp] * u[:, i_rtp]
        seismograms = u_enz_green_north.T

    elif output_type in three_com_list:
        u_all = raw_final
        u_enz_green_north = np.zeros((sampling_num, 3))
        for i_rtp in range(6):
            for i_enz in range(3):
                u_enz_green_north[:, i_enz] += (
                    mt_rtp[i_rtp] * u_all[:, i_enz + 3 * i_rtp]
                )
        u_rtz = np.zeros((sampling_num, 3))
        u_rtz[:, 0] = u_enz_green_north[:, 1]
        u_rtz[:, 1] = -u_enz_green_north[:, 0]
        u_rtz[:, 2] = u_enz_green_north[:, 2]
        seismograms = u_rtz.T

        if rotate:
            seismograms = rotate_rtz_to_enz(
                az_deg, r=u_rtz[:, 0], t=u_rtz[:, 1], z=u_rtz[:, 2]
            )

    elif output_type in six_com_list:
        epsilon_all = raw_final
        epsilon_enz_green_north = np.tensordot(
            epsilon_all.reshape(sampling_num, 6, 6), mt_rtp, axes=(1, 0)
        )
        if rotate:
            seismograms = rotate_symmetric_tensor_series(
                epsilon_enz_green_north, gamma
            ).T
        else:
            seismograms = epsilon_enz_green_north.T
    else:
        raise ValueError(
            "output_type must be one of: disp, velo, acce, rota, rota_rate, gravimeter, gravitation, strain, strain_rate, stress, stress_rate"
        )

    return _process_qssp(
        seismograms, path_green, event_depth_km, receiver_depth_km, dist_km, srate,
        before_p, pad_zeros, shift, model_name, freq_band, butter_order, zero_phase,
        srate_grn, time_reduction, tpts_table,
    )


def _process_qssp(
    seismograms, path_green, event_depth_km, receiver_depth_km, dist_km, srate,
    before_p, pad_zeros, shift, model_name, freq_band, butter_order, zero_phase,
    srate_grn, time_reduction, tpts_table,
):
    """Keep the native time origin, filters and resampling common to both bases."""
    sampling_num = seismograms.shape[1]
    # Filter at the native rate before moving the requested window.
    if freq_band is not None and (freq_band[0] is not None or freq_band[1] is not None):
        seismograms = filter_butter(
            seismograms, srate_grn, freq_band, butter_order, zero_phase
        )

    # P-relative offsets use whole samples. For origin alignment retain
    # any fractional offset introduced by time_reduction.
    ts_count = 0
    if before_p is not None:
        ts_count = round(
            (tpts_table["p_onset"] - time_reduction - before_p) * srate_grn
        )
    if pad_zeros:
        if before_p is not None:
            raise ValueError("can not set before_p and pad_zeros together")
        ts_count = -time_reduction * srate_grn
    seismograms = _shift_window(seismograms, ts_count)

    if shift:
        seismograms, first_p, first_s = shift_green2real_tpts(
            seismograms=seismograms,
            tpts_table=tpts_table,
            srate=srate_grn,
            # Measure the P lead from the first sample of the selected window.
            green_before_p=tpts_table["p_onset"]
            - time_reduction
            - ts_count / srate_grn,
            event_depth_km=event_depth_km,
            dist_in_km=dist_km,
            receiver_depth_km=receiver_depth_km,
            model_name=resolve_shift_model(path_green, model_name),
        )
    else:
        first_p = None
        first_s = None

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
        seismograms_resample = np.zeros((seismograms.shape[0], len_after_resample))
        for i in range(seismograms.shape[0]):
            seismograms_resample[i] = resample(
                seismograms[i], srate_old=srate_grn, srate_new=srate, zero_phase=True
            )[:len_after_resample]

    return seismograms_resample, first_p, first_s


if __name__ == "__main__":
    pass
