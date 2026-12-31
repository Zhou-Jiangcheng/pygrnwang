import os
import json

import numpy as np

from ._qseis import native_rate, reduced_time
from .read_qseis06 import _read_qseis06, synthesize_qseis06
from .create_qseis06_bulk import create_order_ind
from .focal_mechanism import check_convert_fm
from .geo import rotate_symmetric_tensor_series
from .utils import read_nd, shift_green2real_tpts, read_tpts_table, resolve_shift_model
from .signal_process import resample


def diff_central_1order(v_array, diff_accu_order):
    if diff_accu_order == 2:
        return (v_array[2] - v_array[0]) / 2
    elif diff_accu_order == 4:
        return (
            1 / 12 * v_array[0]
            - 2 / 3 * v_array[1]
            + 2 / 3 * v_array[3]
            - 1 / 12 * v_array[4]
        )
    elif diff_accu_order == 6:
        return (
            -1 / 60 * v_array[0]
            + 3 / 20 * v_array[1]
            - 3 / 4 * v_array[2]
            + 3 / 4 * v_array[4]
            - 3 / 20 * v_array[5]
            + 1 / 60 * v_array[6]
        )
    elif diff_accu_order == 8:
        return (
            1 / 280 * v_array[0]
            - 4 / 105 * v_array[1]
            + 1 / 5 * v_array[2]
            - 4 / 5 * v_array[3]
            + 4 / 5 * v_array[5]
            - 1 / 5 * v_array[6]
            + 4 / 105 * v_array[7]
            - 1 / 280 * v_array[8]
        )
    else:
        raise ValueError("diff_accu_order must be in [2,4,6,8]")


def seek_qseis06_strain_rate_diff(
    path_green,
    event_depth_km,
    receiver_depth_km,
    az_deg,
    dist_km,
    focal_mechanism,
    srate,
    before_p=None,
    pad_zeros=False,
    shift=False,
    only_seismograms=True,
    model_name=None,
    green_info=None,
):
    """Calculate strain rate by finite differencing a QSEIS06 perturbation library.

    .. warning::

        QSEIS06 is deprecated. Use QSEIS2027 for new calculations.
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
    before_p : float or None, optional
        Seconds before the library P onset at the new first sample. None preserves the native window. Default: None.
    pad_zeros : bool, optional
        Align with source origin to the nearest native sample and fill exposed
        samples with zeros. Use separately from before_p. Default is False.
    shift : bool, optional
        Recompute arrivals for the requested geometry and model while keeping
        the window start fixed. Both P times must be finite. If S is missing,
        apply the P shift to the full trace. Default is False.
    only_seismograms : bool, optional
        Return just the waveform array when True; False returns the array and six metadata fields. Default: True.
    model_name : str or None, optional
        TauP model name or path. None uses the library's noQ.nd if available, otherwise ak135.
    green_info : dict or None, optional
        Preloaded green_lib_info.json mapping; None loads it from path_green. Default: None.

    Returns
    -------
    series : numpy.ndarray
        Strain rate in 1/s, shape (6, N), in the tensor layout described in Notes.
    metadata : tuple, conditional
        With only_seismograms=False returns (series, tpts_table, first_p,
        first_s, grn_dep_source, grn_dep_receiver, grn_dist). Arrival seconds are
        relative to source origin; first_p/first_s are None unless shift=True.
        Grid depth and distance values are km.

    Raises
    ------
    OSError
        A perturbation waveform or travel-time table is missing.
    KeyError
        A normal waveform library was supplied instead of a finite-difference library.
    ValueError
        Time alignment or resampling parameters are invalid.

    Notes
    -----
    Use pre_process_qseis06_strain_rate with velocity kernels (wavelet_type=1
    by default). Spatial derivatives of type-2 displacement kernels give
    strain or stress without a time derivative. All perturbation jobs must
    be available. Each component may be binary or ASCII. Avoid zero distance
    and depth perturbations above the surface.

    Before rotation the strain-rate rows are [e_tt, e_rt, -e_tz, e_rr, -e_rz,
    e_zz]. This reader uses -az_deg for rotation and QSEIS2025 uses +az_deg.
    Verify the signs before treating the output as geographic ENU.
    """
    if green_info is None:
        with open(os.path.join(path_green, "green_lib_info.json"), "r") as fr:
            green_info = json.load(fr)
    srate_grn = native_rate(green_info)
    sampling_num = green_info["sampling_num"]
    dist_range = green_info["dist_range"]
    delta_dist = green_info["delta_dist"]
    num_each_group = green_info["N_each_group"]
    grn_dep_list = green_info["event_depth_list"]
    grn_receiver_list = green_info["receiver_depth_list"]
    diff_accu_order = green_info["diff_accu_order"]
    k_dr = green_info["k_dr"]
    dz = green_info["dz"] * 1e3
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

    path_greenfunc = str(
        os.path.join(path_green, "%.2f" % grn_dep_source, "%.2f" % grn_dep_receiver)
    )
    ind = round((dist_km - dist_range[0]) / delta_dist)
    ind_group = ind // num_each_group

    grn_dist = dist_range[0] + ind * delta_dist
    dr = grn_dist * k_dr * 1e3
    start_count = ind - ind_group * num_each_group

    [M11, M12, M13, M22, M23, M33] = check_convert_fm(focal_mechanism=focal_mechanism)

    exp = (M11 + M22 + M33) / 3
    ss1 = M12
    ss2 = (M11 - M22) / 2
    ds1 = M13
    ds2 = M23
    clvd = (-M11 / 2 - M22 / 2 + M33) / (3 / 2)

    az_rad = np.deg2rad(az_deg)
    sin_az, cos_az = np.sin(az_rad), np.cos(az_rad)
    sin_2az, cos_2az = np.sin(2 * az_rad), np.cos(2 * az_rad)

    m1 = [exp, ss1 * sin_2az + ss2 * cos_2az, ds1 * cos_az + ds2 * sin_az, clvd]
    m2 = [ss1 * cos_2az - ss2 * sin_2az, ds1 * sin_az - ds2 * cos_az]
    # The isotropic and vertical CLVD weights are independent of azimuth.
    pm1_paz = [
        0.0,
        2 * (ss1 * cos_2az - ss2 * sin_2az),
        -ds1 * sin_az + ds2 * cos_az,
        0.0,
    ]
    pm2_paz = [
        ss1 * (-2) * sin_2az - ss2 * 2 * cos_2az,
        ds1 * cos_az - ds2 * (-1) * sin_az,
    ]

    # partial u_i / partial r
    velo_raw_dr = np.zeros((3 * (diff_accu_order + 1), sampling_num))
    for order in range(diff_accu_order + 1):
        order_ind = create_order_ind(order, diff_accu_order)
        path_greenfunc_order = str(
            os.path.join(path_greenfunc, "%d_%d" % (ind_group, order_ind))
        )
        time_series_list = _read_qseis06(path_greenfunc_order, start_count, sampling_num)
        velo_dr = synthesize_qseis06(time_series_list=time_series_list, m1=m1, m2=m2)
        velo_raw_dr[order * 3 : (order + 1) * 3, :] = velo_dr
    pur_pr = diff_central_1order(velo_raw_dr[0:-1:3, :], diff_accu_order) / dr
    put_pr = diff_central_1order(velo_raw_dr[1:-1:3, :], diff_accu_order) / dr
    puz_pr = (
        diff_central_1order(velo_raw_dr[2 : len(velo_raw_dr) : 3, :], diff_accu_order)
        / dr
    )

    # partial u_i / partial theta
    path_greenfunc_order = str(os.path.join(path_greenfunc, "%d_%d" % (ind_group, 0)))
    time_series_list = _read_qseis06(path_greenfunc_order, start_count, sampling_num)
    velo_dt = synthesize_qseis06(
        time_series_list=time_series_list, m1=pm1_paz, m2=pm2_paz
    )
    pur_pt = velo_dt[0]
    put_pt = velo_dt[1]
    puz_pt = velo_dt[2]

    # calculate err, ert, ett
    center = 3 * (diff_accu_order // 2)
    ur0, ut0 = velo_raw_dr[center : center + 2]
    r = grn_dist * 1e3  # m
    e_rr = pur_pr
    e_tt = (put_pt + ur0) / r
    e_rt = 1 / 2 * (pur_pt / r + put_pr - ut0 / r)

    # partial u_i / partial z
    # calculate erz, etz, ezz
    if grn_dep_receiver > 0:
        velo_raw_dz = np.zeros((3 * (diff_accu_order + 1), sampling_num))
        for order in range(diff_accu_order + 1):
            if order == diff_accu_order // 2:
                continue
            order_ind = create_order_ind(order, diff_accu_order) + diff_accu_order
            path_greenfunc_order = str(
                os.path.join(path_greenfunc, "%d_%d" % (ind_group, order_ind))
            )
            time_series_list = _read_qseis06(path_greenfunc_order, start_count, sampling_num)
            velo_dz = synthesize_qseis06(
                time_series_list=time_series_list, m1=m1, m2=m2
            )
            velo_raw_dz[order * 3 : (order + 1) * 3, :] = velo_dz
        pur_pz = diff_central_1order(velo_raw_dz[0:-1:3, :], diff_accu_order) / dz
        put_pz = diff_central_1order(velo_raw_dz[1:-1:3, :], diff_accu_order) / dz
        puz_pz = (
            diff_central_1order(
                velo_raw_dz[2 : len(velo_raw_dr) : 3, :], diff_accu_order
            )
            / dz
        )
        e_rz = 1 / 2 * (pur_pz + puz_pr)
        e_tz = 1 / 2 * (put_pz + puz_pt / r)
        e_zz = puz_pz
    else:
        path_nd_noQ = green_info["path_nd_without_Q"]
        nd_model = read_nd(path_nd_noQ)
        depth_array = nd_model[:, 0]
        layer = np.argmin(np.abs(depth_array - grn_dep_receiver))
        vp = nd_model[layer, 1] * 1e3
        vs = nd_model[layer, 2] * 1e3
        rho = nd_model[layer, 3] * 1e3
        mu = rho * vs**2
        lam = rho * vp**2 - 2 * mu
        e_rz = np.zeros_like(e_rr)
        e_tz = np.zeros_like(e_rr)
        e_zz = -lam / (lam + 2 * mu) * (e_rr + e_tt)

    strain_tensor = np.array([e_tt, e_rt, -e_tz, e_rr, -e_rz, e_zz])
    seismograms = rotate_symmetric_tensor_series(strain_tensor.T, np.deg2rad(-az_deg)).T

    tpts_table = None
    if (before_p is not None) or shift or pad_zeros:
        first_p_grn, first_s_grn = read_tpts_table(
            path_green=path_green,
            event_depth_km=grn_dep_source,
            receiver_depth_km=grn_dep_receiver,
            ind=ind,
        )
        tpts_table = {"p_onset": first_p_grn, "s_onset": first_s_grn}

    time_reduction = reduced_time(green_info, grn_dist, grn_dep_receiver)

    ts_count = 0
    if before_p is not None:
        ts_count = round(
            (tpts_table["p_onset"] - time_reduction - before_p) * srate_grn
        )
    if pad_zeros:
        if before_p is not None:
            raise ValueError("can not set before_p and pad_zeros together")
        ts_count = round(-time_reduction * srate_grn)
    seismograms = np.roll(seismograms, -ts_count)
    if ts_count > 0:
        seismograms[:, -ts_count:] = 0
    elif ts_count < 0:
        seismograms[:, :-ts_count] = 0

    first_p = None
    first_s = None
    if shift:
        seismograms, first_p, first_s = shift_green2real_tpts(
            seismograms=seismograms,
            tpts_table=tpts_table,
            # time from the start of the (already rolled) array to the P onset
            srate=srate_grn,
            green_before_p=tpts_table["p_onset"]
            - time_reduction
            - ts_count / srate_grn,
            event_depth_km=event_depth_km,
            dist_in_km=dist_km,
            receiver_depth_km=receiver_depth_km,
            model_name=resolve_shift_model(path_green, model_name),
        )

    len_after_resample = round(sampling_num * srate / srate_grn)
    seismograms_resample = np.zeros((6, len_after_resample))
    for i in range(6):
        seismograms_resample[i] = resample(
            seismograms[i], srate_old=srate_grn, srate_new=srate, zero_phase=True
        )[:len_after_resample]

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


def convert_strain2stress(strain, lam, mu):
    # ee en ez nn nz zz
    """Apply isotropic Hooke law to a tensor strain or strain-rate series.

    Parameters
    ----------
    strain : numpy.ndarray
        Tensor strain or strain-rate series with shape (6, N) in [ee, en, eu, nn, nu, uu] order.
    lam : float
        First Lame parameter in Pa for the homogeneous half-space.
    mu : float
        Shear modulus in Pa for the homogeneous half-space.

    Returns
    -------
    stress : numpy.ndarray
        Shape (6, N), same ordering as input; Pa for strain input or Pa/s for
        strain-rate input when lam and mu are in Pa.

    Notes
    -----
    Off-diagonal terms are physical tensor strain, not doubled engineering strain.
    """
    stress = np.zeros_like(strain)
    s = strain[0, :] + strain[3, :] + strain[5, :]
    stress[0, :] = lam * s + 2 * mu * strain[0, :]
    stress[1, :] = 2 * mu * strain[1, :]
    stress[2, :] = 2 * mu * strain[2, :]
    stress[3, :] = lam * s + 2 * mu * strain[3, :]
    stress[4, :] = 2 * mu * strain[4, :]
    stress[5, :] = lam * s + 2 * mu * strain[5, :]
    return stress


def seek_qseis06_stress_rate_diff(
    path_green,
    event_depth_km,
    receiver_depth_km,
    az_deg,
    dist_km,
    focal_mechanism,
    srate,
    before_p=None,
    pad_zeros=False,
    shift=False,
    only_seismograms=True,
    model_name=None,
    green_info=None,
):
    """Calculate stress rate by finite differencing a QSEIS06 perturbation library.

    .. warning::

        QSEIS06 is deprecated. Use QSEIS2027 for new calculations.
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
    before_p : float or None, optional
        Seconds before the library P onset at the new first sample. None preserves the native window. Default: None.
    pad_zeros : bool, optional
        Align with source origin to the nearest native sample and fill exposed
        samples with zeros. Use separately from before_p. Default is False.
    shift : bool, optional
        Recompute arrivals for the requested geometry and model while keeping
        the window start fixed. Both P times must be finite. If S is missing,
        apply the P shift to the full trace. Default is False.
    only_seismograms : bool, optional
        Return just the waveform array when True; False returns the array and six metadata fields. Default: True.
    model_name : str or None, optional
        TauP model name or path. None uses the library's noQ.nd if available, otherwise ak135.
    green_info : dict or None, optional
        Preloaded green_lib_info.json mapping; None loads it from path_green. Default: None.

    Returns
    -------
    series : numpy.ndarray
        Stress rate in Pa/s, shape (6, N), with the same row order as strain rate.
    metadata : tuple, conditional
        With only_seismograms=False returns (series, tpts_table, first_p,
        first_s, grn_dep_source, grn_dep_receiver, grn_dist). Arrival seconds are
        relative to source origin; first_p/first_s are None unless shift=True.
        Grid depth and distance values are km.

    Raises
    ------
    OSError
        A perturbation waveform or travel-time table is missing.
    KeyError
        A normal waveform library was supplied instead of a finite-difference library.
    ValueError
        Time alignment or resampling parameters are invalid.

    Notes
    -----
    This function uses seek_qseis06_strain_rate_diff, including its
    velocity-kernel requirement and historical rotation convention.
    It applies isotropic Hooke's law using the material row nearest the
    stored receiver depth in the four-column noQ.nd model.
    """
    if green_info is None:
        with open(os.path.join(path_green, "green_lib_info.json"), "r") as fr:
            green_info = json.load(fr)
    srate_grn = native_rate(green_info)
    sampling_num = green_info["sampling_num"]
    (
        strain_rate,
        tpts_table,
        first_p,
        first_s,
        grn_dep_source,
        grn_dep_receiver,
        grn_dist,
    ) = seek_qseis06_strain_rate_diff(
        path_green,
        event_depth_km,
        receiver_depth_km,
        az_deg,
        dist_km,
        focal_mechanism,
        srate_grn,
        before_p,
        pad_zeros,
        shift,
        False,
        model_name,
        green_info,
    )

    path_nd_noQ = green_info["path_nd_without_Q"]
    nd_model = read_nd(path_nd_noQ)
    depth_array = nd_model[:, 0]
    ind = np.argmin(np.abs(depth_array - grn_dep_receiver))
    vp = nd_model[ind, 1] * 1e3
    vs = nd_model[ind, 2] * 1e3
    rho = nd_model[ind, 3] * 1e3
    mu = rho * vs**2
    lam = rho * vp**2 - 2 * mu
    seismograms = convert_strain2stress(strain_rate, lam, mu)

    len_after_resample = round(sampling_num * srate / srate_grn)
    seismograms_resample = np.zeros((6, len_after_resample))
    for i in range(6):
        seismograms_resample[i] = resample(
            seismograms[i], srate_old=srate_grn, srate_new=srate, zero_phase=True
        )[:len_after_resample]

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
