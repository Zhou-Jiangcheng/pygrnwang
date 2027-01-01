"""Prepare and run QSEIS2027 with the QSEIS2025 library layout."""

import math

from .create_qseis2025 import (
    QSEIS2025_MEMORY_PER_JOB_GB as QSEIS2027_MEMORY_PER_JOB_GB,
    QSEIS2025_NDEPMAX as QSEIS2027_NDEPMAX,
    QSEIS2025_NRMAX as QSEIS2027_NRMAX,
    _call_qseis,
    check_output_qseis2025 as check_output_qseis2027,
    convert_pd2bin_qseis2025 as convert_pd2bin_qseis2027,
    create_dir_qseis2025 as create_dir_qseis2027,
    create_inp_qseis2025,
    qseis2025_output_coms as qseis2027_output_coms,
    read_output_observables_qseis2025 as read_output_observables_qseis2027,
)


def _source_window(source_shape, source_radius, source_radius_ratio):
    """Return shape, physical width in km and effective legacy ratio."""
    shape = "legacy" if source_shape is None else str(source_shape).strip().lower()
    if shape not in ("legacy", "point", "gaussian", "disk"):
        raise ValueError("source_shape must be legacy, point, gaussian or disk")
    radius = 0.0 if source_radius is None else float(source_radius)
    if shape in ("disk", "gaussian"):
        if not math.isfinite(radius) or radius <= 0:
            raise ValueError("source_radius must be positive and finite in km")
    elif radius != 0:
        raise ValueError("source_radius requires source_shape='disk' or 'gaussian'")
    ratio = float(source_radius_ratio) if shape == "legacy" else 0.0
    if not math.isfinite(ratio) or ratio < 0:
        raise ValueError("source_radius_ratio must be finite and nonnegative")
    return shape, radius, ratio


def create_inp_qseis2027(
    path_green, event_depth, receiver_depth, dist_range, delta_dist, N_dist,
    N_dist_group, N_each_group, time_window, sampling_interval, output_observables,
    slowness_int_algorithm=0, eps_estimate_wavenumber=1e-6, source_radius_ratio=0.05,
    slowness_window=None, time_reduction_velo=0, wavenumber_sampling_rate=12,
    anti_alias=0.01, free_surface=0, wavelet_duration=4, wavelet_type=1,
    flat_earth_transform=True, path_nd=None, earth_model_layer_num=None,
    *, source_shape=None, source_radius=None,
):
    """Write one depth's decks. Radius is disk radius or Gaussian sigma in km."""
    window = _source_window(source_shape, source_radius, source_radius_ratio)
    return create_inp_qseis2025(
        path_green, event_depth, receiver_depth, dist_range, delta_dist, N_dist,
        N_dist_group, N_each_group, time_window, sampling_interval, output_observables,
        slowness_int_algorithm, eps_estimate_wavenumber, window[2], slowness_window,
        time_reduction_velo, wavenumber_sampling_rate, anti_alias, free_surface,
        wavelet_duration, wavelet_type, flat_earth_transform, path_nd,
        earth_model_layer_num, _source_window=window,
    )


def call_qseis2027(
    event_depth, receiver_depth, n_group, path_green, check_finished=False,
    receiver_depth_mode="multi", *, binary=False,
):
    """Run QSEIS2027 on one distance group of prepared per-depth inputs.

    A scalar selects the original one-depth input. A sequence uses MULTI,
    GROUPED or separate invocations according to receiver_depth_mode.
    Set binary=True to write the final grn_<component>.bin files directly.
    """
    return _call_qseis(
        "qseis2027", event_depth, receiver_depth, n_group, path_green,
        check_finished, receiver_depth_mode, binary=binary,
    )
