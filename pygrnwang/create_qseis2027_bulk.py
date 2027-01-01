"""Build QSEIS2027 float32 libraries directly, or explicitly request text output."""

from functools import partial

from . import create_qseis2025_bulk as _shared
from .create_qseis2025_bulk import (
    check_grnlib_qseis2025 as check_grnlib_qseis2027,
    convert_pd2bin_qseis2025_all as convert_pd2bin_qseis2027_all,
)
from .utils import read_failure_log
from .create_qseis2027 import QSEIS2027_MEMORY_PER_JOB_GB, _source_window, call_qseis2027


def pre_process_qseis2027(
    processes_num, path_green, event_depth_list, receiver_depth_list, dist_range, delta_dist,
    N_each_group, time_window, sampling_interval, output_observables, slowness_int_algorithm=0,
    eps_estimate_wavenumber=1e-6, source_radius_ratio=0.05, slowness_window=None,
    time_reduction_velo=0, wavenumber_sampling_rate=12, anti_alias=0.01, free_surface=0,
    wavelet_duration=0, wavelet_type=1, flat_earth_transform=True, path_nd=None,
    earth_model_layer_num=None, check_finished_tpts_table=False, receiver_depth_mode="multi",
    receiver_depth_batch_size=None, *, source_shape=None, source_radius=None,
):
    """Prepare scalar inputs and record the QSEIS2027 source and precision.

    Omitting source_shape keeps the adaptive Gaussian ratio (default 0.05).
    Explicit point, gaussian or disk disables that ratio. For gaussian supply
    the horizontal standard deviation in km as source_radius, for disk its
    physical radius in km. Point sources use zero radius.
    """
    window = _source_window(source_shape, source_radius, source_radius_ratio)
    return _shared.pre_process_qseis2025(
        processes_num, path_green, event_depth_list, receiver_depth_list, dist_range,
        delta_dist, N_each_group, time_window, sampling_interval, output_observables,
        slowness_int_algorithm, eps_estimate_wavenumber, window[2], slowness_window,
        time_reduction_velo, wavenumber_sampling_rate, anti_alias, free_surface,
        wavelet_duration, wavelet_type, flat_earth_transform, path_nd, earth_model_layer_num,
        check_finished_tpts_table, receiver_depth_mode, receiver_depth_batch_size,
        _backend="qseis2027", _source_window=window,
    )


def _run_job(task, *, binary=True):
    source, receiver, group, root, resume = task
    # The native runner checks the requested format in a private directory
    # before publishing. Keep the original batch on retries to preserve its grid.
    try:
        info = _shared._load_green_info(root)
        if not call_qseis2027(source, receiver, group, root, resume,
                             receiver_depth_mode=info.get("receiver_depth_mode", "single"),
                             binary=binary):
            folder = _shared._job_dir(root, source, receiver, group)
            return [f"QSEIS2027 {task[:3]} failed: {read_failure_log(folder)}"]
        return []
    except Exception as exc:
        return [f"QSEIS2027 {task[:3]} failed: {type(exc).__name__}: {exc}"]


def _output_mode(convert_pd2bin, remove_pd):
    # Explicitly requesting both formats retains the historical text conversion.
    if convert_pd2bin and remove_pd:
        return _run_job, False
    return partial(_run_job, binary=False), convert_pd2bin


def create_grnlib_qseis2027_sequential(
    path_green, check_finished=False, convert_pd2bin=True, remove_pd=True, max_retries=2
):
    """Write binary waveforms directly by default.

    Set convert_pd2bin=False for text only, or remove_pd=False with conversion
    enabled to keep both the text and its binary copy.
    """
    worker, convert_text = _output_mode(convert_pd2bin, remove_pd)
    _shared._run_sequential(
        worker, path_green, check_finished, convert_text, remove_pd, max_retries
    )


def create_grnlib_qseis2027_parallel(
    path_green, check_finished=False, convert_pd2bin=True, remove_pd=True,
    memory_per_job_gb=QSEIS2027_MEMORY_PER_JOB_GB, max_retries=2,
):
    """Build a QSEIS2027 library using the worker count set during preprocessing."""
    worker, convert_text = _output_mode(convert_pd2bin, remove_pd)
    _shared._run_parallel(
        worker, path_green, check_finished, convert_text, remove_pd,
        memory_per_job_gb, max_retries,
    )


def create_grnlib_qseis2027_parallel_multi_nodes(
    path_green, check_finished=False, convert_pd2bin=True, remove_pd=True,
    memory_per_job_gb=QSEIS2027_MEMORY_PER_JOB_GB, max_retries=2,
):
    """Distribute QSEIS2027 batches across MPI ranks and validate on rank zero."""
    worker, convert_text = _output_mode(convert_pd2bin, remove_pd)
    _shared._run_mpi(
        worker, path_green, check_finished, convert_text, remove_pd,
        memory_per_job_gb, max_retries,
    )
