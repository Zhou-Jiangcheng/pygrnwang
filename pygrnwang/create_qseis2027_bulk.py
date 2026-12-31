"""Build QSEIS2027 float32 waveform libraries from nine-digit native output."""

from . import create_qseis2025_bulk as _shared
from .create_qseis2025_bulk import (
    check_grnlib_qseis2025 as check_grnlib_qseis2027,
    convert_pd2bin_qseis2025_all as convert_pd2bin_qseis2027_all,
)
from .create_qseis2025 import _current_output
from .create_qseis2027 import QSEIS2027_MEMORY_PER_JOB_GB, call_qseis2027


def pre_process_qseis2027(
    processes_num, path_green, event_depth_list, receiver_depth_list, dist_range, delta_dist,
    N_each_group, time_window, sampling_interval, output_observables, slowness_int_algorithm=0,
    eps_estimate_wavenumber=1e-6, source_radius_ratio=0.05, slowness_window=None,
    time_reduction_velo=0, wavenumber_sampling_rate=12, anti_alias=0.01, free_surface=0,
    wavelet_duration=0, wavelet_type=1, flat_earth_transform=True, path_nd=None,
    earth_model_layer_num=None, check_finished_tpts_table=False, receiver_depth_mode="multi",
    receiver_depth_batch_size=None,
):
    """Prepare scalar inputs and record the QSEIS2027 waveform precision."""
    return _shared.pre_process_qseis2025(
        processes_num, path_green, event_depth_list, receiver_depth_list, dist_range,
        delta_dist, N_each_group, time_window, sampling_interval, output_observables,
        slowness_int_algorithm, eps_estimate_wavenumber, source_radius_ratio, slowness_window,
        time_reduction_velo, wavenumber_sampling_rate, anti_alias, free_surface,
        wavelet_duration, wavelet_type, flat_earth_transform, path_nd, earth_model_layer_num,
        check_finished_tpts_table, receiver_depth_mode, receiver_depth_batch_size,
        _backend="qseis2027",
    )


def _run_job(task):
    source, receiver, group, root, resume = task
    # Batched jobs validate each receiver in _call_depth_batch. Scalar jobs
    # pass through run_checked_job, which would otherwise skip a legacy file.
    if resume and not isinstance(receiver, tuple):
        folder = _shared._job_dir(root, source, receiver, group)
        if not _current_output(folder, "qseis2027"):
            task = (source, receiver, group, root, False)
    return _shared._run_job(task, solver=call_qseis2027)


def create_grnlib_qseis2027_sequential(
    path_green, check_finished=False, convert_pd2bin=True, remove_pd=True, max_retries=2
):
    """Run a prepared QSEIS2027 library sequentially, then validate the output."""
    _shared._run_sequential(
        _run_job, path_green, check_finished, convert_pd2bin, remove_pd, max_retries
    )


def create_grnlib_qseis2027_parallel(
    path_green, check_finished=False, convert_pd2bin=True, remove_pd=True,
    memory_per_job_gb=QSEIS2027_MEMORY_PER_JOB_GB, max_retries=2,
):
    """Build a QSEIS2027 library using the worker count set during preprocessing."""
    _shared._run_parallel(
        _run_job, path_green, check_finished, convert_pd2bin, remove_pd,
        memory_per_job_gb, max_retries,
    )


def create_grnlib_qseis2027_parallel_multi_nodes(
    path_green, check_finished=False, convert_pd2bin=True, remove_pd=True,
    memory_per_job_gb=QSEIS2027_MEMORY_PER_JOB_GB, max_retries=2,
):
    """Distribute QSEIS2027 batches across MPI ranks and validate on rank zero."""
    _shared._run_mpi(
        _run_job, path_green, check_finished, convert_pd2bin, remove_pd,
        memory_per_job_gb, max_retries,
    )
