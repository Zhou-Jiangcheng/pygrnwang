"""Build QSEIS2027 libraries in source-depth and distance groups.

Receiver depths in one batch share the propagation calculation. Each depth
still has its own float32 traces. Keep the metadata and travel-time tables
with the traces when moving a library.
"""

import os
import math
import pickle
import json
import datetime
from functools import partial

from tqdm import tqdm

from ._qseis import sampling_grid

from .create_qseis2027 import (
    _source_window,
    QSEIS2027_NRMAX,
    QSEIS2027_NDEPMAX,
    QSEIS2027_MEMORY_PER_JOB_GB,
    create_dir_qseis2027,
    create_inp_qseis2027,
    call_qseis2027,
    check_output_qseis2027,
    convert_pd2bin_qseis2027,
    read_output_observables_qseis2027,
)
from .pytaup import create_tpts_table
from .utils import (
    group,
    convert_earth_model_nd2nd_without_Q,
    cal_grid,
    check_path_lengths,
    read_failure_log,
    run_jobs_sequential,
    run_jobs_parallel,
    run_jobs_mpi,
    run_until_complete,
    finish_library,
)


def _load_green_info(path_green):
    with open(
        os.path.join(path_green, "green_lib_info.json"), "r", encoding="utf-8"
    ) as fr:
        return json.load(fr)


def _job_dir(path_green, event_depth, receiver_depth, n_group):
    return str(
        os.path.join(
            path_green, "%.2f" % event_depth, "%.2f" % receiver_depth, "%d_0" % n_group
        )
    )


def _check_job(path_green, green_info, event_depth, receiver_depth, n_group,
               check_values=False):
    sub_sub_dir = _job_dir(path_green, event_depth, receiver_depth, n_group)
    path_inp = os.path.join(sub_sub_dir, "grn.inp")
    if not os.path.exists(path_inp):
        return ["%s is missing" % path_inp]
    try:
        output_observables = read_output_observables_qseis2027(path_inp)
    except (OSError, ValueError):
        return ["%s cannot be read" % path_inp]
    N_each_group = green_info["N_each_group"]
    return check_output_qseis2027(
        sub_sub_dir,
        output_observables,
        green_info["sampling_num"],
        min(N_each_group, green_info["N_dist"] - n_group * N_each_group),
        check_values,
    )


def _tasks(path_green, check_finished):
    with open(os.path.join(path_green, "group_list.pkl"), "rb") as fr:
        group_list = pickle.load(fr)
    # Keep the saved index scalar so existing scripts can still visit and
    # edit each grn.inp. Only the executable invocation groups receivers.
    info = _load_green_info(path_green)
    if info.get("receiver_depth_mode", "single") != "single":
        by_source = {}
        for jobs in group_list:
            for source, depth, number in jobs:
                by_source.setdefault((source, number), []).append(depth)
        size = info.get("receiver_depth_batch_size") or QSEIS2027_NDEPMAX
        batches = []
        for (source, number), depths in by_source.items():
            for batch in group(depths, size):
                receiver = tuple(batch) if len(batch) > 1 else batch[0]
                batches.append([source, receiver, number])
        group_list = group(batches, info["processes_num"])
    return [[tuple(job + [path_green, check_finished]) for job in grp] for grp in group_list]


def _finish(path_green, run_problems, convert_pd2bin, remove_pd):
    """Convert the jobs, check the whole library and raise if incomplete."""
    if convert_pd2bin:
        convert_pd2bin_qseis2027_all(path_green, remove_pd)
    finish_library(path_green, run_problems, lambda: check_grnlib_qseis2027(path_green))


def _get_mpi():
    try:
        from mpi4py import MPI
    except ImportError as exc:
        raise RuntimeError("mpi4py is required for multi-node MPI mode") from exc
    return MPI


def pre_process_qseis2027(
    processes_num, path_green, event_depth_list, receiver_depth_list, dist_range, delta_dist,
    N_each_group, time_window, sampling_interval, output_observables, slowness_int_algorithm=0,
    eps_estimate_wavenumber=1e-6, source_radius_ratio=0.05, slowness_window=None,
    time_reduction_velo=0, wavenumber_sampling_rate=12, anti_alias=0.01, free_surface=0,
    wavelet_duration=0, wavelet_type=1, flat_earth_transform=True, path_nd=None,
    earth_model_layer_num=None, check_finished_tpts_table=False, receiver_depth_mode="multi",
    receiver_depth_batch_size=None, *, source_shape=None, source_radius=None,
):
    """Prepare the qseis2027 library grid, input files and job groups.

    Parameters
    ----------
    processes_num : int
        Worker count used to group jobs. MPI ranks can remain idle when
        combining depths leaves fewer jobs than workers.
    path_green : str
        Absolute library root containing green_lib_info.json and backend subdirectories.
    event_depth_list : list of float
        Source depth nodes in km, positive down; supply a nonempty sorted list.
    receiver_depth_list : list of float
        Receiver depth nodes in km, positive down; supply a nonempty sorted list.
    dist_range : list of float
        Minimum and maximum epicentral distances in km.
    delta_dist : float
        Positive regular distance increment in km. The last grid point can exceed the requested maximum by less than one increment.
    N_each_group : int
        Positive maximum number of distances in each backend input file; at most 101, the distance limit (nrmax) of the bundled qseis2027 build.
    time_window : float
        Output time-window duration in seconds.
    sampling_interval : float
        Positive time step in seconds. Metadata records this request as
        requested_sampling_interval and the native step as sampling_interval.
        The native step is time_window / (sampling_num - 1).
    output_observables : list of int
        Five 0/1 flags in displacement (or velocity), volume, strain, stress, rotation order; rate versus integrated quantities depend on wavelet_type.
    slowness_int_algorithm : int, optional
        QSEIS integration selector: 0 for the full wavefield; 1 or 2 for narrow tapered slowness windows. Default: 0.
    eps_estimate_wavenumber : float, optional
        Full-wavefield wavenumber truncation tolerance; smaller values increase accuracy and computation. Default: 1e-06.
    source_radius_ratio : float, optional
        Dimensionless Gaussian spatial-smoothing ratio. At each frequency and
        receiver, the native radius is ``source_radius_ratio *
        min(sqrt(r**2 + (zs-zr)**2), Vp_source/(f+df))``, using epicentral
        distance r, source/receiver depths zs/zr, source-layer P-wave speed,
        frequency f and FFT increment df in consistent units. Coordinates and
        speed include any selected Earth flattening. The kernel is multiplied
        by ``exp(-(k*radius)**2/2)`` at wavenumber k; this is not a fixed-radius
        source disk. Zero disables smoothing. Larger values generally reduce
        the automatically estimated wavenumber cutoff and computation time.
        Default: 0.05.
    slowness_window : list of float or None, optional
        Four ordered slowness taper corners in s/km; None writes zeros for backend automatic limits. Default: None.
    time_reduction_velo : float, optional
        A positive velocity in km/s starts each trace at the solver distance
        divided by this velocity. Earth flattening scales that distance to
        the receiver radius. Nonpositive values disable reduction (default 0).
    wavenumber_sampling_rate : float, optional
        Dimensionless spatial Nyquist oversampling factor for wavenumber integration. Default: 12.
    anti_alias : float, optional
        Dimensionless time-domain alias suppression factor; use a small positive value below 1. Default: 0.01.
    free_surface : bool or int, optional
        Backend free-surface selection; see Notes for the backend-specific encoding. Default: 0.
    wavelet_duration : int, optional
        Wavelet duration in native time samples, not seconds. Nonpositive values request the backend default of two samples. Default: 0.
    wavelet_type : int, optional
        1 selects the normalized squared half-sinusoid; 2 selects its tapered Heaviside integral. Custom type 0 requires manually supplying wavelet samples; readers treat them as a moment-rate function, like type 1. Default: 1.
    flat_earth_transform : bool, optional
        Apply the backend flat-Earth transformation and receiver-radius distance correction. Default: True.
    path_nd : str or None, optional
        Six-column named-discontinuity model path: depth (km), Vp/Vs (km/s), density (g/cm3), Qp/Qs. Bulk preprocessing requires a real path even though the signature default is None. Default: None.
    earth_model_layer_num : int or None, optional
        Number of numeric model rows retained, not the number of discontinuities; None retains all. Default: None.
    check_finished_tpts_table : bool, optional
        Reuse existing P/S table files without validating their model or grid provenance. Default: False.
    receiver_depth_mode : {"multi", "grouped", "single"}, optional
        "multi" shares a propagation grid across depths at each source and
        distance group. The deepest model cutoff and finest wavenumber step
        can change results slightly compared with separate runs. "grouped"
        retains each receiver's original grid. "single" runs each separately.
    receiver_depth_batch_size : int or None, optional
        Maximum receivers per Fortran call (1 to 500). None uses 500.
        Smaller batches reduce peak memory and expose more parallel jobs.
    source_shape : {"legacy", "point", "gaussian", "disk"} or None, optional
        None uses adaptive Gaussian smoothing. Explicit shapes disable the ratio.
    source_radius : float or None, optional
        Disk radius or Gaussian standard deviation in km. A point uses zero.

    Returns
    -------
    group_list : list
        Per-depth jobs grouped by processes_num and saved as a pickle file.
        The runners combine jobs into depth batches at execution time.

    Raises
    ------
    OSError
        Required files are missing or output paths cannot be read or written.
    ValueError
        The time grid is nonpositive or has fewer than two samples,
        N_each_group exceeds the qseis2027 distance limit, or a job input
        path exceeds 160 characters.

    Notes
    -----
    See the qseis2027 tutorial for a complete prepare, run and read workflow. Preprocessing writes inputs and travel-time/model metadata; run the matching create_grnlib function to calculate Green functions. free_surface=0 includes the free surface; 1 removes it; 2 removes it with amplitude correction for surface receivers.
    """
    shape, radius, ratio = _source_window(source_shape, source_radius, source_radius_ratio)
    if receiver_depth_mode not in ("multi", "grouped", "single"):
        raise ValueError("receiver_depth_mode must be 'multi', 'grouped' or 'single'")
    if receiver_depth_batch_size is not None and (
        type(receiver_depth_batch_size) is not int
        or not 1 <= receiver_depth_batch_size <= QSEIS2027_NDEPMAX
    ):
        raise ValueError("receiver_depth_batch_size must be an integer from 1 to 500")
    for depths in (event_depth_list, receiver_depth_list):
        if not len(depths) or len({"%.2f" % d for d in depths}) != len(depths):
            raise ValueError("Depths must be nonempty and distinct at 0.01 km precision")
    if dist_range[0] == 0 and ({"%.2f" % d for d in event_depth_list}
                               & {"%.2f" % d for d in receiver_depth_list}):
        raise ValueError("At zero distance the receiver cannot coincide with the source")
    if N_each_group > QSEIS2027_NRMAX:
        # qseis2027 would stop with "nr > nrmax" and write no Green's functions
        raise ValueError(
            "N_each_group=%d exceeds %d, the number of distances qseis2027 can "
            "compute in one job" % (N_each_group, QSEIS2027_NRMAX)
        )
    N_dist = len(cal_grid(dist_range[0], dist_range[1], delta_dist))
    n_group_last = math.ceil(N_dist / N_each_group) - 1
    check_path_lengths(
        os.path.join(_job_dir(path_green, event_dep, receiver_dep, n_group_last), "grn.inp")
        for event_dep in event_depth_list
        for receiver_dep in receiver_depth_list
    )
    print("Preprocessing")
    sampling_num, actual_interval = sampling_grid(time_window, sampling_interval)
    os.makedirs(path_green, exist_ok=True)

    N_dist, N_dist_group = None, None
    for event_depth in event_depth_list:
        for receiver_depth in receiver_depth_list:
            N_dist, N_dist_group = create_dir_qseis2027(
                path_green=path_green,
                event_depth=event_depth,
                receiver_depth=receiver_depth,
                dist_range=dist_range,
                delta_dist=delta_dist,
                N_each_group=N_each_group,
            )
            create_inp_qseis2027(
                path_green=path_green,
                event_depth=event_depth,
                receiver_depth=receiver_depth,
                dist_range=dist_range,
                delta_dist=delta_dist,
                N_dist=N_dist,
                N_dist_group=N_dist_group,
                N_each_group=N_each_group,
                time_window=time_window,
                sampling_interval=sampling_interval,
                output_observables=output_observables,
                slowness_int_algorithm=slowness_int_algorithm,
                eps_estimate_wavenumber=eps_estimate_wavenumber,
                source_radius_ratio=ratio,
                source_shape=shape,
                source_radius=radius,
                slowness_window=slowness_window,
                time_reduction_velo=time_reduction_velo,
                wavenumber_sampling_rate=wavenumber_sampling_rate,
                anti_alias=anti_alias,
                free_surface=free_surface,
                wavelet_duration=wavelet_duration,
                wavelet_type=wavelet_type,
                flat_earth_transform=flat_earth_transform,
                path_nd=path_nd,
                earth_model_layer_num=earth_model_layer_num,
            )

    path_nd_without_Q = os.path.join(path_green, "noQ.nd")
    convert_earth_model_nd2nd_without_Q(path_nd, path_nd_without_Q)

    # creating tp and ts tables
    dist_kms = cal_grid(dist_range[0], dist_range[1], delta_dist)
    for event_depth in tqdm(event_depth_list, desc="Creating travel time tables"):
        for receiver_depth in receiver_depth_list:
            create_tpts_table(
                path_green,
                event_depth,
                receiver_depth,
                dist_kms,
                path_nd_without_Q,
                check_finished_tpts_table,
            )

    green_info = {
        "processes_num": processes_num,
        "event_depth_list": event_depth_list,
        "receiver_depth_list": receiver_depth_list,
        "receiver_depth_mode": receiver_depth_mode,
        "receiver_depth_batch_size": receiver_depth_batch_size,
        "grn_dist_range": dist_range,
        "grn_delta_dist": delta_dist,
        "N_dist": N_dist,
        "N_dist_group": N_dist_group,
        "N_each_group": N_each_group,
        "time_window": time_window,
        "requested_sampling_interval": sampling_interval,
        "sampling_interval": actual_interval,
        "sampling_num": sampling_num,
        "slowness_int_algorithm": slowness_int_algorithm,
        "slowness_window": slowness_window,
        "time_reduction_velo": time_reduction_velo,
        "wavenumber_sampling_rate": wavenumber_sampling_rate,
        "anti_alias": anti_alias,
        "free_surface": free_surface,
        "wavelet_duration": wavelet_duration,
        "wavelet_type": wavelet_type,
        "flat_earth_transform": flat_earth_transform,
        "path_nd": path_nd,
        "path_nd_without_Q": path_nd_without_Q,
        "earth_model_layer_num": earth_model_layer_num,
        "backend": "qseis2027",
        "waveform_dtype": "float32",
        "waveform_digits": 9,
        "source_shape": shape,
        "source_radius": radius,
        "source_radius_ratio": ratio,
        "eps_estimate_wavenumber": float(eps_estimate_wavenumber),
    }
    json_str = json.dumps(green_info, indent=4, ensure_ascii=False)
    with open(
        os.path.join(path_green, "green_lib_info.json"), "w", encoding="utf-8"
    ) as file:
        file.write(json_str)

    inp_list = []
    for event_dep in event_depth_list:
        for receiver_dep in receiver_depth_list:
            for nn in range(N_dist_group):
                inp_list.append([event_dep, receiver_dep, nn])
    group_list = group(inp_list, processes_num)
    with open(os.path.join(path_green, "group_list.pkl"), "wb") as fw:
        pickle.dump(group_list, fw)  # type: ignore
    return group_list


def _run_job(task, *, binary=True):
    source, receiver, group, root, resume = task
    # The native runner checks the requested format in a private directory
    # before publishing. Keep the original batch on retries to preserve its grid.
    try:
        info = _load_green_info(root)
        if not call_qseis2027(source, receiver, group, root, resume,
                             receiver_depth_mode=info.get("receiver_depth_mode", "single"),
                             binary=binary):
            folder = _job_dir(root, source, receiver, group)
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
    _run_sequential(
        worker, path_green, check_finished, convert_text, remove_pd, max_retries
    )


def create_grnlib_qseis2027_parallel(
    path_green, check_finished=False, convert_pd2bin=True, remove_pd=True,
    memory_per_job_gb=QSEIS2027_MEMORY_PER_JOB_GB, max_retries=2,
):
    """Build a QSEIS2027 library using the worker count set during preprocessing."""
    worker, convert_text = _output_mode(convert_pd2bin, remove_pd)
    _run_parallel(
        worker, path_green, check_finished, convert_text, remove_pd,
        memory_per_job_gb, max_retries,
    )


def create_grnlib_qseis2027_parallel_multi_nodes(
    path_green, check_finished=False, convert_pd2bin=True, remove_pd=True,
    memory_per_job_gb=QSEIS2027_MEMORY_PER_JOB_GB, max_retries=2,
):
    """Distribute QSEIS2027 batches across MPI ranks and validate on rank zero."""
    worker, convert_text = _output_mode(convert_pd2bin, remove_pd)
    _run_mpi(
        worker, path_green, check_finished, convert_text, remove_pd,
        memory_per_job_gb, max_retries,
    )


def _run_sequential(run_job, path_green, check_finished, convert_pd2bin, remove_pd, max_retries):
    problems = run_until_complete(
        lambda tasks: run_jobs_sequential(run_job, tasks, desc="Computing QSEIS Green's library"),
        sum(_tasks(path_green, check_finished), []),
        max_retries,
    )
    _finish(path_green, problems, convert_pd2bin, remove_pd)


def _run_parallel(run_job, path_green, check_finished, convert_pd2bin, remove_pd,
                  memory_per_job_gb, max_retries):
    processes = _load_green_info(path_green).get("processes_num", None)
    problems = run_until_complete(
        lambda tasks: run_jobs_parallel(
            run_job, tasks, processes, memory_per_job_gb, desc="Computing QSEIS Green's library"
        ),
        sum(_tasks(path_green, check_finished), []),
        max_retries,
    )
    _finish(path_green, problems, convert_pd2bin, remove_pd)


def convert_pd2bin_qseis2027_all(path_green, remove=False):
    """Convert all completed qseis2027 outputs to float32 binary libraries.

    Parameters
    ----------
    path_green : str
        Absolute library root containing green_lib_info.json and backend subdirectories.
    remove : bool, optional
        Delete source ASCII files after converting them; keep False when inspecting backend output. Default: False.

    Returns
    -------
    None
        Writes backend inputs, metadata or output files to the library.

    Raises
    ------
    OSError
        Required files are missing or output paths cannot be read or written.

    Notes
    -----
    See the qseis2027 tutorial for a complete prepare, run and read workflow. Conversion is a storage operation; it does not resample or change physical units. Jobs with incomplete output are skipped and keep their files, so they can be inspected and recomputed.
    """
    print("Converting ascii files to bytes files")
    green_info = _load_green_info(path_green)
    for event_dep in green_info["event_depth_list"]:
        for receiver_dep in green_info["receiver_depth_list"]:
            for n_group in range(green_info["N_dist_group"]):
                if _check_job(path_green, green_info, event_dep, receiver_dep, n_group):
                    continue
                convert_pd2bin_qseis2027(
                    _job_dir(path_green, event_dep, receiver_dep, n_group),
                    remove=remove,
                )


def check_grnlib_qseis2027(path_green, check_values=False):
    """Check that a qseis2027 library holds every file the readers need.

    Parameters
    ----------
    path_green : str
        Absolute library root containing green_lib_info.json and backend subdirectories.
    check_values : bool, optional
        Also read every binary Green's function file and report NaN or infinite values; this reads the whole library. Default: False.

    Returns
    -------
    problems : list of str
        One line per missing or incomplete file; empty when the library is complete.

    Raises
    ------
    OSError
        green_lib_info.json cannot be read.

    Notes
    -----
    For every source depth, receiver depth and distance group, each observable selected in the job's grn.inp must exist as a float32 binary file of the size the readers expect, or as complete ASCII files with one row per sample and one column per distance. The P and S travel-time tables must hold one value per distance. Rerun the create_grnlib function with check_finished=True to recompute only incomplete jobs.
    """
    green_info = _load_green_info(path_green)
    problems = []
    for event_dep in green_info["event_depth_list"]:
        for receiver_dep in green_info["receiver_depth_list"]:
            sub_dir = os.path.join(path_green, "%.2f" % event_dep, "%.2f" % receiver_dep)
            for name in ["tp_table.bin", "ts_table.bin"]:
                path_table = os.path.join(sub_dir, name)
                if not os.path.exists(path_table):
                    problems.append("%s is missing" % path_table)
                elif os.path.getsize(path_table) != 4 * green_info["N_dist"]:
                    problems.append(
                        "%s has %d bytes, expected %d"
                        % (path_table, os.path.getsize(path_table), 4 * green_info["N_dist"])
                    )
            for n_group in range(green_info["N_dist_group"]):
                problems += _check_job(
                    path_green, green_info, event_dep, receiver_dep, n_group, check_values
                )
    return problems


def _run_mpi(run_job, path_green, check_finished, convert_pd2bin, remove_pd,
             memory_per_job_gb, max_retries):
    s = datetime.datetime.now()
    MPI = _get_mpi()
    tasks = _tasks(path_green, check_finished)
    # Batching can leave fewer tasks than the prepared number of MPI ranks.
    info = _load_green_info(path_green)
    allow_idle = (info.get("receiver_depth_mode", "single") != "single"
                  and len(tasks[0]) < info["processes_num"])
    rank, problems = run_jobs_mpi(
        MPI, tasks, run_job, memory_per_job_gb,
        exact_ranks=not allow_idle, max_retries=max_retries,
    )
    if rank == 0:
        _finish(path_green, problems, convert_pd2bin, remove_pd)
    e = datetime.datetime.now()
    print("run time:" + str(e - s))
