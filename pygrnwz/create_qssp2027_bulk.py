"""Build QSSP2027 spectra and time series in receiver-depth batches.

The spectral stage depends on the Earth model and harmonic controls.
Reuse spectra only when those settings match. The compact and full choices
control which time-domain records the synthesis stage writes.
"""

import json
import math
from pathlib import Path

from ._qssp2027 import _load_green_info, basis_mode as _basis_mode, trace_names
from .create_qssp2027 import (
    GRAVITY_INTEGRAL,
    SPECTRAL_REVISION,
    _folders,
    _input_text,
    _matching_traces,
    call_qssp2027,
    check_func_qssp2027,
    convert_pd2bin_qssp2027,
    create_dir_qssp2027,
    create_inp_qssp2027,
    mt_com_list,
    qssp_sampling_num,
    resolve_harmonic_tolerance,
    resolve_source_shape,
)
from .pytaup import create_tpts_table, taup_create_npz_file
from .utils import (
    cal_grid,
    check_file_size,
    convert_earth_model_nd2inp,
    convert_earth_model_nd2nd_without_Q,
    group,
    raise_if_incomplete,
    run_jobs_mpi,
    run_jobs_parallel,
    run_jobs_sequential,
    run_until_complete,
)


def _get_mpi():
    try:
        from mpi4py import MPI
    except ImportError as exc:
        raise RuntimeError("mpi4py is required for multi-node MPI mode") from exc
    return MPI


def pre_process_qssp2027(
    processes_num, path_green, event_depth_list, receiver_depth_list,
    spec_time_window, sampling_interval, max_frequency, max_slowness, anti_alias,
    turning_point_filter, turning_point_d1, turning_point_d2, free_surface_filter,
    gravity_fc, gravity_harmonic, cal_sph, cal_tor, min_harmonic, max_harmonic,
    source_radius, source_duration, output_observables, time_window, time_reduction,
    dist_range, delta_dist, path_nd=None, earth_model_layer_num=None,
    physical_dispersion=0, check_finished_tpts_table=False,
    receiver_depth_batch_size=None, expos=24.0, analytic_decay=True, basis_mode="spgrn",
    harmonic_tolerance=None, source_shape=None,
):
    """Prepare a QSSP2027 grid, receiver batches and eleven output flags.

    basis_mode="spgrn" keeps only the independent records for meridional
    stations (10 per polar vector, 20 per symmetric tensor, 8 per axial
    vector and 4 per scalar). "full" writes all six RTP responses per
    component. The time grid and physical output definitions are identical.

    source_shape=None retains point sources at source_radius=0 and tapered
    disks for a positive radius in km. Choose "gaussian" to interpret a
    positive size as the local Gaussian standard deviation (km). The
    window applies to all source depths. Changing it requires new spectra.

    Set max_slowness, min_harmonic or max_harmonic to zero for automatic
    selection of that bound. A positive max_harmonic is a hard ceiling.
    With any automatic bound, harmonic_tolerance defaults to 1e-4. With
    three positive bounds it defaults to zero (the fixed schedule).
    A positive tolerance below one requests adaptive truncation. The
    spectral error estimate does not bound time-domain waveform errors.
    Recompute spectra after changing any of these four controls.

    receiver_depth_batch_size limits receivers per solver invocation. None
    groups all receivers at each source depth. The prepared batch order stays
    fixed during retries and spectrum reuse. Run the generated qssp2027.inp
    from the library root if using the executable directly.
    """
    _basis_mode({"basis_mode": basis_mode})
    source_shape = resolve_source_shape(source_radius, source_shape)
    if not isinstance(processes_num, int) or processes_num < 1:
        raise ValueError("processes_num must be a positive integer")
    if receiver_depth_batch_size is not None and (
        type(receiver_depth_batch_size) is not int or receiver_depth_batch_size <= 0
    ):
        raise ValueError("receiver_depth_batch_size must be a positive integer or None")
    if not (0 < sampling_interval <= time_window <= spec_time_window):
        raise ValueError("Require 0 < sampling_interval <= time_window <= spec_time_window")
    n = qssp_sampling_num(spec_time_window, sampling_interval)
    fft_size = max(4, 1 << (n - 1).bit_length())
    df = (fft_size - 1) / (fft_size * spec_time_window)
    if not df / 2 <= max_frequency <= 0.5 / sampling_interval:
        raise ValueError("max_frequency must include a positive frequency bin and not exceed Nyquist")
    harmonic_tolerance = resolve_harmonic_tolerance(
        max_slowness, min_harmonic, max_harmonic, harmonic_tolerance
    )
    if not (math.isfinite(expos) and expos > 0 and analytic_decay in (0, 1)):
        raise ValueError("Require positive expos and analytic_decay in (0, 1)")
    if len(output_observables) != 11 or not any(output_observables) or any(
        x not in (0, 1) for x in output_observables
    ):
        raise ValueError("Choose at least one of eleven binary output_observables flags")
    if len(dist_range) != 2 or not (0 <= dist_range[0] <= dist_range[1] and delta_dist > 0):
        raise ValueError("Check dist_range and delta_dist")
    sources, receivers = list(map(float, event_depth_list)), list(map(float, receiver_depth_list))
    for depths in (sources, receivers):
        if not depths or len({f"{z:.2f}" for z in depths}) != len(depths) or any(
            not 0 <= z < 6371 for z in depths
        ):
            raise ValueError("Depths must be nonempty, within Earth and distinct at 0.01 km")
    if turning_point_filter and not max(receivers) <= turning_point_d1 < turning_point_d2:
        raise ValueError("Require max(receiver_depth_list) <= turning_point_d1 < turning_point_d2")
    if path_nd is None:
        raise ValueError("path_nd must be a velocity and attenuation model")
    layers = convert_earth_model_nd2inp(path_nd, None)
    count = len(layers) if earth_model_layer_num is None else earth_model_layer_num
    if not 2 <= count <= len(layers) or any(len(row.split()) != 7 for row in layers[:count]):
        raise ValueError("Check earth_model_layer_num and the six numeric columns of path_nd")
    root = Path(path_green).resolve()
    root.mkdir(parents=True, exist_ok=True)
    model = root / "qssp2027_model.dat"
    model.write_text(f"{count} {physical_dispersion:d} 0\n" + "".join(layers[:count]),
                     encoding="ascii")
    batches = group(receivers, receiver_depth_batch_size or len(receivers))
    no_q = root / "noQ.nd"
    info = dict(
        backend="qssp2027", basis_mode=basis_mode, processes_num=processes_num,
        gravity_integral=GRAVITY_INTEGRAL, waveform_dtype="float32", waveform_digits=9,
        spectral_revision=SPECTRAL_REVISION, event_depth_list=sources,
        receiver_depth_list=receivers, receiver_depth_batch_size=receiver_depth_batch_size,
        receiver_depth_batches=batches, spec_time_window=spec_time_window,
        sampling_interval=sampling_interval, max_frequency=max_frequency,
        max_slowness=float(max_slowness), anti_alias=anti_alias,
        turning_point_filter=turning_point_filter, turning_point_d1=turning_point_d1,
        turning_point_d2=turning_point_d2, free_surface_filter=free_surface_filter,
        gravity_fc=gravity_fc, gravity_harmonic=gravity_harmonic,
        cal_sph=cal_sph, cal_tor=cal_tor, min_harmonic=int(min_harmonic),
        max_harmonic=int(max_harmonic), harmonic_tolerance=harmonic_tolerance,
        source_radius=float(source_radius), source_shape=source_shape,
        source_duration=source_duration, output_observables=list(map(int, output_observables)),
        time_window=time_window, sampling_num=qssp_sampling_num(time_window, sampling_interval),
        time_reduction=time_reduction, grn_dist_range=list(dist_range), grn_delta_dist=delta_dist,
        path_nd=str(path_nd), path_nd_without_Q=str(no_q), earth_model_layer_num=earth_model_layer_num,
        physical_dispersion=physical_dispersion, expos=expos, analytic_decay=bool(analytic_decay),
    )
    # Reuse arrival tables only if the velocity model and grid are unchanged.
    metadata = root / "green_lib_info.json"
    previous = _load_green_info(root) if metadata.exists() else {}
    old_model = no_q.read_bytes() if no_q.exists() else None
    convert_earth_model_nd2nd_without_Q(path_nd, str(no_q))
    reuse = (check_finished_tpts_table and old_model == no_q.read_bytes()
             and all(previous.get(k) == info[k] for k in (
                 "grn_dist_range", "grn_delta_dist", "event_depth_list", "receiver_depth_list"
             )))
    taup = taup_create_npz_file(nd_file=str(no_q))
    distances = cal_grid(*dist_range, delta_dist)
    for source in sources:
        for depth in receivers:
            create_dir_qssp2027(source, depth, str(root))
            create_tpts_table(str(root / "GreenFunc"), source, depth, distances, taup, reuse)
        for batch in batches:
            create_inp_qssp2027(root, source, batch, info)
    metadata.write_text(json.dumps(info, indent=4, ensure_ascii=False), encoding="utf-8")


def _tasks(path_green, cal_spec, check_finished, convert_pd2bin=True, remove_pd=True, *, spec_only=False):
    info = _load_green_info(path_green)
    # Only an explicit request to keep both formats needs the text converter.
    binary = convert_pd2bin and remove_pd and not spec_only
    tasks = [
        (source, tuple(depths), str(path_green), check_finished, cal_spec, spec_only, binary)
        for source in info["event_depth_list"] for depths in info["receiver_depth_batches"]
    ]
    return group(tasks, info["processes_num"])


def _run_job(task):
    try:
        call_qssp2027(*task)
        return []
    except Exception as exc:
        return [f"QSSP2027 {task[:2]} failed: {type(exc).__name__}: {exc}"]


def _trace_problems(folder, info, nr, check_values=False):
    mode = _basis_mode(info)
    return [
        problem for mt in mt_com_list
        for problem in check_func_qssp2027(
            folder / mt, info["output_observables"], info["sampling_num"], nr,
            check_values, mode=mode,
        )
    ]


def convert_pd2bin_qssp2027_all(path_green):
    """Convert complete depth pairs while preserving incomplete output for retries."""
    info = _load_green_info(path_green)
    nr = len(cal_grid(*info["grn_dist_range"], info["grn_delta_dist"]))
    for source in info["event_depth_list"]:
        for depth in info["receiver_depth_list"]:
            folder = _folders(path_green, source, [depth])[0][1]
            if _trace_problems(folder, info, nr):
                continue
            for i, enabled in enumerate(info["output_observables"]):
                if enabled:
                    convert_pd2bin_qssp2027(path_green, source, depth, i, mode=_basis_mode(info))


def check_grnlib_qssp2027(path_green, check_values=False):
    """Check trace dimensions, arrival tables and batch parameters independently of spectra."""
    problems = []
    info = _load_green_info(path_green)
    nr = len(cal_grid(*info["grn_dist_range"], info["grn_delta_dist"]))
    root = Path(path_green)
    for source in info["event_depth_list"]:
        for depths in info["receiver_depth_batches"]:
            _, _, key = _input_text(root, source, depths, info)
            for _, folder in _folders(root, source, depths):
                problems.extend(_trace_problems(folder, info, nr, check_values))
                for phase in ("tp", "ts"):
                    problem = check_file_size(folder / (phase + "_table.bin"), 4 * nr)
                    if problem:
                        problems.append(problem)
                if not _matching_traces(folder, key):
                    problems.append(f"{folder} is incomplete or has different QSSP2027 parameters")
    return problems


def remove_dat_files(path_green):
    """Remove only the selected, converted ASCII files for this grid."""
    info = _load_green_info(path_green)
    mode = _basis_mode(info)
    for source in info["event_depth_list"]:
        for _, folder in _folders(path_green, source, info["receiver_depth_list"]):
            for mt in mt_com_list:
                for name in trace_names(info["output_observables"], mt, mode):
                    if (folder / mt / (name + ".bin")).is_file():
                        (folder / mt / (name + ".dat")).unlink(missing_ok=True)


def _finish(path_green, problems, convert_pd2bin, remove_pd, check_finished):
    raise_if_incomplete(problems, path_green)
    if convert_pd2bin and not remove_pd:
        convert_pd2bin_qssp2027_all(path_green)
    elif convert_pd2bin and check_finished:
        # A completed batch from a previous dual-format run may still have text.
        remove_dat_files(path_green)
    raise_if_incomplete(check_grnlib_qssp2027(path_green), path_green)


def create_grnlib_qssp2027_sequential(
    path_green, cal_spec=True, check_finished=False, convert_pd2bin=True, remove_pd=True,
    max_retries=2,
):
    """Compute or reuse spectra and synthesize the prepared batches sequentially.

    By default QSSP2027 writes float32 waveform binaries directly. Set
    convert_pd2bin=False for text only, or remove_pd=False with conversion
    enabled to retain text alongside the binary files.
    """
    tasks = sum(_tasks(path_green, cal_spec, check_finished, convert_pd2bin, remove_pd), [])
    problems = run_until_complete(
        lambda jobs: run_jobs_sequential(_run_job, jobs, desc="QSSP2027"), tasks, max_retries
    )
    _finish(path_green, problems, convert_pd2bin, remove_pd, check_finished)


def create_grnlib_qssp2027_parallel(
    path_green, cal_spec=True, check_finished=False, convert_pd2bin=True, remove_pd=True,
    memory_per_job_gb=None, max_retries=2,
):
    """Run local batches with the same native binary defaults as the sequential builder."""
    tasks = sum(_tasks(path_green, cal_spec, check_finished, convert_pd2bin, remove_pd), [])
    processes = _load_green_info(path_green)["processes_num"]
    problems = run_until_complete(
        lambda jobs: run_jobs_parallel(_run_job, jobs, processes, memory_per_job_gb, "QSSP2027"),
        tasks, max_retries,
    )
    _finish(path_green, problems, convert_pd2bin, remove_pd, check_finished)


def create_grnlib_qssp2027_parallel_multi_nodes(
    path_green, cal_spec=True, check_finished=False, convert_pd2bin=True, remove_pd=True,
    memory_per_job_gb=None, max_retries=2,
):
    """Write native binary traces by default on MPI ranks and validate on rank zero."""
    rank, problems = run_jobs_mpi(
        _get_mpi(), _tasks(path_green, cal_spec, check_finished, convert_pd2bin, remove_pd), _run_job,
        memory_per_job_gb, exact_ranks=False, max_retries=max_retries,
    )
    if rank == 0:
        _finish(path_green, problems, convert_pd2bin, remove_pd, check_finished)


def create_grnlib_qssp2027_spec_parallel_multi_nodes(
    path_green, check_finished=False, memory_per_job_gb=None, max_retries=2,
):
    """Compute only spectra for a later cal_spec=False run."""
    rank, problems = run_jobs_mpi(
        _get_mpi(), _tasks(path_green, True, check_finished, spec_only=True), _run_job,
        memory_per_job_gb, exact_ranks=False, max_retries=max_retries,
    )
    if rank == 0:
        raise_if_incomplete(problems, path_green)


def create_grnlib_qssp2027_func_parallel_multi_nodes(
    path_green, check_finished=False, memory_per_job_gb=None, max_retries=2,
    *, convert_pd2bin=True, remove_pd=True,
):
    """Synthesize native binaries from existing spectra, or select text with convert_pd2bin=False."""
    create_grnlib_qssp2027_parallel_multi_nodes(
        path_green, cal_spec=False, check_finished=check_finished, convert_pd2bin=convert_pd2bin,
        remove_pd=remove_pd, memory_per_job_gb=memory_per_job_gb, max_retries=max_retries,
    )
