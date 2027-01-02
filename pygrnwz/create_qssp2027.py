"""QSSP2027 multi-depth execution and compact or full tensor libraries."""

import hashlib
import json
import math
import os
import warnings
from numbers import Integral, Real
from pathlib import Path

import numpy as np

from ._qssp2027 import (
    _component_suffixes,
    _job_dir,
    _load_green_info,
    basis_mode,
    mt_com_list,
    output_type_list,
    qssp_sampling_num,
    same_depth_point,
    spec_prefix_list,
    trace_names,
    warn_coincident_point,
)
from .geo import d2m
from .utils import cal_grid, call_exe, check_ascii_table, check_file_size, read_failure_log, write_bin_atomic


# This identifier belongs to the radial solver, not the waveform basis.
# Include it even when reopening metadata written by an earlier release.
GRAVITY_INTEGRAL = "linear-density-shell-v2"

# Updating the angular synthesis invalidates traces but leaves radial spectra usable.
ANGULAR_SYNTHESIS = "kummer-v4"

# Only the adaptive schedule changes radial spectra. The same-depth point
# correction is a synthesis change even on fixed-degree runs.
SPECTRAL_REVISION = 3


def create_dir_qssp2027(event_depth, receiver_depth, path_green):
    """Create one depth pair's waveform and spectrum directories."""
    path_func = _job_dir(path_green, event_depth, receiver_depth, "")
    for mt in mt_com_list:
        os.makedirs(os.path.join(path_func, mt), exist_ok=True)
    path_spec = os.path.join(_job_dir(path_green, event_depth, receiver_depth, "spec"), "")
    os.makedirs(path_spec, exist_ok=True)
    return path_func, path_spec


def create_points(dist_range, delta_dist):
    """Convert the distance grid (km) to northward positions on the reference meridian."""
    latitudes = cal_grid(dist_range[0], dist_range[1], delta_dist) * 1e3 / d2m
    return np.column_stack((latitudes, np.zeros_like(latitudes)))


def output_names_qssp2027(output_observables):
    """Return the file stems (e.g. "_disp_e") of the selected observables."""
    return [
        "_%s%s" % (output_type_list[ind], suffix)
        for ind, selected in enumerate(output_observables)
        if selected
        for suffix in _component_suffixes(output_type_list[ind])
    ]


def check_spec_qssp2027(path_green, event_depth, receiver_depth):
    """List missing radial spectra for one source and receiver depth pair."""
    folder = Path(_job_dir(path_green, event_depth, receiver_depth, "spec"))
    return [f"{path} is missing" for path in _spectra(folder, event_depth) if not path.exists()]


def resolve_source_shape(source_radius, source_shape=None):
    """Return the canonical angular window and enforce its size in km."""
    if (isinstance(source_radius, bool) or not isinstance(source_radius, Real)
            or not math.isfinite(source_radius) or source_radius < 0):
        raise ValueError("source_radius must be finite and nonnegative (km)")
    if source_shape is None:
        return "point" if source_radius == 0 else "disk"
    if not isinstance(source_shape, str) or source_shape.lower() not in ("point", "disk", "gaussian"):
        raise ValueError("source_shape must be 'point', 'disk', 'gaussian' or None")
    shape = source_shape.lower()
    if (shape == "point") != (source_radius == 0):
        raise ValueError("source_radius must be zero for a point and positive for a disk or Gaussian")
    return shape


def resolve_harmonic_tolerance(max_slowness, min_harmonic, max_harmonic, harmonic_tolerance=None):
    """Validate the spectral controls and resolve the optional relative tolerance.

    Zero selects an automatic bound for each control independently. Omitting
    the tolerance selects 1e-4 for automatic inputs or the original fixed
    schedule for three positive controls. Explicit zero disables refinement.
    """
    if (isinstance(max_slowness, bool) or not isinstance(max_slowness, Real)
            or not math.isfinite(max_slowness) or max_slowness < 0):
        raise ValueError("max_slowness must be finite and nonnegative (0 for automatic)")
    for name, degree in (("min_harmonic", min_harmonic), ("max_harmonic", max_harmonic)):
        # Match the Fortran index guard for intermediate degree arithmetic.
        if (isinstance(degree, bool) or not isinstance(degree, Integral)
                or not 0 <= degree <= (2**31 - 1) // 32):
            raise ValueError(f"{name} must be an integer in [0, 67108863] (0 for automatic)")
    if max_harmonic and max_harmonic < max(12, min_harmonic):
        raise ValueError("A positive max_harmonic must be at least 12 and >= min_harmonic")
    if harmonic_tolerance is None:
        return 0.0 if max_slowness and min_harmonic and max_harmonic else 1e-4
    if (isinstance(harmonic_tolerance, bool) or not isinstance(harmonic_tolerance, Real)
            or not 0 <= harmonic_tolerance < 1):
        raise ValueError("harmonic_tolerance must be in [0, 1) or None")
    return float(harmonic_tolerance)


def _harmonic_field(info):
    """Keep the original header and cache key for fixed, positive inputs."""
    controls = info["max_slowness"], info["min_harmonic"], info["max_harmonic"]
    tolerance = resolve_harmonic_tolerance(*controls, info.get("harmonic_tolerance"))
    return f" {tolerance:.17g}" if tolerance or not all(controls) else ""


def create_locs(points, time_reduction):
    """Preserve double-precision station coordinates, including sub-metre offsets."""
    return [
        f"{lat:.17g} {lon:.17g} 'Loc{i}' {time_reduction:.17g}\n"
        for i, (lat, lon) in enumerate(points)
    ]


def _folders(root, source, depths):
    return [(Path(_job_dir(root, source, z, "spec")), Path(_job_dir(root, source, z, "")))
            for z in depths]


def _input_text(root, source, depths, info, cal_spec=True, spec_only=False):
    """Render a complete independent input. Paths are relative to the library root."""
    model = (root / "qssp2027_model.dat").read_text(encoding="ascii")
    src = f"{source:.2f}"
    controls = _harmonic_field(info)
    shape = resolve_source_shape(info["source_radius"], info.get("source_shape"))
    # Preserve both historical headers and keys for point and cap windows.
    window = " GAUSSIAN" if shape == "gaussian" else ""
    rows = [
        f"QSSP2027 1 {info['expos']:.17g} {int(info['analytic_decay'])}{controls}",
        f"MULTI {len(depths)}",
    ]
    for z in depths:
        sub = f"{src}/{z:.2f}/"
        rows.append(f"{z:.2f} 'GreenSpec/{sub}' 'GreenFunc/{sub}'")
    rows += [
        "{spec_time_window:.17g} {sampling_interval:.17g}",
        "{max_frequency:.17g}", "{max_slowness:.17g}", "{anti_alias:.17g}",
        "{turning_point_filter:d} {turning_point_d1:.17g} {turning_point_d2:.17g}",
        "6371 {free_surface_filter:d}", "{gravity_fc:.17g} {gravity_harmonic:d}",
        "{cal_sph:d} {cal_tor:d} {min_harmonic:d} {max_harmonic:d}",
        "1 './'",
        f"{src} {info['source_radius']:.17g} 'Green_{src}km'",
    ]
    header = "\n".join(rows).format(**info)
    # The spectrum depends on the ordered receiver set. Wavelet, stations
    # and requested output components enter only during synthesis.
    signature = "\n".join((GRAVITY_INTEGRAL, header, model))
    if window:
        signature += f"\nwindow-v1{window}"
    if controls:
        signature += f"\nautomatic-v{SPECTRAL_REVISION}"
    spectral_key = hashlib.sha256(signature.encode("ascii")).hexdigest()
    # Compact and full waveforms share exactly the same radial spectra.
    if basis_mode(info) == "spgrn":
        header = header.replace("QSSP2027 1 ", "QSSP2027 2 ", 1)
    points = create_points(info["grn_dist_range"], info["grn_delta_dist"])
    stations = [] if spec_only else create_locs(points, info["time_reduction"])
    flags = " ".join(str(int(x)) for x in info["output_observables"])
    body = (
        f"1 1\n1 1 0 0 0 0 0 0 0 {src} 0 {info['source_duration']:.17g} 0\n"
        f"0\n{flags}\n'./'\n{info['time_window']:.17g}\n0 0 1\n0 0 1\n"
        f"0 {info['max_slowness']:.17g}\n{len(stations)}\n" + "".join(stations)
    )
    tag = "spgrn:" if basis_mode(info) == "spgrn" else ""
    if any(same_depth_point(info, source, z) for z in depths):
        tag += f"same-depth-v{SPECTRAL_REVISION}:"
    # Text and native binary represent the same float32 traces.
    trace_key = hashlib.sha256(
        (spectral_key + ":float32-9:" + ANGULAR_SYNTHESIS + ":" + tag + body).encode("ascii")
    ).hexdigest()
    return f"{header} {int(cal_spec)}{window}\n{body}{model}", spectral_key, trace_key


def _write_input(folder, text, cal_spec, spec_only):
    filename = "spec.inp" if spec_only else ("qssp2027.inp" if cal_spec else "reuse.inp")
    path = folder / filename
    path.write_text(text, encoding="ascii")
    return path


def create_inp_qssp2027(path_green, event_depth, receiver_depth, green_info=None,
                        cal_spec=True, spec_only=False):
    """Write one standalone input below the first receiver's GreenSpec directory."""
    root = Path(path_green)
    info = green_info if green_info is not None else _load_green_info(root)
    depths = [receiver_depth] if np.isscalar(receiver_depth) else list(receiver_depth)
    text, _, _ = _input_text(root, event_depth, depths, info, cal_spec, spec_only)
    folder = _folders(root, event_depth, depths)[0][0]
    return str(_write_input(folder, text, cal_spec, spec_only))


def _spectra(folder, source):
    return [folder / f"{name}_Green_{source:.2f}km" for name in spec_prefix_list]


def _spectrum_record(folder, source, key):
    sizes = [path.stat().st_size for path in _spectra(folder, source)]
    if not all(sizes):
        raise ValueError(f"Empty QSSP2027 spectrum in {folder}")
    return json.dumps([key, sizes])


def _valid_spectrum(folder, source, key):
    try:
        return (folder / ".finished").read_text(encoding="ascii") == _spectrum_record(
            folder, source, key
        )
    except (OSError, ValueError):
        return False


def _matching_traces(folder, key):
    try:
        return all((folder / mt / ".finished").read_text(encoding="ascii") == key
                   for mt in mt_com_list)
    except (OSError, ValueError):
        return False


def check_func_qssp2027(path_func, output_observables, sampling_num, n_dist,
                        check_values=False, *, mode=None, binary=None):
    """Validate a requested format, or follow the reader's preference for binary."""
    folder = Path(path_func).resolve()
    if mode is None:
        root = folder.parent.parent.parent.parent
        mode = basis_mode(_load_green_info(root)) if (root / "green_lib_info.json").is_file() else "full"
    problems = []
    for name in trace_names(output_observables, folder.name, mode):
        path = folder / (name + ".bin")
        if binary or (binary is None and path.is_file()):
            problem = check_file_size(path, n_dist * sampling_num * 4, check_values)
        else:
            problem = check_ascii_table(folder / (name + ".dat"), sampling_num, n_dist + 1)
            # Readers prefer an existing binary even on a resumed dual-format
            # job. A damaged copy must invalidate that job before conversion.
            if not problem and binary is not None and path.is_file():
                problem = check_file_size(path, n_dist * sampling_num * 4, check_values)
        if problem:
            problems.append(problem)
    return problems


def convert_pd2bin_qssp2027(path_green, event_depth, receiver_depth, output_type_ind, *, mode=None):
    """Convert just the retained source-component pairs in native distance order."""
    if mode is None:
        mode = basis_mode(_load_green_info(path_green))
    flags = [0] * len(output_type_list)
    flags[output_type_ind] = 1
    for mt in mt_com_list:
        folder = Path(_job_dir(path_green, event_depth, receiver_depth, mt))
        for name in trace_names(flags, mt, mode):
            path = folder / (name + ".dat")
            binary = path.with_suffix(".bin")
            if not path.exists() and binary.is_file():
                continue
            data = np.loadtxt(path, dtype=np.float32, skiprows=1, ndmin=2)
            write_bin_atomic(data[:, 1:].T, str(binary))


def _publish_traces(folders, names, nt, nr, key, binary):
    """Validate the entire batch before renaming raw traces into the RTP directories."""
    suffix = ".bin" if binary else ".dat"
    outputs = []
    for _, folder in folders:
        for mt in mt_com_list:
            for name in names[mt]:
                raw = folder / f"{mt}{name}{suffix}"
                # Native streams contain one contiguous float32 time series per
                # station, with no time column or Fortran record markers.
                problem = (check_file_size(raw, nr * nt * 4) if binary
                           else check_ascii_table(raw, nt, nr + 1))
                if problem:
                    if binary and not raw.exists() and raw.with_suffix(".dat").exists():
                        raise RuntimeError(f"{problem}. Rebuild QSSP2027 with --binary support")
                    raise RuntimeError(problem)
                outputs.append((raw, folder / mt / (name + suffix)))
    for raw, target in outputs:
        raw.replace(target)
        target.with_suffix(".dat" if binary else ".bin").unlink(missing_ok=True)
    # A new selection must not leave old observables visible to the readers.
    all_names = set(output_names_qssp2027([1] * 11))
    for _, folder in folders:
        for mt in mt_com_list:
            disabled = all_names.difference(names[mt])
            if disabled:
                for path in (folder / mt).iterdir():
                    if path.suffix in (".dat", ".bin") and path.stem in disabled:
                        path.unlink()
            (folder / mt / ".finished").write_text(key, encoding="ascii")


def call_qssp2027(event_depth, receiver_depth, path_green, check_finished=False,
                  cal_spec=True, spec_only=False, binary=False):
    """Run one batch using the prepared full or meridional basis.

    A spectrum-only run writes eight spectral files per depth. cal_spec=False
    requires matching spectral parameters, model and receiver batch.
    Set binary=True for native float32 waveform streams. Standalone calls
    default to text, while the bulk builders request binary by default.
    """
    root = Path(path_green).resolve()
    info = _load_green_info(root)
    depths = [receiver_depth] if np.isscalar(receiver_depth) else list(receiver_depth)
    if event_depth not in info["event_depth_list"] or depths not in info["receiver_depth_batches"]:
        raise ValueError("Use one complete receiver batch from the prepared QSSP2027 library")
    if spec_only and not cal_spec:
        raise ValueError("A spectrum-only job requires cal_spec=True")
    folders = _folders(root, event_depth, depths)
    job = folders[0][0]
    text, spec_key, trace_key = _input_text(root, event_depth, depths, info, cal_spec, spec_only)
    mode = basis_mode(info)
    flags = info["output_observables"]
    nt = qssp_sampling_num(info["time_window"], info["sampling_interval"])
    nr = len(create_points(info["grn_dist_range"], info["grn_delta_dist"]))
    same_depth = any(same_depth_point(info, event_depth, z) for z in depths)
    if same_depth and not spec_only and info["grn_dist_range"][0] == 0:
        warn_coincident_point()
    if not cal_spec or check_finished:
        valid = all(_valid_spectrum(spec, event_depth, spec_key) for spec, _ in folders)
        if not cal_spec and not valid:
            raise RuntimeError(f"Missing or incompatible QSSP2027 spectra in {job}. Run cal_spec=True")
        if check_finished and valid and (spec_only or all(
            _matching_traces(folder, trace_key)
            and all(not check_func_qssp2027(folder / mt, flags, nt, nr, mode=mode, binary=binary)
                    for mt in mt_com_list)
            for _, folder in folders
        )):
            return True

    inp = _write_input(job, text, cal_spec, spec_only)
    names = {mt: trace_names(flags, mt, mode) for mt in mt_com_list}
    suffix = ".bin" if binary else ".dat"
    for spec, folder in folders:
        if cal_spec:
            (spec / ".finished").unlink(missing_ok=True)
            for path in _spectra(spec, event_depth):
                path.unlink(missing_ok=True)
        if not spec_only:
            for mt in mt_com_list:
                (folder / mt / ".finished").unlink(missing_ok=True)
                for name in names[mt]:
                    (folder / f"{mt}{name}{suffix}").unlink(missing_ok=True)
    controls = _harmonic_field(info)
    # Reusing spectra must not overwrite the per-frequency refinement log.
    log = job / ("qssp2027-reuse.log" if controls and not cal_spec else "qssp2027.log")
    unmet = 0
    try:
        if not call_exe(path_inp=inp.relative_to(root).as_posix(),
                        path_finished=str(log), name="qssp2027", cwd=str(root),
                        binary=binary and not spec_only):
            raise RuntimeError(read_failure_log(job) or "QSSP2027 failed")
        # A previous executable may parse the same input while using a
        # different stopping rule or an uncorrected equal-radius kernel.
        gaussian = resolve_source_shape(info["source_radius"], info.get("source_shape")) == "gaussian"
        if controls or same_depth or gaussian:
            window_supported = False
            revision = f"QSSP2027 spectral revision {SPECTRAL_REVISION}"
            supported = False
            with log.open(encoding="utf-8") as stream:
                for line in stream:
                    supported |= line.strip() == revision
                    window_supported |= line.strip() == "QSSP2027 source window GAUSSIAN"
                    unmet += "WARNING: harmonic tolerance unmet" in line
            # Older executables ignore the fifth field and silently calculate a cap.
            if gaussian and not window_supported:
                raise RuntimeError("Rebuild QSSP2027 with GAUSSIAN source window support")
            if not supported:
                raise RuntimeError(f"Rebuild QSSP2027 with {revision} support")
        if cal_spec:
            for spec, _ in folders:
                record = _spectrum_record(spec, event_depth, spec_key)
                (spec / ".finished").write_text(record, encoding="ascii")
        if not spec_only:
            _publish_traces(folders, names, nt, nr, trace_key, binary)
    except Exception as exc:
        failed = job / ".failed"
        if not failed.exists():
            failed.write_text(str(exc), encoding="utf-8")
        raise
    if unmet:
        warnings.warn(
            f"QSSP2027 harmonic tolerance unmet in {unmet} frequency bin(s). "
            f"Results retained. Check the degree limit and path filter in {log}.",
            RuntimeWarning, stacklevel=2,
        )
    return True
