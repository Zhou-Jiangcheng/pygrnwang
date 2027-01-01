import os
import math
from hashlib import sha256
from pathlib import Path
import shutil
import tempfile

import numpy as np
import pandas as pd

from .utils import (
    convert_earth_model_nd2inp,
    call_exe,
    read_failure_log,
    check_ascii_table,
    check_file_size,
    write_bin_atomic,
)
from ._qseis import PSV_STYPES, SH_STYPES, distance_scale, sampling_grid
from .qseis2025inp import s as str_inp

# nrmax in fortran_src_codes/qseis2025_src/qsglobal.h: distances per input file
QSEIS2025_NRMAX = 101
QSEIS2025_NDEPMAX = 500
# Advisory estimate for the parallel runner. Actual memory depends on the
# frequency, distance, component and receiver counts in each Fortran batch.
QSEIS2025_MEMORY_PER_JOB_GB = 1.4

# output files for each of the five output_observables flags
# (disp/velo, volume, strain, stress, rotation):
# P-SV components for ex, ss, ds, cl and SH components for ss, ds
PSV_COMS_QSEIS2025 = [["tz", "tr"], ["tv"], ["ezz", "ezr", "err", "ett"],
                      ["szz", "szr", "srr", "stt"], ["ot"]]
SH_COMS_QSEIS2025 = [["tt"], [], ["ezt", "ert"], ["szt", "srt"], ["oz", "or"]]


def create_dir_qseis2025(
    path_green,
    event_depth,
    receiver_depth,
    dist_range,
    delta_dist,
    N_each_group=500,
):
    sub_dir = str(
        os.path.join(path_green, "%.2f" % event_depth, "%.2f" % receiver_depth)
    )
    N_dist = math.ceil((dist_range[1] - dist_range[0]) / delta_dist) + 1
    N_dist_group = math.ceil(N_dist / N_each_group)
    for n in range(N_dist_group):
        os.makedirs(os.path.join(sub_dir, "%d_0" % n), exist_ok=True)
    return N_dist, N_dist_group


def create_inp_qseis2025(
    path_green,
    event_depth,
    receiver_depth,
    dist_range,
    delta_dist,
    N_dist,
    N_dist_group,
    N_each_group,
    time_window,
    sampling_interval,
    output_observables,
    slowness_int_algorithm=0,
    eps_estimate_wavenumber=1e-6,
    source_radius_ratio=0.05,
    slowness_window=None,
    time_reduction_velo=0,
    wavenumber_sampling_rate=12,
    anti_alias=0.01,
    free_surface=0,
    wavelet_duration=4,
    wavelet_type=1,
    flat_earth_transform=True,
    path_nd=None,
    earth_model_layer_num=None,
    *, _source_window=None,
):
    dist_range = dist_range.copy()
    output_observables = output_observables.copy()
    path_sub_dir = str(
        os.path.join(path_green, "%.2f" % event_depth, "%.2f" % receiver_depth)
    )
    r_ratio = distance_scale(receiver_depth, flat_earth_transform)
    lines = str_inp.split("\n")
    lines = [line + "\n" for line in lines]

    lines_earth = lines[233:-22]
    lines_end = lines[-22:]

    # SOURCE PARAMETERS
    lines[26] = "%.2f\n" % event_depth

    # RECEIVER PARAMETERS
    lines[42] = "%.2f\n" % receiver_depth
    lines[43] = "1 1\n"
    sampling_num, _ = sampling_grid(time_window, sampling_interval)
    lines[46] = "0.0 %.17g %d\n" % (time_window, sampling_num)
    lines[47] = "1 %.17g\n" % time_reduction_velo

    # WAVENUMBER INTEGRATION PARAMETERS
    lines[73] = "%d\n" % slowness_int_algorithm
    lines[74] = "%.17g %.17g\n" % (eps_estimate_wavenumber, source_radius_ratio)
    if _source_window is not None:
        shape, radius, ratio = _source_window
        lines[0] = "# QSEIS2027 Green functions in a layered half-space.\n"
        lines[59:62] = [
            "#    Gaussian width ratio for automatic smoothing, e.g. 0.05.\n",
            "#    For a fixed window use epswv 0 shape radius_km.\n",
            "#    Shapes: point 0, gaussian sigma_km or disk radius_km.\n",
        ]
        if shape != "legacy":
            lines[74] = f"{eps_estimate_wavenumber:.17g} {ratio:g} {shape} {radius:.17g}\n"
    if slowness_window is not None:
        lines[75] = "%f %f %f %f\n" % (
            slowness_window[0],
            slowness_window[1],
            slowness_window[2],
            slowness_window[3],
        )
    else:
        lines[75] = "0.0 0.0 0.0 0.0\n"
    lines[76] = "%f\n" % wavenumber_sampling_rate
    lines[77] = "%f\n" % anti_alias

    # OPTIONS FOR PARTIAL SOLUTIONS
    lines[111] = "%d\n" % free_surface

    # SOURCE TIME FUNCTION (WAVELET) PARAMETERS (Note 3)
    lines[132] = "%d %d\n" % (wavelet_duration, wavelet_type)

    # OUTPUT FILES FOR GREEN'S FUNCTIONS (Note 4)
    lines[181] = " ".join(["%d" % output_observables[_] for _ in range(5)]) + "\n"

    # GLOBAL MODEL PARAMETERS (Note 5)
    if flat_earth_transform:
        lines[217] = "1\n"
    else:
        lines[217] = "0\n"

    if path_nd is not None:
        lines_earth = convert_earth_model_nd2inp(
            path_nd=path_nd, path_output="earth_model.dat"
        )
    if earth_model_layer_num is None:
        earth_model_layer_num = len(lines_earth)
    else:
        lines_earth = lines_earth[:earth_model_layer_num]
    lines[226] = "%d\n" % earth_model_layer_num
    lines = lines[:227] + lines_earth + lines_end

    for n in range(N_dist_group - 1):
        lines[44] = "%d\n" % N_each_group
        lines[45] = "%f %f\n" % (
            (dist_range[0] + n * N_each_group * delta_dist) * r_ratio,
            (dist_range[0] + ((n + 1) * N_each_group - 1) * delta_dist) * r_ratio,
        )
        path_inp = os.path.join(path_sub_dir, "%d_0" % n, "grn.inp")
        with open(path_inp, "w") as fw:
            fw.writelines(lines)
    else:
        res = N_dist - (N_dist_group - 1) * N_each_group
        lines[44] = "%d\n" % res
        lines[45] = "%f %f\n" % (
            (dist_range[0] + (N_dist_group - 1) * N_each_group * delta_dist) * r_ratio,
            # keep the spacing at delta_dist: the last point may pass dist_range[1]
            (dist_range[0] + (N_dist - 1) * delta_dist) * r_ratio,
        )
        path_inp = os.path.join(path_sub_dir, "%d_0" % (N_dist_group - 1), "grn.inp")
        with open(path_inp, "w") as fw:
            fw.writelines(lines)
    return path_inp


def _depth_input(directories, mode):
    """Combine generated inputs, retaining the exact distance and wavelet records."""
    depths, ranges = [], []
    template = None
    for directory in directories:
        path = directory / "grn.inp"
        lines = path.read_text().splitlines(keepends=True)
        # The receiver block precedes any user-inserted wavelet samples.
        if (len(lines) < 48 or lines[43].split() != ["1", "1"]
                or lines[42].strip() != directory.parent.name):
            raise ValueError("Unexpected QSEIS2025 receiver block in %s" % path)
        depths.append(lines[42].strip())
        ranges.append(lines[45])
        lines[42] = lines[45] = ""
        if template is not None and lines != template:
            raise ValueError(
                "Inputs in a depth batch differ outside the receiver records (%s). "
                "Use receiver_depth_mode='single' for different models or wavelets." % path
            )
        template = lines

    template[42] = "%s %d\n%s\n" % (mode.upper(), len(depths), " ".join(depths))
    if len(set(ranges)) == 1:
        template[45] = ranges[0]
    else:
        # Earth flattening scales distance by the radius at each receiver.
        template[43] = "2 1\n"
        template[45] = "".join(ranges)
    return "".join(template), int(template[46].split()[2]), int(template[44])


def _discard_stale_outputs(directory, flags, binary=False):
    """Invalidate old binaries and components excluded from the new result."""
    selected = {com for com, _ in qseis2025_output_coms(flags)}
    present = set(os.listdir(directory))
    for com, stypes in qseis2025_output_coms([1] * 5):
        # Keep selected binaries until their validated replacements are ready.
        stale = ["grn_%s.bin.tmp" % com]
        if not binary or com not in selected:
            stale.append("grn_%s.bin" % com)
        if binary or com not in selected:
            stale.extend("%s.%s" % (stype, com) for stype in stypes)
        for name in stale:
            if name in present:
                (directory / name).unlink()


def _current_output(directory, backend, binary=False, signature=None):
    """A four-digit run has the right byte count but must not pass a 2027 restart."""
    marker = Path(directory) / ".finished"
    if backend != "qseis2027":
        return marker.is_file()
    try:
        with marker.open("rb") as stream:
            header = stream.read(4096)
            if signature is not None:
                stream.seek(max(0, marker.stat().st_size - 256))
                if signature not in stream.read().splitlines():
                    return False
        # Nine-digit traces converted by an earlier release have the same layout.
        return (b"Waveform output: float32 (9 digits)" in header
                or (binary and b"Waveform output: float32 (binary)" in header))
    except OSError:
        return False


def _call_depth_batch(directories, mode, check_finished, path_green, backend, binary=False):
    first = directories[0] / "grn.inp"
    if mode == "single":
        text = first.read_text()
        lines = text.splitlines()
        nt, nr = int(lines[46].split()[2]), int(lines[44])
    else:
        text, nt, nr = _depth_input(directories, mode)
    flags = read_output_observables_qseis2025(first)
    components = qseis2025_output_coms(flags)
    storage = "bin" if binary else ("text" if backend == "qseis2027" else "auto")
    # Bind restarts to the exact combined input, including every depth and
    # the source window. Identical file sizes alone cannot detect a new source.
    signature = None
    if backend == "qseis2027":
        signature = b"QSEIS2027 input sha256 " + sha256(text.encode()).hexdigest().encode()
    pending = []
    for index, directory in enumerate(directories, 1):
        if (check_finished and _current_output(directory, backend, binary, signature)
                and not check_output_qseis(directory, components, nt, nr, storage=storage)):
            if binary:
                # A prior dual-format run can leave redundant text behind.
                _discard_stale_outputs(directory, flags, binary=True)
            continue
        pending.append((index, directory))
    if not pending:
        return True

    # Recompute the original grid on retry, publishing only unfinished depths.
    # A smaller MULTI batch could change the layer cutoff and wavenumber step.
    with tempfile.TemporaryDirectory(prefix=".qseis-", dir=path_green) as tmp:
        work = Path(tmp)
        (work / "grn.inp").write_text(text)
        for _, directory in pending:
            (directory / ".finished").unlink(missing_ok=True)
        try:
            ok = call_exe(path_inp="grn.inp", path_finished=str(work / ".finished"),
                          name=backend, cwd=tmp, binary=binary)
            if not ok:
                if mode == "single":
                    # Preserve the scalar API's False return on executable failure.
                    failure = directories[0] / ".failed"
                    failure.write_text(read_failure_log(tmp) or f"{backend.upper()} failed",
                                       encoding="utf-8")
                    return False
                raise RuntimeError(read_failure_log(tmp) or f"{backend.upper()} failed")
            outputs = []
            for index, directory in pending:
                suffix = "" if mode == "single" else "_z%04d" % index
                for com, stypes in components:
                    if binary:
                        # The solver packs (distance, basis, time) in reader order.
                        source = work / f"grn{suffix}_{com}.bin"
                        problem = check_file_size(source, nr * len(stypes) * nt * 4)
                        if problem:
                            if not source.exists() and (work / f"{stypes[0]}{suffix}.{com}").exists():
                                raise RuntimeError(f"{problem}. Rebuild QSEIS2027 with --binary support")
                            raise RuntimeError(problem)
                        outputs.append((source, directory / f"grn_{com}.bin"))
                        continue
                    for stype in stypes:
                        source = work / f"{stype}{suffix}.{com}"
                        problem = check_ascii_table(source, nt, nr + 1)
                        if problem:
                            raise RuntimeError(problem)
                        outputs.append((source, directory / ("%s.%s" % (stype, com))))
            if signature is not None:
                marker = work / ".finished"
                window = first.read_text().splitlines()[74].split()
                if len(window) == 4 and window[2].lower() in ("point", "disk", "gaussian"):
                    # Older executables silently ignore trailing list-directed fields.
                    if "QSEIS2027 source window:" not in marker.read_text(encoding="utf-8"):
                        raise RuntimeError("Rebuild QSEIS2027 with source window support")
                with marker.open("ab") as stream:
                    stream.write(b"\n" + signature + b"\n")
            # Readers prefer existing binaries. Invalidate stale results only
            # after every requested output has passed validation.
            for _, directory in pending:
                _discard_stale_outputs(directory, flags, binary)
            for source, target in outputs:
                source.replace(target)
            for _, directory in pending:
                if (work / "layered_model.dat").exists():
                    shutil.copyfile(work / "layered_model.dat", directory / "layered_model.dat")
                (directory / ".failed").unlink(missing_ok=True)
                shutil.copyfile(work / ".finished", directory / ".finished")
        except Exception as exc:
            for _, directory in pending:
                (directory / ".finished").unlink(missing_ok=True)
                if (work / ".failed").exists():
                    shutil.copyfile(work / ".failed", directory / ".failed")
                else:
                    (directory / ".failed").write_text(str(exc), encoding="utf-8")
            raise
    return True


def call_qseis2025(
    event_depth, receiver_depth, n_group, path_green, check_finished=False,
    receiver_depth_mode="multi",
):
    """Run one distance group for a scalar depth or a sequence of up to 500 depths.

    The per-depth grn.inp files must already exist. 'multi' shares the
    propagation grid, 'grouped' preserves per-depth grids, and 'single'
    invokes the original input separately for each receiver.
    """
    return _call_qseis(
        "qseis2025", event_depth, receiver_depth, n_group, path_green,
        check_finished, receiver_depth_mode,
    )


def _call_qseis(backend, event_depth, receiver_depth, n_group, path_green,
                check_finished, receiver_depth_mode, *, binary=False):
    """Run a compatible QSEIS executable with scalar or batched depth records."""
    if receiver_depth_mode not in ("multi", "grouped", "single"):
        raise ValueError("receiver_depth_mode must be 'multi', 'grouped' or 'single'")
    depths = [receiver_depth] if np.isscalar(receiver_depth) else list(receiver_depth)
    if not 1 <= len(depths) <= QSEIS2025_NDEPMAX:
        raise ValueError("Provide 1 to 500 receiver depths per call")
    directories = [
        Path(path_green) / ("%.2f" % event_depth) / ("%.2f" % depth) / ("%d_0" % n_group)
        for depth in depths
    ]
    if len(set(directories)) != len(directories):
        raise ValueError("Receiver depths must be distinct at 0.01 km precision")
    if len(depths) > 1 and receiver_depth_mode != "single":
        return _call_depth_batch(
            directories, receiver_depth_mode, check_finished, path_green, backend, binary
        )
    if backend == "qseis2027":
        # Stage both formats for scalar calls, including switches from binary
        # to text. Otherwise a reader could prefer a stale binary.
        for directory in directories:
            if not _call_depth_batch([directory], "single", check_finished, path_green,
                                     backend, binary):
                return False
        return True

    for directory in directories:
        path_finished = directory / ".finished"
        path_inp = directory / "grn.inp"
        if check_finished and _current_output(directory, backend):
            lines = path_inp.read_text().splitlines()
            nt, nr = int(lines[46].split()[2]), int(lines[44])
            flags = read_output_observables_qseis2025(path_inp)
            if not check_output_qseis2025(directory, flags, nt, nr):
                if len(depths) == 1:
                    return path_finished.read_text(encoding="utf-8").splitlines(keepends=True)
                continue
        if not call_exe(path_inp="grn.inp", path_finished=str(path_finished),
                        name=backend, cwd=str(directory)):
            return False
        if len(depths) > 1 or check_finished:
            _discard_stale_outputs(directory, read_output_observables_qseis2025(path_inp))
    return True


def read_output_observables_qseis2025(path_inp):
    """Read the five output_observables flags from a generated grn.inp."""
    with open(path_inp, "r") as fr:
        lines = fr.readlines()
    # Locate the flags by section, not line number: custom wavelet samples
    # (wavelet_type=0) are inserted above this section and shift it down.
    headings = [i for i, line in enumerate(lines)
                if "OUTPUT FILES FOR GREEN'S FUNCTIONS" in line]
    data = []
    if len(headings) == 1:
        data = [line.split("#", 1)[0].strip() for line in lines[headings[0] + 1:]]
        data = [line for line in data if line]
    # source-type switches, file names, then the output_observables flags
    flags = data[2].split() if len(data) > 2 else []
    if len(flags) != 5 or any(flag not in ("0", "1") for flag in flags):
        raise ValueError("Cannot read output_observables from %s" % path_inp)
    return [int(flag) for flag in flags]


def qseis2025_output_coms(output_observables):
    """Return (component, source types) for the files of the selected observables."""
    coms = []
    for ind, selected in enumerate(output_observables):
        if selected:
            coms += [(com, PSV_STYPES) for com in PSV_COMS_QSEIS2025[ind]]
            coms += [(com, SH_STYPES) for com in SH_COMS_QSEIS2025[ind]]
    return coms


def check_output_qseis(path_greenfunc, coms, sampling_num, n_dist, check_values=False,
                       *, storage="auto"):
    """List the problems with the output of one QSEIS job.

    Parameters
    ----------
    path_greenfunc : str
        Job directory.
    coms : list of tuple
        (component, source types) of every file the job must write.
    sampling_num : int
        Samples per trace.
    n_dist : int
        Distances computed by the job.
    check_values : bool, optional
        Also read binary files and report NaN or infinite values. Default: False.
    storage : {"auto", "bin", "text"}, optional
        Require the requested format when resuming a 2027 build.

    Returns
    -------
    problems : list of str
        Empty when every component exists, as a binary file of the size the
        readers expect or as complete ASCII files.
    """
    problems = []
    for com, stypes in coms:
        path_bin = os.path.join(path_greenfunc, "grn_%s.bin" % com)
        if storage == "bin" or os.path.exists(path_bin):
            problem = check_file_size(
                path_bin, len(stypes) * sampling_num * n_dist * 4, check_values
            )
            problems += [problem] if problem else []
            # A dual-format restart also needs the text. Readers still prefer
            # the binary, so a truncated copy above must invalidate the job.
            if storage != "text":
                continue
        for stype in stypes:
            # a header line, then one row per sample: time and one value per distance
            problem = check_ascii_table(
                os.path.join(path_greenfunc, "%s.%s" % (stype, com)),
                sampling_num,
                n_dist + 1,
            )
            problems += [problem] if problem else []
    return problems


def check_output_qseis2025(
    path_greenfunc, output_observables, sampling_num, n_dist, check_values=False
):
    """List the problems with the output of one qseis2025 job (see check_output_qseis)."""
    return check_output_qseis(
        path_greenfunc,
        qseis2025_output_coms(output_observables),
        sampling_num,
        n_dist,
        check_values,
    )


def convert_qseis_ascii(path_greenfunc, coms, remove=False):
    """Convert the ASCII output of one QSEIS job to grn_<component>.bin files.

    Components without any ASCII file are skipped; ASCII files are removed
    only after their binary file is written.
    """
    for com, stypes in coms:
        paths_ascii = [
            os.path.join(path_greenfunc, "%s.%s" % (stype, com)) for stype in stypes
        ]
        exist = [os.path.exists(path) for path in paths_ascii]
        if not any(exist):
            continue
        if not all(exist):
            raise ValueError(
                "Incomplete output in %s: %s missing"
                % (
                    path_greenfunc,
                    ", ".join(
                        os.path.basename(path)
                        for path, ok in zip(paths_ascii, exist)
                        if not ok
                    ),
                )
            )
        time_series_com = [
            pd.read_csv(path, sep="\\s+").to_numpy()[:, 1:] for path in paths_ascii
        ]
        if len({data.shape for data in time_series_com}) != 1:
            raise ValueError(
                "Output files for %s in %s have different sizes; "
                "the job did not finish" % (com, path_greenfunc)
            )
        write_bin_atomic(
            np.concatenate(time_series_com, dtype=np.float32).T,
            os.path.join(path_greenfunc, "grn_%s.bin" % com),
        )
        if remove:
            for path in paths_ascii:
                os.remove(path)


def convert_pd2bin_qseis2025(path_greenfunc, remove=False):
    convert_qseis_ascii(path_greenfunc, qseis2025_output_coms([1] * 5), remove)


if __name__ == "__main__":
    pass
