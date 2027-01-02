"""Shared QSSP2027 geometry, file layout and meridional basis conventions."""

import json
import math
import os
import warnings
from pathlib import Path

import numpy as np


mt_com_list = ["mrr", "mtt", "mpp", "mrt", "mrp", "mtp"]
# The order of the eleven output flags matches qpgetinp.f.
output_type_list = [
    "disp",
    "velo",
    "acce",
    "strain",
    "strain_rate",
    "stress",
    "stress_rate",
    "rota",
    "rota_rate",
    "gravitation",
    "gravimeter",
]
# A complete radial solution contains all eight spectral files.
spec_prefix_list = ["U", "V", "W", "E", "F", "G", "P", "Q"]


def qssp_sampling_num(time_window, sampling_interval):
    """Match QSSP's 1 + IDNINT(twinout / dtout), including half samples."""
    intervals = float(time_window) / float(sampling_interval)
    count = math.floor(intervals)
    return 1 + count + int(intervals - count >= 0.5)


def _load_green_info(path_green):
    return json.loads((Path(path_green) / "green_lib_info.json").read_text(encoding="utf-8"))


def _job_dir(path_green, event_depth, receiver_depth, mt_com):
    """Build the path used by both the native job and the library reader."""
    branch = "GreenSpec" if mt_com == "spec" else "GreenFunc"
    base = os.path.join(path_green, branch, f"{event_depth:.2f}", f"{receiver_depth:.2f}")
    return base if mt_com == "spec" else os.path.join(base, mt_com)


def _component_suffixes(output_type):
    if output_type == "gravimeter":
        return [""]
    if output_type in ["disp", "velo", "acce", "rota", "rota_rate", "gravitation"]:
        return ["_e", "_n", "_z"]
    if output_type in ["stress", "stress_rate", "strain", "strain_rate"]:
        return ["_ee", "_en", "_ez", "_nn", "_nz", "_zz"]
    raise ValueError(f"Unsupported QSSP2027 output type: {output_type!r}")


def same_depth_point(info, source, receiver):
    """Use the depth precision of the actual Fortran input and directory names."""
    return (info.get("source_radius", 0) <= 0
            and round(float(source), 2) == round(float(receiver), 2))


def warn_coincident_point():
    """Keep the raw zero-distance node while making its interpretation explicit."""
    warnings.warn(
        "Coincident QSSP2027 point source and receiver. The zero-distance node "
        "holds a truncated series at a physical singularity. Interpolation "
        "using this node can depend on the degree cutoff.",
        RuntimeWarning, stacklevel=3,
    )


def basis_mode(info):
    """Select the storage layout within QSSP2027.

    Early QSSP2027 builds wrote the full basis without a mode field.
    The 'spgrn' value denotes compact QSSP records, not a separate solver.
    """
    mode = info.get("basis_mode", "full")
    if mode not in ("spgrn", "full"):
        raise ValueError("basis_mode must be 'spgrn' or 'full'")
    return mode


def component_groups(kind):
    """Even and odd ENU component indices under east-west reflection."""
    suffixes = _component_suffixes(kind)
    if len(suffixes) == 1:
        return (0,), ()
    if len(suffixes) == 6:
        return (0, 3, 4, 5), (1, 2)
    if kind in ("rota", "rota_rate"):
        return (0,), (1, 2)  # Axial vectors acquire the determinant sign.
    return (2, 1), (0,)  # Vertical, radial, then east (negative transverse).


def trace_names(flags, mt, mode):
    """Native filenames retained for one RTP source and observable mask."""
    names = []
    for kind, selected in zip(output_type_list, flags):
        if selected:
            suffixes = _component_suffixes(kind)
            indices = (component_groups(kind)[mt in ("mrp", "mtp")]
                       if mode == "spgrn" else range(len(suffixes)))
            names.extend(f"_{kind}{suffixes[i]}" for i in indices)
    return names


def pack_basis(raw, kind):
    """Map native RTP columns into EX, SS, DS, CLVD rows in SPGRN order."""
    even, odd = component_groups(kind)
    # Form linear combinations in double, then round once to the input storage type.
    rr, tt, pp, rt, rp, tp = raw.astype(np.float64, copy=False).T.reshape(6, -1, len(raw))
    # Mtt and Mpp share the horizontal mean. Its trace and difference
    # isolate the isotropic, vertical CLVD and horizontal SS responses.
    horizontal = tt[list(even)] + pp[list(even)]
    sign = -1 if even == (2, 1) else 1  # SPGRN stores T, not E.
    return np.concatenate((
        rr[list(even)] + horizontal,
        tt[list(even)] - pp[list(even)], sign * tp[list(odd)],
        -rt[list(even)], sign * rp[list(odd)],
        rr[list(even)] - 0.5 * horizontal,
    )).astype(raw.dtype, copy=False)
