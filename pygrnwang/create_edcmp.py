import os

import numpy as np
import pandas as pd

from .edcmp2inp import s as str_inp
from .utils import (
    call_exe,
    cal_grid,
    check_ascii_table,
    check_file_size,
    write_bin_atomic,
)

fm_base_list = (
    (315.0, 90.0, 0.0),  # [1,0,0,-1,0,0] m1
    (0.0, 90.0, 0.0),  # [0,1,0,0,0,0] mne
    (0.0, 0.0, 180.0),  # [0,0,1,0,0,0] mnd
    # Conjugate of (180, 45, -90), same tensor. Strike 180 put receivers at
    # y=0 on the negative extension of a rectangle's edge, where Okada's DC3D
    # singular-branch test gives inconsistent corners (stress up to 1e5 Pa).
    (0.0, 45.0, -90.0),  # [0,0,0,1,0,-1] m2
    (0.0, 0.0, 90.0),  # [0,0,0,0,1,0] med
)
output_name_list = ("disp", "strain", "stress", "tilt")
# values per receiver of each output
output_cha_num = {"disp": 3, "strain": 6, "stress": 6, "tilt": 2}
# NRECMAX in fortran_src_codes/edcmp2.0_src/edcglobal.h: receivers per job
EDCMP2_NRECMAX = 500000
# The Fortran arrays are static, so every edcmp2 process commits about
# 0.93 GiB (measured) whatever the grid size; the margin covers the Python side.
EDCMP2_MEMORY_PER_JOB_GB = 1.0


def create_inp_edcmp2(
    path_green: str,
    event_depth: float,
    obs_depth: float,
    dist_range: tuple[float, float],
    delta_dist: float,
    mt_ind: int,
    output_observables: tuple[int, int, int, int],
    layered: bool = True,
    lam: float = 30516224000.0,
    mu: float = 33701888000.0,
):
    """Write grn.inp for one of the five EDCMP basis mechanisms (0–4).

    All depths and distances are in km. In a layered medium, event_depth
    locates the top edge of a 1 m square with 1 m slip. For a homogeneous
    half-space it locates a unit-potency point source (1 m³), with lam and
    mu in Pa. The four output flags select displacement, strain, stress
    and tilt in that order.
    """
    fm = fm_base_list[mt_ind]
    path_sub_dir = str(
        os.path.join(
            path_green,
            "edcmp2",
            "%.2f" % event_depth,
            "%.2f" % obs_depth,
            "%d" % mt_ind,
            "",
        )
    )
    os.makedirs(path_sub_dir, exist_ok=True)
    lines = str_inp.split("\n")
    lines = [line + "\n" for line in lines]
    lines_after_sources = lines[97:]
    lines = lines[:96]

    lines[44] = "1\n"
    dist_grid = cal_grid(dist_range[0], dist_range[1], delta_dist)
    nx = len(dist_grid)
    lines[45] = "%d\n" % nx
    lines[46] = "(%f,0) (%f,0)\n" % (
        dist_grid[0] * 1e3,
        # keep the spacing at delta_dist; the end may pass dist_range[1]
        dist_grid[-1] * 1e3,
    )

    lines[59] = "'%s'\n" % path_sub_dir
    lines[60] = "%d %d %d %d\n" % (
        output_observables[0],
        output_observables[1],
        output_observables[2],
        output_observables[3],
    )
    lines[91] = "1\n"

    # Layered: 1 m x 1 m rectangle, 1 m slip. Half-space: unit-potency point
    # source (1 m^3, Okada DC3D0), which has no rectangle-edge singularities.
    size = 1 if layered else 0
    lines_sources = [
        "1 1 0 0 %f %d %d %.1f %.1f %.1f\n"
        % (event_depth * 1e3, size, size, fm[0], fm[1], fm[2])
    ]
    if layered:
        lines_after_sources[32] = "1\n"
        path_edgrn = os.path.join(path_green, "edgrn2", "%.2f" % obs_depth, "")
        lines_after_sources[33] = "'%s' 'edgrn.ss' 'edgrn.ds' 'edgrn.cl'\n" % (
            path_edgrn
        )
    else:
        lines_after_sources[32] = "0\n"
        lines_after_sources[33] = "%f %f %f\n" % (obs_depth * 1e3, lam, mu)

    lines = lines + lines_sources + lines_after_sources
    with open(os.path.join(path_sub_dir, "grn.inp"), "w") as fw:
        fw.writelines(lines)


def _ignored_geometry(path_sub_dir):
    """Return the first out-of-table warning, including from older libraries."""
    for marker in (".finished", ".failed"):
        path = os.path.join(path_sub_dir, marker)
        if os.path.isfile(path):
            with open(path, encoding="utf-8", errors="replace") as fr:
                for line in fr:
                    if "sources ignored!" in line or "distances ignored!" in line:
                        return "%s: %s" % (path, line.strip())
            break
    return None


def call_edcmp2(event_depth, obs_depth, mt_ind, path_green, check_finished=False):
    os.chdir(path_green)
    sub_sub_dir = str(
        os.path.join(
            path_green,
            "edcmp2",
            "%.2f" % event_depth,
            "%.2f" % obs_depth,
            "%d" % mt_ind,
            "",
        )
    )
    path_inp = str(os.path.join(sub_sub_dir, "grn.inp"))
    path_finished = os.path.join(sub_sub_dir, ".finished")

    if (
        check_finished
        and os.path.exists(path_finished)
        and len(os.listdir(sub_sub_dir)) > 2
        and not _ignored_geometry(sub_sub_dir)
    ):
        with open(path_finished, "r", encoding="utf-8") as fr:
            output = fr.readlines()
        return output

    output = call_exe(
        path_inp=path_inp,
        path_finished=path_finished,
        name="edcmp2",
    )
    # The executable exits normally even when it dropped a source/receiver.
    if output and _ignored_geometry(sub_sub_dir):
        os.replace(path_finished, os.path.join(sub_sub_dir, ".failed"))
        return False
    return output


def check_output_edcmp2(path_sub_dir, output_observables, n_dist, check_values=False):
    """List the problems with the output of one edcmp2 job.

    Every selected output must exist as <output>.bin with one float32 row per
    receiver, or as hs.<output> with three header lines, then one row per
    receiver with its x, y and values. A log entry reporting an ignored
    source or distance invalidates the job even if every row is present.
    """
    problem = _ignored_geometry(path_sub_dir)
    problems = [problem] if problem else []
    for ind, selected in enumerate(output_observables):
        if not selected:
            continue
        output_name = output_name_list[ind]
        cha_num = output_cha_num[output_name]
        path_bin = os.path.join(path_sub_dir, "%s.bin" % output_name)
        if os.path.exists(path_bin):
            problem = check_file_size(path_bin, n_dist * cha_num * 4, check_values)
        else:
            problem = check_ascii_table(
                os.path.join(path_sub_dir, "hs.%s" % output_name),
                n_dist,
                2 + cha_num,
                skip_rows=3,
            )
        problems += [problem] if problem else []
    return problems


def convert_edcmp2(path_sub_dir, output_type_ind, remove=False):
    output_name = output_name_list[output_type_ind]
    path_bin = os.path.join(path_sub_dir, "%s.bin" % output_name)
    fname_df = str(os.path.join(path_sub_dir, "hs.%s" % output_name))
    if not os.path.exists(fname_df) and os.path.exists(path_bin):
        # converted before and the ASCII file removed
        return np.fromfile(path_bin, dtype=np.float32).reshape(
            -1, output_cha_num[output_name]
        )
    df = pd.read_csv(
        fname_df,
        skiprows=3,
        sep="\\s+",
        header=None,
    )
    values_raw = np.asarray(df.to_numpy()[:, 2:], dtype=np.float32)
    write_bin_atomic(values_raw, path_bin)
    if remove:
        os.remove(fname_df)
    return values_raw
