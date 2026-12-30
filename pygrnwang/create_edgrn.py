import os
import math

from .edgrn2inp import s as str_inp
from .utils import convert_earth_model_nd2inp, call_exe

# EDGRN supports 10001 distances, EDCMP reads 10000. Both allow 402 depths,
# one of which is reserved for interpolation below the last requested layer.
EDGRN2_NRMAX = 10000
EDGRN2_NZSMAX = 401
# edgrn2 arrays are static and small: about 10 MiB per process (measured)
EDGRN2_MEMORY_PER_JOB_GB = 0.05
# Green's function tables and the number of values in each of their rows
EDGRN2_TABLES = [("edgrn.ss", 10), ("edgrn.ds", 10), ("edgrn.cl", 7)]


def create_inp_edgrn2(
    path_green,
    obs_depth,
    grn_dist_range,
    grn_delta_dist,
    grn_source_depth_range,
    grn_delta_source_depth,
    wavenumber_sampling_rate=12,
    path_nd=None,
    earth_model_layer_num=None,
):
    """Write grn.inp for one receiver depth and a regular EDGRN grid.

    Distances and depths are supplied in km and written in metres. The
    output grid includes one extra source depth for EDCMP interpolation.
    """
    lines = str_inp.split("\n")
    lines = [line + "\n" for line in lines]
    lines_earth = lines[84:-1]
    lines_end = lines[-1]
    lines = lines[:84]

    lines[39] = "%.2f\n" % (obs_depth * 1e3)
    n_dist = math.ceil((grn_dist_range[1] - grn_dist_range[0]) / grn_delta_dist) + 1
    lines[40] = "%d %f %f\n" % (
        n_dist,
        grn_dist_range[0] * 1e3,
        # keep the spacing at grn_delta_dist; the end may pass grn_dist_range[1]
        (grn_dist_range[0] + (n_dist - 1) * grn_delta_dist) * 1e3,
    )
    n_source_depth = (
        math.ceil(
            (grn_source_depth_range[1] - grn_source_depth_range[0])
            / grn_delta_source_depth
        )
        + 1
    )
    # EDCMP places the centre of a dipping 1 m rectangle up to 0.5 m
    # below its nominal top edge. Keep that centre inside the EDGRN table
    # without adding another source to the public EDCMP grid.
    n_source_depth += 1
    lines[41] = "%d %f %f\n" % (
        n_source_depth,
        grn_source_depth_range[0] * 1e3,
        (grn_source_depth_range[0] + (n_source_depth - 1) * grn_delta_source_depth)
        * 1e3,
    )
    lines[51] = "%.17g\n" % wavenumber_sampling_rate
    path_edgrn_obs_dep = str(os.path.join(path_green, "edgrn2", "%.2f" % obs_depth, ""))
    lines[61] = "'%s' 'edgrn.ss' 'edgrn.ds' 'edgrn.cl'\n" % (path_edgrn_obs_dep)

    if path_nd is not None:
        lines_earth = convert_earth_model_nd2inp(
            path_nd=path_nd, path_output="earth_model.dat"
        )
        # Keep the row number, drop Qp and Qs, and convert depth, Vp, Vs
        # and density from km, km/s and g/cm³ to m, m/s and kg/m³.
        # The built-in template already uses SI units.
        for i in range(len(lines_earth)):
            temp = lines_earth[i].split()
            lines_earth[i] = (
                temp[0] + " " + " ".join("%.4f" % (float(_) * 1e3) for _ in temp[1:-2])
            )
            lines_earth[i] = lines_earth[i] + "\n"
    if earth_model_layer_num is None:
        earth_model_layer_num = len(lines_earth)
    else:
        lines_earth = lines_earth[:earth_model_layer_num]
    lines[80] = "%d\n" % earth_model_layer_num

    lines = lines + lines_earth + [lines_end]
    with open(os.path.join(path_edgrn_obs_dep, "grn.inp"), "w") as fw:
        fw.writelines(lines)


def check_output_edgrn2(path_obs_dep):
    """List the problems with the Green's function tables of one edgrn2 job.

    Each table has comment lines, a parameter line starting with the numbers
    of distances and source depths, then one row per distance and source depth.
    """
    # A previously finished table may still lack the extra depth after
    # preprocessing. Compare with the prepared job before reusing it.
    path_inp = os.path.join(path_obs_dep, "grn.inp")
    expected_depths = None
    if os.path.isfile(path_inp):
        with open(path_inp, "rb") as fr:
            data = (s for s in fr if s.strip() and not s.lstrip().startswith(b"#"))
            try:
                next(data)  # receiver depth
                next(data)  # distance grid
                expected_depths = int(next(data).split()[0])
            except (StopIteration, ValueError):
                return ["%s has no source-depth grid" % path_inp]

    problems = []
    for name, n_cols in EDGRN2_TABLES:
        path = os.path.join(path_obs_dep, name)
        if not os.path.exists(path):
            problems.append("%s is missing" % path)
            continue
        with open(path, "rb") as fr:
            lines = [
                line
                for line in fr.read().splitlines()
                if line.strip() and not line.startswith(b"#")
            ]
        try:
            params = lines[0].split()
            n_depths = int(params[3])
            n_rows = int(params[0]) * n_depths
        except (IndexError, ValueError):
            problems.append("%s has no parameter line" % path)
            continue
        if expected_depths is not None and n_depths != expected_depths:
            problems.append(
                "%s has %d source depths, expected %d" % (path, n_depths, expected_depths)
            )
        rows = lines[1:]
        if not rows or len(rows) != n_rows or len(rows[-1].split()) != n_cols:
            problems.append(
                "%s is incomplete: %d rows, expected %d" % (path, len(rows), n_rows)
            )
    return problems


def call_edgrn2(obs_depth, path_green, check_finished=False):
    os.chdir(path_green)
    sub_sub_dir = str(os.path.join("edgrn2", "%.2f" % obs_depth))
    path_inp = str(os.path.join(sub_sub_dir, "grn.inp"))
    path_finished = os.path.join(sub_sub_dir, ".finished")

    if (
        check_finished
        and os.path.exists(path_finished)
        and not check_output_edgrn2(sub_sub_dir)
    ):
        with open(path_finished, "r", encoding="utf-8") as fr:
            output = fr.readlines()
        return output

    output = call_exe(
        path_inp=path_inp,
        path_finished=path_finished,
        name="edgrn2",
    )
    return output
