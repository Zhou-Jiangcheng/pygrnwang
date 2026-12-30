"""Time grids, reduced distances and component storage shared by both QSEIS versions."""

import os

import numpy as np
import pandas as pd


PSV_STYPES = ["ex", "ss", "ds", "cl"]
SH_STYPES = ["ss", "ds"]


def sampling_grid(time_window, requested_interval):
    """Return the existing QSEIS sample count and the interval used by qsgetinp."""
    if time_window <= 0 or requested_interval <= 0:
        raise ValueError("time_window and sampling_interval must be positive")
    count = round(time_window / requested_interval + 1)
    if count < 2:
        raise ValueError("QSEIS requires at least two samples")
    return count, time_window / (count - 1)


def native_rate(info):
    # Older libraries saved the requested interval even for non-integral grids.
    if "time_window" in info:
        return (info["sampling_num"] - 1) / info["time_window"]
    return 1 / info["sampling_interval"]


def distance_scale(receiver_depth, flat_earth_transform):
    return (6371 - receiver_depth) / 6371 if flat_earth_transform else 1.0


def reduced_time(info, grn_dist, grn_dep_receiver):
    """qsfftinv uses the same receiver-radius distance as the input writer."""
    velocity = info["time_reduction_velo"]
    if velocity <= 0:
        return 0.0
    scale = distance_scale(grn_dep_receiver, info.get("flat_earth_transform", False))
    return grn_dist * scale / velocity


def read_components(folder, start_count, psv, sh, sampling_num=None, storage="auto"):
    """Select storage per component, including partially converted libraries."""
    series = []
    for names, stypes in ((psv, PSV_STYPES), (sh, SH_STYPES)):
        for name in names:
            path = os.path.join(folder, "grn_%s.bin" % name)
            if storage == "bin" or (storage == "auto" and os.path.exists(path)):
                count = len(stypes) * sampling_num
                values = np.fromfile(
                    path, dtype=np.float32, count=count, offset=start_count * count * 4
                )
                if values.size != count:
                    raise ValueError("Incomplete QSEIS record %d in %s" % (start_count, path))
                series.append(values.reshape(len(stypes), sampling_num))
            else:
                traces = []
                for stype in stypes:
                    path = os.path.join(folder, "%s.%s" % (stype, name))
                    # The first ASCII column is time, followed by one per distance.
                    table = pd.read_csv(path, sep=r"\s+")
                    traces.append(table.iloc[:, start_count + 1].to_numpy())
                series.append(np.asarray(traces, dtype=np.float32))
    return series
