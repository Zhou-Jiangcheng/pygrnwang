"""QSSP2027 waveforms on the original QSSP time grid and RTP directory layout."""

from collections import OrderedDict
from itertools import product
import json
from pathlib import Path

import numpy as np

from ._qssp2027 import (
    basis_mode, component_groups, pack_basis, same_depth_point, warn_coincident_point,
)
from .create_qssp2020 import qssp_sampling_num
from .geo import rotate_rtz_to_enz, rotate_symmetric_tensor_series
from .read_qssp2020 import (
    _process_qssp,
    _read_qssp_node,
    _synthesize_qssp,
    read_time_series_qssp2020 as read_time_series_qssp2027,
)
from .read_spgrn2020 import _spgrn_weights, synthesize_spgrn
from .utils import cal_grid, read_tpts_table


def _info(path_green, green_info):
    if green_info is not None:
        return green_info
    return json.loads((Path(path_green) / "green_lib_info.json").read_text(encoding="utf-8"))


def _index(info, dist):
    return round((dist - info["grn_dist_range"][0]) / info["grn_delta_dist"])


def seek_raw_qssp2027(path_green, event_depth, receiver_depth, dist,
                      output_type="disp", green_info=None):
    """Return native (N, 6*C) RTP responses, restoring structural zeros only."""
    info = _info(path_green, green_info)
    groups = component_groups(output_type) if basis_mode(info) == "spgrn" else None
    index = _index(info, dist)
    if (index == 0 and info["grn_dist_range"][0] == 0
            and same_depth_point(info, event_depth, receiver_depth)):
        warn_coincident_point()
    return _read_qssp_node(
        path_green, event_depth, receiver_depth, index, output_type,
        qssp_sampling_num(info["time_window"], info["sampling_interval"]), groups,
        dtype=np.float32,
    )


def seek_basis_qssp2027(path_green, event_depth, receiver_depth, dist,
                        output_type="disp", green_info=None):
    """Return (K, N) independent EX, SS, DS and CLVD responses.

    Polar vector order is EX(Z,R), SS(Z,R,T), DS(Z,R,T), CLVD(Z,R).
    The native window starts at time_reduction. No differentiation or
    integration is applied. Full libraries are projected on the same basis.
    """
    raw = seek_raw_qssp2027(path_green, event_depth, receiver_depth, dist,
                            output_type, green_info)
    return pack_basis(raw, output_type)


def synthesize_qssp2027(az_deg, time_series, focal_mechanism, output_type="disp", rotate=True):
    """Return float32 traces after contracting the SPGRN radiation coefficients."""
    wave = _contract_basis(az_deg, time_series, focal_mechanism, output_type, rotate)
    return wave.astype(np.float32, copy=False)


def _contract_basis(az_deg, time_series, focal_mechanism, output_type, rotate):
    # Keep moment scaling and rotation in double precision until output.
    even, odd = component_groups(output_type)
    ne, no = len(even), len(odd)
    block = np.asarray(time_series, dtype=float)
    if block.ndim != 2 or block.shape[0] != 4 * ne + 2 * no:
        raise ValueError(f"Invalid independent basis shape for {output_type}")
    if even == (2, 1):
        rtz = synthesize_spgrn(az_deg, block, focal_mechanism)
        return rotate_rtz_to_enz(az_deg, *rtz) if rotate else rtz

    m, t = _spgrn_weights(az_deg, focal_mechanism)
    local = np.empty((ne + no, block.shape[1]))
    # Rows are EX_even, SS_even, SS_odd, DS_even, DS_odd, CLVD_even.
    ds = 2 * ne + no
    local[list(even)] = (m[0] * block[:ne] + m[1] * block[ne:2*ne]
                         + m[2] * block[ds:ds+ne] + m[3] * block[-ne:])
    if no:
        local[list(odd)] = t[0] * block[2*ne:ds] + t[1] * block[ds+ne:ds+ne+no]
    if len(local) == 3:  # Axial vector in ENU at the reference meridian.
        rtz = np.array([local[1], -local[0], local[2]])
        return rotate_rtz_to_enz(az_deg, *rtz) if rotate else rtz
    if len(local) == 6 and rotate:
        return rotate_symmetric_tensor_series(local.T, np.deg2rad(az_deg)).T
    return local


def _weights(grid, target):
    hi = int(np.searchsorted(grid, target))
    if hi == len(grid):
        return [(hi - 1, 1.0)]
    if hi == 0 or grid[hi] == target:
        return [(hi, 1.0)]
    w = (target - grid[hi - 1]) / (grid[hi] - grid[hi - 1])
    return [(hi - 1, 1.0 - w), (hi, w)]


class GridGFCache:
    """LRU of QSSP basis blocks. The observable is part of each cache key.

    Compact blocks use independent SPGRN rows. Full libraries retain all
    6*C rows to reproduce legacy results. max_blocks=0 disables caching.
    """

    def __init__(self, path_green, green_info=None, max_blocks=None):
        if max_blocks is not None and (
            not isinstance(max_blocks, (int, np.integer)) or max_blocks < 0
        ):
            raise ValueError("max_blocks must be a nonnegative integer or None")
        self.path_green = path_green
        self.green_info = info = _info(path_green, green_info)
        self.compact = basis_mode(info) == "spgrn"
        self.dist_arr = cal_grid(*info["grn_dist_range"], info["grn_delta_dist"])
        self.grn_dep_list = np.atleast_1d(info["event_depth_list"]).astype(float)
        self.grn_receiver_list = np.atleast_1d(info["receiver_depth_list"]).astype(float)
        self._sources = np.sort(self.grn_dep_list)
        self._receivers = np.sort(self.grn_receiver_list)
        self._dt = info["sampling_interval"]
        self._nt = qssp_sampling_num(info["time_window"], self._dt)
        self.max_blocks = max_blocks
        self._blocks = OrderedDict()

    def _nearest_key(self, event_depth_km, receiver_depth_km, dist_km):
        src = self.grn_dep_list[np.argmin(np.abs(self.grn_dep_list - event_depth_km))]
        rec = self.grn_receiver_list[np.argmin(np.abs(self.grn_receiver_list - receiver_depth_km))]
        return float(src), float(rec), _index(self.green_info, dist_km)

    def get_block(self, depth_node, rec_node, dist_idx, output_type="disp"):
        """Read a (K, N) basis block by zero-based distance index."""
        if not 0 <= dist_idx < len(self.dist_arr):
            raise IndexError("distance index outside the library")
        if self.dist_arr[dist_idx] == 0 and same_depth_point(self.green_info, depth_node, rec_node):
            warn_coincident_point()
        key = (depth_node, rec_node, dist_idx, output_type)
        if key in self._blocks:
            self._blocks.move_to_end(key)
            return self._blocks[key]
        groups = component_groups(output_type) if self.compact else None
        raw = _read_qssp_node(self.path_green, *key, self._nt, groups, dtype=np.float32)
        block = pack_basis(raw, output_type) if self.compact else raw.T
        if self.max_blocks != 0:
            self._blocks[key] = block
            if self.max_blocks is not None and len(self._blocks) > self.max_blocks:
                self._blocks.popitem(last=False)
        return block

    def tpts_table(self, event_depth_km, receiver_depth_km, dist_km):
        """Return the nearest node's first P and S arrivals in seconds."""
        key = self._nearest_key(event_depth_km, receiver_depth_km, dist_km)
        p, s = read_tpts_table(Path(self.path_green) / "GreenFunc", *key)
        return dict(p_onset=p, s_onset=s)

    def time_series(self, event_depth_km, receiver_depth_km, dist_km, n_cols=None,
                    output_type="disp"):
        """Trilinearly interpolate directly on the common native time grid."""
        src = _weights(self._sources, event_depth_km)
        rec = _weights(self._receivers, receiver_depth_km)
        dist = _weights(self.dist_arr, dist_km)
        result = None
        for (i, a), (j, b), (k, c) in product(src, rec, dist):
            block = self.get_block(self._sources[i], self._receivers[j], k, output_type)
            part = np.multiply(block[:, :n_cols], a * b * c, dtype=np.float64)
            if result is None:
                result = part
            else:
                result += part
        return result.astype(np.float32)

    def _read(self, src, rec, dist, kind, interpolation):
        if interpolation == 0:
            return self.get_block(*self._nearest_key(src, rec, dist), kind)
        if interpolation == 1:
            return self.time_series(src, rec, dist, output_type=kind)
        raise ValueError("interpolate_type must be 0 or 1")

    def _synthesize(self, block, src, rec, az, dist, mechanism, srate, kind, rotate,
                    before_p, pad_zeros, shift, model, band, order, zero_phase, table):
        options = (before_p, pad_zeros, shift, model, band, order, zero_phase,
                   1 / self._dt, self.green_info["time_reduction"], table)
        if not self.compact:
            return _synthesize_qssp(block.T, self.path_green, src, rec, az, dist,
                                    mechanism, srate, kind, rotate, *options)
        wave = _contract_basis(az, block, mechanism, kind, rotate)
        return _process_qssp(wave, self.path_green, src, rec, dist, srate, *options)


def seek_qssp2027(
    path_green, event_depth_km, receiver_depth_km, az_deg, dist_km,
    focal_mechanism, srate, output_type="disp", rotate=True, before_p=None,
    pad_zeros=False, shift=False, only_seismograms=True, model_name=None,
    green_info=None, interpolate_type=0, freq_band=None, butter_order=4,
    zero_phase=False,
):
    """Read either basis with the original QSSP2020 arguments and return structure."""
    info = _info(path_green, green_info)
    # Use the same native float32 nodes, interpolation and postprocessing
    # as cached synthesis for both full and compact libraries.
    cache = GridGFCache(path_green, info, max_blocks=0)
    geometry = (event_depth_km, receiver_depth_km, dist_km)
    block = cache._read(*geometry, output_type, interpolate_type)
    table = cache.tpts_table(*geometry) if before_p is not None or shift or pad_zeros else None
    data, first_p, first_s = cache._synthesize(
        block, event_depth_km, receiver_depth_km, az_deg, dist_km, focal_mechanism,
        srate, output_type, rotate, before_p, pad_zeros, shift, model_name,
        freq_band, butter_order, zero_phase, table,
    )
    data = data.astype(np.float32, copy=False)
    if only_seismograms:
        return data
    src, rec, idx = cache._nearest_key(*geometry)
    return data, table, first_p, first_s, src, rec, cache.dist_arr[idx]


def synthesize_from_cache(
    cache, event_depth_km, receiver_depth_km, az_deg, dist_km, focal_mechanisms,
    srate, output_type="disp", rotate=True, before_p=None, pad_zeros=False,
    shift=False, freq_band=None, butter_order=4, zero_phase=False, n_keep=None,
    model_name=None, interpolate_type=1,
):
    """Return (mechanisms, components, samples) and the nearest P/S table."""
    if n_keep is not None and (not isinstance(n_keep, (int, np.integer)) or n_keep < 0):
        raise ValueError("n_keep must be a nonnegative integer or None")
    mechanisms = list(focal_mechanisms)
    if not mechanisms:
        raise ValueError("Supply at least one focal mechanism")
    geometry = (event_depth_km, receiver_depth_km, dist_km)
    block = cache._read(*geometry, output_type, interpolate_type)
    table = cache.tpts_table(*geometry)
    for i, mechanism in enumerate(mechanisms):
        data, _, _ = cache._synthesize(
            block, event_depth_km, receiver_depth_km, az_deg, dist_km, mechanism,
            srate, output_type, rotate, before_p, pad_zeros, shift, model_name,
            freq_band, butter_order, zero_phase, table,
        )
        kept = data[:, :n_keep]
        if i == 0:
            traces = np.empty((len(mechanisms), *kept.shape), dtype=np.float32)
        traces[i] = kept
    return traces, table
