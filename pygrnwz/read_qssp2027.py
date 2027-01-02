"""Read QSSP2027 waveforms on the native time grid and RTP directory layout."""

from collections import OrderedDict
from itertools import product
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import signal

from ._qssp2027 import (
    _component_suffixes,
    _job_dir,
    _load_green_info,
    basis_mode,
    component_groups,
    mt_com_list,
    pack_basis,
    qssp_sampling_num,
    same_depth_point,
    warn_coincident_point,
)
from .focal_mechanism import check_convert_fm, convert_mt_axis, tensor2full_tensor_matrix
from .geo import create_rotate_z_mat, rotate_rtz_to_enz, rotate_symmetric_tensor_series
from .signal_process import _shift_window, filter_butter, resample
from .utils import cal_grid, read_tpts_table, resolve_shift_model, shift_green2real_tpts


def read_time_series_qssp2027(path_bin, ind, sampling_num):
    """Read one zero-based station's native float32 trace."""
    return np.fromfile(
        path_bin, dtype=np.float32, count=sampling_num, offset=ind * sampling_num * 4
    )


def _read_qssp_node(path_green, event_depth, receiver_depth, ind, output_type, nt_cut,
                    groups=None, *, dtype=np.float32):
    """Read six RTP responses, restoring only symmetry-forbidden columns."""
    suffixes = _component_suffixes(output_type)
    n = len(suffixes)
    data = np.zeros((nt_cut, len(mt_com_list) * n), dtype=dtype)
    for i, mt in enumerate(mt_com_list):
        folder = Path(_job_dir(path_green, event_depth, receiver_depth, mt))
        indices = range(n) if groups is None else groups[mt in ("mrp", "mtp")]
        for j in indices:
            path = folder / f"_{output_type}{suffixes[j]}.bin"
            if path.is_file():
                trace = read_time_series_qssp2027(path, ind, nt_cut)
            else:
                # Text tables include a time column before the station columns.
                stations = pd.read_csv(path.with_suffix(".dat"), sep=r"\s+").to_numpy()[:, 1:]
                trace = stations[:, ind]
            data[:, i * n + j] = trace
    return data


def _radiation_weights(az_in_deg, focal_mechanism):
    """Return the four even and two odd radiation coefficients in SPGRN order."""
    [M11, M12, M13, M22, M23, M33] = check_convert_fm(focal_mechanism=focal_mechanism)
    # Isotropic, strike-slip, dip-slip and vertical CLVD amplitudes.
    exp = (M11 + M22 + M33) / 3
    ss1 = -M12
    ss2 = (M11 - M22) / 2
    ds1 = M13
    ds2 = -M23
    clvd = M33 - exp

    az = np.deg2rad(180 - az_in_deg)
    sin_az, cos_az = np.sin(az), np.cos(az)
    sin_2az, cos_2az = np.sin(2 * az), np.cos(2 * az)
    m1 = [exp, ss1 * sin_2az + ss2 * cos_2az, ds1 * cos_az + ds2 * sin_az, clvd]
    m2 = [ss1 * cos_2az - ss2 * sin_2az, ds1 * sin_az - ds2 * cos_az]
    return m1, m2


def _synthesize_polar(az_in_deg, time_series, focal_mechanism):
    m1, m2 = _radiation_weights(az_in_deg, focal_mechanism)
    z = (
        time_series[0] * m1[0]
        + time_series[2] * m1[1]
        + time_series[5] * m1[2]
        + time_series[8] * m1[3]
    )
    r = (
        time_series[1] * m1[0]
        + time_series[3] * m1[1]
        + time_series[6] * m1[2]
        + time_series[9] * m1[3]
    )
    t = time_series[4] * m2[0] + time_series[7] * m2[1]

    seismograms = np.array([r, t, z])
    return seismograms


def _synthesize_qssp(
    raw_final, path_green, event_depth_km, receiver_depth_km, az_deg, dist_km,
    focal_mechanism, srate, output_type, rotate, before_p, pad_zeros, shift,
    model_name, freq_band, butter_order, zero_phase, srate_grn, time_reduction, tpts_table,
):
    """Rotate and process one QSSP basis block on its aligned time grid."""
    sampling_num = raw_final.shape[0]
    # Rotate the source into the reference geometry used by the library.
    gamma = np.deg2rad(az_deg)
    A_rotate = create_rotate_z_mat(gamma=gamma)
    focal_mechanism = check_convert_fm(focal_mechanism)
    mt_ned_full = tensor2full_tensor_matrix(mt=focal_mechanism, flag="ned")
    mt_rotate = A_rotate.T @ mt_ned_full @ A_rotate
    mt_list = np.array(
        [
            mt_rotate[0, 0],
            mt_rotate[0, 1],
            mt_rotate[0, 2],
            mt_rotate[1, 1],
            mt_rotate[1, 2],
            mt_rotate[2, 2],
        ]
    )
    mt_rtp = convert_mt_axis(mt_list, "ned2rtp")

    n_components = len(_component_suffixes(output_type))
    if n_components == 1:
        u = raw_final
        u_enz_green_north = np.zeros((sampling_num, 1))
        for i_rtp in range(6):
            u_enz_green_north[:, 0] += mt_rtp[i_rtp] * u[:, i_rtp]
        seismograms = u_enz_green_north.T

    elif n_components == 3:
        u_all = raw_final
        u_enz_green_north = np.zeros((sampling_num, 3))
        for i_rtp in range(6):
            for i_enz in range(3):
                u_enz_green_north[:, i_enz] += (
                    mt_rtp[i_rtp] * u_all[:, i_enz + 3 * i_rtp]
                )
        u_rtz = np.zeros((sampling_num, 3))
        u_rtz[:, 0] = u_enz_green_north[:, 1]
        u_rtz[:, 1] = -u_enz_green_north[:, 0]
        u_rtz[:, 2] = u_enz_green_north[:, 2]
        seismograms = u_rtz.T

        if rotate:
            seismograms = rotate_rtz_to_enz(
                az_deg, r=u_rtz[:, 0], t=u_rtz[:, 1], z=u_rtz[:, 2]
            )

    else:  # Six independent components of a symmetric tensor.
        epsilon_all = raw_final
        epsilon_enz_green_north = np.tensordot(
            epsilon_all.reshape(sampling_num, 6, 6), mt_rtp, axes=(1, 0)
        )
        if rotate:
            seismograms = rotate_symmetric_tensor_series(
                epsilon_enz_green_north, gamma
            ).T
        else:
            seismograms = epsilon_enz_green_north.T

    return _process_qssp(
        seismograms, path_green, event_depth_km, receiver_depth_km, dist_km, srate,
        before_p, pad_zeros, shift, model_name, freq_band, butter_order, zero_phase,
        srate_grn, time_reduction, tpts_table,
    )


def _process_qssp(
    seismograms, path_green, event_depth_km, receiver_depth_km, dist_km, srate,
    before_p, pad_zeros, shift, model_name, freq_band, butter_order, zero_phase,
    srate_grn, time_reduction, tpts_table,
):
    """Keep the native time origin, filters and resampling common to both bases."""
    sampling_num = seismograms.shape[1]
    # Filter at the native rate before moving the requested window.
    if freq_band is not None and (freq_band[0] is not None or freq_band[1] is not None):
        seismograms = filter_butter(
            seismograms, srate_grn, freq_band, butter_order, zero_phase
        )

    # P-relative offsets use whole samples. For origin alignment retain
    # any fractional offset introduced by time_reduction.
    ts_count = 0
    if before_p is not None:
        ts_count = round(
            (tpts_table["p_onset"] - time_reduction - before_p) * srate_grn
        )
    if pad_zeros:
        if before_p is not None:
            raise ValueError("can not set before_p and pad_zeros together")
        ts_count = -time_reduction * srate_grn
    seismograms = _shift_window(seismograms, ts_count)

    if shift:
        seismograms, first_p, first_s = shift_green2real_tpts(
            seismograms=seismograms,
            tpts_table=tpts_table,
            srate=srate_grn,
            # Measure the P lead from the first sample of the selected window.
            green_before_p=tpts_table["p_onset"]
            - time_reduction
            - ts_count / srate_grn,
            event_depth_km=event_depth_km,
            dist_in_km=dist_km,
            receiver_depth_km=receiver_depth_km,
            model_name=resolve_shift_model(path_green, model_name),
        )
    else:
        first_p = None
        first_s = None

    len_after_resample = round(sampling_num * srate / srate_grn)
    # Trim the polyphase result to the same rounded length as the FFT path.
    if float(srate_grn).is_integer() and float(srate).is_integer():
        gcd = np.gcd(int(srate), int(srate_grn))
        p = int(srate) // gcd
        q = int(srate_grn) // gcd
        seismograms_resample = signal.resample_poly(seismograms, p, q, axis=1)[
            :, :len_after_resample
        ]
    else:
        seismograms_resample = np.zeros((seismograms.shape[0], len_after_resample))
        for i in range(seismograms.shape[0]):
            seismograms_resample[i] = resample(
                seismograms[i], srate_old=srate_grn, srate_new=srate, zero_phase=True
            )[:len_after_resample]

    return seismograms_resample, first_p, first_s


def _info(path_green, green_info):
    if green_info is not None:
        return green_info
    return _load_green_info(path_green)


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
        rtz = _synthesize_polar(az_deg, block, focal_mechanism)
        return rotate_rtz_to_enz(az_deg, *rtz) if rotate else rtz

    m, t = _radiation_weights(az_deg, focal_mechanism)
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
    6*C rows for direct contraction in the RTP basis. max_blocks=0 disables caching.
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
    """Read and synthesize either compact or full QSSP2027 responses."""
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
