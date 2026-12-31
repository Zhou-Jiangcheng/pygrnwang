import os
import json
from collections import OrderedDict
from typing import Union

import numpy as np
from scipy import signal

from .read_tpts_table import read_tpts_table
from .utils import resolve_shift_model, shift_green2real_tpts
from .focal_mechanism import check_convert_fm
from .geo import rotate_rtz_to_enz
from .signal_process import _shift_window, resample, filter_butter


def _spgrn_weights(az_in_deg, focal_mechanism):
    """Return the four even and two odd radiation coefficients in SPGRN order."""
    [M11, M12, M13, M22, M23, M33] = check_convert_fm(focal_mechanism=focal_mechanism)
    # expl.,strike-slip,dip-slip,clvd
    exp = (M11 + M22 + M33) / 3
    ss1 = -M12
    ss2 = (M11 - M22) / 2
    ds1 = M13
    ds2 = -M23
    clvd = M33 - exp

    az = np.deg2rad(180 - az_in_deg)
    # az = np.deg2rad(az_in_deg)
    sin_az, cos_az = np.sin(az), np.cos(az)
    sin_2az, cos_2az = np.sin(2 * az), np.cos(2 * az)
    m1 = [exp, ss1 * sin_2az + ss2 * cos_2az, ds1 * cos_az + ds2 * sin_az, clvd]
    m2 = [ss1 * cos_2az - ss2 * sin_2az, ds1 * sin_az - ds2 * cos_az]
    return m1, m2


def synthesize_spgrn(az_in_deg, time_series, focal_mechanism):
    m1, m2 = _spgrn_weights(az_in_deg, focal_mechanism)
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


def _check_spgrn_output_type(output_type):
    if output_type not in ("disp", "velo", "acce"):
        raise ValueError("SPGRN output_type must be 'disp', 'velo' or 'acce'")


def _spgrn_record_length(green_info):
    # Use the stored count because Fortran and Python round half samples differently.
    return 3 + 10 * (2 + green_info["samples_num"])


def _spgrn_timing(record_start, p_onset, srate, before_p, pad_zeros):
    """Return the window offset in samples and the original P lead in seconds.

    Positive offsets move the window start later. P-relative windows use
    whole samples. Origin alignment preserves fractional offsets for
    interpolation. Cached synthesis may defer reading the record start.
    """
    if before_p is not None and pad_zeros:
        raise ValueError("can not set before_p and pad_zeros together")
    if record_start is None:
        return 0, None
    green_before_p = p_onset - record_start
    if pad_zeros:
        return -record_start * srate, green_before_p
    if before_p is not None:
        return round((green_before_p - before_p) * srate), green_before_p
    return 0, green_before_p


def read_spgrn_data_by_index(path_grn_data, dist_index, green_info, *, return_start=False):
    """Read the ten velocity traces at one distance index.

    With return_start=True, also return the first sample time in seconds
    from the source origin, stored between the two Fortran record markers.
    """
    N_T = green_info["samples_num"]
    # The time header and each trace have a leading and a trailing marker.
    length_each = _spgrn_record_length(green_info)
    start_count = dist_index * length_each

    with open(path_grn_data, "rb") as fr:
        time_series = np.fromfile(
            file=fr, dtype=np.float32, count=length_each, offset=start_count * 4
        )

    data = time_series[3:].reshape(10, 2 + N_T)[:, 1:-1]
    return (data, float(time_series[1])) if return_start else data


def read_spgrn_data_two_indices(path_grn_data, dist_idx_low, dist_idx_high, green_info):
    """Read two distance indices in a single file open for efficiency."""
    N_T = green_info["samples_num"]
    length_each = _spgrn_record_length(green_info)
    bytes_each = length_each * 4

    with open(path_grn_data, "rb") as fr:
        fr.seek(dist_idx_low * bytes_each)
        raw_low = np.frombuffer(fr.read(bytes_each), dtype=np.float32).copy()
        fr.seek(dist_idx_high * bytes_each)
        raw_high = np.frombuffer(fr.read(bytes_each), dtype=np.float32).copy()

    shape = (10, 2 + N_T)
    data_low = raw_low[3:].reshape(shape)[:, 1:-1]
    data_high = raw_high[3:].reshape(shape)[:, 1:-1]
    return data_low, data_high


def get_sorted_grid_params(target, grid_list):
    """
    Helper to find neighbors and weight for 1D interpolation on a sorted list.
    Returns: val_low, val_high, weight_high, idx_low
    """
    arr = np.array(grid_list)
    if len(arr) == 0:
        raise ValueError("Grid list is empty")
    if len(arr) == 1:
        return arr[0], arr[0], 0.0, 0

    # Handle out of bounds by clamping
    if target <= arr[0]:
        return arr[0], arr[0], 0.0, 0
    if target >= arr[-1]:
        return arr[-1], arr[-1], 0.0, len(arr) - 1

    idx = np.searchsorted(arr, target)
    # arr[idx-1] <= target <= arr[idx]
    val_low = arr[idx - 1]
    val_high = arr[idx]

    if val_high == val_low:
        weight = 0.0
    else:
        weight = (target - val_low) / (val_high - val_low)

    return val_low, val_high, weight, idx - 1


def seek_spgrn2020(
    path_green: str,
    event_depth_km: float,
    receiver_depth_km: float,
    az_deg: float,
    dist_km: float,
    focal_mechanism: Union[np.ndarray, list],
    srate: float,
    output_type: str = "disp",
    rotate: bool = True,
    before_p: Union[float, None] = None,
    pad_zeros: bool = False,
    shift: bool = False,
    only_seismograms: bool = True,
    model_name: Union[str, None] = None,
    green_info: Union[dict, None] = None,
    interpolate_type: int = 0,
    freq_band=None,
    butter_order: int = 4,
    zero_phase: bool = False,
):
    """Synthesize SPGRN2020 waveforms from a precomputed Green library.

    Parameters
    ----------
    path_green : str
        Absolute library root containing green_lib_info.json and backend subdirectories.
    event_depth_km : float
        Requested source depth in km, positive down.
    receiver_depth_km : float
        Requested receiver depth in km, positive down.
    az_deg : float
        Source-to-receiver azimuth in degrees clockwise from north.
    dist_km : float
        Epicentral distance in km; query within the stored distance grid.
    focal_mechanism : array_like
        Either [strike, dip, rake] in degrees; [M0, strike, dip, rake]; six NED components [Mnn, Mne, Mnd, Mee, Med, Mdd]; or [M0, six components]. Three angles imply unit moment; seven entries normalize the six-component shape to M0. Moments are in N m.
    srate : float
        Positive output sampling rate in Hz.
    output_type : str, optional
        Choose 'disp' (m), 'velo' (m/s) or 'acce' (m/s^2).
    rotate : bool, optional
        Return east, north, up if True or radial, transverse, up if False.
        Positive transverse points counterclockwise from radial viewed from above.
    before_p : float or None, optional
        Requested lead in seconds before the nearest node's P arrival.
        The reader rounds the window shift to the nearest native sample.
        Leave this unset to keep the native start or use pad_zeros.
    pad_zeros : bool, optional
        Set the first sample to the source origin. Fractional offsets use
        linear interpolation. Use this option only when before_p is None.
    shift : bool, optional
        Adjust arrivals to the requested geometry with TauP while keeping
        the selected window fixed. The correction uses P alone if the
        stored or recomputed S arrival is unavailable.
    only_seismograms : bool, optional
        Return just the waveform array when True; False returns the array and six metadata fields. Default: True.
    model_name : str or None, optional
        TauP name or model path for shift=True. None uses the library's
        noQ.nd when available and the built-in ak135 otherwise.
    green_info : dict or None, optional
        Preloaded green_lib_info.json mapping; None loads it from path_green. Default: None.
    interpolate_type : int, optional
        Use 0 for the nearest node or 1 for trilinear interpolation in
        source depth, receiver depth and distance. Arrival metadata always
        comes from the nearest node.
    freq_band : sequence of float or None, optional
        Optional Butterworth cutoffs [low, high] in Hz at the native rate.
        Use None for either cutoff to omit that side of the band.
    butter_order : int, optional
        Butterworth filter order. Default: 4.
    zero_phase : bool, optional
        Apply the optional filter forward and backward if True or causally
        if False. Resampling is independent of this setting.

    Returns
    -------
    seismograms : numpy.ndarray
        Three components by N time samples at the requested rate.
    metadata : tuple, conditional
        If only_seismograms=False, returns the seven-tuple
        (seismograms, tpts_table, first_p, first_s, grn_dep_source,
        grn_dep_receiver, grn_dist). The last three fields describe the nearest
        stored node in km, including when waveforms are interpolated.
        first_p and first_s are None unless shift=True. Recomputed arrival
        times are in seconds from the source origin. A missing S arrival
        may be NaN.
        tpts_table contains the nearest node's P and S onset times in
        seconds from the source origin, takeoff angles and slownesses.

    Raises
    ------
    OSError
        Metadata, selected observables or travel-time files are missing.
    ValueError
        Time options conflict, filter or output parameters are invalid,
        or shift=True requires a missing P arrival.
    KeyError
        Library metadata lacks keys required by this backend.

    Notes
    -----
    The Fortran header gives the first sample time in seconds from the
    source origin. Each grid node can start at a different time. For
    interpolation, the reader aligns the contributing records to the
    nearest node's time grid or to time zero if pad_zeros=True. Window
    shifts preserve the sample count and fill uncovered times with zeros.

    The reader resamples velocity before converting it to displacement or
    acceleration. The cumulative sum includes the first velocity sample.
    The backward difference assumes zero velocity before the first sample.
    Moments retain the scale supplied to check_convert_fm.
    """
    _check_spgrn_output_type(output_type)
    if green_info is None:
        with open(os.path.join(path_green, "green_lib_info.json"), "r") as fr:
            green_info = json.load(fr)
    srate_grn = 1 / green_info["sampling_interval"]
    sampling_num = green_info["samples_num"]
    grn_dep_list = green_info["event_depth_list"]
    grn_receiver_list = green_info["receiver_depth_list"]
    dist_list = green_info["dist_list"]

    # Keep arrival times and reported coordinates tied to the same node.
    if not isinstance(grn_dep_list, list):
        grn_dep_source = grn_dep_list
    else:
        grn_dep_source = grn_dep_list[
            np.argmin(np.abs(event_depth_km - np.array(grn_dep_list)))
        ]
    if not isinstance(grn_receiver_list, list):
        grn_dep_receiver = grn_receiver_list
    else:
        grn_dep_receiver = grn_receiver_list[
            np.argmin(np.abs(receiver_depth_km - np.array(grn_receiver_list)))
        ]

    nearest_dist_idx = np.argmin(np.abs(np.array(dist_list) - dist_km))
    grn_dist = dist_list[nearest_dist_idx]

    # Read the actual start time from each record's Fortran header.
    cache = GridGFCache(path_green, green_info)
    if interpolate_type == 0:
        time_series, record_start = cache._get_record(
            grn_dep_source, grn_dep_receiver, nearest_dist_idx
        )
    else:
        time_series, record_start = cache._interpolate(
            event_depth_km, receiver_depth_km, dist_km, pad_zeros=pad_zeros
        )

    seismograms = synthesize_spgrn(
        az_in_deg=az_deg, time_series=time_series, focal_mechanism=focal_mechanism
    )
    if rotate:
        seismograms = rotate_rtz_to_enz(
            az_in_deg=az_deg, r=seismograms[0], t=seismograms[1], z=seismograms[2]
        )[:]

    path_greenfunc_meta = str(
        os.path.join(
            path_green,
            "GreenFunc",
            "%.2f" % grn_dep_source,
            "%.2f" % grn_dep_receiver,
        )
    )
    tpts_table = read_tpts_table(
        path_greenfunc=path_greenfunc_meta, dist_in_km=dist_km, green_info=green_info
    )

    # Filter at the native rate before moving the requested window.
    if freq_band is not None and (freq_band[0] is not None or freq_band[1] is not None):
        seismograms = filter_butter(
            seismograms, srate_grn, freq_band, butter_order, zero_phase
        )

    ts_count, green_before_p = _spgrn_timing(
        record_start, tpts_table["p_onset"], srate_grn, before_p, pad_zeros
    )
    seismograms = _shift_window(seismograms, ts_count)

    first_p = None
    first_s = None
    if shift:
        seismograms, first_p, first_s = shift_green2real_tpts(
            seismograms=seismograms,
            tpts_table=tpts_table,
            srate=srate_grn,
            # Measure the P lead from the first sample of the selected window.
            green_before_p=green_before_p - ts_count / srate_grn,
            event_depth_km=event_depth_km,
            dist_in_km=dist_km,
            receiver_depth_km=receiver_depth_km,
            model_name=resolve_shift_model(path_green, model_name),
        )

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
        seismograms_resample = np.zeros((3, len_after_resample))
        for i in range(3):
            seismograms_resample[i] = resample(
                seismograms[i], srate_old=srate_grn, srate_new=srate, zero_phase=True
            )[:len_after_resample]

    if output_type == "disp":
        seismograms_resample = np.cumsum(seismograms_resample, axis=1) / srate
    elif output_type == "acce":
        seismograms_resample = (
            signal.convolve(
                seismograms_resample.T,
                np.array([1, -1])[:, None],
                mode="same",
                method="auto",
            ).T
            * srate
        )

    if only_seismograms:
        return seismograms_resample
    else:
        return (
            seismograms_resample,
            tpts_table,
            first_p,
            first_s,
            grn_dep_source,
            grn_dep_receiver,
            grn_dist,
        )


class GridGFCache:
    """Cache SPGRN waveform blocks and SPGRN2020 travel times on demand.

    Parameters
    ----------
    path_green : str
        Absolute library root containing green_lib_info.json and backend subdirectories.
    green_info : dict
        Contents of green_lib_info.json for this library.
    max_blocks : int or None, optional
        Maximum number of waveform blocks to retain. When full, the cache
        evicts the least recently used block. None keeps all blocks.
        Travel-time tables are cached separately without this limit.

    Returns
    -------
    cache : GridGFCache
        Initially empty cache. Reads occur when a block or table is requested.

    Raises
    ------
    KeyError
        The metadata lacks a source depth, receiver depth or distance grid.

    Notes
    -----
    Each block holds ten float32 traces and the first sample time from the
    Fortran header. Treat returned arrays as read-only because they can
    share memory with cached data. Create a new cache if the library changes.
    """

    def __init__(self, path_green, green_info, max_blocks=None):
        self.path_green = path_green
        self.green_info = green_info
        self.grn_dep_list = green_info["event_depth_list"]
        self.grn_receiver_list = green_info["receiver_depth_list"]
        self.dist_list = green_info["dist_list"]
        self.dist_arr = np.asarray(self.dist_list, dtype=float)
        self.max_blocks = max_blocks
        # Each LRU entry stores both the (10, N_T) block and its start time.
        self._blocks = OrderedDict()
        # _tpts[(depth_node, rec_node)] -> ((n_dist, 3) P, (n_dist, 3) S)
        self._tpts = {}

    def get_block(self, depth_node, rec_node, dist_idx):
        """Get one exact stored grid block and update its LRU position.

        Parameters
        ----------
        depth_node : float
            Exact source depth node in km.
        rec_node : float
            Exact receiver depth node in km.
        dist_idx : int
            Zero-based index into the library distance list.

        Returns
        -------
        data : numpy.ndarray
            Raw basis Green functions with shape (10, N), in native sampling.

        Raises
        ------
        OSError
            Required library files are missing or cannot be read.

        Notes
        -----
        The returned float32 array uses the stored block's native time grid.
        Copy it before modifying any samples.
        """
        return self._get_record(depth_node, rec_node, dist_idx)[0]

    def _get_record(self, depth_node, rec_node, dist_idx):
        key = (depth_node, rec_node, dist_idx)
        b = self._blocks.get(key)
        if b is not None:
            self._blocks.move_to_end(key)
            return b
        path_grn_data = os.path.join(
            self.path_green,
            "GreenFunc",
            "%.2f" % depth_node,
            "%.2f" % rec_node,
            "grn_d%.2f" % depth_node,
        )
        b = read_spgrn_data_by_index(
            path_grn_data, dist_idx, self.green_info, return_start=True
        )
        self._blocks[key] = b
        if self.max_blocks is not None and len(self._blocks) > self.max_blocks:
            self._blocks.popitem(last=False)
        return b

    def _get_tpts_tables(self, depth_node, rec_node):
        key = (depth_node, rec_node)
        tab = self._tpts.get(key)
        if tab is None:
            folder = os.path.join(
                self.path_green, "GreenFunc", "%.2f" % depth_node, "%.2f" % rec_node
            )
            n = len(self.dist_list)
            # tptable.dat / tstable.dat: 4-byte Fortran record marker, then n
            # triples (onset, takeoff, slowness) of float32, then trailer.
            p_tab = np.fromfile(
                os.path.join(folder, "tptable.dat"),
                dtype=np.float32,
                count=n * 3,
                offset=4,
            ).reshape(n, 3)
            s_tab = np.fromfile(
                os.path.join(folder, "tstable.dat"),
                dtype=np.float32,
                count=n * 3,
                offset=4,
            ).reshape(n, 3)
            tab = (p_tab, s_tab)
            self._tpts[key] = tab
        return tab

    def _interp_params(self, event_depth_km, receiver_depth_km, dist_km):
        if not isinstance(self.grn_dep_list, list):
            d_src_low, d_src_high, w_src = self.grn_dep_list, self.grn_dep_list, 0.0
        else:
            d_src_low, d_src_high, w_src, _ = get_sorted_grid_params(
                event_depth_km, self.grn_dep_list
            )
        if not isinstance(self.grn_receiver_list, list):
            d_rec_low, d_rec_high, w_rec = (
                self.grn_receiver_list,
                self.grn_receiver_list,
                0.0,
            )
        else:
            d_rec_low, d_rec_high, w_rec, _ = get_sorted_grid_params(
                receiver_depth_km, self.grn_receiver_list
            )
        _, _, w_dist, dist_idx_low = get_sorted_grid_params(dist_km, self.dist_list)
        dist_idx_high = min(dist_idx_low + 1, len(self.dist_list) - 1)
        if dist_idx_low == dist_idx_high:
            w_dist = 0.0
        return (
            d_src_low,
            d_src_high,
            w_src,
            d_rec_low,
            d_rec_high,
            w_rec,
            w_dist,
            dist_idx_low,
            dist_idx_high,
        )

    def time_series(self, event_depth_km, receiver_depth_km, dist_km, n_cols=None):
        """Interpolate cached basis waveforms in source depth, receiver depth and distance.

        Parameters
        ----------
        event_depth_km : float
            Requested source depth in km, positive down.
        receiver_depth_km : float
            Requested receiver depth in km, positive down.
        dist_km : float
            Epicentral distance in km; query within the stored distance grid.
        n_cols : int or None, optional
            Keep the first n_cols samples after alignment. None keeps the
            full window.

        Returns
        -------
        data : numpy.ndarray
            Raw basis Green functions with shape (10, N), in native sampling.

        Raises
        ------
        OSError
            Required library files are missing or cannot be read.

        Notes
        -----
        The nearest record sets the first sample time. Each contributing
        record is sampled on that grid, with zeros outside its own window.
        Spatial coordinates are clamped to the grid boundaries. The result
        may be a view of a cached block.
        """
        return self._interpolate(
            event_depth_km, receiver_depth_km, dist_km, n_cols=n_cols
        )[0]

    def _interpolate(self, event_depth_km, receiver_depth_km, dist_km,
                     *, pad_zeros=False, n_cols=None):
        """Return aligned basis traces and their start in seconds from origin."""
        (
            d_src_low,
            d_src_high,
            w_src,
            d_rec_low,
            d_rec_high,
            w_rec,
            w_dist,
            dist_idx_low,
            dist_idx_high,
        ) = self._interp_params(event_depth_km, receiver_depth_km, dist_km)

        nearest = self._nearest_key(event_depth_km, receiver_depth_km, dist_km)
        data, start = self._get_record(*nearest)
        if all(weight in (0.0, 1.0) for weight in (w_src, w_rec, w_dist)):
            # Preserve the native window (including filter history) at a node.
            return data[:, :n_cols], start

        # Align each record once, before any spatial mixing. For an origin
        # window do this directly on the target grid to avoid two fractional
        # interpolations and discontinuities when the nearest node changes.
        if pad_zeros:
            start = 0.0
        dt = self.green_info["sampling_interval"]

        def aligned(src_depth, rec_depth, dist_idx):
            block, t0 = self._get_record(src_depth, rec_depth, dist_idx)
            if t0 != start:
                block = _shift_window(block, (start - t0) / dt)
            return block[:, :n_cols]

        def fetch_distance_layer(src_depth, rec_depth):
            d0 = aligned(src_depth, rec_depth, dist_idx_low)
            if w_dist > 1e-4:
                d1 = aligned(src_depth, rec_depth, dist_idx_high)
                return (1 - w_dist) * d0 + w_dist * d1
            return d0

        def fetch_receiver_layer(src_depth):
            data_r0 = fetch_distance_layer(src_depth, d_rec_low)
            if w_rec > 1e-4 and d_rec_high != d_rec_low:
                data_r1 = fetch_distance_layer(src_depth, d_rec_high)
                return (1 - w_rec) * data_r0 + w_rec * data_r1
            return data_r0

        ts_low = fetch_receiver_layer(d_src_low)
        if w_src > 1e-4 and d_src_high != d_src_low:
            ts_high = fetch_receiver_layer(d_src_high)
            ts_low = (1 - w_src) * ts_low + w_src * ts_high
        return ts_low, start

    def tpts_table(self, event_depth_km, receiver_depth_km, dist_km):
        """Read nearest-node SPGRN P/S arrival metadata from cached tables.

        Parameters
        ----------
        event_depth_km : float
            Requested source depth in km, positive down.
        receiver_depth_km : float
            Requested receiver depth in km, positive down.
        dist_km : float
            Epicentral distance in km; query within the stored distance grid.

        Returns
        -------
        tpts_table : dict
            The p_onset, p_takeoff and p_slowness fields and their S
            counterparts give seconds from origin, degrees and s/m.

        Raises
        ------
        OSError
            Required library files are missing or cannot be read.

        Notes
        -----
        A source and receiver depth pair shares one set of SPGRN2020
        travel-time tables across all distances. Arrivals use the nearest
        node even when the waveforms are interpolated.
        """
        dep_node, rec_node, idx = self._nearest_key(
            event_depth_km, receiver_depth_km, dist_km
        )
        p_tab, s_tab = self._get_tpts_tables(dep_node, rec_node)
        p = p_tab[idx]
        s = s_tab[idx]
        return {
            "p_onset": float(p[0]),
            "p_takeoff": float(p[1]),
            "p_slowness": float(p[2]),
            "s_onset": float(s[0]),
            "s_takeoff": float(s[1]),
            "s_slowness": float(s[2]),
        }

    def _nearest_key(self, event_depth_km, receiver_depth_km, dist_km):
        if not isinstance(self.grn_dep_list, list):
            dep_node = self.grn_dep_list
        else:
            arr = np.asarray(self.grn_dep_list, dtype=float)
            dep_node = self.grn_dep_list[int(np.argmin(np.abs(event_depth_km - arr)))]
        if not isinstance(self.grn_receiver_list, list):
            rec_node = self.grn_receiver_list
        else:
            arr = np.asarray(self.grn_receiver_list, dtype=float)
            rec_node = self.grn_receiver_list[
                int(np.argmin(np.abs(receiver_depth_km - arr)))
            ]
        idx = int(np.argmin(np.abs(self.dist_arr - dist_km)))
        return dep_node, rec_node, idx


def synthesize_from_cache(
    cache: GridGFCache,
    event_depth_km: float,
    receiver_depth_km: float,
    az_deg: float,
    dist_km: float,
    focal_mechanisms,
    srate: float,
    output_type: str = "disp",
    rotate: bool = True,
    before_p: Union[float, None] = None,
    pad_zeros: bool = False,
    shift: bool = False,
    freq_band=None,
    butter_order: int = 4,
    zero_phase: bool = False,
    n_keep: Union[int, None] = None,
    model_name: Union[str, None] = None,
):
    """Synthesize multiple mechanisms from one SPGRN2020 cache.

    Parameters
    ----------
    cache : GridGFCache
        Reusable cache for one SPGRN2020 library.
    event_depth_km : float
        Requested source depth in km, positive down.
    receiver_depth_km : float
        Requested receiver depth in km, positive down.
    az_deg : float
        Source-to-receiver azimuth in degrees clockwise from north.
    dist_km : float
        Epicentral distance in km; query within the stored distance grid.
    focal_mechanisms : sequence of array_like
        Nonempty sequence of mechanisms accepted by check_convert_fm.
    srate : float
        Positive output sampling rate in Hz.
    output_type : str, optional
        Choose 'disp' (m), 'velo' (m/s) or 'acce' (m/s^2).
    rotate : bool, optional
        Return east, north, up if True or radial, transverse, up if False.
        Positive transverse points counterclockwise from radial viewed from above.
    before_p : float or None, optional
        Requested lead in seconds before the nearest node's P arrival.
        The reader rounds the window shift to the nearest native sample.
        Leave this unset to keep the native start or use pad_zeros.
    pad_zeros : bool, optional
        Set the first sample to the source origin. Fractional offsets use
        linear interpolation. Use this option only when before_p is None.
    shift : bool, optional
        Adjust arrivals to the requested geometry with TauP while keeping
        the selected window fixed. The correction uses P alone if the
        stored or recomputed S arrival is unavailable.
    freq_band : sequence of float or None, optional
        Optional Butterworth cutoffs [low, high] in Hz at the native rate.
        Use None for either cutoff to omit that side of the band.
    butter_order : int, optional
        Butterworth filter order. Default: 4.
    zero_phase : bool, optional
        Apply the optional filter forward and backward if True or causally
        if False. Resampling is independent of this setting.
    n_keep : int or None, optional
        Return at most this many samples per trace at the output rate.
        None keeps the full available window.
    model_name : str or None, optional
        TauP name or model path for shift=True. None uses the library's
        noQ.nd when available and the built-in ak135 otherwise.

    Returns
    -------
    seis_stack : numpy.ndarray
        Shape (number_of_mechanisms, 3, N), with ENU rows if rotate=True or
        radial, transverse, up otherwise. N is limited by n_keep and available data.
    tpts_table : dict
        Nearest-node P and S metadata shared by all mechanisms. Arrival
        times remain relative to the source origin even with shift=True.

    Raises
    ------
    OSError
        Required library files are missing or cannot be read.
    ValueError
        No mechanisms are supplied, time options conflict, or filter parameters are invalid.

    Notes
    -----
    All mechanisms share one set of interpolated velocity traces. This
    follows the time, filter and output conventions of seek_spgrn2020
    with interpolate_type=1. The window is selected on the native grid
    before resampling and conversion to displacement or acceleration.
    """
    _check_spgrn_output_type(output_type)
    green_info = cache.green_info
    srate_grn = 1 / green_info["sampling_interval"]
    sampling_num = green_info["samples_num"]

    tpts_table = cache.tpts_table(event_depth_km, receiver_depth_km, dist_km)

    record_start = None
    if before_p is not None or (shift and not pad_zeros):
        key = cache._nearest_key(event_depth_km, receiver_depth_km, dist_km)
        record_start = cache._get_record(*key)[1]
    ts_count, green_before_p = _spgrn_timing(
        record_start, tpts_table["p_onset"], srate_grn, before_p, pad_zeros
    )

    # Process a shorter prefix only when later samples cannot affect it.
    # Zero-phase filtering, FFT resampling and arrival corrections need
    # the full record. Keep extra samples for the polyphase FIR below.
    int_srate = float(srate_grn).is_integer() and float(srate).is_integer()
    truncate = (
        n_keep is not None
        and not shift
        and not zero_phase
        and int_srate
        and ts_count >= 0
        and before_p is not None
        and not pad_zeros
    )
    n_cols = None
    if truncate:
        gcd = np.gcd(int(srate), int(srate_grn))
        p = int(srate) // gcd
        q = int(srate_grn) // gcd
        n_keep_grn = int(np.ceil(n_keep * q / p))
        guard = 10 * max(p, q) + 64
        n_proc = ts_count + n_keep_grn + guard
        if n_proc >= sampling_num:
            truncate = False
        else:
            n_cols = n_proc

    time_series, aligned_start = cache._interpolate(
        event_depth_km, receiver_depth_km, dist_km, n_cols=n_cols,
        pad_zeros=pad_zeros,
    )
    # Interpolation may already have aligned the window to the origin.
    if pad_zeros:
        ts_count, green_before_p = _spgrn_timing(
            aligned_start, tpts_table["p_onset"], srate_grn, before_p, pad_zeros
        )

    seis_list = []
    for fm in focal_mechanisms:
        s = synthesize_spgrn(
            az_in_deg=az_deg, time_series=time_series, focal_mechanism=fm
        )
        if rotate:
            s = rotate_rtz_to_enz(az_in_deg=az_deg, r=s[0], t=s[1], z=s[2])[:]
        seis_list.append(s)
    seis = np.stack(seis_list, axis=0)  # (n_fm, 3, N)

    if freq_band is not None and (freq_band[0] is not None or freq_band[1] is not None):
        seis = filter_butter(seis, srate_grn, freq_band, butter_order, zero_phase)

    seis = _shift_window(seis, ts_count)

    if shift:
        # Recompute the P lead from the selected window for all mechanisms.
        model_name = resolve_shift_model(cache.path_green, model_name)
        green_before_p_rolled = green_before_p - ts_count / srate_grn
        for fi in range(seis.shape[0]):
            seis[fi] = shift_green2real_tpts(
                seismograms=seis[fi],
                tpts_table=tpts_table,
                green_before_p=green_before_p_rolled,
                srate=srate_grn,
                event_depth_km=event_depth_km,
                dist_in_km=dist_km,
                receiver_depth_km=receiver_depth_km,
                model_name=model_name,
            )[0]

    len_after_resample = round(sampling_num * srate / srate_grn)
    if int_srate:
        gcd = np.gcd(int(srate), int(srate_grn))
        p = int(srate) // gcd
        q = int(srate_grn) // gcd
        seis = signal.resample_poly(seis, p, q, axis=-1)
        if not truncate:
            seis = seis[..., :len_after_resample]
    else:
        out = np.zeros((seis.shape[0], 3, len_after_resample))
        for fi in range(seis.shape[0]):
            for ci in range(3):
                out[fi, ci] = resample(
                    seis[fi, ci], srate_old=srate_grn, srate_new=srate, zero_phase=True
                )[:len_after_resample]
        seis = out

    if output_type == "disp":
        seis = np.cumsum(seis, axis=-1) / srate
    elif output_type == "acce":
        kernel = np.array([1.0, -1.0])[:, None]
        out = np.empty_like(seis)
        for fi in range(seis.shape[0]):
            out[fi] = (
                signal.convolve(seis[fi].T, kernel, mode="same", method="auto").T
                * srate
            )
        seis = out

    if n_keep is not None:
        seis = seis[..., :n_keep]
    return seis, tpts_table


if __name__ == "__main__":
    pass
