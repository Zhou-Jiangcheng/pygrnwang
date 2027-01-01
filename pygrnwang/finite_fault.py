"""Finite-source quadrature on EDSTAT2027, QSEIS2027 and QSSP2027 libraries."""

from collections.abc import Mapping
from itertools import product
import json
import math
from pathlib import Path
import warnings

import numpy as np
from scipy.signal import convolve

from ._qseis import native_rate, reduced_time
from .edstat2027 import _full_grid, _sum_full
from .focal_mechanism import check_convert_fm
from .geo import rotate_symmetric_tensor_series
from .read_qseis2027 import seek_qseis2027
from .read_qssp2027 import seek_qssp2027
from .utils import cal_grid


_RADIUS_KM = 6371.0


def _positive(value, field):
    x = float(value)
    if not math.isfinite(x) or x <= 0:
        raise ValueError(f"{field} must be positive and finite")
    return x


def _count(value, field):
    if not isinstance(value, (int, np.integer)) or value < 1:
        raise ValueError(f"{field} must be a positive integer")
    return int(value)


def _position(value, geographic):
    p = np.asarray(value, dtype=float)
    if p.shape != (3,) or not np.isfinite(p).all():
        raise ValueError("Expected two horizontal coordinates and depth in km")
    if geographic and abs(p[0]) > 90:
        raise ValueError("Latitude outside [-90, 90]")
    return tuple(p)


def _offset(origin, north, east, down, geographic):
    x, y, z = origin
    if not geographic:
        return x + north, y + east, z + down
    if north == east == 0:
        return x, y, z + down
    lat = math.radians(x)
    arc = math.hypot(north, east) / _RADIUS_KM
    az = math.atan2(east, north)
    s = math.sin(lat) * math.cos(arc) + math.cos(lat) * math.sin(arc) * math.cos(az)
    dest = math.asin(max(-1., min(1., s)))
    dlon = math.atan2(math.sin(az) * math.sin(arc) * math.cos(lat),
                      math.cos(arc) - math.sin(lat) * math.sin(dest))
    return math.degrees(dest), y + math.degrees(dlon), z + down


def _path(source, receiver, geographic):
    """Return distance and the forward bearings at *both* ends of the ray."""
    x, y, _ = source
    a, b, _ = receiver
    if not geographic:
        az = math.degrees(math.atan2(b - y, a - x))
        return math.hypot(a - x, b - y), az, az
    p, q, lon = np.deg2rad([x, a, (b - y + 180) % 360 - 180])
    east = math.sin(lon) * math.cos(q)
    north = math.cos(p)*math.sin(q) - math.sin(p)*math.cos(q)*math.cos(lon)
    dot = math.sin(p)*math.sin(q) + math.cos(p)*math.cos(q)*math.cos(lon)
    cross = math.hypot(east, north)
    if cross < 1e-14:
        if dot < 0:
            raise ValueError("Ambiguous great-circle bearing at the antipode")
        return 0., 0., 0.
    end = math.atan2(math.sin(lon)*math.cos(p),
                     math.sin(q)*math.cos(p)*math.cos(lon) - math.cos(q)*math.sin(p))
    return (_RADIUS_KM * math.atan2(cross, dot),
            math.degrees(math.atan2(east, north)), math.degrees(end))


def _extra_kernel(record, dt):
    """Bin an additional unit-area moment rate while retaining its centroid."""
    if "moment_rate" in record:
        kernel = np.asarray(record.pop("moment_rate"), dtype=float)
        if (kernel.ndim != 1 or not np.isfinite(kernel).all()
                or np.any(kernel < 0) or not 0 < kernel.sum() < np.inf):
            raise ValueError("moment_rate must be nonnegative with finite positive sum")
        return kernel / kernel.sum()
    duration = float(record.pop("rise_time_s", 0))
    if not math.isfinite(duration) or duration < 0:
        raise ValueError("rise_time_s must be finite and nonnegative")
    if duration == 0:
        return None
    steps = duration / dt
    x = np.minimum(np.arange(math.ceil(steps) + 1) / steps, 1.)
    w = 2 * np.pi
    area = np.diff(x - np.sin(w*x) / w)
    first = np.diff(x*x / 2 - x*np.sin(w*x) / w + (1 - np.cos(w*x)) / w**2)
    right = steps * first - np.arange(area.size) * area
    weights = np.zeros_like(x)
    weights[:-1] += area - right
    weights[1:] += right
    return weights


def _grid(record, shape):
    """Return along-strike and down-dip offsets and the effective area in m²."""
    if shape == "point":
        return np.zeros((1, 1)), np.zeros((1, 1)), None
    if shape == "rectangle":
        length = _positive(record.pop("length_km"), "length_km")
        width = _positive(record.pop("width_km"), "width_km")
        nx = _count(record.pop("n_strike", 1), "n_strike")
        ny = _count(record.pop("n_dip", 1), "n_dip")
        u, v = np.meshgrid((np.arange(nx)+.5)*length/nx, (np.arange(ny)+.5)*width/ny)
        return u, v, 1e6 * length * width
    nr = _count(record.pop("n_radius", 4), "n_radius")
    na = _count(record.pop("n_azimuth", 12), "n_azimuth")
    q = (np.arange(nr)[:, None] + .5) / nr
    theta = 2 * np.pi * np.arange(na) / na
    if shape == "disk":
        radius = _positive(record.pop("radius_km"), "radius_km")
        r = radius * np.sqrt(q)
        area = np.pi * radius**2
    else:
        sigma = _positive(record.pop("sigma_km"), "sigma_km")
        mass = -np.expm1(-8.)  # Truncate at four standard deviations.
        r = sigma * np.sqrt(-2 * np.log1p(-mass * q))
        area = 2 * np.pi * sigma**2 * mass
    return r * np.cos(theta), r * np.sin(theta), 1e6 * area


def _cells(source, dt, geographic):
    row = dict(source)
    shape = row.pop("shape", "point")
    geometry = {
        "point": {"center"},
        "rectangle": {"top", "length_km", "width_km"},
        "disk": {"center", "radius_km"},
        "gaussian": {"center", "sigma_km"},
    }
    if shape not in geometry:
        raise ValueError("shape must be point, rectangle, disk or gaussian")
    required = geometry[shape]
    centered = shape == "rectangle" and "center" in row
    if centered:
        if "top" in row:
            raise ValueError("Specify either top or center for a rectangle")
        required.remove("top")
        required.add("center")
    if "tensor_nm" not in row:
        required.update(("strike_deg", "dip_deg", "rake_deg"))
        if shape == "point":
            required.add("moment_nm")
        elif "moment_nm" not in row:
            required.update(("slip_m", "shear_modulus_pa"))
    missing = required.difference(row)
    if missing:
        raise ValueError(f"Missing {shape} fields: {sorted(missing)}")
    position = _position(row.pop("top" if shape == "rectangle" and not centered else "center"), geographic)
    u, v, area = _grid(row, shape)
    if "moment_rate" in row and "rise_time_s" in row:
        raise ValueError("Specify either moment_rate or rise_time_s")
    rates = _extra_kernel(row, dt) if "moment_rate" in row else None
    durations = np.broadcast_to(row.pop("rise_time_s", 0.), u.shape).astype(float)
    if np.any(durations < 0) or not np.isfinite(durations).all():
        raise ValueError("rise_time_s must be finite and nonnegative")
    kernels = {0.: rates}

    def cell_kernel(index):
        duration = durations[index]
        if duration not in kernels:
            kernels[duration] = _extra_kernel({"rise_time_s": duration}, dt)
        return kernels[duration]

    onset = np.broadcast_to(row.pop("onset_s", 0.), u.shape).astype(float)
    if "rupture_velocity_km_s" in row:
        vr = _positive(row.pop("rupture_velocity_km_s"), "rupture_velocity_km_s")
        u0, v0 = row.pop("hypocenter_km", (0., 0.))
        onset += np.hypot(u - u0, v - v0) / vr
    if np.any(onset < 0) or not np.isfinite(onset).all():
        raise ValueError("Cell delays must be finite and nonnegative")
    if "tensor_nm" in row:
        tensor = np.asarray(row.pop("tensor_nm"), dtype=float)
        if shape != "point" or tensor.shape != (6,) or not np.isfinite(tensor).all():
            raise ValueError("tensor_nm requires a point and six finite NED components")
        if row:
            raise ValueError(f"Unexpected fields for a tensor point: {sorted(row)}")
        yield position, tensor, onset[0, 0], cell_kernel((0, 0))
        return
    strike, dip = float(row.pop("strike_deg")), float(row.pop("dip_deg"))
    rake = np.broadcast_to(row.pop("rake_deg"), u.shape).astype(float)
    if not math.isfinite(strike) or not 0 <= dip <= 90 or not np.isfinite(rake).all():
        raise ValueError("Use finite strike and rake with dip in [0, 90]")
    if "moment_nm" in row:
        total = _positive(row.pop("moment_nm"), "moment_nm")
        weights = np.broadcast_to(row.pop("weights", 1.), u.shape).astype(float)
        if np.any(weights < 0) or not 0 < weights.sum() < np.inf:
            raise ValueError("weights must be nonnegative and have a finite positive sum")
        moments = total * (weights / weights.sum())
    else:
        slip = np.broadcast_to(row.pop("slip_m"), u.shape).astype(float)
        mu = np.broadcast_to(row.pop("shear_modulus_pa"), u.shape).astype(float)
        if np.any(slip < 0) or np.any(mu <= 0) or not np.isfinite(mu * slip).all():
            raise ValueError("Use positive shear modulus and nonnegative slip")
        moments = (area / u.size) * mu * slip
    if row:
        raise ValueError(f"Unexpected source fields: {sorted(row)}")
    phi, delta = np.deg2rad([strike, dip])
    # Hypocenter coordinates are measured from the top corner in both forms.
    if centered:
        u, v = u - u.mean(), v - v.mean()
    north = u*np.cos(phi) - v*np.cos(delta)*np.sin(phi)
    east = u*np.sin(phi) + v*np.cos(delta)*np.cos(phi)
    for i in np.ndindex(u.shape):
        if moments[i] > 0:
            loc = _offset(position, north[i], east[i], v[i]*np.sin(delta), geographic)
            yield loc, [moments[i], strike, dip, rake[i]], onset[i], cell_kernel(i)


def _weights(grid, x, linear, field):
    """Never silently clamp an out-of-library source or receiver."""
    hi = int(np.searchsorted(grid, x))
    for i in (hi, hi - 1):
        if 0 <= i < len(grid) and abs(grid[i] - x) < 1e-9:
            return [(grid[i], 1.)]
    if hi == 0 or hi == len(grid):
        raise ValueError(f"{field}={x:g} km outside [{grid[0]:g}, {grid[-1]:g}] km")
    f = (x - grid[hi-1]) / (grid[hi] - grid[hi-1])
    if not linear:
        return [(grid[hi - 1 + int(f > .5)], 1.)]
    return [(grid[hi-1], 1-f), (grid[hi], f)]


def _rotate(wave, angle):
    if angle == 0 or len(wave) == 1:
        return wave
    gamma = np.deg2rad(angle)
    if len(wave) == 6:
        return rotate_symmetric_tensor_series(wave.T, gamma).T
    e, n, up = wave
    c, s = np.cos(gamma), np.sin(gamma)
    return np.array([c*e + s*n, -s*e + c*n, up])


def _accumulate(result, wave, offset, weight):
    """Move the node onto an absolute clock by linear, non-circular delay."""
    lo = math.floor(offset)
    f = offset - lo
    for j, factor in ((lo, 1-f), (lo+1, f)):
        start = max(j, 0)
        end = min(j + wave.shape[1], result.shape[1])
        if end > start and factor:
            result[:, start:end] += (weight * factor) * wave[:, start-j:end-j]


def _geographic_offsets(lat, lon, xy):
    """Map each arc to the source's local north/east plane in metres."""
    phi = np.deg2rad(lat)
    theta = np.deg2rad(xy[:, 0])
    dlon = np.deg2rad((xy[:, 1] - lon + 180) % 360 - 180)
    east = np.cos(theta) * np.sin(dlon)
    north = np.cos(phi)*np.sin(theta) - np.sin(phi)*np.cos(theta)*np.cos(dlon)
    sine = np.hypot(north, east)
    cosine = np.sin(phi)*np.sin(theta) + np.cos(phi)*np.cos(theta)*np.cos(dlon)
    if np.any((sine < 1e-14) & (cosine < 0)):
        raise ValueError("Ambiguous great-circle bearing at the antipode")
    scale = np.divide(1000*_RADIUS_KM*np.arctan2(sine, cosine), sine,
                      out=np.zeros_like(sine), where=sine >= 1e-14)
    return north*scale, east*scale


def _static_points(sources, geographic):
    """Use final slip with the same area and moment quadrature as for waveforms."""
    zero = np.zeros(3)
    for source in sources:
        row = dict(source)
        for key in ("onset_s", "hypocenter_km", "rupture_velocity_km_s",
                    "rise_time_s", "moment_rate"):
            row.pop(key, None)
        force = zero
        if "force_n" in row:
            force = np.asarray(row.pop("force_n"), dtype=float)
            if (row.get("shape", "point") != "point" or force.shape != (3,)
                    or not np.isfinite(force).all()):
                raise ValueError("force_n requires a point and three finite NED components")
            if "moment_nm" not in row:
                row.setdefault("tensor_nm", np.zeros(6))
        for (x, y, z), mt, _, _ in _cells(row, None, geographic):
            if z < 0:
                raise ValueError("Source depth must be non-negative")
            if not geographic:
                x, y = 1000*x, 1000*y
            yield (x, y, 1000*z), check_convert_fm(mt), force


def _static_fault(root, sources, receiver, geographic, interpolation, output):
    if output not in ("disp", "stress", "strain", "tilt"):
        raise ValueError("EDSTAT2027 supports disp, strain, stress and tilt")
    grid = _full_grid(root)
    stations = np.asarray(receiver, dtype=float)
    single = stations.ndim == 1
    if single:
        stations = stations[None, :]
    if (stations.ndim != 2 or stations.shape[1] != 3 or not len(stations)
            or not np.isfinite(stations).all()):
        raise ValueError("Expected one receiver triple or an (N, 3) array")
    if geographic and np.any(abs(stations[:, 0]) > 90):
        raise ValueError("Latitude outside [-90, 90]")
    if np.any(abs(1000*stations[:, 2] - grid[6]) > 1e-6):
        raise ValueError(f"EDSTAT2027 receiver depth must equal {grid[6]/1000:g} km")
    xy = stations[:, :2] if geographic else 1000*stations[:, :2]
    result = _sum_full(root, grid, _static_points(sources, geographic), xy,
                       offsets=_geographic_offsets if geographic else None,
                       linear=bool(interpolation), field=output)
    # Native output tensors use NN, EE, DD, NE, ED, DN, unlike the input MT.
    if output == "disp":
        result = result[:, [1, 0, 2]]
        result[:, 2] *= -1
    elif output == "tilt":
        result = result[:, [1, 0]]  # horizontal derivative per positive depth
    else:
        result = result[:, [1, 3, 4, 0, 5, 2]]
        result[:, [2, 4]] *= -1
    data = result.astype(np.float32)
    if not np.isfinite(data).all():
        raise FloatingPointError("Non-finite static field")
    return None, data[0] if single else data


def synthesize_finite_fault(
    path_green, sources, receiver, *, output_type="disp", coordinates="local",
    interpolate_type=1, start_time_s=None, sampling_num=None,
):
    """Synthesize static EDSTAT2027 fields or dynamic QSEIS2027 and QSSP2027 traces.

    Parameters
    ----------
    path_green : str or pathlib.Path
        EDSTAT2027 FULL directory with edstat2027.json, or a dynamic
        point-source library root with green_lib_info.json.
    sources : mapping or iterable of mappings
        One record or a collection representing a finite fault. Shapes are
        point, rectangle, disk and gaussian. Use top for the first corner
        of a rectangle or center for its centroid and all other shapes. Supply strike_deg, dip_deg,
        rake_deg and total moment_nm (optional relative weights), or slip_m
        and shear_modulus_pa for distributed sources. A point may instead
        carry tensor_nm in NED order NN, NE, ND, EE, ED, DD. See the guide for
        quadrature, rupture_velocity_km_s, onset_s and additional kernels.
    receiver : sequence of float
        Two horizontal coordinates and positive-down receiver depth in km.
        EDSTAT2027 also accepts (N, 3) at the library depth.
    output_type : str
        Observable supported by the library's point-source reader.
        For static fields use disp, stress, strain or tilt.
    coordinates : str
        Local north and east in km ("local") or latitude and longitude in
        degrees ("geographic"). The depth coordinate always uses km.
    interpolate_type : int
        Zero uses the nearest grid node. One weights neighbouring nodes
        after restoring their individual start times for dynamic records.
    start_time_s : float or None
        Start in seconds relative to origin. Defaults to the earliest native
        start before rupture delays. Earlier samples are assumed zero.
    sampling_num : int or None
        Number of samples on the native grid. The default keeps the native
        record length. Use a longer library for later arrivals.

    Returns
    -------
    time_s : numpy.ndarray or None
        Absolute time relative to origin in seconds, or None for static fields.
    data : numpy.ndarray
        Float32 (components, samples) for waveforms. Static results have
        shape (components,) or (N, components). SI vectors use ENU, tensors
        use EE, EN, EU, NN, NU, UU. Tilt uses E, N per positive depth.

    Notes
    -----
    Static sources use final slip or moment and ignore time histories.
    A static point can also carry force_n in NED order. For dynamic data
    the stored pulse is retained. Optional rise_time_s or sampled moment_rate
    broadens it by causal convolution. Delays and summation use float64.
    """
    if coordinates not in ("local", "geographic") or interpolate_type not in (0, 1):
        raise ValueError("Choose local or geographic coordinates and interpolation 0 or 1")
    geographic = coordinates == "geographic"
    sources = [sources] if isinstance(sources, Mapping) else list(sources)
    if not all(isinstance(row, Mapping) for row in sources):
        raise ValueError("Each source must be a mapping of source parameters")
    root = Path(path_green)
    info_path = root / "green_lib_info.json"
    if (root / "edstat2027.json").is_file():
        if info_path.exists():
            raise ValueError("Ambiguous static and dynamic manifests. Use separate library roots")
        if start_time_s is not None or sampling_num is not None:
            raise ValueError("Static fields do not have a time window")
        return _static_fault(root, sources, receiver, geographic, interpolate_type, output_type)
    info = json.loads(info_path.read_text(encoding="utf-8"))
    backend = info.get("backend")
    if backend not in ("qseis2027", "qssp2027"):
        raise ValueError("Expected an EDSTAT2027 FULL, QSEIS2027 or QSSP2027 library")
    receiver = _position(receiver, geographic)
    flat = backend == "qseis2027"
    seek = seek_qseis2027 if flat else seek_qssp2027
    rate = native_rate(info) if flat else 1 / info["sampling_interval"]
    dt = 1 / rate
    n = info["sampling_num"]
    if any(row.get("shape", "point") != "point" for row in sources):
        if (info.get("source_shape") in ("gaussian", "disk")
                or info.get("source_radius", 0) > 0 or info.get("source_radius_ratio", 0) > 0):
            raise ValueError("Spatial quadrature requires an unsmoothed point-source library")
        if flat and "source_shape" not in info and "source_radius_ratio" not in info:
            warnings.warn("Check that the original QSEIS input used source_radius_ratio=0. "
                          "The library lacks spatial window metadata.", RuntimeWarning, stacklevel=2)

    depths = np.sort(np.atleast_1d(info["event_depth_list"]).astype(float))
    receivers = np.sort(np.atleast_1d(info["receiver_depth_list"]).astype(float))
    distances = cal_grid(*info["grn_dist_range"], info["grn_delta_dist"])
    rec = _weights(receivers, receiver[2], interpolate_type, "receiver depth")
    nodes = []
    for row in sources:
        for center, mt, delay, kernel in _cells(row, dt, geographic):
            dist, az, end_az = _path(center, receiver, geographic)
            src = _weights(depths, center[2], interpolate_type, "source depth")
            radial = _weights(distances, dist, interpolate_type, "distance")
            for (zs, a), (zr, b), (r, c) in product(src, rec, radial):
                if r == 0 and round(float(zs), 2) == round(float(zr), 2):
                    raise ValueError("Interpolation reaches a coincident point source and receiver")
                t0 = reduced_time(info, r, zr) if flat else info["time_reduction"]
                nodes.append((t0, delay, a*b*c, zs, zr, az, r, mt, kernel, end_az))
    if not nodes:
        raise ValueError("Supply at least one active source")
    if start_time_s is None:
        start_time_s = min(node[0] for node in nodes)
    if not np.isfinite(start_time_s):
        raise ValueError("start_time_s must be finite")
    count = n if sampling_num is None else _count(sampling_num, "sampling_num")
    latest = min(node[0] + node[1] for node in nodes) + (n-1)*dt
    if start_time_s + (count-1)*dt > latest + 1e-8*dt:
        raise ValueError("Requested time window extends beyond available source records")

    result = None
    for t0, delay, weight, zs, zr, az, r, mt, kernel, end_az in nodes:
        wave = seek(path_green, zs, zr, az, r, mt, rate, output_type=output_type,
                    rotate=True, green_info=info, interpolate_type=0)
        if result is None:
            result = np.zeros((len(wave), count), dtype=np.float64)
        wave = _rotate(wave.astype(float, copy=False), end_az - az)
        if kernel is not None:
            wave = convolve(wave, kernel[None, :], mode="full")
        _accumulate(result, wave, (t0 + delay - start_time_s) * rate, weight)
    data = result.astype(np.float32)
    if not np.isfinite(data).all():
        raise FloatingPointError("Non-finite finite-source waveform")
    return start_time_s + dt * np.arange(count), data
