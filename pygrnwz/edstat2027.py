"""Build static tables with run_edstat2027 and read FULL tables with seek_edstat2027.

Coordinates are north, east and down in metres. Each receiver depth has
its own directory. The six FULL tables and edstat2027.json form one library.
"""

from pathlib import Path
import json
import subprocess
import warnings

import numpy as np

from .wrappers import _get_binary_path


# The binary layout is unchanged. Only the native table writer can
# certify which quadrature was used to compute the responses.
QUADRATURE_REVISION = 2
_TABLES = (("mss", 1, 10), ("mds", 2, 10), ("mcl", 3, 7),
           ("iso", 0, 7), ("fz", 4, 7), ("fx", 5, 10))
_FIELDS = {"disp": 3, "strain": 6, "stress": 6, "tilt": 2}


def _array(data, shape, field):
    a = np.asarray(data, dtype=float)
    if a.shape != shape or not np.isfinite(a).all():
        raise ValueError(f"Expected {field} with finite values and shape {shape}")
    return a


def _row(a):
    return " ".join(format(v, ".17g") for v in a)


def _grid(grid, limit):
    n, lo, hi = _array(grid, (3,), "grid")
    if not (2 <= n <= limit and n == int(n) and 0 <= lo < hi):
        raise ValueError(f"Expected (integer count in [2, {limit}], min, max) in metres")
    return _row((n, lo, hi))


def _receivers(xy):
    r = np.asarray(xy, dtype=float)
    if (r.ndim != 2 or r.shape[1] != 2 or not 1 <= len(r) <= 500000
            or not np.isfinite(r).all()):
        raise ValueError("Expected 1 to 500000 finite receiver pairs (N, E) in m")
    return r


def _point(source):
    if not isinstance(source, dict) or "position_m" not in source:
        raise ValueError("Point sources need position_m")
    if set(source) - {"position_m", "moment_tensor_nm", "force_n"}:
        raise ValueError("Unexpected point source field")
    if "moment_tensor_nm" not in source and "force_n" not in source:
        raise ValueError("Supply moment_tensor_nm and/or force_n")
    p = _array(source["position_m"], (3,), "position_m")
    if p[2] < 0:
        raise ValueError("Depth must be non-negative")
    m = _array(source.get("moment_tensor_nm", np.zeros(6)), (6,), "moment_tensor_nm")
    f = _array(source.get("force_n", np.zeros(3)), (3,), "force_n")
    return p, m, f


def _pack(root):
    """Stream one depth per write. A manifest marks a complete binary library."""
    header = None
    for name, mode, width in _TABLES:
        table = root / ("edgrn." + name)
        with table.open(encoding="utf-8") as stream:
            marker = f"# EDSTAT2027 quadrature {QUADRATURE_REVISION}"
            verified = False
            for line in stream:
                if not line.lstrip().startswith("#"):
                    break
                verified |= line.strip() == marker
            if not verified:
                raise ValueError("Recompile EDSTAT2027 with the corrected quadrature and rebuild the FULL tables")
            items = line.split()
            if len(items) != 11 or items[9:] != ["FULL", str(mode)]:
                raise ValueError(f"Wrong kernel in {table}")
            h = list(map(float, items[:9]))
            if header is not None and header != h:
                raise ValueError("Mismatched EDSTAT2027 grids")
            header = h
            nr, nz = int(h[0]), int(h[3])
            out = np.lib.format.open_memmap(root / (name + ".npy"), mode="w+",
                                            dtype="<f4", shape=(nz, nr, width))
            for iz in range(nz):
                block = np.loadtxt(stream, max_rows=nr, dtype="<f4", ndmin=2)
                if block.shape != (nr, width) or not np.isfinite(block).all():
                    raise ValueError(f"Invalid kernel block in {table}")
                out[iz] = block
            out.flush()
            del out
    (root / "edstat2027.json").write_text(
        json.dumps({"format": "EDSTAT2027-FULL-1", "grid": header,
                    "quadrature_revision": QUADRATURE_REVISION}, indent=2),
        encoding="utf-8",
    )


def run_edstat2027(path_green, *, model=None, distances_m=None, source_depths_m=None,
                   receiver_depth_m=0., sampling_rate=16., sources=None, receivers_m=None,
                   basis="full", executable=None):
    """Build tables, synthesize records, or perform both with one EDSTAT2027 input.

    Parameters
    ----------
    path_green : path-like
        Dedicated working directory for a single receiver depth.
    model : array-like, optional
        Rows (depth, Vp, Vs, density) in SI, starting at zero. Omit to reuse
        tables. For basis='okada' supply the two Lame constants in Pa instead.
    distances_m, source_depths_m : tuple, optional
        Uniform grids (count, minimum, maximum) in metres, required to build.
    receiver_depth_m : float
        Non-negative depth for a new library or the Okada half-space.
    sampling_rate : float
        Positive wavenumber oversampling factor. Compare two values (e.g.
        12 and 16) at fixed depth and distance spacing for far-field tests.
    sources : sequence, optional
        FULL mappings with position_m and moment_tensor_nm (NN, NE, ND, EE,
        ED, DD in N m) and/or force_n (N, E, D in N). For SHEAR or OKADA
        supply rows (slip, N, E, D, length, width, strike, dip, rake) in m
        and degrees. Omit sources and receivers together for BUILD.
    receivers_m : array-like, optional
        North and east offsets in metres, one pair per receiver.
    basis : str
        'full' for point forces and moments, 'shear' for dislocations, or
        'okada' for analytical dislocations in a homogeneous half-space.
    executable : path-like, optional
        Override the installed EDSTAT2027 executable.

    Returns
    -------
    dict or None
        Float32 disp, strain, stress and tilt in native NED order, or None
        for BUILD. FULL builds also produce a binary library for seek_edstat2027.
    """
    basis = basis.upper()
    if basis not in ("FULL", "SHEAR", "OKADA"):
        raise ValueError("Unknown EDSTAT2027 basis")
    if (sources is None) != (receivers_m is None):
        raise ValueError("Provide sources and receivers_m together")
    if model is None and sources is None:
        raise ValueError("No build or synthesis requested")
    if not np.isfinite(receiver_depth_m) or receiver_depth_m < 0:
        raise ValueError("Invalid receiver depth")
    mode = "SYNTH" if model is None else ("BUILD" if sources is None else "RUN")
    rows = [f"EDSTAT2027 {mode} {basis}"]
    if basis == "OKADA":
        if mode != "RUN":
            raise ValueError("OKADA needs elastic constants, sources and receivers")
        rows.append(_row((receiver_depth_m, *_array(model, (2,), "Lame constants"))))
    else:
        rows.append("'./'")
        if mode == "SYNTH":
            if distances_m is not None or source_depths_m is not None or receiver_depth_m != 0:
                raise ValueError("SYNTH uses the grid and receiver depth stored in the tables")
        else:
            a = np.asarray(model, dtype=float)
            if (a.ndim != 2 or a.shape[1] != 4 or not 2 <= len(a) <= 1000
                    or not np.isfinite(a).all() or a[0, 0] != 0
                    or np.any(np.diff(a[:, 0]) < 0) or np.any(a[:, 1:] <= 0)):
                raise ValueError("Expected ordered elastic model (depth, Vp, Vs, density)")
            if not np.isfinite(sampling_rate) or sampling_rate <= 0:
                raise ValueError("Invalid sampling_rate")
            rows.extend([str(float(receiver_depth_m)), _grid(distances_m, 10000),
                         _grid(source_depths_m, 402), str(float(sampling_rate)), str(len(a))])
            rows.extend(f"{i} {_row(v)}" for i, v in enumerate(a, 1))
    if sources is not None:
        xy = _receivers(receivers_m)
        rows.extend(["0", str(len(xy))])
        rows.extend(f"({x:.17g},{y:.17g})" for x, y in xy)
        rows.extend(["'./'", "1 1 1 1", " ".join(f"'edstat.{k}'" for k in _FIELDS)])
        if not len(sources):
            raise ValueError("Empty source list")
        if basis == "FULL":
            rows.append(f"POINTS {len(sources)}")
            for source in sources:
                rows.append("BOTH " + _row(np.concatenate(_point(source))))
        else:
            rows.append(str(len(sources)))
            for i, v in enumerate(sources, 1):
                rows.append(f"{i} " + _row(_array(v, (9,), "rectangle")))
    binary = Path(executable or _get_binary_path("edstat2027")).resolve(strict=True)
    root = Path(path_green).resolve()
    root.mkdir(parents=True, exist_ok=True)
    config = root / "edstat2027.inp"
    if mode == "SYNTH":
        # Preserve the reproducible build input when querying an existing grid.
        config = root / "edstat2027-synth.inp"
    if basis == "FULL" and model is not None:
        (root / "edstat2027.json").unlink(missing_ok=True)
    config.write_text("\n".join(rows) + "\n", encoding="utf-8")
    proc = subprocess.run([str(binary), config.name], cwd=root, stdout=subprocess.PIPE,
                          stderr=subprocess.STDOUT, text=True, errors="replace")
    if proc.returncode or "EDSTAT2027 completed" not in proc.stdout:
        raise RuntimeError(proc.stdout[-3000:])
    if basis == "FULL" and model is not None:
        _pack(root)
    if sources is None:
        return None
    result = {}
    for key, width in _FIELDS.items():
        data = np.loadtxt(root / ("edstat." + key), ndmin=2, dtype=np.float32)
        if data.shape != (len(xy), width + 2) or not np.isfinite(data).all():
            raise ValueError(f"Invalid EDSTAT2027 {key} output")
        result[key] = data[:, 2:].copy()
    return result


def _cell(x, lo, hi, count):
    t = (x - lo) * ((count - 1) / (hi - lo))
    if np.any(t < -1e-8) or np.any(t > count - 1 + 1e-8):
        raise ValueError("Source depth or range outside the EDSTAT2027 library")
    t = np.clip(t, 0., count - 1.)
    i = np.minimum(np.floor(t).astype(int), count - 2)
    return i, t - i


def seek_edstat2027(path_green, sources, receivers_m):
    """Sum point moments and forces from the six memory-mapped FULL tables.

    Parameters
    ----------
    path_green : path-like
        FULL library produced by run_edstat2027.
    sources : sequence of dict
        Source position_m (N, E, D in metres), plus moment_tensor_nm (NN, NE,
        ND, EE, ED, DD) and/or force_n (N, E, D).
    receivers_m : array-like
        North and east coordinates in metres, one pair per row.

    Returns
    -------
    dict
        Float32 disp (N, E, D), strain and stress (NN, EE, DD, NE, ED, DN)
        and tilt (N, E). Units are m, dimensionless, Pa and rad respectively.
    """
    root = Path(path_green)
    xy = _receivers(receivers_m)
    if not len(sources):
        raise ValueError("Empty source list")
    return _sum_full(root, _full_grid(root), map(_point, sources), xy)


def _full_grid(root):
    meta = json.loads((root / "edstat2027.json").read_text(encoding="utf-8"))
    if meta.get("format") != "EDSTAT2027-FULL-1":
        raise ValueError("Expected an EDSTAT2027 FULL binary library")
    if meta.get("quadrature_revision") != QUADRATURE_REVISION:
        warnings.warn(
            "Unverified EDSTAT2027 quadrature. Rebuild the FULL tables before "
            "using far-field stresses. Changing the header cannot correct the data.",
            RuntimeWarning, stacklevel=2,
        )
    grid = _array(meta["grid"], (9,), "header")
    nr, r0, r1, nz, z0, z1, zr, lam, mu = grid
    if (nr != int(nr) or nz != int(nz) or min(nr, nz) < 2
            or not 0 <= r0 < r1 or not 0 <= z0 < z1 or zr < 0
            or mu <= 0 or 3*lam + 2*mu <= 0):
        raise ValueError("Invalid EDSTAT2027 grid or receiver moduli")
    return grid


def _sum_full(root, grid, points, xy, *, offsets=None, linear=True, field=None):
    """Open each kernel once. Each point yields position, NED moment and force."""
    nr, r0, r1, nz, z0, z1, zr, lam, mu = grid
    nr, nz = int(nr), int(nz)
    tables = {}
    for name, _, width in _TABLES:
        t = np.load(root / (name + ".npy"), mmap_mode="r", allow_pickle=False)
        if t.shape != (nz, nr, width) or t.dtype != np.dtype("<f4"):
            raise ValueError(f"Invalid {name} table")
        tables[name] = t
    # A single-field request can skip the other tensor rotations and gradients.
    want_disp = field in (None, "disp")
    want_tensor = field in (None, "strain", "stress")
    want_tilt = field in (None, "tilt")
    disp = np.zeros((3, len(xy))) if want_disp else None
    strain = np.zeros((6, len(xy))) if want_tensor else None
    tilt = np.zeros((2, len(xy))) if want_tilt else None
    active = False
    for (x, y, z), (nn, ne, nd, ee, ed, dd), (fn, fe, fd) in points:
        active = True
        if offsets is None:
            dx, dy = xy.T - np.array([[x], [y]])
        else:
            dx, dy = offsets(x, y, xy)
        r = np.hypot(dx, dy)
        if abs(z-zr) <= 1e-12 * max(1., zr, z1) and np.any(r == 0):
            raise ValueError("Coincident point source and receiver")
        iz, b = _cell(z, z0, z1, nz)
        ir, a = _cell(r, r0, r1, nr)
        if not linear:
            b, a = float(b > .5), (a > .5).astype(float)
        if r0 == 0 and np.any((ir == 0) & (a < 1 - 1e-12)):
            for j, weight in ((iz, 1 - b), (iz + 1, b)):
                depth = z0 + j * ((z1 - z0) / (nz - 1))
                if weight > 1e-12 and abs(depth - zr) <= 1e-12 * max(1., abs(zr), z1):
                    raise ValueError("Interpolation touches a coincident point source and receiver")
        c = np.divide(dx, r, out=np.ones_like(r), where=r > 0)
        s = np.divide(dy, r, out=np.zeros_like(r), where=r > 0)
        if not linear:
            # Retain the true azimuth, but evaluate the angular derivative
            # at the selected node, including its analytic axial limit.
            r = r0 + (ir + a) * ((r1 - r0) / (nr - 1))
        c2, s2 = c*c - s*s, 2*c*s
        iso = (nn + ee + dd) / 3
        weights = {
            "mss": (ne*s2 + (nn-ee)*c2/2, ne*c2 - (nn-ee)*s2/2),
            "mds": (nd*c + ed*s, nd*s - ed*c),
            "mcl": (dd-iso, 0.),
            "iso": (iso, 0.),
            "fz": (fd, 0.),
            "fx": (fn*c + fe*s, fn*s - fe*c),
        }
        for name, (p, q) in weights.items():
            if not (np.any(p) or np.any(q)):
                continue
            t = tables[name]
            w = ((1-b)*((1-a)*t[iz, ir].T + a*t[iz, ir+1].T)
                 + b*((1-a)*t[iz+1, ir].T + a*t[iz+1, ir+1].T))
            if len(w) == 7:
                uz, ur, ez, er, et, erz, gr = w
                ut = ert = etz = gt = 0.
            else:
                uz, ur, ut, ez, er, et, erz, ert, etz, gr = w
                if name == "mss" and r0 == 0 and (want_disp or want_tilt):
                    uz *= np.where(ir == 0, a, 1.)
                if want_tilt:
                    if name == "mss":
                        gt = np.divide(2*q*uz, r, out=np.zeros_like(r), where=r > 0)
                    else:
                        gt = -q * np.divide(uz, r, out=gr.copy(), where=r > 0)
            if want_disp:
                disp[0] += p*ur*c - q*ut*s
                disp[1] += p*ur*s + q*ut*c
                disp[2] += p*uz
            if want_tensor:
                strain[0] += p*(er*c*c + et*s*s) - q*ert*s2
                strain[1] += p*(er*s*s + et*c*c) + q*ert*s2
                strain[2] += p*ez
                strain[3] += p*(er-et)*s2/2 + q*ert*c2
                strain[4] += p*erz*s + q*etz*c
                strain[5] += p*erz*c - q*etz*s
            if want_tilt:
                tilt[0] += p*(2*erz-gr)*c - (2*q*etz-gt)*s
                tilt[1] += p*(2*erz-gr)*s + (2*q*etz-gt)*c
    if not active:
        raise ValueError("Supply at least one active source")
    if field in ("disp", "strain", "tilt"):
        return {"disp": disp, "strain": strain, "tilt": tilt}[field].T
    stress = 2*mu*strain
    stress[:3] += lam*strain[:3].sum(axis=0)
    if zr == 0:
        stress[[2, 4, 5]] = 0.
    outputs = dict(zip(_FIELDS, (disp, strain, stress, tilt)))
    if field is not None:
        return outputs[field].T
    return {key: array.T.astype(np.float32) for key, array in outputs.items()}
