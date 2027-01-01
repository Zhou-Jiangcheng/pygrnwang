"""Compare QSEIS2027 and QSSP2027 at matched stations, without aligning traces."""
import argparse
import json
from pathlib import Path

import numpy as np

from plot_documented_comparison import LABELS, SOLVERS, UNITS, render, validate


def collect(roots):
    data = {"time_s": np.arange(256) * 2., "distance_km": np.array([300., 600., 900.])}
    expected = dict(source_depth_km=10., receiver_depth_km=3., moment_nm=1e15,
                    strike_dip_rake_deg=[30., 45., 90.], azimuth_deg=30., sampling_interval_s=2.,
                    native_samples=512, source_duration_s=32., source_radius_km=0.)
    models = []
    for name, folder in zip(SOLVERS, roots):
        meta = json.loads((folder / "summary.json").read_text(encoding="utf-8"))
        for key, value in dict(expected, backend=name.upper()).items():
            if meta.get(key) != value:
                raise ValueError(f"Unexpected {key} in {folder}")
        models.append((folder / "ak135_tutorial.nd").read_text(encoding="utf-8"))
        for kind, labels in LABELS.items():
            with np.load(folder / f"{kind}.npz", allow_pickle=False) as archive:
                np.testing.assert_array_equal(archive["distance_km"], data["distance_km"])
                np.testing.assert_array_equal(archive["components"], labels)
                np.testing.assert_array_equal(archive["time_s"], np.tile(data["time_s"], (3, 1)))
                if archive["unit"].item() != UNITS[kind]:
                    raise ValueError(f"Inconsistent units in {folder}/{kind}")
                values = archive["values"]
                validate(values, kind)
                data[f"{name}_{kind}"] = values
    if models[0] != models[1]:
        raise ValueError("Different source models")
    return data


if __name__ == "__main__":
    base = Path(__file__).resolve().parent / "output"
    parser = argparse.ArgumentParser(description=__doc__)
    for solver in SOLVERS:
        parser.add_argument("--" + solver, type=Path, default=base / solver)
    parser.add_argument("--output-dir", type=Path, default=base / "backend-comparison")
    args = parser.parse_args()
    data = collect([args.qseis2027, args.qssp2027])
    render(data, args.output_dir)
    np.savez_compressed(args.output_dir / "waves.npz", **data)
