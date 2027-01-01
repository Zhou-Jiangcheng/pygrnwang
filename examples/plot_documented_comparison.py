"""Redraw the 2027 comparison from the published arrays using NumPy and Matplotlib."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

SOLVERS = ("qseis2027", "qssp2027")
LABELS = {"disp": ["E", "N", "U"],
          "strain": ["EE", "EN", "EU", "NN", "NU", "UU"],
          "stress": ["EE", "EN", "EU", "NN", "NU", "UU"]}
UNITS = {"disp": "m", "strain": "1", "stress": "Pa"}
DISPLAY = {"disp": ("Displacement", 1e9, "nm"), "strain": ("Strain", 1e12, "10⁻¹²"),
           "stress": ("Stress", 1e3, "mPa")}


def validate(values, kind):
    if values.shape != (3, len(LABELS[kind]), 256) or values.dtype != np.float32:
        raise ValueError(f"Unexpected shape or precision for {kind}")
    if not np.isfinite(values).all() or not np.any(values, axis=(1, 2)).all():
        raise ValueError(f"Empty or nonfinite waveform in {kind}")


def render(data, output):
    output.mkdir(parents=True, exist_ok=True)
    distances, t = data["distance_km"], data["time_s"]
    np.testing.assert_array_equal(distances, [300, 600, 900])
    np.testing.assert_array_equal(t, 2 * np.arange(256))
    report = {"reference": "QSSP2027", "distance_km": distances.tolist(),
              "time_s": [0, 510], "relative_l2_percent": {}}
    for kind, labels in LABELS.items():
        series = [data[f"{s}_{kind}"] for s in SOLVERS]
        for waves in series:
            validate(waves, kind)
        left, right = [a.astype(float) for a in series]
        residual = np.linalg.norm(left - right, axis=(1, 2))
        reference = np.linalg.norm(right, axis=(1, 2))
        report["relative_l2_percent"][kind] = (100 * residual / reference).tolist()
        title, scale, unit = DISPLAY[kind]
        fig, grid = plt.subplots(len(labels), 3, sharex=True, figsize=(11, 1.35 * len(labels) + 1.1))
        fig.subplots_adjust(left=.09, right=.985, top=1 - .76 / fig.get_figheight(),
                            bottom=.55 / fig.get_figheight(), wspace=.27, hspace=.26)
        for col, distance in enumerate(distances):
            for row, label in enumerate(labels):
                ax = grid[row, col]
                ax.axhline(0, color="#becbd4", lw=.65)
                ax.plot(t, left[col, row] * scale, color="#006e80", lw=1.65, label="QSEIS2027")
                ax.plot(t, right[col, row] * scale, color="#ca5123", ls=(0, (3, 2)),
                        lw=1.25, label="QSSP2027")
                ax.set_xlim(0, 510)
                ax.set_xticks(range(0, 501, 100))
                ax.tick_params(length=2, labelsize=8, colors="#435570")
                ax.locator_params(axis="y", nbins=3)
                ax.grid(axis="x", color="#dbe5ec", lw=.55)
                for edge in ("top", "right", "left"):
                    ax.spines[edge].set_visible(False)
                ax.spines["bottom"].set_color("#a9bdc9")
                if row == 0:
                    ax.set_title(f"{distance:g} km", color="#263f54", fontsize=11, weight="bold")
                if col == 0:
                    ax.set_ylabel(label, rotation=0, ha="right", va="center",
                                  color="#263f54", fontsize=10, weight="bold")
        fig.text(.034, .97, f"{title} ({unit})", va="top", fontsize=14,
                 color="#163553", weight="bold")
        fig.legend(*grid[0, 0].get_legend_handles_labels(), loc="upper right",
                   ncol=2, frameon=False, bbox_to_anchor=(.99, .99))
        fig.text(.53, .08 / fig.get_figheight(), "Time since origin (s)", ha="center")
        fig.savefig(output / f"{kind}.png", dpi=180)
        plt.close(fig)
    (output / "comparison.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    root = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path,
                        default=root.parent / "docs/_static/comparisons/2027/waves.npz")
    parser.add_argument("--output-dir", type=Path, default=root / "output/redrawn-2027")
    args = parser.parse_args()
    with np.load(args.data, allow_pickle=False) as archive:
        render(archive, args.output_dir)
