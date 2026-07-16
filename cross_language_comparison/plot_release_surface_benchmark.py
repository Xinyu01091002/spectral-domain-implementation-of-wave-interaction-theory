"""Create the publication-facing C++/MATLAB surface-only benchmark figure."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

import matplotlib.pyplot as plt


COLORS = {"matlab": "#1f4e79", "cpp": "#b04a00"}
MARKERS = {"matlab": "o", "cpp": "s"}
LABELS = {"matlab": "MATLAB", "cpp": "C++ (OpenMP, 20 threads)"}


def read_rows(path: Path) -> list[dict[str, float | str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle))
    for row in rows:
        for key in ("component_count", "Nx", "Ny", "mean_total_s"):
            row[key] = float(row[key])
    return rows


def plot_panel(ax: plt.Axes, rows: list[dict[str, float | str]], x_key: str, x_label: str, title: str) -> None:
    ratio_ax = ax.twinx()
    for language in ("matlab", "cpp"):
        subset = sorted((row for row in rows if row["language"] == language), key=lambda row: float(row[x_key]))
        x = [float(row[x_key]) for row in subset]
        y = [float(row["mean_total_s"]) for row in subset]
        ax.plot(x, y, color=COLORS[language], marker=MARKERS[language], linewidth=1.8, markersize=4.8, label=LABELS[language])

    paired = {}
    for row in rows:
        paired.setdefault(float(row[x_key]), {})[str(row["language"])] = float(row["mean_total_s"])
    x_ratio = sorted(paired)
    speedup = [paired[x]["matlab"] / paired[x]["cpp"] for x in x_ratio]
    ratio_ax.plot(x_ratio, speedup, color="#555555", marker="^", linestyle="--", linewidth=1.25, markersize=4.2, label="MATLAB/C++")

    ax.set_yscale("log")
    ax.set_xlabel(x_label)
    ax.set_ylabel("Mean runtime (s)")
    ratio_ax.set_ylabel("Runtime ratio")
    ax.set_title(title, loc="left", fontweight="bold")
    ax.grid(True, which="both", axis="y", color="#d7d7d7", linewidth=0.55)
    ax.set_axisbelow(True)
    ratio_ax.set_ylim(bottom=1.0)

    handles, labels = ax.get_legend_handles_labels()
    r_handles, r_labels = ratio_ax.get_legend_handles_labels()
    ax.legend(handles + r_handles, labels + r_labels, loc="upper left", frameon=False, fontsize=8)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--component-csv", required=True, type=Path)
    parser.add_argument("--grid-csv", required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    args = parser.parse_args()

    component_rows = read_rows(args.component_csv)
    grid_rows = read_rows(args.grid_csv)
    args.output_dir.mkdir(parents=True, exist_ok=True)

    plt.rcParams.update({"font.size": 8.5, "axes.linewidth": 0.8, "pdf.fonttype": 42, "ps.fonttype": 42})
    fig, axes = plt.subplots(1, 2, figsize=(7.25, 3.15), constrained_layout=True)
    plot_panel(axes[0], component_rows, "component_count", "Retained components", "(a) Fixed grid: 513 × 513")
    plot_panel(axes[1], grid_rows, "Nx", "Grid resolution N (N × N)", "(b) Fixed components: 80")
    fig.text(
        0.5,
        -0.045,
        "Third-order coefficients + free-surface eta/phi reconstruction only; 3 warm-ups and mean of 5 repeats.\n"
        "149 components at 513 × 513: max |Δeta| = 9.75e-13, max |Δphi| = 1.51e-11.",
        ha="center",
        va="top",
        fontsize=8,
    )
    for extension in ("png", "pdf"):
        fig.savefig(args.output_dir / f"cpp_matlab_surface_runtime_scaling.{extension}", dpi=450, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main()
