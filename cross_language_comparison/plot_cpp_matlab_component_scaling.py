"""Plot one clear matched MATLAB/C++ component-scaling comparison."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

import matplotlib.pyplot as plt


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--csv", required=True, type=Path)
    parser.add_argument("--extra-csv", type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    args = parser.parse_args()

    with args.csv.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle))
    if args.extra_csv is not None:
        with args.extra_csv.open(encoding="utf-8", newline="") as handle:
            rows.extend(csv.DictReader(handle))
    args.output_dir.mkdir(parents=True, exist_ok=True)

    plt.rcParams.update({"font.size": 9, "axes.linewidth": 0.8, "pdf.fonttype": 42, "ps.fonttype": 42})
    fig, ax = plt.subplots(figsize=(4.9, 3.55), constrained_layout=True)
    values = {}
    for language, color, marker, label in (
        ("matlab", "#1f4e79", "o", "MATLAB"),
        ("cpp", "#b04a00", "s", "C++ (OpenMP, 20 threads)"),
    ):
        subset = sorted((r for r in rows if r["language"] == language), key=lambda r: int(r["component_count"]))
        n = [int(r["component_count"]) for r in subset]
        runtime = [float(r["mean_total_s"]) for r in subset]
        values[language] = dict(zip(n, runtime))
        ax.plot(n, runtime, color=color, marker=marker, linewidth=2.0, markersize=5.5, label=label)

    n_last = 149
    ratio = values["matlab"][n_last] / values["cpp"][n_last]
    ax.annotate(
        f"{ratio:.2f}× at {n_last} components",
        xy=(n_last, values["cpp"][n_last]),
        xytext=(104, 0.038),
        arrowprops={"arrowstyle": "-", "color": "#555555", "lw": 0.9},
        color="#333333",
        fontsize=8.5,
    )
    ax.set_yscale("log")
    ax.set_xlabel("Retained components")
    ax.set_ylabel("Mean runtime (s)")
    ax.set_title("Matched spectral-evaluation timing at 513 × 513", loc="left", fontweight="bold")
    ax.grid(True, which="both", axis="y", color="#d7d7d7", linewidth=0.55)
    ax.set_axisbelow(True)
    ax.legend(frameon=False, loc="upper left")
    ax.text(
        0.5,
        -0.23,
        "Third-order coefficients + free-surface eta/phi reconstruction;\n3 warm-ups and mean of 5 timed evaluations.",
        transform=ax.transAxes,
        ha="center",
        va="top",
        fontsize=8,
    )
    for extension in ("png", "pdf"):
        fig.savefig(args.output_dir / f"cpp_matlab_component_scaling_513.{extension}", dpi=450, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main()
