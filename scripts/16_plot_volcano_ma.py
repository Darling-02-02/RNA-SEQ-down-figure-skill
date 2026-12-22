from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from plot_style import (
    FIGSIZE_STANDARD,
    GRID_ALPHA,
    LINE_WIDTH,
    PLOT_DPI,
    POINT_ALPHA_BACKGROUND,
    POINT_ALPHA_SIGNAL,
    POINT_SIZE,
    apply_plot_style,
)


# Run from the analysis project root; the skill scripts may live elsewhere.
PROJECT_ROOT = Path.cwd().resolve()
DIFF_ROOT = next(
    path for path in PROJECT_ROOT.iterdir()
    if path.is_dir() and path.name.startswith("02")
)
OUTPUT_ROOT = next(
    (path for path in PROJECT_ROOT.iterdir()
     if path.is_dir() and path.name.startswith("04")),
    PROJECT_ROOT / "04volcano",
)
FDR_THRESHOLD = 0.10
LOG2FC_THRESHOLD = 1.0

COLORS = {
    "up": "#D1495B",
    "down": "#2F6690",
    "normal": "#B0B7C3",
}
MA_COLORS = {
    "normal": "#000000",
    "up": "#E66A83",
    "down": "#66CC55",
}


def save_figure(ax: plt.Axes, path: Path, labels: list[str], vector: bool) -> None:
    fig = ax.figure
    try:
        # Reserve a separate row below the x label, independent of point positions.
        fig.set_dpi(PLOT_DPI)
        handles, _ = ax.get_legend_handles_labels()
        fig.draw_without_rendering()
        renderer = fig.canvas.get_renderer()
        floor = ax.xaxis.get_tightbbox(renderer).y0
        anchor_y = ax.transAxes.inverted().transform((0, floor - renderer.points_to_pixels(8)))[1]
        legend = ax.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.5, anchor_y),
                           ncols=len(labels), frameon=False, borderaxespad=0, fontsize=11,
                           handlelength=1.2, handletextpad=0.4, columnspacing=1.8)
        fig.draw_without_rendering()
        gap = floor - legend.get_window_extent(renderer).y1
        if gap < renderer.points_to_pixels(7):
            raise ValueError(f"Not enough clearance below x-axis: {path}")
        fig.savefig(path, dpi=PLOT_DPI, bbox_inches="tight", pad_inches=0.1)
        if vector:
            fig.savefig(path.with_suffix(".pdf"), bbox_inches="tight")
            fig.savefig(path.with_suffix(".svg"), bbox_inches="tight")
    finally:
        plt.close(fig)


def prepare(df: pd.DataFrame) -> pd.DataFrame:
    out = df.copy()
    out["significance"] = out["significance"].astype(str).replace({"ns": "normal"})
    if "neg_log10_padj" not in out.columns:
        out["neg_log10_padj"] = -np.log10(out["padj"].clip(lower=1e-300))
    if "neg_log10_pvalue" not in out.columns:
        out["neg_log10_pvalue"] = -np.log10(out["pvalue"].clip(lower=1e-300))
    if "logCPM" not in out.columns:
        out["logCPM"] = np.log2(out["baseMean"].clip(lower=0) + 1.0)
    return out


def plot_volcano(df: pd.DataFrame, comparison: str, sample_1: str, sample_2: str,
                 out_prefix: Path, vector: bool = False) -> None:
    fig, ax = plt.subplots(figsize=FIGSIZE_STANDARD)
    for group in ["normal", "down", "up"]:
        subset = df[df["significance"] == group]
        ax.scatter(
            subset["log2FoldChange"],
            subset["neg_log10_padj"],
            s=POINT_SIZE,
            alpha=POINT_ALPHA_SIGNAL if group != "normal" else POINT_ALPHA_BACKGROUND,
            c=COLORS[group],
            label=group,
            linewidths=0,
        )

    ax.axvline(LOG2FC_THRESHOLD, color="#555555", linestyle="--", linewidth=LINE_WIDTH)
    ax.axvline(-LOG2FC_THRESHOLD, color="#555555", linestyle="--", linewidth=LINE_WIDTH)
    ax.axhline(-np.log10(FDR_THRESHOLD), color="#555555", linestyle="--", linewidth=LINE_WIDTH)
    ax.set_ylim(0, df["neg_log10_padj"].max() * 1.15)

    ax.set_title(comparison, fontweight="bold")
    ax.set_xlabel(f"log2 fold change ({sample_1} vs {sample_2})")
    ax.set_ylabel("-log10 adjusted p-value")
    ax.grid(alpha=GRID_ALPHA)
    save_figure(ax, out_prefix.with_suffix(".png"),
                ["Other", f"{sample_2} higher", f"{sample_1} higher"], vector)


def plot_ma(df: pd.DataFrame, comparison: str, sample_1: str, sample_2: str,
            out_prefix: Path, vector: bool = False) -> None:
    fig, ax = plt.subplots(figsize=FIGSIZE_STANDARD)
    for group in ["normal", "up", "down"]:
        subset = df[df["significance"] == group]
        ax.scatter(
            subset["logCPM"],
            subset["log2FoldChange"],
            s=POINT_SIZE,
            alpha=POINT_ALPHA_SIGNAL if group != "normal" else POINT_ALPHA_BACKGROUND,
            c=MA_COLORS[group],
            label=group,
            linewidths=0,
        )

    ax.axhline(0, color="#666666", linestyle="-", linewidth=LINE_WIDTH)
    ax.axhline(LOG2FC_THRESHOLD, color="#666666", linestyle="--", linewidth=LINE_WIDTH)
    ax.axhline(-LOG2FC_THRESHOLD, color="#666666", linestyle="--", linewidth=LINE_WIDTH)

    ax.set_title(comparison, fontweight="bold")
    ax.set_xlabel("logCPM")
    ax.set_ylabel(f"logFC ({sample_1} vs {sample_2})")
    ax.grid(alpha=GRID_ALPHA)
    save_figure(ax, out_prefix.with_suffix(".png"), ["None", "Up", "Down"], vector)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--vector", action="store_true", help="Also export editable PDF and SVG")
    parser.add_argument("--output", type=Path, default=OUTPUT_ROOT)
    args = parser.parse_args()
    apply_plot_style()
    plt.rcParams.update({
        "font.family": "Arial", "svg.fonttype": "none", "pdf.fonttype": 42,
        "axes.unicode_minus": True,
    })
    args.output.mkdir(parents=True, exist_ok=True)
    for comp_dir in sorted(DIFF_ROOT.iterdir()):
        if not comp_dir.is_dir() or "_vs_" not in comp_dir.name:
            continue
        all_file = comp_dir / "all_genes.csv"
        if not all_file.exists():
            continue
        comparison = comp_dir.name
        sample_1, sample_2 = comparison.split("_vs_", 1)
        df = prepare(pd.read_csv(all_file))
        out_dir = args.output / comparison
        out_dir.mkdir(parents=True, exist_ok=True)
        plot_volcano(df, comparison, sample_1, sample_2, out_dir / "volcano", args.vector)
        plot_ma(df, comparison, sample_1, sample_2, out_dir / "ma", args.vector)


if __name__ == "__main__":
    main()
