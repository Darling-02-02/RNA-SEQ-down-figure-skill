from review_gate import require_step
require_step('16volcano')

import argparse
from pathlib import Path
import textwrap

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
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


DIFF_ROOT = Path.cwd() / "02_DEG"
OUTPUT_ROOT = Path.cwd() / "04volcano"
FDR_THRESHOLD = 0.10
LOG2FC_THRESHOLD = 1.0
COLORS = {"normal": "#929CA9", "down": "#246B9E", "up": "#CA4659"}


def save_figure(ax: plt.Axes, path: Path, labels: list[str], vector: bool) -> None:
    fig = ax.figure
    try:
        # Reserve a separate row below the complete x-axis, including wrapped labels.
        fig.set_dpi(PLOT_DPI)
        handles, _ = ax.get_legend_handles_labels()
        fig.draw_without_rendering()
        renderer = fig.canvas.get_renderer()
        floor = ax.xaxis.get_tightbbox(renderer).y0
        anchor_y = ax.transAxes.inverted().transform((0, floor - renderer.points_to_pixels(10)))[1]
        legend = ax.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.5, anchor_y),
                           ncol=len(labels), borderaxespad=0, fontsize=11,
                           handlelength=1.2, handletextpad=0.4, columnspacing=1.8)
        fig.draw_without_rendering()
        gap = floor - legend.get_window_extent(renderer).y1
        if gap < renderer.points_to_pixels(7):
            raise ValueError(f"Not enough clearance below x-axis: {path}")
        fig.savefig(path, dpi=PLOT_DPI)
        if vector:
            fig.savefig(path.with_suffix(".pdf"))
            fig.savefig(path.with_suffix(".svg"))
    finally:
        plt.close(fig)


def prepare(df: pd.DataFrame) -> pd.DataFrame:
    out = df.copy()
    out["significance"] = out["significance"].replace({"ns": "normal"})
    padj = pd.to_numeric(out["padj"])
    if not (padj.isna() | padj.between(0, 1)).all():
        raise ValueError("Adjusted p-values must be between 0 and 1")
    # Do not silently cap very small adjusted p-values or take log10(0).
    out["padj"] = padj
    out["neg_log10_padj"] = -np.log10(padj.where(padj > 0))
    return out


def scatter_groups(ax: plt.Axes, df: pd.DataFrame, x: str, y: str) -> None:
    for group, color in COLORS.items():
        subset = df[df["significance"] == group]
        ax.scatter(subset[x], subset[y], s=POINT_SIZE, c=color, label=group,
                   alpha=POINT_ALPHA_BACKGROUND if group == "normal" else POINT_ALPHA_SIGNAL,
                   linewidths=0, zorder=2)
    ax.grid(alpha=GRID_ALPHA)


def group_labels(sample_1: str, sample_2: str) -> list[str]:
    return ["Other", textwrap.fill(f"{sample_2} higher", 20), textwrap.fill(f"{sample_1} higher", 20)]


def plot_volcano(df: pd.DataFrame, comparison: str, sample_1: str, sample_2: str,
                 out_prefix: Path, vector: bool = False) -> None:
    fig, ax = plt.subplots(figsize=FIGSIZE_STANDARD)
    cutoff = -np.log10(FDR_THRESHOLD)
    top = max(cutoff, df["neg_log10_padj"].max())
    zero = df["padj"].eq(0)
    if zero.any():
        # Show reported zeros on a separate, non-numeric row, never as finite p-values.
        df = df.copy()
        zero_row = 1.18 * top
        df.loc[zero, "neg_log10_padj"] = zero_row
        ticks = mticker.MaxNLocator(6).tick_values(0, top)
        ticks = ticks[(ticks >= 0) & (ticks <= top)]
        ax.set_yticks([*ticks, zero_row], labels=[*(f"{v:g}" for v in ticks), "padj = 0"])
        ax.axhline(1.09 * top, color="#929CA9", linewidth=0.8, zorder=1)
        top = zero_row
    scatter_groups(ax, df, "log2FoldChange", "neg_log10_padj")
    for fc in (-LOG2FC_THRESHOLD, LOG2FC_THRESHOLD):
        ax.axvline(fc, color="#555555", linestyle="--", linewidth=LINE_WIDTH, zorder=1)
    ax.axhline(cutoff, color="#555555", linestyle="--", linewidth=LINE_WIDTH, zorder=1)
    ax.set_ylim(-0.025 * top, 1.07 * top)
    ax.set_title(textwrap.fill(comparison, 48), fontweight="bold")
    ax.set_xlabel(textwrap.fill(f"log2 fold change ({sample_1} vs {sample_2})", 56))
    ax.set_ylabel("−log10 adjusted p-value (padj)")
    save_figure(ax, out_prefix.with_suffix(".png"), group_labels(sample_1, sample_2), vector)


def plot_ma(df: pd.DataFrame, comparison: str, sample_1: str, sample_2: str,
            out_prefix: Path, vector: bool = False) -> None:
    fig, ax = plt.subplots(figsize=FIGSIZE_STANDARD)
    scatter_groups(ax, df, "logCPM", "log2FoldChange")
    ax.axhline(0, color="#666666", linewidth=LINE_WIDTH, zorder=1)
    for fc in (-LOG2FC_THRESHOLD, LOG2FC_THRESHOLD):
        ax.axhline(fc, color="#666666", linestyle="--", linewidth=LINE_WIDTH, zorder=1)
    ax.set_title(textwrap.fill(comparison, 48), fontweight="bold")
    ax.set_xlabel("logCPM")
    ax.set_ylabel(textwrap.fill(f"log2 fold change ({sample_1} vs {sample_2})", 46))
    save_figure(ax, out_prefix.with_suffix(".png"), group_labels(sample_1, sample_2), vector)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--vector", action="store_true", help="Also export editable PDF and SVG")
    args = parser.parse_args()
    apply_plot_style()
    for comp_dir in sorted(DIFF_ROOT.iterdir()):
        if not comp_dir.is_dir() or "_vs_" not in comp_dir.name:
            continue
        comparison = comp_dir.name
        sample_1, sample_2 = comparison.split("_vs_", 1)
        df = prepare(pd.read_csv(comp_dir / "all_genes.csv"))
        out_dir = OUTPUT_ROOT / comparison
        out_dir.mkdir(parents=True, exist_ok=True)
        plot_volcano(df, comparison, sample_1, sample_2, out_dir / "volcano", args.vector)
        plot_ma(df, comparison, sample_1, sample_2, out_dir / "ma", args.vector)


if __name__ == "__main__":
    main()
