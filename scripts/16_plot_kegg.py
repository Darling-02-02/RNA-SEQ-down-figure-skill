from __future__ import annotations

from pathlib import Path
import re
import textwrap

import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import numpy as np
import pandas as pd

from plot_style import PLOT_DPI, apply_plot_style


# Run from the analysis project root; the skill scripts may live elsewhere.
PROJECT_ROOT = Path.cwd().resolve()
ENRICH_ROOT = next(
    (path for path in PROJECT_ROOT.iterdir()
     if path.is_dir() and path.name.startswith("03go_kegg")),
    PROJECT_ROOT / "03go_kegg",
)
TOP_N = 20
FIG_WIDTH = 7.6
CBAR_WIDTH_IN = 0.32
CBAR_HEIGHT_IN = 2.2
CBAR_RIGHT_IN = 0.55
CBAR_TOP_IN = 1.55
PVAL_NORM_MIN = 1e-9
PVAL_NORM_MAX = 1e-1
PVAL_TICKS = [1e-9, 1e-6, 1e-4, 1e-2]


def wrap_label(text: str, width: int = 34) -> str:
    label = str(text).strip()
    label = re.sub(r"\b(?:ko|map)\d{5}\s*[:：-]?\s*", "", label, flags=re.IGNORECASE)
    label = re.sub(r"\bK\d{5}\s*[:：-]?\s*", "", label)
    label = re.sub(r"\s+", " ", label).strip(" ;|,()")
    return textwrap.fill(label, width=width)


def size_scale(counts: pd.Series, min_size: float = 70, max_size: float = 260) -> np.ndarray:
    counts = counts.astype(float)
    if counts.empty:
        return np.array([])
    c_min = float(counts.min())
    c_max = float(counts.max())
    if c_min == c_max:
        return np.full(len(counts), (min_size + max_size) / 2.0)
    return min_size + (counts - c_min) * (max_size - min_size) / (c_max - c_min)


def pick_legend_counts(counts: pd.Series) -> list[int]:
    uniq = sorted({int(x) for x in counts.tolist()})
    if len(uniq) <= 3:
        return uniq
    quantiles = counts.quantile([0.25, 0.5, 0.75]).round().astype(int).tolist()
    picked = []
    for value in quantiles:
        if value > 0 and value not in picked:
            picked.append(value)
    return picked[:3] or [int(counts.min()), int(counts.max())]


def save_figure_with_fallback(fig: plt.Figure, path: Path, **kwargs) -> Path:
    try:
        fig.savefig(path, **kwargs)
        return path
    except PermissionError:
        fallback = path.with_name(f"{path.stem}.updated{path.suffix}")
        fig.savefig(fallback, **kwargs)
        return fallback


def plot_kegg_reference(comp_dir: Path) -> None:
    kegg_file = comp_dir / "kegg.xlsx"
    kegg_desc_file = comp_dir / "kegg_desc.xlsx"
    if kegg_file.exists():
        df = pd.read_excel(kegg_file)
        if df.empty:
            return
        out = df.copy()
        out["selected_gene_count"] = out["selected_gene_count"].astype(int)
        out["selected_ratio"] = out["selected_ratio"].astype(float)
        out["pvalue"] = out["pvalue"].astype(float)
        out = out.sort_values(
            ["selected_ratio", "selected_gene_count", "pvalue", "term_id"],
            ascending=[False, False, True, True],
        ).head(TOP_N)
    elif kegg_desc_file.exists():
        desc_df = pd.read_excel(kegg_desc_file)
        if desc_df.empty:
            return
        desc_df["gene_id"] = desc_df["gene_id"].astype(str).str.strip()
        desc_df["pathway_id"] = desc_df["pathway_id"].astype(str).str.strip()
        desc_df["pathway_description"] = (
            desc_df["pathway_description"]
            .astype(str)
            .str.replace(r"\b(?:ko|map)\d{5}\s*[:：-]?\s*", "", regex=True, case=False)
            .str.replace(r"\bK\d{5}\s*[:：-]?\s*", "", regex=True)
            .str.replace(r"\s+", " ", regex=True)
            .str.strip(" ;|,()")
        )
        desc_df["pvalue"] = pd.to_numeric(desc_df["pvalue"], errors="coerce")

        sig_file = comp_dir / "sig.xlsx"
        if sig_file.exists():
            sig_df = pd.read_excel(sig_file)
            total_sig_genes = max(sig_df.iloc[:, 0].astype(str).str.strip().nunique(), 1)
        else:
            total_sig_genes = max(desc_df["gene_id"].nunique(), 1)

        # Some legacy exports repeat the same pathway description under multiple
        # pathway IDs. Collapse those rows by description so the plotted labels
        # are unique and the gene counts reflect the merged pathway name.
        out = (
            desc_df.groupby(["pathway_description"], as_index=False)
            .agg(
                selected_gene_count=("gene_id", "nunique"),
                pvalue=("pvalue", "min"),
                term_id=("pathway_id", lambda s: ";".join(sorted({str(x).strip() for x in s if str(x).strip()}))),
            )
        )
        out["selected_ratio"] = out["selected_gene_count"] / total_sig_genes
        out["term_name"] = out["pathway_description"]
        out = out.sort_values(
            ["selected_ratio", "selected_gene_count", "pvalue", "term_id"],
            ascending=[False, False, True, True],
        ).head(TOP_N)
    else:
        return

    if out.empty:
        return

    out = out.sort_values("selected_ratio", ascending=True).reset_index(drop=True)
    out["label"] = out["term_name"].map(wrap_label)
    out["y"] = np.arange(len(out))
    out["size"] = size_scale(out["selected_gene_count"])
    clipped_pvalue = out["pvalue"].clip(lower=PVAL_NORM_MIN, upper=PVAL_NORM_MAX)
    norm = mcolors.LogNorm(vmin=PVAL_NORM_MIN, vmax=PVAL_NORM_MAX)

    apply_plot_style()
    plt.rcParams["font.family"] = "Arial"

    fig_height = max(6.4, 0.42 * len(out) + 1.7)
    fig, ax = plt.subplots(figsize=(FIG_WIDTH, fig_height))

    scatter = ax.scatter(
        out["selected_ratio"],
        out["y"],
        s=out["size"],
        c=clipped_pvalue,
        cmap="coolwarm_r",
        norm=norm,
        edgecolors="#4A4A4A",
        linewidths=1.0,
        alpha=0.92,
    )

    ax.set_yticks(out["y"])
    ax.set_yticklabels(out["label"], fontsize=10, fontweight="bold")
    ax.set_xlabel("GeneRatio", fontsize=13, fontweight="bold")
    ax.set_title("KEGG Enrichment Analysis", fontsize=16, fontweight="bold")
    ax.grid(True, color="#D9D9D9", linewidth=1.0, alpha=0.45)
    ax.set_axisbelow(True)

    x_min = max(0.0, float(out["selected_ratio"].min()) - 0.01)
    x_max = float(out["selected_ratio"].max()) * 1.06
    ax.set_xlim(x_min, x_max)
    ax.xaxis.set_major_locator(mticker.MaxNLocator(4))
    ax.xaxis.set_major_formatter(mticker.FormatStrFormatter("%.2f"))

    for spine in ax.spines.values():
        spine.set_linewidth(1.0)
        spine.set_color("#777777")

    cbar_width = CBAR_WIDTH_IN / FIG_WIDTH
    cbar_height = min(CBAR_HEIGHT_IN / fig_height, 0.70)
    cbar_x0 = 1.0 - (CBAR_RIGHT_IN / FIG_WIDTH) - cbar_width
    cbar_y0 = 1.0 - (CBAR_TOP_IN / fig_height) - cbar_height
    cax = fig.add_axes([cbar_x0, cbar_y0, cbar_width, cbar_height])
    cbar = fig.colorbar(scatter, cax=cax)
    cbar.set_label("pvalue", fontsize=11, fontweight="bold")
    cbar.ax.invert_yaxis()
    cbar.set_ticks(PVAL_TICKS)
    cbar.formatter = mticker.FormatStrFormatter("%.0e")
    cbar.update_ticks()
    cbar.ax.tick_params(which="both", length=0, width=0.0, pad=4)
    cbar.ax.yaxis.set_ticks_position("none")

    legend_counts = pick_legend_counts(out["selected_gene_count"])
    legend_sizes = size_scale(pd.Series(legend_counts))
    handles = [
        ax.scatter([], [], s=size, facecolors="none", edgecolors="#666666", linewidths=1.0)
        for size in legend_sizes
    ]
    labels = [str(v) for v in legend_counts]
    ax.legend(
        handles,
        labels,
        title="Gene count",
        frameon=False,
        scatterpoints=1,
        loc="center left",
        bbox_to_anchor=(1.20, 0.12),
        labelspacing=1.2,
        borderaxespad=0.0,
        handletextpad=1.0,
        title_fontsize=11,
        fontsize=10,
    )

    fig.subplots_adjust(left=0.37, right=0.82, bottom=0.09, top=0.93)
    prefix = comp_dir.name
    save_figure_with_fallback(fig, comp_dir / f"{prefix}_ref_kegg.png", dpi=PLOT_DPI, bbox_inches="tight")
    save_figure_with_fallback(fig, comp_dir / f"{prefix}_ref_kegg.pdf", bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    if not ENRICH_ROOT.exists():
        raise FileNotFoundError(f"Enrichment result directory not found: {ENRICH_ROOT}")

    for comp_dir in sorted(ENRICH_ROOT.iterdir()):
        if comp_dir.is_dir() and "_vs_" in comp_dir.name:
            plot_kegg_reference(comp_dir)


if __name__ == "__main__":
    main()
