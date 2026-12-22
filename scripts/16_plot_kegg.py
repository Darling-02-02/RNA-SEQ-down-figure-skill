from review_gate import require_step
require_step('16kegg')

from pathlib import Path
import re
import textwrap

import matplotlib
matplotlib.use("Agg")
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import numpy as np
import pandas as pd

from plot_style import apply_plot_style, note_empty_ora, save_ora, term_rows


ENRICH_ROOT = Path.cwd() / "03go_kegg"
TOP_N = 20


def wrap_label(name: str, term_id: str) -> str:
    label = re.sub(r"\b(?:ko|map|K)\d{5}\s*[:：-]?\s*", "", str(name), flags=re.IGNORECASE)
    return textwrap.fill(label.strip(" ;|,") or str(term_id), width=40)


def size_scale(counts: pd.Series) -> np.ndarray:
    """Compute marker areas once; the legend uses a subset of these exact areas."""
    lo, hi = counts.min(), counts.max()
    if lo == hi:
        return np.full(len(counts), 160.0)
    return 55.0 + 225.0 * (counts.to_numpy(dtype=float) - lo) / (hi - lo)


def add_size_legend(ax: plt.Axes, out: pd.DataFrame) -> None:
    keys = out.drop_duplicates("selected_gene_count").sort_values("selected_gene_count")
    if len(keys) > 3:
        keys = keys.iloc[[0, len(keys) // 2, -1]]
    handles = [ax.scatter([], [], s=area, facecolors="none", edgecolors="#454545", linewidths=0.7)
               for area in keys["area"]]
    ax.legend(handles, [str(int(n)) for n in keys["selected_gene_count"]],
              title="Gene count", scatterpoints=1, markerscale=1, loc="center left",
              bbox_to_anchor=(1.08, 0.22), labelspacing=1.2, borderaxespad=0,
              title_fontsize=11, fontsize=10)


def plot_kegg_reference(comp_dir: Path) -> None:
    df = pd.read_excel(comp_dir / "kegg.xlsx")
    if df.empty:
        note_empty_ora(comp_dir, "kegg", "the ORA table has no pathways")
        return

    # Use the upstream BH correction across the full testing family, never a
    # correction refitted to the displayed subset or a raw-p fallback.
    for key in ("selected_gene_count", "selected_ratio", "padj"):
        df[key] = pd.to_numeric(df[key])
    valid = ((df["selected_gene_count"] > 0) & df["selected_ratio"].between(0, 1)
             & df["padj"].between(0, 1))
    out = df.loc[valid].sort_values(
        ["padj", "selected_gene_count", "term_id"], ascending=[True, False, True]
    ).head(TOP_N).copy()
    if out.empty:
        note_empty_ora(comp_dir, "kegg", "no pathways with positive count, valid gene ratio and BH padj")
        return

    labels = [wrap_label(row.term_name, row.term_id) for row in out.itertuples()]
    y, height = term_rows(labels)
    out["area"] = size_scale(out["selected_gene_count"])
    apply_plot_style()
    fig, ax = plt.subplots(figsize=(9.0, max(5.5, height + 1.6)))
    fig.subplots_adjust(left=0.36, right=0.79, top=1 - 0.85 / fig.get_figheight(),
                        bottom=0.75 / fig.get_figheight())

    # A linear scale represents reported zeros exactly. A shared value across
    # every row gets a single key instead of a fictitious color gradient.
    lo, hi = out["padj"].min(), out["padj"].max()
    norm = mcolors.Normalize(vmin=lo, vmax=hi)
    scatter = ax.scatter(out["selected_ratio"], y, s=out["area"], c=out["padj"],
                         cmap="viridis", norm=norm, edgecolors="#454545", linewidths=0.7)
    ax.set_ylim(height, 0)
    ax.set_yticks(y, labels=labels)
    ax.tick_params(axis="y", length=0, pad=8)
    ax.set_xlabel("Selected gene ratio")
    ax.set_title(f"KEGG pathways\nTop {TOP_N} by lowest BH-adjusted p-value (padj)",
                 fontsize=12, linespacing=1.5)
    ax.grid(alpha=0.25)
    ax.margins(x=0.09)
    ax.xaxis.set_major_locator(mticker.MaxNLocator(4))

    if lo == hi:
        ax.text(1.09, 0.73, f"BH padj\n{lo:.4g}", transform=ax.transAxes,
                va="center", fontsize=11, linespacing=1.5)
    else:
        cax = ax.inset_axes([1.10, 0.55, 0.045, 0.34])
        ticks = np.unique(np.linspace(lo, hi, 4))
        # Format the actual values, not a shared offset/exponent beside the title.
        for precision in range(3, 18):
            tick_labels = [f"{v:.{precision}g}" for v in ticks]
            if len(set(tick_labels)) == len(ticks):
                break
        cbar = fig.colorbar(scatter, cax=cax, ticks=ticks)
        cbar.set_ticklabels(tick_labels)
        cbar.ax.set_title("BH padj", loc="left", fontsize=11, pad=10)
        cbar.ax.invert_yaxis()
        cbar.ax.tick_params(length=3, pad=5)
    add_size_legend(ax, out)
    save_ora(fig, comp_dir, "kegg")


def main() -> None:
    for comp_dir in sorted(ENRICH_ROOT.iterdir()):
        if comp_dir.is_dir() and "_vs_" in comp_dir.name:
            plot_kegg_reference(comp_dir)


if __name__ == "__main__":
    main()
