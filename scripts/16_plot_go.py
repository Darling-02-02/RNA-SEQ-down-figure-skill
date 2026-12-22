from review_gate import require_step
require_step('16go')

from pathlib import Path
import re
import textwrap

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
import pandas as pd

from plot_style import apply_plot_style, note_empty_ora, save_ora, term_rows


ENRICH_ROOT = Path.cwd() / "03go_kegg"
TOP_N_PER_ONTOLOGY = 6
ONTOLOGIES = {
    "Biological Process": "#247BA0",
    "Cellular Component": "#8871B3",
    "Molecular Function": "#D98231",
}


def clean_term_label(name: str, term_id: str) -> str:
    text = name.partition(":")[2].strip()
    text = re.sub(r"\(?GO:\d{7}\)?", "", text).strip(" ;|,")
    return textwrap.fill(text or str(term_id), width=40)


def prepare_go_data(go_file: Path) -> pd.DataFrame:
    df = pd.read_excel(go_file)
    if df.empty:
        return df
    df["ontology"] = df["term_name"].str.split(":", n=1).str[0].str.strip()
    df["selected_gene_count"] = pd.to_numeric(df["selected_gene_count"])
    df = df[df["selected_gene_count"] > 0]
    # Descriptive counts only: even ties are resolved without a test statistic.
    blocks = []
    for ontology in ONTOLOGIES:
        sub = df.loc[df["ontology"] == ontology].sort_values(
            ["selected_gene_count", "term_id"], ascending=[False, True]
        )
        blocks.append(sub.head(TOP_N_PER_ONTOLOGY))
    out = pd.concat(blocks, ignore_index=True)
    out["label"] = [clean_term_label(row.term_name, row.term_id) for row in out.itertuples()]
    return out


def plot_go_reference(comp_dir: Path) -> None:
    df = prepare_go_data(comp_dir / "go.xlsx")
    if df.empty:
        note_empty_ora(comp_dir, "go", "no BP, CC or MF terms with a positive selected gene count")
        return

    apply_plot_style()
    y, height = term_rows(df["label"], df["ontology"].tolist())
    fig, ax = plt.subplots(figsize=(8.5, max(3.0, height + 1.6)))
    # Reserve physical room for each wrapped term; tight export includes both
    # the term labels on the left and the ontology labels outside the right edge.
    fig.subplots_adjust(left=0.36, right=0.81, top=1 - 0.85 / fig.get_figheight(),
                        bottom=0.75 / fig.get_figheight())
    counts = df["selected_gene_count"]
    bars = ax.barh(y, counts, height=0.25, color=df["ontology"].map(ONTOLOGIES))
    ax.bar_label(bars, padding=4, fontsize=10)
    ax.set_xlim(0, counts.max() * 1.25)
    ax.xaxis.set_major_locator(MaxNLocator(nbins=5, integer=True))
    ax.grid(axis="x", alpha=0.25)
    ax.set_ylim(height, 0)
    ax.set_yticks(y, labels=df["label"])
    ax.tick_params(axis="y", length=0, pad=8)
    ax.set_xlabel("Selected gene count")
    ax.set_title(f"GO terms by gene count\nTop {TOP_N_PER_ONTOLOGY} per ontology (descriptive, not ranked by significance)",
                 fontsize=12, linespacing=1.5)

    for name, block in df.groupby("ontology", sort=False):
        top, bottom = y[block.index[0]], y[block.index[-1]]
        transform = ax.get_yaxis_transform()
        ax.plot([1.02, 1.02], [top - 0.13, bottom + 0.13], transform=transform,
                color=ONTOLOGIES[name], linewidth=3, clip_on=False)
        ax.text(1.055, (top + bottom) / 2, name.replace(" ", "\n"),
                transform=transform, va="center", fontsize=11, fontweight="bold")
    save_ora(fig, comp_dir, "go")


def main() -> None:
    for comp_dir in sorted(ENRICH_ROOT.iterdir()):
        if comp_dir.is_dir() and "_vs_" in comp_dir.name:
            plot_go_reference(comp_dir)


if __name__ == "__main__":
    main()
