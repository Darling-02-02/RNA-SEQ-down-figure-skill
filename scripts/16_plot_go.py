from __future__ import annotations

from pathlib import Path
import textwrap
import re

import matplotlib.pyplot as plt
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
TOP_N_PER_ONTOLOGY = 6
FIG_WIDTH = 8.2
LEFT_MARGIN = 0.42
RIGHT_MARGIN = 0.90

ONTOLOGY_CONFIG = {
    "BP": {
        "title": "Biological Process",
        "prefix": "Biological Process:",
        "color": "#19A7C6",
    },
    "CC": {
        "title": "Cellular Component",
        "prefix": "Cellular Component:",
        "color": "#FF1493",
    },
    "MF": {
        "title": "Molecular Function",
        "prefix": "Molecular Function:",
        "color": "#FF8C00",
    },
}

GO_CLASS_TO_ONTOLOGY = {
    "BP": "BP",
    "CC": "CC",
    "MF": "MF",
}

GO_CLASS_TO_PREFIX = {
    "BP": "Biological Process:",
    "CC": "Cellular Component:",
    "MF": "Molecular Function:",
}


def clean_term_label(term_name: str, ontology: str, width: int = 34) -> str:
    text = str(term_name).strip()
    prefix = ONTOLOGY_CONFIG[ontology]["prefix"]
    if text.startswith(prefix):
        text = text[len(prefix):].strip()
    text = re.sub(r"\(?GO:\d{7}\)?", "", text)
    text = re.sub(r"\s+", " ", text).strip(" ;|,()")
    return textwrap.fill(text, width=width)


def assign_ontology(term_name: str) -> str | None:
    text = str(term_name)
    for ontology, cfg in ONTOLOGY_CONFIG.items():
        if text.startswith(cfg["prefix"]):
            return ontology
    return None


def prepare_go_data(go_file: Path) -> dict[str, pd.DataFrame]:
    df = pd.read_excel(go_file)
    if df.empty:
        return {key: pd.DataFrame() for key in ONTOLOGY_CONFIG}

    out = df.copy()
    out["ontology"] = out["term_name"].map(assign_ontology)
    out = out[out["ontology"].notna()].copy()
    if out.empty:
        return {key: pd.DataFrame() for key in ONTOLOGY_CONFIG}

    out["selected_gene_count"] = out["selected_gene_count"].astype(int)
    out["pvalue"] = out["pvalue"].astype(float)

    grouped: dict[str, pd.DataFrame] = {}
    for ontology in ONTOLOGY_CONFIG:
        sub = out[out["ontology"].eq(ontology)].copy()
        if sub.empty:
            grouped[ontology] = sub
            continue
        sub = sub.sort_values(
            ["selected_gene_count", "pvalue", "term_id"],
            ascending=[False, True, True],
        ).head(TOP_N_PER_ONTOLOGY)
        sub["label"] = sub["term_name"].map(lambda x: clean_term_label(x, ontology))
        grouped[ontology] = sub.reset_index(drop=True)
    return grouped


def prepare_go_data_from_desc(go_desc_file: Path) -> dict[str, pd.DataFrame]:
    df = pd.read_excel(go_desc_file)
    if df.empty:
        return {key: pd.DataFrame() for key in ONTOLOGY_CONFIG}

    out = df.copy()
    out["gene_id"] = out["gene_id"].astype(str).str.strip()
    out["go_id"] = out["go_id"].astype(str).str.strip()
    out["go_class"] = out["go_class"].astype(str).str.strip()
    out["go_description"] = (
        out["go_description"]
        .astype(str)
        .str.replace(r"\(?GO:\d{7}\)?", "", regex=True)
        .str.replace(r"\s+", " ", regex=True)
        .str.strip(" ;|,()")
    )
    out["pvalue"] = pd.to_numeric(out["pvalue"], errors="coerce")
    out = out[out["go_class"].isin(GO_CLASS_TO_ONTOLOGY)].copy()
    if out.empty:
        return {key: pd.DataFrame() for key in ONTOLOGY_CONFIG}

    grouped_df = (
        out.groupby(["go_class", "go_id", "go_description"], as_index=False)
        .agg(
            selected_gene_count=("gene_id", "nunique"),
            pvalue=("pvalue", "min"),
        )
    )
    grouped_df["ontology"] = grouped_df["go_class"].map(GO_CLASS_TO_ONTOLOGY)
    grouped_df["term_id"] = grouped_df["go_id"]
    grouped_df["term_name"] = grouped_df.apply(
        lambda row: f"{GO_CLASS_TO_PREFIX[row['go_class']]} {row['go_description']}",
        axis=1,
    )

    grouped: dict[str, pd.DataFrame] = {}
    for ontology in ONTOLOGY_CONFIG:
        sub = grouped_df[grouped_df["ontology"].eq(ontology)].copy()
        if sub.empty:
            grouped[ontology] = sub
            continue
        sub = sub.sort_values(
            ["selected_gene_count", "pvalue", "term_id"],
            ascending=[False, True, True],
        ).head(TOP_N_PER_ONTOLOGY)
        sub["label"] = sub["term_name"].map(lambda x: clean_term_label(x, ontology))
        grouped[ontology] = sub.reset_index(drop=True)
    return grouped


def build_plot_rows(go_groups: dict[str, pd.DataFrame]) -> tuple[pd.DataFrame, list[tuple[str, int, int]]]:
    rows = []
    meta = []
    cursor = 0
    gap = 1.1
    for ontology in ["BP", "CC", "MF"]:
        sub = go_groups.get(ontology, pd.DataFrame())
        if sub.empty:
            continue
        start = cursor
        for _, row in sub.iterrows():
            rows.append(
                {
                    "ontology": ontology,
                    "label": row["label"],
                    "count": int(row["selected_gene_count"]),
                    "y": cursor,
                }
            )
            cursor += 1
        end = cursor - 1
        meta.append((ontology, start, end))
        cursor += gap

    return pd.DataFrame(rows), meta


def plot_go_reference(comp_dir: Path) -> None:
    go_file = comp_dir / "go.xlsx"
    go_desc_file = comp_dir / "go_desc.xlsx"
    if go_file.exists():
        go_groups = prepare_go_data(go_file)
    elif go_desc_file.exists():
        go_groups = prepare_go_data_from_desc(go_desc_file)
    else:
        return

    plot_df, block_meta = build_plot_rows(go_groups)
    if plot_df.empty:
        return

    apply_plot_style()
    plt.rcParams["font.family"] = "Arial"

    fig_height = max(6.6, 0.48 * len(plot_df) + 1.8)
    fig, ax = plt.subplots(figsize=(FIG_WIDTH, fig_height))

    for ontology in ["BP", "CC", "MF"]:
        sub = plot_df[plot_df["ontology"].eq(ontology)]
        if sub.empty:
            continue
        ax.barh(
            sub["y"],
            sub["count"],
            height=0.68,
            color=ONTOLOGY_CONFIG[ontology]["color"],
            edgecolor="#2F2F2F",
            linewidth=1.1,
        )

    x_max = max(plot_df["count"].max() * 1.22, 10)
    ax.set_xlim(0, x_max)
    ax.set_yticks(plot_df["y"])
    ax.set_yticklabels(plot_df["label"], fontsize=10)
    ax.invert_yaxis()
    ax.set_xlabel("Number of Genes", fontsize=14, fontweight="bold")
    ax.set_ylabel("GO term", fontsize=14, fontweight="bold")
    ax.tick_params(axis="x", labelsize=11, width=1.0)
    ax.tick_params(axis="y", length=0, pad=10)
    ax.grid(False)

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_linewidth(1.0)
    ax.spines["bottom"].set_linewidth(1.0)

    for ontology, start, end in block_meta:
        center_y = (start + end) / 2
        ymin, ymax = ax.get_ylim()
        y_frac = (center_y - ymin) / (ymax - ymin)
        ax.plot(
            [0.92, 0.92],
            [max(0.02, y_frac - 0.09), min(0.98, y_frac + 0.09)],
            transform=ax.transAxes,
            color=ONTOLOGY_CONFIG[ontology]["color"],
            linewidth=4,
            solid_capstyle="butt",
            clip_on=False,
        )
        ax.text(
            0.94,
            y_frac,
            ONTOLOGY_CONFIG[ontology]["title"],
            transform=ax.transAxes,
            va="center",
            ha="left",
            fontsize=12,
            fontweight="bold",
        )

    fig.subplots_adjust(left=LEFT_MARGIN, right=RIGHT_MARGIN, bottom=0.10, top=0.98)
    prefix = comp_dir.name
    fig.savefig(comp_dir / f"{prefix}_ref_go.png", dpi=PLOT_DPI, bbox_inches="tight")
    fig.savefig(comp_dir / f"{prefix}_ref_go.pdf", bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    if not ENRICH_ROOT.exists():
        raise FileNotFoundError(f"Enrichment result directory not found: {ENRICH_ROOT}")

    for comp_dir in sorted(ENRICH_ROOT.iterdir()):
        if comp_dir.is_dir() and "_vs_" in comp_dir.name:
            plot_go_reference(comp_dir)


if __name__ == "__main__":
    main()
