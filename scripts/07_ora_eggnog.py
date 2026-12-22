from __future__ import annotations

from review_gate import require_step
require_step("07")

from pathlib import Path
import re

import numpy as np
import pandas as pd
from scipy.stats import hypergeom


# Run from the analysis project root; the skill scripts may live elsewhere.
PROJECT_ROOT = Path.cwd().resolve()
ANNOTATION_FILE = PROJECT_ROOT / "eggnog" / "query.emapper.annotations"
DIFF_ROOT = next(
    path for path in PROJECT_ROOT.iterdir()
    if path.is_dir() and path.name.startswith("02")
)
OUTPUT_ROOT = next(
    (path for path in PROJECT_ROOT.iterdir()
     if path.is_dir() and path.name.startswith("03go_kegg")),
    PROJECT_ROOT / "03go_kegg",
)
GO_DESC_FILE = Path(__file__).resolve().parent / "GO_basic_Description.txt"
KEGG_DESC_FILE = Path(__file__).resolve().parent / "kegg_pathway_description.tsv"
MIN_TERM_SIZE = 10


ANNOTATION_COLUMNS = [
    "query", "seed_ortholog", "evalue", "score", "eggNOG_OGs", "max_annot_lvl",
    "farthest_donor_lineage", "COG_category", "Preferred_name", "GOs", "EC",
    "KEGG_ko", "KEGG_Pathway", "KEGG_Module", "KEGG_Reaction", "KEGG_rclass",
    "BRITE", "KEGG_TC", "CAZy", "BiGG_Reaction", "PFAMs", "annotation_confidence",
]


def clean_gene_id(value: str) -> str:
    return re.sub(r"\.t\d+$", "", str(value).strip())


def parse_annotation() -> pd.DataFrame:
    ann = pd.read_csv(
        ANNOTATION_FILE,
        sep="\t",
        comment="#",
        header=None,
        names=ANNOTATION_COLUMNS,
        dtype=str,
        keep_default_na=False,
    )
    ann["gene_id"] = ann["query"].map(clean_gene_id)
    return ann


def build_term_map(ann: pd.DataFrame, column: str, pattern: str, prefix: str = "") -> dict[str, set[str]]:
    term_to_genes: dict[str, set[str]] = {}
    regex = re.compile(pattern)
    for row in ann[["gene_id", column]].itertuples(index=False):
        gene_id, text = row
        for token in regex.findall(str(text)):
            term = f"{prefix}{token}"
            term_to_genes.setdefault(term, set()).add(gene_id)
    return term_to_genes


def load_term_names() -> tuple[dict[str, str], dict[str, str]]:
    go = pd.read_csv(GO_DESC_FILE, sep="\t", dtype=str)
    prefixes = {"BP": "Biological Process:", "CC": "Cellular Component:", "MF": "Molecular Function:"}
    go_names = {
        row.GO_IDs: f"{prefixes.get(row.Class, row.Class + ':')} {row.Description}"
        for row in go.itertuples(index=False)
    }
    kegg = pd.read_csv(KEGG_DESC_FILE, sep="\t", dtype=str)
    kegg_names = dict(zip(kegg.KEGG_Pathway.str.lower(), kegg.Description))
    return go_names, kegg_names


def bh_adjust(values: pd.Series) -> np.ndarray:
    p = values.to_numpy(dtype=float)
    order = np.argsort(p)
    ranked = p[order] * len(p) / np.arange(1, len(p) + 1)
    adjusted = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty_like(adjusted)
    out[order] = np.minimum(adjusted, 1.0)
    return out


def run_ora(
    all_genes: set[str],
    selected_genes: set[str],
    term_to_genes: dict[str, set[str]],
    term_names: dict[str, str],
) -> pd.DataFrame:
    universe = all_genes & set().union(*term_to_genes.values())
    selected = selected_genes & universe
    if not universe or not selected:
        return pd.DataFrame(columns=[
            "term_id", "term_name", "background_gene_count", "selected_gene_count",
            "background_ratio", "selected_ratio", "pvalue", "hit_genes", "padj",
        ])

    rows = []
    n_universe = len(universe)
    n_selected = len(selected)
    for term_id, genes in term_to_genes.items():
        background_hits = genes & universe
        if len(background_hits) < MIN_TERM_SIZE:
            continue
        selected_hits = sorted(background_hits & selected)
        if not selected_hits:
            continue
        pvalue = float(hypergeom.sf(len(selected_hits) - 1, n_universe, len(background_hits), n_selected))
        rows.append(
            {
                "term_id": term_id,
                "term_name": term_names.get(term_id, term_id),
                "background_gene_count": len(background_hits),
                "selected_gene_count": len(selected_hits),
                "background_ratio": len(background_hits) / n_universe,
                "selected_ratio": len(selected_hits) / n_selected,
                "pvalue": pvalue,
                "hit_genes": "; ".join(selected_hits),
            }
        )

    if not rows:
        return pd.DataFrame(columns=[
            "term_id", "term_name", "background_gene_count", "selected_gene_count",
            "background_ratio", "selected_ratio", "pvalue", "hit_genes", "padj",
        ])
    result = pd.DataFrame(rows)
    result["padj"] = bh_adjust(result["pvalue"])
    return result.sort_values(["pvalue", "selected_gene_count", "term_id"], ascending=[True, False, True])


def backup_existing_outputs(out_dir: Path, stem: str) -> None:
    for suffix in (".csv", ".xlsx"):
        source = out_dir / f"{stem}{suffix}"
        backup = out_dir / f"{stem}_previous{suffix}"
        if source.exists() and not backup.exists():
            source.replace(backup)


def main() -> None:
    ann = parse_annotation()
    go_names, kegg_names = load_term_names()
    go_map = build_term_map(ann, "GOs", r"GO:\d{7}")
    kegg_map = build_term_map(ann, "KEGG_Pathway", r"\d{5}", prefix="ko")

    for comp_dir in sorted(path for path in DIFF_ROOT.iterdir() if path.is_dir() and "_vs_" in path.name):
        all_file = comp_dir / "all_genes.csv"
        sig_file = comp_dir / "sig.csv"
        if not all_file.exists() or not sig_file.exists():
            continue
        all_genes = set(pd.read_csv(all_file, usecols=["gene_id"])["gene_id"].astype(str))
        selected_genes = set(pd.read_csv(sig_file, usecols=["gene_id"])["gene_id"].astype(str))
        out_dir = OUTPUT_ROOT / comp_dir.name
        out_dir.mkdir(parents=True, exist_ok=True)
        for stem, mapping, names in (("go", go_map, go_names), ("kegg", kegg_map, kegg_names)):
            result = run_ora(all_genes, selected_genes, mapping, names)
            backup_existing_outputs(out_dir, stem)
            result.to_csv(out_dir / f"{stem}.csv", index=False)
            result.to_excel(out_dir / f"{stem}.xlsx", index=False)


if __name__ == "__main__":
    main()
