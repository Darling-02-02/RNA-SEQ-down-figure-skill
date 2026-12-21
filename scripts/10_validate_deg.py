"""Validate DEG table columns and the declared candidate rule."""
from pathlib import Path
import argparse
import pandas as pd

ap=argparse.ArgumentParser(); ap.add_argument("deg_root"); args=ap.parse_args()
required={"gene_id","log2FoldChange","pvalue","padj"}
for f in Path(args.deg_root).rglob("all_genes.csv"):
    d=pd.read_csv(f)
    missing=required-set(d.columns)
    if missing: raise SystemExit(f"{f}: missing {sorted(missing)}")
    sig=d[(d.padj < .10) & (d.log2FoldChange.abs() >= 1)]
    print(f.parent.name, len(d), len(sig))
