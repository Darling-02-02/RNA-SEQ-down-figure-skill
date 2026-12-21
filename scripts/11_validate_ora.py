"""Validate current GO/KEGG ORA table schemas."""
from pathlib import Path
import argparse
import pandas as pd

ap=argparse.ArgumentParser(); ap.add_argument("ora_root"); args=ap.parse_args()
required={"term_id","term_name","pvalue","padj","hit_genes"}
for f in Path(args.ora_root).rglob("*.csv"):
    if f.name not in {"go.csv","kegg.csv"}: continue
    missing=required-set(pd.read_csv(f,nrows=0).columns)
    if missing: raise SystemExit(f"{f}: missing {sorted(missing)}")
print("ORA schemas valid")
