"""Validate current GSEA table schemas."""
from pathlib import Path
import argparse
import pandas as pd

ap=argparse.ArgumentParser(); ap.add_argument("gsea_root"); args=ap.parse_args()
required={"ID","Description","NES","pvalue","p.adjust"}
for f in Path(args.gsea_root).rglob("gsea_*.csv"):
    if "previous" in f.name or "pre_finite" in f.name: continue
    missing=required-set(pd.read_csv(f,nrows=0).columns)
    if missing: raise SystemExit(f"{f}: missing {sorted(missing)}")
print("GSEA schemas valid")
