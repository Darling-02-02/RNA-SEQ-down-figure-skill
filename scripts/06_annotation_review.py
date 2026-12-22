"""Summarize eggNOG annotation coverage for human review."""
from review_gate import require_step
require_step("06")

from pathlib import Path
import argparse
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("annotation")
ap.add_argument("output")
args = ap.parse_args()
ann = pd.read_csv(args.annotation, sep="\t", comment="#", header=None, dtype=str)
out = Path(args.output); out.parent.mkdir(parents=True, exist_ok=True)
pd.DataFrame({"metric": ["annotation_rows", "columns"], "value": [len(ann), len(ann.columns)]}).to_csv(out, index=False)
print(f"rows={len(ann)} columns={len(ann.columns)}")
