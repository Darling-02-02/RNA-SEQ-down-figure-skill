"""Validate the human-approved sample_groups.tsv mapping."""
from review_gate import require_step
require_step("02")

from pathlib import Path
import argparse
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("mapping")
ap.add_argument("output_dir")
args = ap.parse_args()
map_df = pd.read_csv(args.mapping, sep="\t")
required = {"sample", "group"}
missing = required - set(map_df.columns)
if missing: raise SystemExit(f"missing columns: {sorted(missing)}")
out = Path(args.output_dir); out.mkdir(parents=True, exist_ok=True)
summary = map_df.groupby("group", as_index=False).size().rename(columns={"size": "library_count"})
summary.to_csv(out / "sample_group_review.csv", index=False)
print(summary.to_string(index=False))
