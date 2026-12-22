"""Create an input inventory for human review."""
from review_gate import require_step
require_step("01")

from pathlib import Path
import argparse
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("count_matrix")
ap.add_argument("output_dir")
args = ap.parse_args()
counts = pd.read_csv(args.count_matrix, sep="\t")
out = Path(args.output_dir); out.mkdir(parents=True, exist_ok=True)
report = pd.DataFrame({"metric": ["rows", "columns", "identifier_column"], "value": [len(counts), len(counts.columns), counts.columns[0]]})
report.to_csv(out / "input_review.csv", index=False)
print(report.to_string(index=False))
