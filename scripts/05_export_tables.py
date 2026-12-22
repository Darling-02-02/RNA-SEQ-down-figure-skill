"""Convert edgeR CSV tables to XLSX when openpyxl is available."""
from review_gate import require_step
require_step("05")

from pathlib import Path
import argparse
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("deg_root")
args = ap.parse_args()
root = Path(args.deg_root)
for csv_file in root.rglob("*.csv"):
    if csv_file.name not in {"all_genes.csv", "sig.csv"}: continue
    pd.read_csv(csv_file).to_excel(csv_file.with_suffix(".xlsx"), index=False)
print("exported XLSX tables")
