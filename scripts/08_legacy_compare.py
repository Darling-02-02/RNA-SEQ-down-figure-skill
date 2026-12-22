"""Write a lightweight file-count comparison between two branches."""
from review_gate import require_step
require_step("08")

from pathlib import Path
import argparse
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("legacy"); ap.add_argument("rerun"); ap.add_argument("output")
args = ap.parse_args()
rows=[]
for label, root in [("legacy", Path(args.legacy)), ("rerun", Path(args.rerun))]:
    files=[p for p in root.rglob("*") if p.is_file()]
    rows.append({"branch": label, "file_count": len(files), "zero_byte_files": sum(p.stat().st_size == 0 for p in files)})
pd.DataFrame(rows).to_csv(args.output, index=False)
