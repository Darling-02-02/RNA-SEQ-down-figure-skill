"""Check that the approved delivery root has the expected stages."""
from pathlib import Path
import argparse

ap=argparse.ArgumentParser(); ap.add_argument("root"); args=ap.parse_args()
root=Path(args.root)
expected=["00script","01_expression","02_DEG","03go_kegg","07gsea","human_review.yaml"]
missing=[name for name in expected if not (root/name).exists()]
if missing: raise SystemExit("missing delivery items: " + ", ".join(missing))
print("delivery structure is complete")
