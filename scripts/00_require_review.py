"""Stop a stage unless its human_review.yaml stage is approved."""
from pathlib import Path
import argparse
import re

ap = argparse.ArgumentParser()
ap.add_argument("review_file")
ap.add_argument("stage")
args = ap.parse_args()
path = Path(args.review_file)
if not path.exists():
    raise SystemExit(f"review file not found: {path}")
lines = path.read_text(encoding="utf-8").splitlines()
in_stage = False
status = None
for line in lines:
    if re.match(rf"^\s{{2}}{re.escape(args.stage)}:\s*$", line):
        in_stage = True
        continue
    if in_stage and re.match(r"^\s{2}\w[\w-]*:\s*$", line):
        break
    if in_stage:
        match = re.match(r"^\s+status:\s*(\w+)", line)
        if match:
            status = match.group(1).lower()
            break
if status != "approved":
    raise SystemExit(f"stage '{args.stage}' is not approved. Current status: {status or 'missing'}")
print(f"approved: {args.stage}")
