"""Write a final review summary only after every human-review stage is approved."""
from pathlib import Path
import argparse
from datetime import datetime, timezone
import re


def parse_review(path: Path):
    lines = path.read_text(encoding="utf-8").splitlines()
    reviewer = ""
    stages = {}
    in_stages = False
    current = None
    for line in lines:
        if re.match(r"^reviewer:\s*", line):
            reviewer = line.split(":", 1)[1].strip().strip("\"'")
        if re.match(r"^stages:\s*$", line):
            in_stages = True
            continue
        if in_stages and re.match(r"^\S", line) and not line.startswith("#"):
            in_stages = False
        if not in_stages:
            continue
        stage = re.match(r"^  ([A-Za-z0-9_-]+):\s*$", line)
        if stage:
            current = stage.group(1)
            stages[current] = None
            continue
        if current:
            status = re.match(r"^    status:\s*([A-Za-z]+)", line)
            if status:
                stages[current] = status.group(1).strip("\"'").lower()
    return reviewer, stages


ap = argparse.ArgumentParser()
ap.add_argument("review_file")
ap.add_argument("reviewer")
ap.add_argument("output")
args = ap.parse_args()
review_path = Path(args.review_file)
if not review_path.exists():
    raise SystemExit(f"review file not found: {review_path}")
recorded_reviewer, stages = parse_review(review_path)
if not stages:
    raise SystemExit("no stages found in human_review.yaml")
if not args.reviewer.strip():
    raise SystemExit("reviewer must be supplied")
if recorded_reviewer and recorded_reviewer != args.reviewer.strip():
    raise SystemExit(f"reviewer mismatch: file={recorded_reviewer!r} argument={args.reviewer!r}")
not_approved = [name for name, status in stages.items() if status != "approved"]
if not_approved:
    raise SystemExit("stages not approved: " + ", ".join(not_approved))
out = Path(args.output)
out.parent.mkdir(parents=True, exist_ok=True)
out.write_text(
    "review_status=human_approved\n"
    f"reviewer={args.reviewer.strip()}\n"
    f"reviewed_at={datetime.now(timezone.utc).isoformat()}\n"
    f"approved_stages={','.join(stages)}\n",
    encoding="utf-8",
)
print(f"wrote review summary: {out}")
