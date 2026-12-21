"""Write a final review summary after human approval."""
from pathlib import Path
import argparse
from datetime import datetime, timezone

ap=argparse.ArgumentParser(); ap.add_argument("output"); args=ap.parse_args()
Path(args.output).write_text(f"review_status=human_approved\nreviewed_at={datetime.now(timezone.utc).isoformat()}\n", encoding="utf-8")
