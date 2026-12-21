"""Check generated image files for zero length."""
from pathlib import Path
import argparse

ap=argparse.ArgumentParser(); ap.add_argument("figure_root"); args=ap.parse_args()
bad=[p for p in Path(args.figure_root).rglob("*") if p.suffix.lower() in {".png",".pdf"} and p.stat().st_size == 0]
if bad: raise SystemExit("zero-byte figures: " + ", ".join(map(str,bad)))
print("figure files are non-empty")
