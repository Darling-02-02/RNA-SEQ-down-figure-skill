"""Check the approved delivery root has complete, non-empty stage outputs."""
from pathlib import Path
import argparse
from datetime import datetime, timezone
import csv
import re


def parse_review(path: Path):
    lines = path.read_text(encoding="utf-8").splitlines()
    stages = {}
    in_stages = False
    current = None
    for line in lines:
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
    return stages


ap = argparse.ArgumentParser()
ap.add_argument("root")
args = ap.parse_args()
root = Path(args.root)
required_dirs = ["00script", "02_DEG", "03go_kegg", "04volcano", "07gsea", "eggnog"]
missing = [name for name in required_dirs if not (root / name).is_dir()]
if missing:
    raise SystemExit("missing delivery directories: " + ", ".join(missing))
if not (root / "README.md").is_file():
    raise SystemExit("missing delivery README.md")
review = root / "human_review.yaml"
if not review.is_file():
    raise SystemExit("missing human_review.yaml")
stages = parse_review(review)
not_approved = [name for name, status in stages.items() if status != "approved"]
if not stages or not_approved:
    raise SystemExit("review stages not approved: " + (", ".join(not_approved) or "none found"))
if not (root / "eggnog" / "query.emapper.annotations").is_file():
    raise SystemExit("missing eggnog/query.emapper.annotations")
count_file = root / "counts_matrix_for_edgeR.tsv"
if not count_file.is_file():
    counts_dir = root / "01_expression"
    count_file = next(iter(counts_dir.glob("*.tsv")), None) if counts_dir.is_dir() else None
    if count_file is None:
        raise SystemExit("missing count matrix (counts_matrix_for_edgeR.tsv or 01_expression/*.tsv)")
manifest_file = root / "02_DEG" / "comparison_manifest.csv"
if not manifest_file.is_file():
    raise SystemExit("missing 02_DEG/comparison_manifest.csv")
with manifest_file.open(encoding="utf-8", newline="") as handle:
    comparisons = [row["comparison"] for row in csv.DictReader(handle)]
if not comparisons:
    raise SystemExit("comparison_manifest.csv has no comparisons")
if not (root / "02_DEG" / "parameters.txt").is_file():
    raise SystemExit("missing 02_DEG/parameters.txt")

missing = []
for comparison in comparisons:
    expected = {
        root / "02_DEG" / comparison: ["all_genes.csv", "sig.csv", "all_genes.xlsx", "sig.xlsx"],
        root / "03go_kegg" / comparison: ["go.csv", "kegg.csv", "go.xlsx", "kegg.xlsx", f"{comparison}_ref_go.png", f"{comparison}_ref_kegg.png"],
        root / "04volcano" / comparison: ["volcano.png", "ma.png"],
        root / "07gsea" / comparison: ["gsea_go.csv", "gsea_kegg.csv"],
    }
    for folder, names in expected.items():
        for name in names:
            path = folder / name
            if not path.is_file() or path.stat().st_size == 0:
                missing.append(str(path.relative_to(root)))
if missing:
    raise SystemExit("missing or empty delivery files: " + ", ".join(missing))
bad = []
for sub in ["03go_kegg", "04volcano", "07gsea"]:
    for path in (root / sub).rglob("*"):
        if path.suffix.lower() in {".png", ".pdf"} and (not path.is_file() or path.stat().st_size == 0):
            bad.append(str(path.relative_to(root)))
if bad:
    raise SystemExit("zero-byte figures: " + ", ".join(bad))
print(f"delivery structure complete: {len(comparisons)} comparisons; review approved at {datetime.now(timezone.utc).isoformat()}")
