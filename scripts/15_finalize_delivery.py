from review_gate import require_step, ORDER, DEG, ORA, VOL, GSEA
require_step("15")

from pathlib import Path
import csv
import json

root = Path('.')
state = json.loads((root / 'human_review.yaml').read_text(encoding='utf-8'))
if len(state['history']) != len(ORDER) - 1:
    raise SystemExit('not all prior steps have a recorded decision')
if [e['step'] for e in state['history']] != ORDER[:-1]:
    raise SystemExit('review history does not follow the required order')
if any(e['status'] != 'approved' for e in state['history']):
    raise SystemExit('not every prior step is approved')
required_dirs = [DEG, ORA, VOL, GSEA, 'eggnog']
missing = [name for name in required_dirs if not (root / name).is_dir()]
if missing:
    raise SystemExit('missing delivery directories: ' + ', '.join(missing))
if not (root / 'counts_matrix_for_edgeR.tsv').is_file():
    raise SystemExit('missing count matrix')
manifest = root / DEG / 'comparison_manifest.csv'
if not manifest.is_file():
    raise SystemExit('missing comparison manifest')
with manifest.open(encoding='utf-8', newline='') as handle:
    comparisons = [row['comparison'] for row in csv.DictReader(handle)]
if not comparisons or len(set(comparisons)) != len(comparisons):
    raise SystemExit('empty or duplicate comparison manifest')
missing = []
for comparison in comparisons:
    expected = {
        root / DEG / comparison: ['all_genes.csv', 'sig.csv', 'all_genes.xlsx', 'sig.xlsx'],
        root / ORA / comparison: ['go.csv', 'kegg.csv', 'go.xlsx', 'kegg.xlsx'],
        root / VOL / comparison: ['volcano.png', 'ma.png'],
        root / GSEA / comparison: ['gsea_go.csv', 'gsea_kegg.csv', 'gsea_go.rds', 'gsea_kegg.rds'],
    }
    for folder, files in expected.items():
        for name in files:
            path = folder / name
            if not path.is_file() or not path.stat().st_size:
                missing.append(str(path))
    for ontology in ('go', 'kegg'):
        stem = f'{comparison}_ref_{ontology}'
        image = root / ORA / comparison / f'{stem}.png'
        empty = root / ORA / comparison / f'{stem}.empty.txt'
        if not (image.is_file() and image.stat().st_size) and not empty.is_file():
            missing.append(str(image) + ' (no empty-result note)')
if missing:
    raise SystemExit('missing or empty delivery files: ' + ', '.join(missing))
bad = [str(p) for sub in [ORA, VOL, GSEA] for p in (root / sub).rglob('*')
       if p.suffix.lower() in {'.png', '.pdf'} and (not p.is_file() or not p.stat().st_size)]
if bad:
    raise SystemExit('zero-byte figures: ' + ', '.join(bad))
report = ('pre-release inventory complete; comparisons={}; approved_prior_steps={}; '
          'note=workflow release adds 00script and README.md\n').format(
              len(comparisons), len(state['history']))
(root / 'review').mkdir(exist_ok=True)
(root / 'review' / '15_finalize_delivery.txt').write_text(report, encoding='utf-8')
print(report, end='')
