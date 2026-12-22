from review_gate import require_step
require_step("12")

from pathlib import Path
import argparse
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument('gsea_root')
ap.add_argument('output', nargs='?', default='review/12_validate_gsea.txt')
args = ap.parse_args()
required = {'ID', 'Description', 'NES', 'pvalue', 'p.adjust', 'core_enrichment'}
lines = []
for f in sorted(Path(args.gsea_root).rglob('gsea_*.csv')):
    d = pd.read_csv(f)
    missing = required - set(d.columns)
    if missing:
        raise SystemExit(f'{f}: missing {sorted(missing)}')
    if len(d) and (d['p.adjust'].isna().any() or (d['p.adjust'] < 0).any()):
        raise SystemExit(f'{f}: invalid adjusted p values')
    rds = f.with_suffix('.rds')
    if not rds.exists():
        raise SystemExit(f'{rds}: missing computed GSEA object')
    lines.append(f'{f.parent.name}/{f.name} rows={len(d)}')
if not lines:
    raise SystemExit('No GSEA tables found')
out = Path(args.output)
out.parent.mkdir(parents=True, exist_ok=True)
out.write_text('\n'.join(lines) + '\n', encoding='utf-8')
print('\n'.join(lines))
