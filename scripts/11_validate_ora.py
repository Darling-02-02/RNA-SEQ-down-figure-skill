from review_gate import require_step
require_step("11")

from pathlib import Path
import argparse
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument('ora_root')
ap.add_argument('output', nargs='?', default='review/11_validate_ora.txt')
args = ap.parse_args()
required = {'term_id', 'term_name', 'pvalue', 'padj', 'hit_genes',
            'background_gene_count', 'selected_gene_count', 'selected_ratio'}
lines = []
for f in sorted(Path(args.ora_root).rglob('*.csv')):
    if f.name not in {'go.csv', 'kegg.csv'}:
        continue
    d = pd.read_csv(f)
    missing = required - set(d.columns)
    if missing:
        raise SystemExit(f'{f}: missing {sorted(missing)}')
    if len(d) and (d.padj.isna().any() or (d.padj < 0).any() or (d.padj > 1).any()):
        raise SystemExit(f'{f}: invalid adjusted p values')
    lines.append(f'{f.parent.name}/{f.name} rows={len(d)}')
if not lines:
    raise SystemExit('No ORA tables found')
out = Path(args.output)
out.parent.mkdir(parents=True, exist_ok=True)
out.write_text('\n'.join(lines) + '\n', encoding='utf-8')
print('\n'.join(lines))
