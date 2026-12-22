from review_gate import require_step
require_step("10")

from pathlib import Path
import argparse
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument('deg_root')
ap.add_argument('output', nargs='?', default='review/10_validate_deg.txt')
args = ap.parse_args()
root = Path(args.deg_root)
required = {'gene_id', 'log2FoldChange', 'pvalue', 'padj', 'stat'}
lines = []
for f in sorted(root.rglob('all_genes.csv')):
    d = pd.read_csv(f)
    missing = required - set(d.columns)
    if missing:
        raise SystemExit(f'{f}: missing {sorted(missing)}')
    if d.gene_id.duplicated().any() or d.padj.isna().any():
        raise SystemExit(f'{f}: duplicate IDs or missing padj')
    sig = d[(d.padj < .10) & (d.log2FoldChange.abs() >= 1)]
    sig_file = f.with_name('sig.csv')
    if not sig_file.exists():
        raise SystemExit(f'{sig_file}: missing')
    s = pd.read_csv(sig_file)
    if set(s.gene_id) != set(sig.gene_id):
        raise SystemExit(f'{f.parent}: sig.csv does not match threshold subset')
    lines.append(f'{f.parent.name} genes={len(d)} candidates={len(sig)}')
if not lines:
    raise SystemExit('No 02_DEG/<comparison>/all_genes.csv found')
out = Path(args.output)
out.parent.mkdir(parents=True, exist_ok=True)
out.write_text('\n'.join(lines) + '\n', encoding='utf-8')
print('\n'.join(lines))
