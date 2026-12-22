"""Check generated image files for zero length."""
from review_gate import require_step
require_step("13")

from pathlib import Path

bad=[]
pngs=pdfs=empty=0
for root in ['03go_kegg','04volcano','07gsea']:
    for p in Path(root).rglob('*'):
        if p.suffix.lower() in {'.png','.pdf'}:
            if p.stat().st_size == 0:
                bad.append(str(p))
            elif p.suffix.lower()=='.png':
                pngs += 1
            else:
                pdfs += 1
    empty += len(list(Path(root).rglob('*.empty.txt')))
if bad:
    raise SystemExit('zero-byte figures: ' + ', '.join(bad))
report = f'png={pngs} pdf={pdfs} empty_result_notes={empty} zero_byte=0\n'
Path('review').mkdir(exist_ok=True)
Path('review/13_validate_figures.txt').write_text(report, encoding='utf-8')
print(report, end='')
