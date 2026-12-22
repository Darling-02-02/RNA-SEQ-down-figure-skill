from review_gate import require_step, STEPS
require_step("14")

from pathlib import Path
import json
import csv

state = json.loads(Path('human_review.yaml').read_text(encoding='utf-8'))
out = Path('review')
out.mkdir(exist_ok=True)
rows = []
for event in state['history']:
    rows.append({
        'step': event['step'], 'status': event['status'],
        'reviewer': event.get('reviewer', ''), 'reviewed_at': event.get('reviewed_at', ''),
        'comment': event.get('comment', ''), 'files': len(event['files']),
        'digest': event.get('digest', ''),
    })
with (out / 'review_summary.csv').open('w', encoding='utf-8', newline='') as handle:
    writer = csv.DictWriter(handle, fieldnames=list(rows[0]) if rows else ['step', 'status'])
    writer.writeheader()
    writer.writerows(rows)
lines = ['# Review history for this run', '',
         'All decisions below were recorded before their stages ran.', '',
         '| Step | Description | Status | Reviewer | Comment |', '|---|---|---|---|---|']
for row in rows:
    lines.append('| {step} | {desc} | {status} | {reviewer} | {comment} |'.format(
        desc=STEPS[row['step']][2], **row))
(out / 'review_summary.md').write_text('\n'.join(lines) + '\n', encoding='utf-8')
print(f'summary rows={len(rows)}')
