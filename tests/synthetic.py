"""Build a non-biological fixture and verify the review-gated workflow in a cloud job.
This script never asks for or records a human approval. The synthetic state is
marked as a CI fixture so it cannot be mistaken for a participant's sign-off.
"""
from __future__ import annotations

import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import uuid

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))
import workflow  # noqa: E402

RSCRIPT = os.getenv('RSCRIPT') or shutil.which('Rscript') or r'C:\Program Files\R\R-4.6.2\bin\Rscript.exe'


def write_fixture(project: Path) -> None:
    rng = np.random.default_rng(17)
    genes = [f'gene_{i:03d}' for i in range(1, 121)]
    samples = ['A', 'B', 'C']
    base = rng.integers(40, 180, size=len(genes))
    counts = {'A': base, 'B': base.copy(), 'C': base.copy()}
    # A vs B: a coherent translation block changes; A vs C is intentionally identical.
    counts['B'][:20] = counts['A'][:20] * 8
    counts['B'][20:35] = np.maximum(4, (counts['A'][20:35] * 0.15).astype(int))
    pd.DataFrame({'gene_id': genes, **{s: counts[s] for s in samples}}).to_csv(
        project / 'counts_matrix_for_edgeR.tsv', sep='\t', index=False)
    pd.DataFrame({'sample': samples, 'group': samples}).to_csv(
        project / 'sample_groups.tsv', sep='\t', index=False)
    pd.DataFrame({'group_1': ['A', 'A'], 'group_2': ['B', 'C']}).to_csv(
        project / 'comparisons.tsv', sep='\t', index=False)
    (project / 'annotation_source.txt').write_text(
        'Synthetic fixture for cloud smoke testing only; not a biological annotation.\n',
        encoding='utf-8')

    go_terms = {
        'GO:0006412': 'Biological Process: translation',
        'GO:0008152': 'Biological Process: metabolic process',
        'GO:0006810': 'Biological Process: transport',
        'GO:0009987': 'Biological Process: cellular process',
        'GO:0005634': 'Cellular Component: nucleus',
        'GO:0005737': 'Cellular Component: cytoplasm',
        'GO:0005739': 'Cellular Component: mitochondrion',
        'GO:0003824': 'Molecular Function: catalytic activity',
        'GO:0005488': 'Molecular Function: binding',
        'GO:0005524': 'Molecular Function: ATP binding',
        'GO:0003677': 'Molecular Function: DNA binding',
    }
    kegg_terms = {
        '01100': 'Metabolic pathways',
        '01110': 'Biosynthesis of secondary metabolites',
        '01200': 'Carbon metabolism',
        '01210': '2-Oxocarboxylic acid metabolism',
    }
    # Make every term large enough for the configured 10-gene minimum.
    go_assignment = {
        'GO:0006412': range(0, 20),
        'GO:0008152': range(0, 45),
        'GO:0006810': range(20, 65),
        'GO:0009987': range(10, 55),
        'GO:0005634': range(30, 75),
        'GO:0005737': range(15, 80),
        'GO:0005739': range(70, 100),
        'GO:0003824': range(0, 50),
        'GO:0005488': range(10, 90),
        'GO:0005524': range(65, 95),
        'GO:0003677': range(75, 100),
    }
    kegg_assignment = {
        '01100': range(0, 35),
        '01110': range(20, 60),
        '01200': range(40, 85),
        '01210': range(70, 100),
    }
    cols = ['query', 'seed_ortholog', 'evalue', 'score', 'eggNOG_OGs', 'max_annot_lvl',
            'farthest_donor_lineage', 'COG_category', 'Preferred_name', 'GOs', 'EC',
            'KEGG_ko', 'KEGG_Pathway', 'KEGG_Module', 'KEGG_Reaction', 'KEGG_rclass',
            'BRITE', 'KEGG_TC', 'CAZy', 'BiGG_Reaction', 'PFAMs', 'annotation_confidence']
    (project / 'eggnog').mkdir()
    rows = []
    for i, gene in enumerate(genes):
        gos = [g for g, genes_in_term in go_assignment.items() if i in genes_in_term]
        keggs = [k for k, genes_in_term in kegg_assignment.items() if i in genes_in_term]
        row = {c: '' for c in cols}
        row.update(query=gene + '.t1', eggNOG_OGs='synthetic', max_annot_lvl='synthetic',
                   COG_category='S', Preferred_name=gene, GOs=','.join(gos),
                   KEGG_ko='', KEGG_Pathway=','.join(keggs), annotation_confidence='fixture')
        rows.append(row)
    pd.DataFrame(rows, columns=cols).to_csv(
        project / 'eggnog' / 'query.emapper.annotations', sep='\t', index=False, header=False)
    # The worker reads the bundled label lookups; chosen IDs are from those files.
    (project / 'legacy').mkdir()
    (project / 'legacy' / 'old.txt').write_text('synthetic legacy placeholder\n', encoding='utf-8')


def run_cli(project: Path, *args: str, check: bool = True) -> subprocess.CompletedProcess:
    command = [sys.executable, str(REPO / 'workflow.py'), *args]
    child = subprocess.run(command, cwd=project, text=True, capture_output=True,
                           env=dict(os.environ, PYTHONUTF8='1', PYTHONDONTWRITEBYTECODE='1',
                                    RSCRIPT=RSCRIPT, MPLBACKEND='Agg'))
    if check and child.returncode:
        raise AssertionError(f'{command}\nstdout:\n{child.stdout}\nstderr:\n{child.stderr}')
    return child


def fixture_approve(project: Path, step: str) -> None:
    """Test-only state edit. Never used by workflow.py's human review command."""
    old = Path.cwd()
    os.chdir(project)
    try:
        state = workflow.load()
        event = state['history'][-1]
        assert event['step'] == step and event['status'] == 'pending'
        event.update(status='approved', reviewer='CI synthetic fixture (not human)',
                     comment='Synthetic fixture smoke test; not a human decision',
                     reviewed_at=workflow.now())
        event['digest'] = workflow.digest(state, len(state['history']) - 1)
        workflow.save(state)
    finally:
        os.chdir(old)


def main() -> None:
    root = REPO / ('.synthetic-' + uuid.uuid4().hex)
    root.mkdir()
    project = root / 'project'
    project.mkdir()
    write_fixture(project)

    # A pending gate must stop the next step; direct calls must also be refused.
    run_cli(project, 'init', '--bcv', '0.4')
    run_cli(project, 'run', '01')
    blocked = run_cli(project, 'run', '02', check=False)
    assert blocked.returncode != 0, blocked.stdout + blocked.stderr
    assert 'pending' in blocked.stdout + blocked.stderr
    blocked = run_cli(project, 'approve', '01', '--reviewer', 'x', '--comment', 'x', check=False)
    assert blocked.returncode != 0
    fixture_approve(project, '01')

    for step in workflow.ORDER[1:]:
        result = run_cli(project, 'run', step)
        assert 'pending human review' in result.stdout, result.stdout + result.stderr
        fixture_approve(project, step)

    released = run_cli(project, 'release')
    assert 'Copied approved run' in released.stdout
    delivery = project / 'analysis-review' / 'delivery'
    assert (delivery / '00script' / 'workflow.py').is_file()
    assert (delivery / '02_DEG' / 'A_vs_B' / 'all_genes.csv').is_file()
    assert (delivery / '02_DEG' / 'A_vs_C' / 'sig.csv').is_file()
    assert (delivery / '03go_kegg' / 'A_vs_B' / 'go.csv').is_file()
    assert (delivery / '04volcano' / 'A_vs_B' / 'volcano.png').stat().st_size > 0
    assert (delivery / '07gsea' / 'A_vs_B' / 'gsea_go.rds').is_file()
    assert list((delivery / '03go_kegg').rglob('*.png'))
    assert list((delivery / '07gsea').rglob('*.png'))

    preview = REPO / 'synthetic-preview'
    if preview.exists():
        shutil.rmtree(preview)
    shutil.copytree(delivery, preview)
    (preview / 'SYNTHETIC_FIXTURE_ONLY.txt').write_text(
        'Synthetic fixture for cloud workflow smoke testing.\n'
        'Not biological data. CI fixture approvals are not human sign-off.\n', encoding='utf-8')
    print('synthetic workflow passed; preview:', preview)
    shutil.rmtree(root, ignore_errors=True)


if __name__ == '__main__':
    main()
