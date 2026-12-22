"""Shared step contract. Workers operate only in a fresh launcher scratch directory."""
from pathlib import Path
import csv
import os
import sys

COUNTS = 'counts_matrix_for_edgeR.tsv'
MAP = 'sample_groups.tsv'
PAIRS = 'comparisons.tsv'
ANN = 'eggnog/query.emapper.annotations'
DEG = '02_DEG'
ORA = '03go_kegg'
GSEA = '07gsea'
VOL = '04volcano'
MANIFEST = DEG + '/comparison_manifest.csv'

# Public review order is independent of historical filenames. Each entry is one stop.
STEPS = {
    '01': ('01_input_review.py', [COUNTS, 'review'], 'Counts, identifiers and library sizes'),
    '02': ('02_sample_group_review.py', [MAP, 'review'], 'Grouping, exclusions, ordered comparisons and BCV'),
    '03': ('03_edgeR_unreplicated.R', [COUNTS, MAP, PAIRS, DEG], 'Exploratory edgeR candidates and direction'),
    '04': ('04_optional_deseq2.R', [COUNTS, MAP, 'deseq2_sensitivity'], 'DESeq2 not-run rationale'),
    '05': ('05_export_tables.py', [DEG], 'Spreadsheet export'),
    '10': ('10_validate_deg.py', [DEG, 'review/10_validate_deg.txt'], 'DEG threshold and identifier checks'),
    '06': ('06_annotation_review.py', [ANN, 'review/annotation_review.csv'], 'Annotation provenance, coverage and duplicate IDs'),
    '07': ('07_ora_eggnog.py', [], 'ORA annotated background, counts and BH family'),
    '11': ('11_validate_ora.py', [ORA, 'review/11_validate_ora.txt'], 'ORA tables and adjusted probabilities'),
    '08': ('08_legacy_compare.py', ['legacy', DEG, 'review/legacy.csv'], 'Legacy inventory or explicit absence'),
    '09': ('09_gsea_clusterProfiler.R', [], 'GSEA tables, ranks, directions and warnings'),
    '12': ('12_validate_gsea.py', [GSEA, 'review/12_validate_gsea.txt'], 'GSEA table and object checks'),
    '16go': ('16_plot_go.py', [], 'GO counts and label clearance'),
    '16kegg': ('16_plot_kegg.py', [], 'KEGG adjusted p and size legend'),
    '16volcano': ('16_plot_volcano_ma.py', ['--vector'], 'Volcano and MA axes, direction and legend'),
    '16gsea': ('16_plot_figures.R', [], 'GSEA panels against approved tables'),
    '13': ('13_validate_figures.py', [], 'Figure inventory, formats and empty results'),
    '14': ('14_write_review_summary.py', [], 'Prior decisions and limitations'),
    '15': ('15_finalize_delivery.py', [], 'Final file inventory before release'),
}


ORDER = list(STEPS)


def require_step(step):
    marker = Path('.review-run')
    run = os.getenv('RNA_REVIEW_RUN')
    if (not run or os.getenv('RNA_REVIEW_STEP') != step or not marker.is_file()
            or marker.read_text(encoding='ascii').strip() != run
            or Path(sys.argv[0]).name != STEPS[step][0]):
        raise SystemExit('Internal worker. Use workflow.py run from the project root.')


def comparisons():
    with open(MANIFEST, encoding='utf-8-sig', newline='') as handle:
        names = [row['comparison'] for row in csv.DictReader(handle)]
    if not names or len(set(names)) != len(names):
        raise SystemExit('Empty or duplicate comparison manifest')
    return names


def required(path):
    path = Path(path)
    if not path.is_file() or not path.stat().st_size:
        raise SystemExit(f'Missing or empty: {path}')
    return path
