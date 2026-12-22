---
name: transcriptome-downstream-analysis
description: Human-reviewed, stepwise transcriptome downstream analysis for unreplicated RNA-seq with fixed-BCV edgeR, eggNOG ORA, split R GSEA calculation/plotting, and hash-bound review gates.
metadata:
  short-description: Human-reviewed unreplicated RNA-seq workflow
---

# Human-reviewed unreplicated RNA-seq workflow

Use this skill for bulk RNA-seq downstream analysis, especially one-library-per-group designs. The workflow is staged: **one invocation runs exactly one stage, stops at `pending`, and refuses the next stage until a human approves the current stage.** An agent must never approve its own output or infer a human decision. CI and synthetic tests are not human review.

The analysis is exploratory: one library per group cannot estimate biological dispersion. The default primary test is edgeR `exactTest` with a declared prior BCV (normally 0.4), TMM normalisation, `filterByExpr`, and candidate rule `padj < 0.10` and `abs(log2FC) >= 1`. Never describe fixed-BCV results as replicate-based inference. See [references/literature.md](references/literature.md) for the method basis.

## Required inputs (Gate 0)

Put these in the analysis project root before `init`:

```text
counts_matrix_for_edgeR.tsv     integer counts, first column gene_id, one column per library
sample_groups.tsv               columns sample, group; exactly one library per group
comparisons.tsv                 columns group_1, group_2 (or control_group, experiment_group)
eggnog/query.emapper.annotations  22-column eggNOG output
annotation_source.txt           source, release/version, query date and approval note
legacy/                         optional legacy files; otherwise an explicit empty directory
```

`comparisons.tsv` defines both the approved pairs and direction. Output is `<group_1>_vs_<group_2>`; positive `log2FoldChange` means `group_1` is higher. The workflow never guesses pairs. `annotation_source.txt` is not a substitute for reviewing mapping coverage; record the provenance according to `references/database-access.md`. The bundled GO/KEGG label files live beside `scripts/` and are used only for labels, never as a substitute for the approved annotation.

## Run protocol

Run all commands from the project root. Use `workflow.py` (at the skill root, or `00script/workflow.py` in a released project). Do not run the numbered worker scripts directly under normal use: each worker refuses calls without the workflow sentinel.

```powershell
python workflow.py init --bcv 0.4
python workflow.py status
python workflow.py run 01
```

Now inspect `analysis-review/results/review/01.log` and the listed outputs. To record a human decision, run the interactive command and type the exact challenge printed by the tool:

```powershell
python workflow.py approve 01 --reviewer "Your Name" --comment "Why this output is acceptable"
```

`approve` and `reject` require a real terminal (they refuse in CI), the exact current step, a reviewer, a rationale, and the displayed challenge. `reject` stops the run; start a fresh project rather than editing approved outputs. After approval, the next `run` is allowed. At the end:

```powershell
python workflow.py run 15
python workflow.py approve 15 --reviewer "Your Name" --comment "Delivery inventory checked"
python workflow.py release
```

`release` copies the approved run, inputs, state and `00script/` to `analysis-review/delivery/`; it refuses to overwrite an existing delivery. Treat that directory as the deliverable. Never copy synthetic test output into a biological delivery.

`human_review.yaml` is the workflow state (JSON-compatible YAML), not a file to edit by hand. Every event stores step, reviewer, comment, timestamp, output hashes and a digest. Changing any input, code or previously reviewed output invalidates the run: `status`/`run` refuse to continue. Start a new project and repeat the review; do not overwrite a prior delivery.

## Ordered stages and review stops

| Step | Worker | Output / inspection focus |
|---|---|---|
| 01 | `01_input_review.py` | `review/input_review.csv`: dimensions, identifier column, library sizes |
| 02 | `02_sample_group_review.py` | `review/sample_group_review.csv`: grouping, one-library status, comparisons, BCV |
| 03 | `03_edgeR_unreplicated.R` | `02_DEG/`: only the approved pairs listed in `comparisons.tsv`; CSV tables and manifest |
| 04 | `04_optional_deseq2.R` | `deseq2_sensitivity/deseq2_not_run.txt`: honest not-run rationale |
| 05 | `05_export_tables.py` | `02_DEG/**/all_genes.xlsx`, `sig.xlsx` |
| 10 | `10_validate_deg.py` | `review/10_validate_deg.txt`: required columns/IDs and threshold subset |
| 06 | `06_annotation_review.py` | `review/annotation_review.csv`: annotation provenance/coverage |
| 07 | `07_ora_eggnog.py` | `03go_kegg/<comp>/go.csv,xlsx`, `kegg.csv,xlsx`; empty tables keep headers |
| 11 | `11_validate_ora.py` | `review/11_validate_ora.txt`: schema and adjusted probabilities |
| 08 | `08_legacy_compare.py` | `review/legacy.csv`: legacy inventory or explicit absence |
| 09 | `09_gsea_clusterProfiler.R` | `07gsea/<comp>/gsea_go.csv,rds`, `gsea_kegg.csv,rds`; no figures yet |
| 12 | `12_validate_gsea.py` | `review/12_validate_gsea.txt`: table schema and RDS pairing |
| 16go | `16_plot_go.py` | GO count bars by ontology; descriptive count ranking; empty-note when no terms |
| 16kegg | `16_plot_kegg.py` | KEGG bubble plot using unmodified BH `padj`, consistent size legend |
| 16volcano | `16_plot_volcano_ma.py` | `04volcano/<comp>/volcano.png`, `ma.png`, external legend |
| 16gsea | `16_plot_figures.R` | GSEA PNG/PDF only from approved `gsea_*.rds`; no recomputation |
| 13 | `13_validate_figures.py` | `review/13_validate_figures.txt`: non-empty PNG/PDF and empty-result notes |
| 14 | `14_write_review_summary.py` | `review/review_summary.md,csv`: prior human decisions and limitations |
| 15 | `15_finalize_delivery.py` | `review/15_finalize_delivery.txt`: pre-release inventory |

The exact worker order is also `scripts/review_gate.py::STEPS`; do not reorder stages ad hoc. Each worker is guarded by `RNA_REVIEW_STEP` and the `.review-run` sentinel.

## Human review protocol and what to inspect

At every stop show the human: (1) the proposed input/parameter and why it is appropriate, (2) the compact output summary and file paths, (3) warnings/empty results, and (4) what decision is requested. Only then may the human run `approve`/`reject`. A completed script is not approval.

Required attention points:

- **Input/grouping**: identifiers, sample-to-group mapping, one library per group, ordered comparison pairs, direction, BCV, excluded samples, annotation source.
- **DEG**: filtering counts, up/down candidates, representative rows, no replacement of empty significant sets by top genes. The edgeR exact-test p-values are exploratory when there is no replication.
- **ORA**: selected genes from `sig.csv`; background = genes in `all_genes.csv` with a domain mapping; min term size 10; BH correction; show first rows and selected/background counts. A short/empty table is retained as an empty header-stable table.
- **GSEA**: ranked metric, version/organism mapping, seed 20261221, `minGSSize=10`, `maxGSSize=500`, BH; display filter `pvalue<0.05`, `p.adjust<0.05`, `|NES|>1`. Review tables/RDS before any figure is drawn.
- **Figures**: inspect every panel at final size for clipped labels, overlaps, legend placement, font, axis direction, empty-result handling and statistical labels. GSEA legends belong below panels; volcano/MA legends must not cover points; KEGG colour is BH-adjusted p, not an unadjusted/capped p-value.
- **Release**: verify the complete inventory, review history, limitations and README before `release`; never delete/replace an earlier delivery without a separate approval.

## Methods and evidence notes

- edgeR's overdispersed Poisson model is designed for replicated counts; with one library per group a fixed BCV prior is required and results are exploratory. Do not use ordinary DESeq2 dispersion estimates as an independent primary result. The optional branch here only records a not-run rationale; run a separately approved replicated analysis when needed.
- ORA uses a hypergeometric survival test with a domain-specific annotated background and BH correction. Inappropriate background lists and omitted multiple-testing correction are common errors in published enrichment analyses (Wijesooriya et al., 2022).
- GSEA uses all ranked genes and weighted enrichment (`p=1`); thresholding a ranked list before GSEA discards information (Subramanian et al., 2005).
- `core_enrichment`, NES, FDR and leading-edge genes are reported as associations, not causal mechanisms. Replication remains the principal limitation.

See [references/literature.md](references/literature.md), [references/human-review-checklist.md](references/human-review-checklist.md), [references/decision-guide.md](references/decision-guide.md), [references/database-access.md](references/database-access.md), [references/output-schema.md](references/output-schema.md), and [references/plotting.md](references/plotting.md).
