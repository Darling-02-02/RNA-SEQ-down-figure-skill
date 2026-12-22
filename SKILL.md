---
name: transcriptome-downstream-analysis
description: Human-reviewed transcriptome downstream analysis for unreplicated RNA-seq, including edgeR, annotation-gated eggNOG enrichment, R GSEA, and reproducible figures.
metadata:
  short-description: Human-reviewed unreplicated RNA-seq workflow
---

# Human-reviewed unreplicated RNA-seq workflow

Use this skill for transcriptome downstream analysis of bulk RNA-seq count matrices, especially designs with no biological replicates. The workflow is reproducible, but it does not run through a consequential decision without a human review gate. The agent must show the proposed choice, the input table, and the expected effect before continuing. A user approval is required at every gate.

The primary differential analysis is edgeR with a declared fixed BCV. Results are exploratory because one library per group cannot estimate biological dispersion.

## Script order

Run `scripts/00_require_review.py human_review.yaml <stage>` before every numbered stage. A stage script must not be called when the gate is pending or rejected. Run the numbered stages in order. `01` reviews the count matrix, `02` reviews sample groups, `03` runs edgeR, `04` records why the unimplemented DESeq2 branch was not run, `05` exports tables, `06` reviews annotation, `07` runs eggNOG ORA, `08` compares branches, `09` runs the R GSEA wrapper, `10-15` validate and finalize outputs, and `16` is the unified plotting entry point.

## Direct script calls

Run all commands from the analysis project root (the directory containing the count matrix and stage outputs). Below, `scripts/...` means the `scripts/` directory inside this skill; substitute its full path if the skill is installed elsewhere. Stage scripts read and write relative to the current project root. After the corresponding human review gate is approved, the scripts can be called directly:

```powershell
python scripts/00_require_review.py human_review.yaml input
python scripts/01_input_review.py counts_matrix_for_edgeR.tsv review
python scripts/00_require_review.py human_review.yaml grouping
python scripts/02_sample_group_review.py sample_groups.tsv review
python scripts/00_require_review.py human_review.yaml differential_method
Rscript scripts/03_edgeR_unreplicated.R counts_matrix_for_edgeR.tsv sample_groups.tsv comparisons.tsv 02_DEG 0.4
Rscript scripts/04_optional_deseq2.R counts_matrix_for_edgeR.tsv sample_groups.tsv deseq2_sensitivity
python scripts/00_require_review.py human_review.yaml deg_results
python scripts/05_export_tables.py 02_DEG
python scripts/06_annotation_review.py eggnog/query.emapper.annotations review/annotation_review.csv
python scripts/00_require_review.py human_review.yaml annotation_ora
python scripts/07_ora_eggnog.py
python scripts/10_validate_deg.py 02_DEG
python scripts/11_validate_ora.py 03go_kegg
python scripts/12_validate_gsea.py 07gsea
python scripts/13_validate_figures.py 07gsea
python scripts/00_require_review.py human_review.yaml gsea
Rscript scripts/09_gsea_clusterProfiler.R <ascii_stage_root> <annotation_file>
# 09 source()s 16_plot_figures.R; do not run both for the same output.
python scripts/00_require_review.py human_review.yaml plots
python scripts/16_plot_go.py
python scripts/16_plot_kegg.py
python scripts/16_plot_volcano_ma.py
python scripts/00_require_review.py human_review.yaml final_delivery
python scripts/14_write_review_summary.py human_review.yaml "<reviewer>" review_summary.txt
python scripts/15_finalize_delivery.py .
```

The R GSEA scripts expect an ASCII staging root containing `diff/`, the description files, and `eggnog/query.emapper.annotations`, as documented in the project README. The skill agent chooses the exact paths after the input and annotation review gates.

## Review protocol

Create a `human_review.yaml` file in the project output root. Each stage has a status of `pending`, `approved`, or `rejected`. Do not continue when the current stage is `pending` or `rejected`. Record the reviewer, timestamp, selected option, and a short comment.

At every gate:

1. show the proposed input, choices, and parameters
2. let the human choose or correct them
3. write the choice to `human_review.yaml`
4. wait for approval
5. run the stage
6. show a compact result summary and wait for review before the next stage

Never silently infer a grouping, comparison direction, annotation source, threshold, plot type, or file replacement decision.

## Gate 0: input selection

Human choices:

- count matrix file
- identifier column
- sample mapping file, automatic grouping, or manual grouping
- output root
- whether legacy folders and filenames must be mirrored

The preferred mapping file has columns `sample` and `group`. If automatic grouping is selected, show the inferred mapping and require correction or approval before any filtering or testing.

## Gate 1: sample grouping and comparisons

Show a table with sample name, selected group, and replicate count. The human must approve:

- group labels
- one-library-per-group status
- comparison pairs
- comparison direction and output names such as `groupA_vs_groupB`
- whether any sample is excluded

Write the approved pairs to `comparisons.tsv` with columns `group_1` and `group_2` (or `control_group` and `experiment_group`). The name is `group_1_vs_group_2` and a positive `log2FoldChange` means `group_1` is higher. `03_edgeR_unreplicated.R` runs only the listed pairs; never generate all pairwise combinations automatically. The comparison name must come from the approved table, never from a loop index.

## Gate 2: differential method and thresholds

The default primary choice is edgeR:

- TMM normalization
- `filterByExpr`
- fixed `BCV = 0.4` only if the project declares that prior
- dispersion `BCV^2`
- `exactTest`
- candidate rule `padj < 0.10` and `abs(log2FC) >= 1`
- finite signed ranking statistic from the exact-test p value

The human must approve BCV, filter, normalization, prior count, thresholds, and comparison direction before running `scripts/03_edgeR_unreplicated.R`.

Keep `all_genes.csv/.xlsx` and `sig.csv/.xlsx` for every comparison. Never replace an empty significant set with top-ranked genes.

## Gate 3: optional second R method

The earlier project discussion used DESeq2. Interpret DGC as DESeq2 only after the human confirms that interpretation.

Human choices:

- edgeR only
- edgeR plus a separately approved DESeq2 sensitivity analysis
- a different named R package, with its exact package name supplied

This skill does not implement a DESeq2 sensitivity analysis. `scripts/04_optional_deseq2.R` always writes an explicit `deseq2_not_run.txt`; with one library per group it records the missing replicates, and otherwise it records that a separately approved DESeq2 analysis is required. With one library per group, ordinary `DESeq()` dispersion estimation is not a valid independent primary result. If the user meant DGCA, classify it as differential correlation analysis and do not use it as a DEG method.

## Gate 4: DEG result review

After edgeR completes, show:

- number of genes retained by filtering
- up/down candidate counts
- a representative all-gene table
- the comparison manifest
- any warnings or empty results

The human must approve the DEG tables before enrichment or GSEA starts. Do not modify approved DEG tables during plotting.

## Database access and annotation gate

If a database is needed, use the project-approved annotation file first. When a live lookup is required, an available E-utilities endpoint or connected MCP may be used. The agent must record the database name, endpoint or MCP tool, query parameters, access date, and release or version in `database_provenance.yaml`. Do not silently mix live results with an older annotation file.

Annotation is a hard dependency for downstream interpretation. The workflow must stop after the annotation stage until the human reviews the mapping rate, identifier conversion, duplicate handling, missing-term rate, database source, and provenance record. ORA, GSEA, pathway plots, and biological interpretation cannot start with incomplete or unreviewed annotation.

## Gate 5: eggNOG GO/KEGG ORA

Human choices:

- exact `query.emapper.annotations` file
- GO and KEGG description files used only for labels
- background definition
- selected-gene definition
- minimum background term size
- multiple-testing method

Default ORA uses a hypergeometric survival test, BH correction, selected genes from `sig.csv`, and domain-specific background genes from `all_genes.csv` that have a mapping. Write `go.csv/.xlsx` and `kegg.csv/.xlsx`. Preserve older tables under explicit `*_previous` names. The label lookup files are bundled as `scripts/GO_basic_Description.txt` and `scripts/kegg_pathway_description.tsv`; supply different approved files if the annotation release requires them.

Show the selected/background counts and the first rows of each table. The human must approve the ORA tables before plotting them.

## Gate 6: R GSEA

Human choices:

- ranking column, default `stat`
- term-to-gene and term-to-name source
- seed
- `minGSSize` and `maxGSSize`
- display thresholds
- whether to show GO, KEGG, or both

Run `clusterProfiler::GSEA` and `enrichplot::gseaplot2` in R. The default display filter is `pvalue < 0.05`, `p.adjust < 0.05`, and `abs(NES) > 1`. This is separate from the DEG rule.

Show the number of tested gene sets, top NES values, and a preview of the result tables. The human must approve GSEA tables before figures are accepted.

## Gate 7: step-16 plotting choices

All reusable plotting code belongs to step 16. Human choices:

- figure types to generate
- PNG/PDF output types
- width, height, and DPI
- font family, default Arial
- label wrapping length
- pathway count per multi-pathway figure
- output filename convention

Use `scripts/16_plot_figures.R` for R GSEA figures. Preserve these project figure types unless the human explicitly selects an additional type:

- `GSEA_up_all_go`, `GSEA_down_all_go`
- `GSEA_up_all_kegg`, `GSEA_down_all_kegg`
- `GSEA_up_1_*`
- `gsearank_*_top3`
- `ridgeplot_*`

Use PNG at 300 dpi and Cairo PDF. Keep legends below multi-pathway running-score panels, do not put p-value tables over curves, and wrap long labels. The existing Python scripts may be used for ORA and volcano/MA plots when the approved project format requires them. They must read result tables and never recalculate differential statistics.

Show representative rendered images and require a human visual review for label overlap, legend placement, font, axis names, and plot type before final delivery.

## Gate 8: final delivery review

Verify the approved output root contains:

```text
00script/
counts_matrix_for_edgeR.tsv              (or 01_expression/*.tsv)
02_DEG/<groupA_vs_groupB>/all_genes.csv sig.csv (plus xlsx)
02_DEG/comparison_manifest.csv
02_DEG/parameters.txt
03go_kegg/<groupA_vs_groupB>/go.csv kegg.csv (plus xlsx and *_ref_go.png/*_ref_kegg.png)
04volcano/<groupA_vs_groupB>/volcano.png ma.png
07gsea/<groupA_vs_groupB>/gsea_go.csv gsea_kegg.csv figures
eggnog/query.emapper.annotations
human_review.yaml
README.md
```

Check that every expected comparison has a table or an explicit empty-result note, all PNG/PDF files are non-empty, and the final review file records the human signoff. Never delete or replace an earlier branch without a separate human approval.

Read [references/human-review-checklist.md](references/human-review-checklist.md), [references/database-access.md](references/database-access.md), [references/decision-guide.md](references/decision-guide.md), and [references/output-schema.md](references/output-schema.md) when making stage decisions.
