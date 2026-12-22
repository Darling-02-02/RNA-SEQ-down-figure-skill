# Output schema

All stage outputs are written under `analysis-review/results/` in the project
until `workflow.py release` copies the approved tree to
`analysis-review/delivery/`. `analysis-review/results/review/<step>.log` records
the worker output for that review stop.

## Input tables

`counts_matrix_for_edgeR.tsv` is tab-delimited with a `gene_id` first column and
integer counts for each sample. `sample_groups.tsv` has `sample` and `group`;
one library per group is enforced. `comparisons.tsv` has approved pairs in
`group_1`/`group_2` (or `control_group`/`experiment_group`).

## Differential tables (`02_DEG/<comparison>/`)

`all_genes.csv` columns: `gene_id`, `baseMean`, `log2FoldChange`, `lfcSE`,
`stat`, `pvalue`, `padj`, `logCPM`, `significance` (`up`/`down`/`normal`).
`sig.csv` is the subset with `padj < 0.10` and `abs(log2FoldChange) >= 1`; an
empty significant set stays empty. `comparison_manifest.csv` lists every
approved comparison, samples, filtering counts and thresholds. `05` creates
`all_genes.xlsx` and `sig.xlsx`.

## ORA tables (`03go_kegg/<comparison>/`)

`go.csv`/`kegg.csv` columns: `term_id`, `term_name`, `background_gene_count`,
`selected_gene_count`, `background_ratio`, `selected_ratio`, `pvalue`, `padj`,
`hit_genes`. Empty results retain these headers. `go.xlsx`/`kegg.xlsx` mirror
the CSV. Figures use `<comparison>_ref_go.png/.pdf` and
`<comparison>_ref_kegg.png/.pdf`; if no term can be drawn, the script writes
`<comparison>_ref_go.empty.txt` or `<comparison>_ref_kegg.empty.txt` instead.

## GSEA tables (`07gsea/<comparison>/`)

`gsea_go.csv`/`gsea_kegg.csv` contain `ID`, `Description`, `setSize`,
`enrichmentScore`, `NES`, `pvalue`, `p.adjust`, `qvalue`, `rank`,
`leading_edge`, and `core_enrichment`. Each has a matching `gsea_*.rds` object
(`NULL` for an untestable/empty set; the CSV then has zero data rows and the
stable header). Figures are produced only in step 16gsea from the RDS:
`GSEA_up_all_*`, `GSEA_down_all_*`, `GSEA_up_1_*`, `gsearank_*_top3`,
`ridgeplot_*` (PNG/PDF).

## Volcano/MA and audits

`04volcano/<comparison>/volcano.png` and `ma.png` use the approved DEG table;
volcano x is log2FC and y is `-log10(padj)`, with an external legend.
`review/*.txt/csv/md` are human-readable audit reports; they are not
replacements for the human review gate.
