# Human review checklist

## State and commands

`workflow.py init` creates `human_review.yaml` (workflow state, not a hand-edited
template) and `analysis-review/results/`. Every `workflow.py run <step>` stops
with `status: pending` for that step. The next `run` is refused until a human
uses the interactive command:

```text
workflow.py approve <step> --reviewer "Name" --comment "reason"
```

The human must type the challenge printed by the command. `reject` stops the
run. Agents, CI jobs and test fixtures must never use `approve` on a biological
run. A completed script is not approval.

Every event in `human_review.yaml` records the step, reviewer, comment, UTC
timestamp, output hashes and digest. Editing an input, a previously reviewed
output, or the state invalidates later steps.

## Required inputs

```text
counts_matrix_for_edgeR.tsv       integer counts; first column gene_id
sample_groups.tsv                 sample, group (exactly one library per group here)
comparisons.tsv                   group_1, group_2 (or control_group, experiment_group)
eggnog/query.emapper.annotations  approved 22-column eggNOG annotation
annotation_source.txt             database/version/date/MCP or file provenance note
legacy/                           optional legacy files
```

`comparisons.tsv` is the approved pair list, never an automatic all-pairs
product. Output is `group_1_vs_group_2`; positive `log2FoldChange` means
`group_1` has higher expression.

## Per-step inspection

- **01 input**: dimensions, unique identifiers, sample columns, library sizes,
  missing/negative/non-integer counts.
- **02 grouping**: mapping table, one-library-per-group status, excluded
  samples, ordered comparison pairs and direction, BCV value.
- **03 edgeR**: methods/parameters, filtered gene counts, candidate counts,
  representative `all_genes.csv`/`sig.csv`, warnings and direction check.
- **04 optional branch**: confirm the DESeq2 not-run rationale; this skill does
  not produce DESeq2 inference.
- **05/10 export/validation**: xlsx files exist, `sig.csv` equals the threshold
  subset of `all_genes.csv`, required columns/IDs are valid.
- **06 annotation**: annotation source/provenance, mapping coverage, duplicate or
  missing identifiers. Do not start ORA/GSEA before this gate.
- **07 ORA**: annotated background definition, selected/background counts,
  minimum term size 10, BH correction, first rows and empty-result handling.
- **11 ORA validation**: header schema remains stable when a table is empty.
- **08 legacy comparison**: legacy inventory or explicit absence; never silently
  rewrite an earlier branch.
- **09 GSEA calculation**: ranking metric, term map, seed 20261221, min/max set
  size 10/500, number of tested gene sets, top NES/FDR and empty results.
- **12 GSEA validation**: table schema and matching `gsea_*.rds` objects.
- **16go / 16kegg / 16volcano / 16gsea**: view every PNG/PDF at final size.
  Check label clipping/overlap, legend placement, empty-result notes, axes,
  direction, unit labels, and that GSEA figures use the already approved RDS.
- **13 figures**: file inventory, non-empty PNG/PDF, no silent stale figures.
- **14 review summary**: prior decisions, warnings, limitations and unresolved
  questions; the agent may prepare the summary but not approve it.
- **15 delivery inventory**: all expected files for every comparison, then the
  human records the final approval before `workflow.py release`.

## Remaining scientific checks

- Is the result exploratory because there are no biological replicates?
- Are GO/KEGG assertions based on the approved eggNOG annotation and stated
  background, not on an unapproved live lookup?
- Are significant/empty results reported honestly, without top-gene substitution?
- Are `core_enrichment`, NES/FDR and pathway names described as associations
  rather than proven mechanisms?
