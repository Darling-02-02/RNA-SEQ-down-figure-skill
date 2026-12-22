# Decision guide

## No biological replicates

One library per group cannot estimate biological dispersion. Use edgeR with a
declared fixed BCV as an exploratory ranking and candidate workflow. The BCV is
a prior, not an estimate from the data. Report this limitation in every summary;
replication is required for inferential claims.

## edgeR versus DESeq2

edgeR's overdispersed Poisson model is designed for replicated counts
(Robinson et al., 2010). A normal DESeq2 run with one sample per group cannot
estimate dispersion and must not be reported as independent inferential
evidence. This skill's optional `04` branch only records why DESeq2 was not run.
Any replicated sensitivity analysis must be separately approved and kept apart
from the primary exploratory result.

## ORA background and multiple testing

Use a domain-specific annotated background: genes in the count matrix/`all_genes`
with a GO mapping for GO, and with a KEGG mapping for KEGG. Do not use every
annotated gene when many are absent from the matrix. Apply BH correction and
report the correction family; background/multiple-testing failures are common
in published enrichment analyses (Wijesooriya et al., 2022). Empty selected
sets are retained as header-stable empty tables.

## GSEA interpretation

GSEA uses all ranked genes and weighted enrichment (Subramanian et al., 2005);
do not threshold to DEGs first. Positive NES means concentration toward the
positive end of the ranking statistic; direction must be read from the declared
log2FC definition. Report NES, pvalue and adjusted p separately, and treat
`core_enrichment` as association/leading-edge evidence, not causal mechanism.

## Reporting references

Full citations and scope notes are in `references/literature.md`. No reference
validates a particular dataset; inspect input quality, annotation mapping and
sensitivity analyses separately.
