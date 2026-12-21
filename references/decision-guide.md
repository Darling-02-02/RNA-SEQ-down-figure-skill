# Decision guide

## No biological replicates

One library per group does not provide information to estimate biological dispersion. Use edgeR with a documented fixed BCV as an exploratory ranking and candidate workflow. The BCV is a prior, not an estimate from the data.

## edgeR versus DESeq2

edgeR supports a fixed-dispersion exact test workflow for this design. DESeq2 is designed to estimate dispersion from replicated data. A normal DESeq2 run with one sample per group should not be reported as an independent inferential result. If a fixed-dispersion sensitivity analysis is scientifically justified, document the supplied prior and keep it separate from the edgeR primary result.

## ORA background

The ORA universe is domain-specific. For GO, use count-matrix genes that have a GO mapping. For KEGG, use count-matrix genes that have a KEGG mapping. Do not use all annotation genes as the universe when many are absent from the count matrix.

## GSEA interpretation

GSEA uses all ranked genes. Positive NES means the term is concentrated toward the positive end of the ranking statistic, and negative NES means concentration toward the negative end. The comparison direction must be read from the declared log2FC definition.
