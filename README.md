# Transcriptome downstream analysis skill

This skill provides a human-reviewed workflow for unreplicated bulk RNA-seq downstream analysis. It includes fixed-BCV edgeR differential analysis, annotation-gated eggNOG GO/KEGG ORA, R/clusterProfiler GSEA, and reproducible PNG/PDF figures. The optional DESeq2 branch is not implemented; it only writes an explicit not-run record.

Every major stage requires a human review gate. Annotation must be approved before ORA, GSEA, pathway plots, or biological interpretation. Live database lookups may use approved E-utilities or connected MCP tools when available, with provenance recorded.

The main instructions are in `SKILL.md`.

## Required design files

`sample_groups.tsv` has columns `sample` and `group`, one library per group for this workflow.

`comparisons.tsv` lists the human-approved pairs with columns `group_1` and `group_2` (`control_group` and `experiment_group` are also accepted). Output names are `group_1_vs_group_2`; positive `log2FoldChange` means `group_1` is higher. The edgeR script never guesses comparison pairs.

## Script order

`01` input review, `02` sample grouping review, `03` edgeR, `04` optional DESeq2 not-run record, `05` table export, `06` annotation review, `07` eggNOG ORA, `08` legacy comparison, `09` R GSEA wrapper, `10-13` validation, `14` review summary after all stages are approved, `15` final delivery check, and `16` plotting entry points.

## Direct calls

Run every command with the analysis project root as the current working directory. The Python scripts locate `02*`, `03go_kegg*`, and `04*` under the current directory, not under the installed skill folder. Each numbered script can be called independently after its human review gate. The exact command examples are in `SKILL.md`.

Every stage must be preceded by `00_require_review.py`; no stage is run before its human approval gate is marked `approved`. `14_write_review_summary.py` refuses to write a summary while any stage is pending or rejected.

## Bundled annotation labels

`scripts/GO_basic_Description.txt` and `scripts/kegg_pathway_description.tsv` are the default label lookup files used by ORA and GSEA plotting. Replace them only after recording the approved annotation release.
