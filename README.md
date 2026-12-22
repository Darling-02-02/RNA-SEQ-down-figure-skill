# Transcriptome downstream analysis skill

A staged, human-reviewed workflow for unreplicated bulk RNA-seq: fixed-BCV edgeR, annotation-gated eggNOG GO/KEGG ORA, R/clusterProfiler GSEA and reproducible figures.

**One invocation runs one step and stops at `pending`.** Continue only after a human runs the interactive `approve` command with the displayed challenge. Do not approve from an agent, script, CI job or synthetic fixture. Every reviewed output is hash-bound; changing inputs, code or earlier outputs invalidates the run.

## Quick start

Run these commands in the analysis project root (where `counts_matrix_for_edgeR.tsv` lives). In a released project, use `python 00script/workflow.py` instead of `python workflow.py`.

```powershell
python workflow.py init --bcv 0.4
python workflow.py run 01
# inspect analysis-review/results/review/01.log and the listed outputs
python workflow.py approve 01 --reviewer "Your Name" --comment "Review rationale"
python workflow.py run 02
# ... repeat run -> inspect -> approve for every step in order
python workflow.py run 15
python workflow.py approve 15 --reviewer "Your Name" --comment "Delivery checked"
python workflow.py release
```

The complete ordered stage table, required input files, review criteria and method notes are in `SKILL.md`. `workflow.py status` shows the current pending step and history. `reject` stops the run; start a fresh project instead of editing reviewed outputs.

Required inputs are `counts_matrix_for_edgeR.tsv`, `sample_groups.tsv`, `comparisons.tsv`, `eggnog/query.emapper.annotations`, `annotation_source.txt`, and an optional `legacy/` folder. `comparisons.tsv` lists approved pairs and direction (`group_1_vs_group_2`; positive log2FC means `group_1` higher); pairs are never guessed. One library per group is enforced for this workflow.

## Workers and guards

Numbered scripts implement the stages but refuse direct invocation without the active workflow sentinel. GSEA is split: step 09 computes and writes `gsea_*.csv` plus `gsea_*.rds`; step 16gsea draws figures from those reviewed RDS objects without re-running enrichment. `human_review.yaml` is managed by `workflow.py` and must not be hand-edited.

## Figure and annotation policy

- Use the bundled GO/KEGG label lookup files in `scripts/` only for labels; never replace approved annotation with unapproved live data.
- PNG is 300 dpi; PDF uses Cairo and an available Arial/sans-serif fallback on Linux.
- GO bars are descriptive counts; KEGG bubbles use unmodified BH `padj` with a consistent size legend. External volcano/MA legends keep plots clear; GSEA legends sit below panels.
- Empty ORA/GSEA results keep stable headers and explicit `.empty.txt` notes; no fabricated points or top-gene substitution.

## Tests and evidence

`tests/synthetic.py` creates a **non-biological synthetic fixture** and checks the workflow in a cloud job. It marks fixture approvals as ``CI synthetic fixture (not human)``; these are not sign-off and must never be mixed into a biological delivery. The workflow rejects approvals in CI and non-interactive sessions. Method references and intended limitations are in `references/literature.md`.

## Method references

Robinson et al. (2010), edgeR, *Bioinformatics*; Subramanian et al. (2005), GSEA, *PNAS*; Wu et al. (2021), clusterProfiler 4.0, *The Innovation*; Wijesooriya et al. (2022), enrichment reporting standards, *PLOS Computational Biology*; Schurch et al. (2016), RNA-seq replicate guidance, *RNA*. DOIs and scope notes are in `references/literature.md`.
