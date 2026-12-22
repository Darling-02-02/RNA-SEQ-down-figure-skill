# Human review checklist

Copy this template to the project output root as `human_review.yaml` and update it after each gate.

```yaml
project: ""
status: pending
reviewer: ""
last_reviewed_at: ""
stages:
  input:
    status: pending
    selected_option: ""
    comment: ""
  grouping:
    status: pending
    selected_option: ""
    comment: ""
  differential_method:
    status: pending
    selected_option: "edgeR"
    parameters: {}
    comment: ""
  deg_results:
    status: pending
    selected_option: ""
    comment: ""
  annotation_ora:
    status: pending
    selected_option: "eggNOG"
    parameters: {}
    comment: ""
  gsea:
    status: pending
    selected_option: "GO+KEGG"
    parameters: {}
    comment: ""
  plots:
    status: pending
    selected_option: "PNG+PDF"
    parameters: {}
    comment: ""
  final_delivery:
    status: pending
    selected_option: ""
    comment: ""
```

The agent must show the proposed values before changing a stage to `approved`. A completed script run is not a human approval.

## Input tables

`sample_groups.tsv` (one library per group for this workflow):

```text
sample	group
PO_0d	PO_0d
PO_3d	PO_3d
```

`comparisons.tsv` (the approved pairs, not all pairwise combinations):

```text
group_1	group_2
PO_0d	PO_3d
PO_0d	PO_6d
```

`03_edgeR_unreplicated.R` also accepts `control_group` and `experiment_group` as the two column names. It writes `group_1_vs_group_2`; positive `log2FoldChange` means `group_1` is higher.
