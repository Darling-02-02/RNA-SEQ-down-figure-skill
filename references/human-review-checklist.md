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
