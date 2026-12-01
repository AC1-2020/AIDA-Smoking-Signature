# AIDA-Smoking-Signature
Mapping smoking associated transcriptomic changes in 588 PBMCs across asians



## Non-Zero Module Scoring & Donor-Level Regression (`Annotation_Level1`)

`Run_AIDA_L1_NonZero_Module_Regression_and_Plots.R` evaluates transcriptional module activity across major PBMC lineages (`Annotation_Level1`) in the Asian Immune Diversity Atlas (AIDA v2, $N = 588$ Asian donors):

1. Cohort & Cluster QC: Excludes non-Asian controls, missing smoking records, technical/doublet clusters (`flagged_`, `_unknown`, `Platelet`, `CD34_HSPC`), and donors with $<800$ total PBMCs or $<70$ cells in a given lineage.
2. Non-Zero Cell Detection: Computes module scores (`Seurat::AddModuleScore`, `ctrl = 30`) on the `RNA` assay and isolates cells with $>0$ normalized expression in $\ge 1$ gene per module to prevent single-cell zero-inflation from collapsing score distributions.
3. Donor-Level 3-Way Regression: Averages non-zero cell scores per donor (`DCP_ID`) and fits multivariable linear models (`Mean_Score ~ past_present + Age + Sex + Ethnicity + Batch`) across Current vs. Never, Former vs. Never, and Current vs. Former contrasts with Benjamini–Hochberg FDR correction.
4. outputs: Generates sparsity/scale metrics (`Table1`), regression statistics (`Table2`), non-zero violin/boxplots, 3-way forest plots, and zero-masked split UMAPs.
