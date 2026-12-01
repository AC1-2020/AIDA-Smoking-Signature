# AIDA-Smoking-Signature
Mapping smoking associated transcriptomic changes in 588 PBMCs across asians

## Cohort Reconciliation & Demographic Summary (`Supplementary Table 1`)

`Run_Donor_Matrix.R` audits participant attrition from the raw AIDA v2 donor metadata and generates the stratified demographic summary matrix:

1. **Cohort Attrition Audit:** Deduplicates raw metadata records ($669 \rightarrow 625$ unique `DCP_ID` donors), removes non-Asian European/Caucasian reference controls ($n = 6 \rightarrow 619$), and excludes donors lacking valid smoking classifications ($n = 31 \rightarrow 588$ Asian donors).
2. **Stratified Age & Sex Summary:** Computes donor counts, smoking-tier age distributions ($\text{Mean} \pm \text{SD}$ for Current, Former, and Never smokers), overall age, and sex ratios (`% Male`) across all 7 national/ethnic populations (India, Japan, Singapore Chinese, Singapore Indian, Singapore Malay, South Korea, and Thailand).
3. **Subcohort Structure:** Explicitly documents the Thai cohort ($n = 59$: $0$ Current, $2$ Former, $57$ Never smokers), clarifying why smoking-interaction models operate across the 5 populations with active smokers ($n = 82$ Current smokers total).



## Smoking $\times$ Ethnicity Interaction & Type-III ANCOVA (`Annotation_Level3`)

`Run_Smoking_Ethnicity_Interaction_ANCOVA.R` tests whether smoking-associated shifts in immune cell proportions vary across Asian ethnicities using a tiered Type-III ANCOVA framework ($N = 588$ Asian donors)[cite: 7]:

1. **Zero-Completed Proportion Matrix:** Excludes non-Asian controls and technical clusters (`flagged_`, `_unknown`, `Platelet`, `CD34_HSPC`), enforces $\ge 800$ clean cells per donor, and completes all `Donor × CellType` pairs (`tidyr::complete`) prior to $\log_{10}(\text{Proportion} + 10^{-6})$ transformation[cite: 7].
2. **Tiered Type-III ANCOVA (`car::Anova`):** Uses sum-to-zero contrasts (`contr.sum`) to evaluate `Log10Prop ~ Age + Sex + past_present * Ethnicity` when all `Smoking × Ethnicity` cells have $\ge 2$ donors, automatically falling back to an additive model (`Log10Prop ~ Age + Sex + Ethnicity + past_present`) when sparse strata (such as the Thai subcohort with $0$ Current smokers) preclude interaction estimation[cite: 9].
3. **Outputs:** Exports `Interaction_ANCOVA_Results/Smoking_Ethnicity_Interaction_Analysis_ANCOVA.csv` with Type-III $F$-test $P$-values and Benjamini–Hochberg FDR values for the interaction term and main effects.




## Non-Zero Module Scoring & Donor-Level Regression (`Annotation_Level1`)

`Run_AIDA_L1_NonZero_Module_Regression_and_Plots.R` evaluates transcriptional module activity across major PBMC lineages (`Annotation_Level1`) in the Asian Immune Diversity Atlas (AIDA v2, $N = 588$ Asian donors):

1. Cohort & Cluster QC: Excludes non-Asian controls, missing smoking records, technical/doublet clusters (`flagged_`, `_unknown`, `Platelet`, `CD34_HSPC`), and donors with $<800$ total PBMCs or $<70$ cells in a given lineage.
2. Non-Zero Cell Detection: Computes module scores (`Seurat::AddModuleScore`, `ctrl = 30`) on the `RNA` assay and isolates cells with $>0$ normalized expression in $\ge 1$ gene per module to prevent single-cell zero-inflation from collapsing score distributions.
3. Donor-Level 3-Way Regression: Averages non-zero cell scores per donor (`DCP_ID`) and fits multivariable linear models (`Mean_Score ~ past_present + Age + Sex + Ethnicity + Batch`) across Current vs. Never, Former vs. Never, and Current vs. Former contrasts with Benjamini–Hochberg FDR correction.
4. outputs: Generates sparsity/scale metrics (`Table1`), regression statistics (`Table2`), non-zero violin/boxplots, 3-way forest plots, and zero-masked split UMAPs.



## Composition-Aware Differential Expression Sensitivity (`edgeR` CADE / CADE-ILR)

`Run_CADE_edgeR_Composition_Sensitivity.R` implements the reference-free **Composition-Aware Differential Expression (CADE)** framework (Huang et al., *BMC Bioinformatics* 2026) using `edgeR` Negative Binomial Quasi-Likelihood GLMs (`glmQLFit` / `glmQLFTest`) on donor-level pseudobulk UMI counts ($N = 588$ Asian donors):

1. **HCA-Curated Lineage Panels:** Computes softmax-normalized relative composition weights (**CADE-lite**) and orthonormal Helmert Isometric Log-Ratio balances (**CADE-ILR**) from 56 non-overlapping PBMC markers spanning 7 immune lineages (`CD8_Tcells`, `CD4_Tcells`, `NK_cells`, `B_cells`, `Monocytes`, `Dendritic`, `gdT_MAIT`).
2. **Paired `edgeR` QL-GLMs & CCI:** Compares unadjusted (`~ past_present + Age + Sex + Ethnicity + Batch`) versus composition-adjusted (`+ Top-4 Weights/ILR` and `+ BMI`) models using rank-safe QR pruning (`limma::nonEstimable`) for nested batch/ethnicity levels, quantifying shift via the **Composition Confounding Index (CCI)**.
3. **200-Iteration Marker-Dropout Bootstrap:** Randomly drops 20% of markers per lineage across 200 draws to verify stability (`Prob_Stable_0.2 >= 0.80`).
4. **Outputs:** Exports `Supplementary_Table_CADE_edgeR_Composition_Sensitivity.csv` and four vector PDFs (`Fig1_Master_3Panel`, `Fig2_Raw_vs_ILR_Quadrant`, `Fig3_Covariate_Robustness_Heatmap`, `Fig4_Lineage_Weights_QC`).



## Sub-Lineage Module Sparsity, Scale & 3-Way Standardized Effects (`Annotation_Level3` & `Annotation_Level4`)

`Address_Reviewer3_3WayContrasts_Sparsity_Scale_Effects.R` evaluates single-cell expression sparsity, score dispersion, and donor-level smoking effect sizes across fine-grained immune subsets (`Annotation_Level3` and `Annotation_Level4`, $N = 588$ Asian donors):

1. **Sub-Lineage Density Filtering:** Requires $\ge 70$ cells per donor within each evaluated subset and $\ge 5$ qualifying donors in each smoking tier (`Never`, `Former`, `Current`).
2. **Sparsity & Scale Metrics:** Computes per-subset detection rates (`% cells with >=1 module gene > 0` and `% cells with AddModuleScore > 0`) alongside single-cell scale/variance (`Min`, `Max`, `Mean`, `SD`, `Median`, `IQR`).
3. **Donor-Level 3-Way Regression:** Averages single-cell module scores per donor (`DCP_ID`) and fits covariate-adjusted OLS models (`Score ~ past_present + Age + Sex + Ethnicity + Batch`) across **Current vs. Never**, **Former vs. Never**, and **Current vs. Former**, reporting raw $\beta$ [95% CI], variance-standardized effect sizes ($\beta / \text{SD}_{\text{donor}}$), and contrast-stratified Benjamini–Hochberg FDR.
4. **Outputs:** Exports `Supplementary_Table_ModuleScore_3Way_Sparsity_Scale_Effects.csv` and dual-panel diagnostic PDFs (`Figure_Reviewer3_3Way_Sparsity_and_StdEffects_L3.pdf` and `_L4.pdf`).
