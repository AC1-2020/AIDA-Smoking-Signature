################################################################################
# PROJECT:     AIDA-Smoking-Signature (https://github.com/AC1-2020/AIDA-Smoking-Signature)
# SCRIPT:      Run_CADE_edgeR_Composition_Sensitivity.R
# REFERENCE:   Huang et al., BMC Bioinformatics (2026) — CADE / CADE-ILR Framework
# DESCRIPTION: Composition-aware differential expression (DE) sensitivity pipeline
#              implemented with edgeR Negative Binomial Quasi-Likelihood GLMs
#              (glmQLFit + glmQLFTest) on donor-level pseudobulk UMI counts from
#              the Asian Immune Diversity Atlas (AIDA v2, N = 588 Asian donors).
#
#              Workflow Steps:
#              1. Cohort QC & metadata sanitization (N = 588 Asian donors, >=800 cells).
#              2. Donor-level raw pseudobulk UMI aggregation & TMM log2-CPM matrix.
#              3. HCA/Azimuth-curated PBMC lineage marker panels (56 unique genes).
#              4. Paired Unadjusted vs. Composition-Adjusted edgeR QL-GLMs:
#                 - CADE-lite: Softmax-normalized relative lineage weights (top-k)
#                 - CADE-ILR:  Orthonormal Helmert Isometric Log-Ratio balances (top-k)
#                 - Extended covariate check (+ BMI)
#              5. 200-iteration marker-dropout bootstrap (20% random marker removal).
#              6. Export supplementary table & 4 Nature-grade vector PDF figures.
# INPUT:       Full AIDA v2 Seurat Object ("aida-v2-final-26.rds")
################################################################################

# ==============================================================================
# 0. LOAD REQUIRED PACKAGES & CONFIGURE OUTPUT DIRECTORY
# ==============================================================================
suppressPackageStartupMessages({
  library(Seurat)     # Single-cell object handling & raw UMI layer extraction
  library(Matrix)     # Sparse matrix multiplication for fast pseudobulk aggregation
  library(edgeR)      # TMM normalization & Negative Binomial QL-GLMs
  library(limma)      # QR-based rank deficiency pruning (limma::nonEstimable)
  library(dplyr)      # Data manipulation and table joins
  library(tidyr)      # Data reshaping for multi-model heatmaps and violin plots
  library(ggplot2)    # Publication-grade plotting
  library(ggrepel)    # Non-overlapping gene text annotations
  library(patchwork)  # Multi-panel figure composition
})

set.seed(42)

# Create structured output directory for tables and vector PDFs
out_dir <- "CADE_edgeR_Sensitivity_Results"
dir.create(out_dir, showWarnings = FALSE)
dir.create(file.path(out_dir, "Figures"), showWarnings = FALSE)

# ==============================================================================
# 1. LOAD SEURAT OBJECT & APPLY COHORT QC (N = 588 ASIAN DONORS)
# ==============================================================================
cat("1. Loading AIDA Seurat object and applying donor-level QC...\n")
AIDA <- readRDS("aida-v2-final-26.rds")
DefaultAssay(AIDA) <- "RNA"

meta <- AIDA@meta.data
meta$barcode_name <- rownames(meta)

# Clean demographic, clinical, and technical metadata fields
meta <- meta %>%
  dplyr::mutate(
    Age          = as.numeric(Age),
    BMI          = as.numeric(BMI),
    per_day      = as.numeric(per_day),
    duration_yr  = as.numeric(duration_yr),
    Sex          = trimws(as.character(Sex)),
    Ethnicity    = trimws(as.character(Ethnicity)),
    Batch        = trimws(as.character(Batch)),
    past_present = trimws(as.character(past_present))
  )

# Step 1A: Exclude non-Asian controls & retain valid 3-tier smoking statuses
valid_smoking <- c("Never", "Former", "Current")
meta <- meta %>%
  dplyr::filter(!Ethnicity %in% c("European", "Caucasian")) %>%
  dplyr::filter(past_present %in% valid_smoking)

# Step 1B: Enforce minimum sequencing depth of >= 800 total cells per donor
donor_totals <- meta %>%
  dplyr::group_by(DCP_ID) %>%
  dplyr::summarise(total_cells = dplyr::n(), .groups = "drop") %>%
  dplyr::filter(total_cells >= 800)

meta_clean <- meta %>%
  dplyr::filter(DCP_ID %in% donor_totals$DCP_ID)

# Construct one-row-per-donor metadata table with "Never" as reference level
donor_meta <- meta_clean %>%
  dplyr::select(DCP_ID, Country, Ethnicity, Age, Sex, BMI, Batch,
                past_present, per_day, duration_yr) %>%
  dplyr::distinct(DCP_ID, .keep_all = TRUE) %>%
  dplyr::left_join(donor_totals, by = "DCP_ID") %>%
  dplyr::mutate(
    past_present = factor(past_present, levels = c("Never", "Former", "Current")),
    Sex          = factor(Sex),
    Ethnicity    = droplevels(factor(Ethnicity)),
    Batch        = droplevels(factor(Batch))
  )

rownames(donor_meta) <- donor_meta$DCP_ID
cat(sprintf("Retained %d complete donors for pseudobulk edgeR CADE modeling.\n", nrow(donor_meta)))

# ==============================================================================
# 2. GENERATE DONOR-LEVEL PSEUDOBULK RAW COUNT MATRIX & LOG2-CPM MATRIX
# ==============================================================================
cat("2. Aggregating donor-level raw pseudobulk counts...\n")

# Extract raw UMI counts (Seurat v5 layer syntax) for QC-passed cells
cells_keep <- meta_clean$barcode_name
counts_raw <- GetAssayData(AIDA, assay = "RNA", layer = "counts")[, cells_keep]

# Aggregate raw UMI counts per donor (DCP_ID) via sparse indicator matrix product
donor_factor <- factor(meta_clean$DCP_ID, levels = donor_meta$DCP_ID)
design_agg   <- Matrix::sparse.model.matrix(~ 0 + donor_factor)
colnames(design_agg) <- levels(donor_factor)

pb_counts <- as.matrix(counts_raw %*% design_agg)

# Release the full single-cell Seurat object and raw count matrix to conserve RAM
rm(AIDA, counts_raw, meta, meta_clean, design_agg)
gc()

# Filter lowly expressed genes (>= 10 UMI counts in at least 10% of donors)
keep_genes <- rowSums(pb_counts >= 10) >= (0.10 * ncol(pb_counts))
pb_counts  <- pb_counts[keep_genes, ]

# Library-size normalized log2-CPM matrix (used strictly for marker weight estimation)
dge_norm <- edgeR::DGEList(counts = pb_counts)
dge_norm <- edgeR::calcNormFactors(dge_norm, method = "TMM")
expr_cpm <- edgeR::cpm(dge_norm, log = TRUE, prior.count = 1)

cat(sprintf("Pseudobulk count matrix ready: %d genes x %d donors.\n", nrow(pb_counts), ncol(pb_counts)))

# ==============================================================================
# 3. DEFINE HCA / AZIMUTH-ALIGNED PBMC LINEAGE MARKER PANELS (8 GENES / LINEAGE)
#    Cross-checked against Hao et al. (Cell 2021) Human Cell Atlas PBMC reference
#    with zero shared markers across panels (CADE Specificity Assumption A2)
# ==============================================================================
lineage_markers <- list(
  CD8_Tcells = c("CD8A", "CD8B", "CD3D", "CD3G", "LINC02446", "NELL2", "CD27", "GZMK"),
  CD4_Tcells = c("CD4", "IL7R", "TCF7", "LEF1", "MAL", "CCR7", "LTB", "TRAC"),
  NK_cells   = c("NCAM1", "NCR1", "KLRD1", "KLRF1", "KLRC1", "SPON2", "FGFBP2", "GNLY"),
  B_cells    = c("MS4A1", "CD79A", "CD79B", "CD19", "BANK1", "TCL1A", "IGHM", "IGHD"),
  Monocytes  = c("CD14", "LYZ", "S100A8", "S100A9", "FCN1", "VCAN", "FCGR3A", "MS4A7"),
  Dendritic  = c("FCER1A", "CD1C", "CLEC10A", "IL3RA", "LILRA4", "PLD4", "SERPINF1", "TCF4"),
  gdT_MAIT   = c("TRDV2", "TRGV9", "TRDC", "KLRB1", "SLC4A10", "ZBTB16", "IL18R1", "CXCR6")
)

# Intersect marker lists with genes passing expression filtering
lineage_markers <- lapply(lineage_markers, function(g) intersect(g, rownames(expr_cpm)))
cat("HCA-curated markers retained per lineage:\n")
print(sapply(lineage_markers, length))

# ==============================================================================
# 4. CORE CADE FUNCTIONS: WEIGHTS, ILR BASIS, & PAIRED EDGER GLM-QL TESTING
# ==============================================================================
#' Step 4A: Compute CADE-lite softmax-normalized relative lineage weights
#' Averages log2-CPM expression across lineage markers per donor and applies a
#' numerically stabilized softmax transformation so weights sum to 1 (simplex).
compute_cade_weights <- function(expr, marker_list) {
  raw_scores <- sapply(marker_list, function(genes) {
    if (length(genes) == 1) return(expr[genes, ])
    colMeans(expr[genes, , drop = FALSE], na.rm = TRUE)
  })
  exp_scores <- exp(sweep(raw_scores, 1, apply(raw_scores, 1, max), "-"))
  weights    <- sweep(exp_scores, 1, rowSums(exp_scores), "/")
  return(weights)
}

#' Step 4B: Isometric Log-Ratio (ILR) transformation using orthonormal Helmert basis
#' Maps D-part closed simplex weights into (D - 1) unconstrained Euclidean coordinates
#' to eliminate sum-to-one collinearity prior to GLM regression.
compute_ilr_coords <- function(weights) {
  w <- pmax(weights, 1e-12)
  w <- sweep(w, 1, rowSums(w), "/")
  D <- ncol(w)
  log_w <- log(w)
  
  H <- matrix(0, nrow = D, ncol = D - 1)
  for (j in 1:(D - 1)) {
    H[1:j, j]   <- 1 / sqrt(j * (j + 1))
    H[j + 1, j] <- -j / sqrt(j * (j + 1))
  }
  ilr_mat <- log_w %*% H
  colnames(ilr_mat) <- paste0("ILR", seq_len(D - 1))
  rownames(ilr_mat) <- rownames(weights)
  return(ilr_mat)
}

#' Step 4C: Run Paired Unadjusted vs. Composition-Adjusted edgeR QL-GLMs & Compute CCI
#' Fits two paired Negative Binomial Quasi-Likelihood GLMs on the exact same
#' donor subset and computes the Composition Confounding Index (CCI):
#'   CCI_g = clamp_0_1( |logFC_unadj - logFC_adj| / |logFC_unadj| )
run_cade_edger_paired <- function(counts_mat, meta_df, covar_vars, comp_mat,
                                  top_k = 4, contrast_level = "Current", tau = 0.1) {
  # Select top-k most variable composition covariates (weights or ILR balances)
  vars_order    <- order(apply(comp_mat, 2, var), decreasing = TRUE)
  selected_cols <- colnames(comp_mat)[vars_order[seq_len(min(top_k, ncol(comp_mat)))]]
  
  df_design <- cbind(meta_df, as.data.frame(comp_mat[, selected_cols, drop = FALSE]))
  
  # Retain complete cases across covariates and selected composition variables
  all_vars   <- c("past_present", covar_vars, selected_cols)
  keep_idx   <- complete.cases(df_design[, all_vars])
  df_sub     <- droplevels(df_design[keep_idx, ])
  counts_sub <- counts_mat[, rownames(df_sub), drop = FALSE]
  
  # Construct paired formulas (Unadjusted vs. Composition-Adjusted)
  fml_unadj <- as.formula(paste("~ past_present",
                                if (length(covar_vars) > 0) paste("+", paste(covar_vars, collapse = " + ")) else ""))
  fml_adj   <- as.formula(paste("~ past_present",
                                if (length(covar_vars) > 0) paste("+", paste(covar_vars, collapse = " + ")) else "",
                                "+", paste(selected_cols, collapse = " + ")))
  
  des_unadj <- model.matrix(fml_unadj, data = df_sub)
  des_adj   <- model.matrix(fml_adj,   data = df_sub)
  
  # Prune linearly dependent Batch columns (nested within Ethnicity in AIDA)
  # to guarantee full-rank design matrices for edgeR::glmQLFit
  ne_unadj <- limma::nonEstimable(des_unadj)
  if (!is.null(ne_unadj)) {
    des_unadj <- des_unadj[, !colnames(des_unadj) %in% ne_unadj, drop = FALSE]
  }
  ne_adj <- limma::nonEstimable(des_adj)
  if (!is.null(ne_adj)) {
    des_adj <- des_adj[, !colnames(des_adj) %in% ne_adj, drop = FALSE]
  }
  
  coef_name <- paste0("past_present", contrast_level)
  
  # Initialize DGEList & TMM normalization once on the shared donor subset
  y_base <- edgeR::DGEList(counts = counts_sub)
  y_base <- edgeR::calcNormFactors(y_base, method = "TMM")
  
  # Model 1: Unadjusted for cell composition (adjusted for demographic/technical covariates)
  y_unadj   <- edgeR::estimateDisp(y_base, des_unadj, robust = TRUE)
  fit_unadj <- edgeR::glmQLFit(y_unadj, des_unadj, robust = TRUE)
  qlf_unadj <- edgeR::glmQLFTest(fit_unadj, coef = coef_name)
  tt_unadj  <- edgeR::topTags(qlf_unadj, n = Inf, sort.by = "none")$table
  
  # Model 2: Composition-adjusted (adds top-k lineage weights or ILR balances)
  y_adj   <- edgeR::estimateDisp(y_base, des_adj, robust = TRUE)
  fit_adj <- edgeR::glmQLFit(y_adj, des_adj, robust = TRUE)
  qlf_adj <- edgeR::glmQLFTest(fit_adj, coef = coef_name)
  tt_adj  <- edgeR::topTags(qlf_adj, n = Inf, sort.by = "none")$table
  
  u <- tt_unadj$logFC
  a <- tt_adj$logFC
  
  # Derive asymptotic SE from edgeR quasi-likelihood F-statistic: SE = |logFC| / sqrt(F)
  se_unadj <- ifelse(tt_unadj$F > 1e-8, abs(u) / sqrt(tt_unadj$F), tau)
  
  # Primary CCI (defined for |logFC_unadj| > tau = 0.1)
  cci_primary <- ifelse(abs(u) > tau,
                        pmax(0, pmin(1, abs(u - a) / abs(u))),
                        NA_real_)
  
  # Stabilized CCI (adaptive denominator max(|logFC_unadj|, 0.1, SE_unadj))
  denom_stab <- pmax(abs(u), tau, se_unadj)
  cci_stab   <- pmax(0, pmin(1, abs(u - a) / denom_stab))
  
  # Classify direction and magnitude of coefficient shift upon composition adjustment
  change_label <- dplyr::case_when(
    sign(u) != sign(a) & abs(a) > 1e-8 ~ "Direction_Reversal",
    abs(a) < abs(u)                    ~ "Attenuation",
    TRUE                               ~ "Amplification"
  )
  
  # Assign CADE sensitivity tiers (<0.2 Stable, 0.2-0.5 Moderate, >0.5 Sensitive)
  cci_tier <- dplyr::case_when(
    is.na(cci_primary) ~ "Near_Zero_Unadj_LogFC",
    cci_primary < 0.2  ~ "Low_CCI_Stable (<0.2)",
    cci_primary <= 0.5 ~ "Moderate_CCI (0.2-0.5)",
    TRUE               ~ "High_CCI_Model_Sensitive (>0.5)"
  )
  
  res <- data.frame(
    Gene             = rownames(counts_sub),
    N_Donors         = nrow(df_sub),
    Selected_Comp    = paste(selected_cols, collapse = ";"),
    logFC_Unadj      = u,
    SE_Unadj         = se_unadj,
    P_Unadj          = tt_unadj$PValue,
    FDR_Unadj        = tt_unadj$FDR,
    logFC_Adj        = a,
    P_Adj            = tt_adj$PValue,
    FDR_Adj          = tt_adj$FDR,
    CCI_Primary      = cci_primary,
    CCI_Stabilized   = cci_stab,
    Change_Direction = change_label,
    Sensitivity_Tier = cci_tier,
    stringsAsFactors = FALSE
  )
  
  # Compute matrix condition number (kappa) to quantify collinearity reduction
  X_comp   <- scale(df_sub[, selected_cols, drop = FALSE], center = TRUE, scale = TRUE)
  cond_num <- kappa(X_comp)
  
  list(table = res, condition_number = cond_num, selected_covariates = selected_cols)
}

# ==============================================================================
# 5. EXECUTE CADE-LITE (RAW WEIGHTS) & CADE-ILR WITH EDGER ACROSS COVARIATES
# ==============================================================================
cat("5. Computing marker-derived composition weights & ILR coordinates...\n")
weights_mat <- compute_cade_weights(expr_cpm, lineage_markers)
ilr_mat     <- compute_ilr_coords(weights_mat)

primary_covars  <- c("Age", "Sex", "Ethnicity", "Batch")
extended_covars <- c("Age", "Sex", "Ethnicity", "Batch", "BMI")

cat("Running edgeR CADE-lite (Raw Weights) & CADE-ILR (Primary Covariates)...\n")
cade_raw_curr <- run_cade_edger_paired(pb_counts, donor_meta, primary_covars,
                                       weights_mat, top_k = 4, contrast_level = "Current")
cade_ilr_curr <- run_cade_edger_paired(pb_counts, donor_meta, primary_covars,
                                       ilr_mat, top_k = 4, contrast_level = "Current")

cat("Running edgeR CADE-ILR Extended Covariate Check (+ BMI)...\n")
cade_ext_curr <- run_cade_edger_paired(pb_counts, donor_meta, extended_covars,
                                       ilr_mat, top_k = 4, contrast_level = "Current")

cat(sprintf("Collinearity Check -> Raw Weights Condition Number: %.1f | ILR Balances Condition Number: %.2f\n",
            cade_raw_curr$condition_number, cade_ilr_curr$condition_number))

# ==============================================================================
# 6. MARKER-DROPOUT BOOTSTRAP (200 ITERATIONS, 20% RANDOM MARKER DROPOUT)
# ==============================================================================
cat("6. Running 200-iteration marker-dropout bootstrap with edgeR (20% dropout)...\n")

# Evaluate bootstrap stability on unadjusted DEGs (FDR < 0.05 & |logFC| > 0.1)
sig_genes <- cade_raw_curr$table %>%
  dplyr::filter(FDR_Unadj < 0.05 & abs(logFC_Unadj) > 0.1) %>%
  dplyr::pull(Gene)

if (length(sig_genes) == 0) {
  sig_genes <- cade_raw_curr$table %>%
    dplyr::filter(abs(logFC_Unadj) > 0.1) %>%
    dplyr::arrange(P_Unadj) %>%
    dplyr::slice_head(n = 100) %>%
    dplyr::pull(Gene)
}

# Pre-compute unadjusted logFC vector once (invariant to marker subsampling)
u_full_vec <- setNames(cade_ilr_curr$table$logFC_Unadj, cade_ilr_curr$table$Gene)[sig_genes]

# Pre-build DGEList for complete-case primary donors
keep_prim  <- complete.cases(donor_meta[, c("past_present", primary_covars)])
df_prim    <- droplevels(donor_meta[keep_prim, ])
y_boot_raw <- edgeR::calcNormFactors(edgeR::DGEList(counts = pb_counts[, rownames(df_prim)]), method = "TMM")

n_boot <- 200
boot_cci_mat <- matrix(NA_real_, nrow = length(sig_genes), ncol = n_boot,
                       dimnames = list(sig_genes, paste0("Boot_", seq_len(n_boot))))

for (b in seq_len(n_boot)) {
  # Randomly drop 20% of markers per lineage without replacement (minimum 3 retained)
  sub_markers <- lapply(lineage_markers, function(m) {
    if (length(m) <= 3) return(m)
    n_keep <- max(3, round(length(m) * 0.8))
    sample(m, size = n_keep, replace = FALSE)
  })
  
  w_boot   <- compute_cade_weights(expr_cpm, sub_markers)
  ilr_boot <- compute_ilr_coords(w_boot)
  
  # Select top-4 most variable ILR balances for this bootstrap draw
  vars_order <- order(apply(ilr_boot, 2, var), decreasing = TRUE)
  sel_cols   <- colnames(ilr_boot)[vars_order[seq_len(min(4, ncol(ilr_boot)))]]
  
  df_b  <- cbind(df_prim, as.data.frame(ilr_boot[rownames(df_prim), sel_cols, drop = FALSE]))
  fml_b <- as.formula(paste("~ past_present +", paste(c(primary_covars, sel_cols), collapse = " + ")))
  des_b <- model.matrix(fml_b, data = df_b)
  ne_b  <- limma::nonEstimable(des_b)
  if (!is.null(ne_b)) {
    des_b <- des_b[, !colnames(des_b) %in% ne_b, drop = FALSE]
  }
  
  # Fit edgeR QL-GLM for composition-adjusted model and extract logFC for target genes
  y_b   <- edgeR::estimateDisp(y_boot_raw, des_b, robust = TRUE)
  fit_b <- edgeR::glmQLFit(y_b, des_b, robust = TRUE)
  qlf_b <- edgeR::glmQLFTest(fit_b, coef = "past_presentCurrent")
  a_b   <- qlf_b$table[sig_genes, "logFC"]
  
  boot_cci_mat[, b] <- pmax(0, pmin(1, abs(u_full_vec - a_b) / pmax(abs(u_full_vec), 1e-8)))
}

boot_summary <- data.frame(
  Gene             = sig_genes,
  Boot_CCI_Median  = apply(boot_cci_mat, 1, median, na.rm = TRUE),
  Boot_CCI_Lower   = apply(boot_cci_mat, 1, quantile, probs = 0.025, na.rm = TRUE),
  Boot_CCI_Upper   = apply(boot_cci_mat, 1, quantile, probs = 0.975, na.rm = TRUE),
  Prob_Stable_0.2  = rowMeans(boot_cci_mat < 0.2, na.rm = TRUE),
  stringsAsFactors = FALSE
)

# ==============================================================================
# 7. MERGE & EXPORT FINAL EDGER CADE SENSITIVITY TABLE
# ==============================================================================
final_cade_edger <- cade_raw_curr$table %>%
  dplyr::left_join(
    cade_ilr_curr$table %>%
      dplyr::select(Gene,
                    logFC_Adj_ILR        = logFC_Adj,
                    P_Adj_ILR            = P_Adj,
                    FDR_Adj_ILR          = FDR_Adj,
                    CCI_Primary_ILR      = CCI_Primary,
                    CCI_Stabilized_ILR   = CCI_Stabilized,
                    Sensitivity_Tier_ILR = Sensitivity_Tier),
    by = "Gene"
  ) %>%
  dplyr::left_join(
    cade_ext_curr$table %>%
      dplyr::select(Gene,
                    logFC_Adj_ILR_BMI   = logFC_Adj,
                    P_Adj_ILR_BMI       = P_Adj,
                    FDR_Adj_ILR_BMI     = FDR_Adj,
                    CCI_Primary_ILR_BMI = CCI_Primary),
    by = "Gene"
  ) %>%
  dplyr::left_join(boot_summary, by = "Gene") %>%
  dplyr::mutate(
    # High-confidence cell-intrinsic gene: CCI < 0.2 in both Raw & ILR + >=80% bootstrap pass
    Robust_Cell_Intrinsic = (CCI_Primary < 0.2) & (CCI_Primary_ILR < 0.2) &
                            (!is.na(Prob_Stable_0.2) & Prob_Stable_0.2 >= 0.80)
  ) %>%
  dplyr::arrange(CCI_Primary_ILR, P_Adj_ILR)

out_csv <- file.path(out_dir, "Supplementary_Table_CADE_edgeR_Composition_Sensitivity.csv")
write.csv(final_cade_edger, out_csv, row.names = FALSE)
cat(sprintf("Done! Saved %s\n", out_csv))

# ==============================================================================
# 8. PUBLICATION-GRADE VISUALIZATION SUITE FOR EDGER CADE SENSITIVITY
#    Generates 4 vector PDFs formatted to Nature Publishing Group (NPG) standards
# ==============================================================================
cat("8. Generating Nature-grade vector PDF visualizations for edgeR CADE...\n")
fig_dir <- file.path(out_dir, "Figures")

# Nature Publishing Group (NPG) Color Palettes
npg_tiers <- c(
  "Low_CCI_Stable (<0.2)"           = "#00A087FF",  # NPG Teal
  "Moderate_CCI (0.2-0.5)"          = "#F39B7FFF",  # NPG Salmon/Amber
  "High_CCI_Model_Sensitive (>0.5)" = "#8491B4FF"   # NPG Slate Blue
)

npg_smoking <- c(
  "Never"   = "#3C5488FF",  # NPG Navy
  "Former"  = "#4DBBD5FF",  # NPG Cyan
  "Current" = "#E64B35FF"   # NPG Crimson
)

# Identify evaluable unadjusted DEGs (FDR_Unadj < 0.05 & |logFC_Unadj| > 0.1)
degs_eval <- final_cade_edger %>%
  dplyr::filter(FDR_Unadj < 0.05 & !is.na(CCI_Primary_ILR)) %>%
  dplyr::arrange(desc(CCI_Primary_ILR)) %>%
  dplyr::mutate(Gene = factor(Gene, levels = Gene))

# Fallback if fewer than 5 genes pass FDR < 0.05: use top 15 by P_Unadj
if (nrow(degs_eval) < 5) {
  degs_eval <- final_cade_edger %>%
    dplyr::filter(!is.na(CCI_Primary_ILR)) %>%
    dplyr::arrange(P_Unadj) %>%
    dplyr::slice_head(n = 15) %>%
    dplyr::arrange(desc(CCI_Primary_ILR)) %>%
    dplyr::mutate(Gene = factor(Gene, levels = Gene))
}

# ------------------------------------------------------------------------------
# FIGURE 1: MASTER 3-PANEL CADE SENSITIVITY SUMMARY
#           (A: Log2FC Dumbbell Shift | B: CCI Waterfall | C: 200-Iter Bootstrap)
# ------------------------------------------------------------------------------
# Panel 1A: Dumbbell / Slope Shift (Unadjusted -> CADE-ILR Adjusted log2FC)
p1A <- ggplot(degs_eval, aes(y = Gene)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40", linewidth = 0.6) +
  geom_segment(aes(x = logFC_Unadj, xend = logFC_Adj_ILR, yend = Gene,
                   color = Sensitivity_Tier_ILR),
               linewidth = 0.9, arrow = arrow(length = unit(0.16, "cm"), type = "closed")) +
  geom_point(aes(x = logFC_Unadj), shape = 21, size = 3.0, fill = "white",
             color = "black", stroke = 0.9) +
  geom_point(aes(x = logFC_Adj_ILR, fill = Sensitivity_Tier_ILR),
             shape = 23, size = 3.2, color = "black", stroke = 0.7) +
  scale_color_manual(values = npg_tiers, guide = "none") +
  scale_fill_manual(values = npg_tiers, guide = "none") +
  theme_classic(base_size = 11.5) +
  labs(
    title    = "a   Effect Size Shift (Unadj -> ILR)",
    subtitle = "Circle = Unadjusted; Diamond = CADE-ILR",
    x        = expression(bold("edgeR " * log[2] * "FC (Current vs. Never)")),
    y        = NULL
  ) +
  theme(
    plot.title         = element_text(size = 12, face = "bold", hjust = 0),
    plot.subtitle      = element_text(size = 9, color = "grey30"),
    axis.text.y        = element_text(face = "bold.italic", color = "black", size = 10),
    axis.text.x        = element_text(color = "black"),
    panel.grid.major.y = element_line(color = "grey94", linewidth = 0.4)
  )

# Panel 1B: CADE-ILR CCI Waterfall
p1B <- ggplot(degs_eval, aes(x = CCI_Primary_ILR, y = Gene, fill = Sensitivity_Tier_ILR)) +
  geom_col(width = 0.65, color = "black", linewidth = 0.35) +
  geom_vline(xintercept = 0.2, linetype = "dashed", color = "#00A087FF", linewidth = 0.7) +
  geom_vline(xintercept = 0.5, linetype = "dashed", color = "#E64B35FF", linewidth = 0.7) +
  geom_text(aes(label = sprintf("%.3f", CCI_Primary_ILR)),
            hjust = -0.15, size = 3.0, fontface = "bold") +
  scale_fill_manual(
    values = npg_tiers,
    labels = c("Stable (<0.2)", "Moderate (0.2–0.5)", "Sensitive (>0.5)"),
    name   = "CADE-ILR Tier"
  ) +
  scale_x_continuous(limits = c(0, max(degs_eval$CCI_Primary_ILR, na.rm = TRUE) + 0.16)) +
  theme_classic(base_size = 11.5) +
  labs(
    title    = "b   Composition Confounding Index",
    subtitle = "Relative shift in edgeR log2FC",
    x        = "Primary CCI (CADE-ILR)",
    y        = NULL
  ) +
  theme(
    plot.title      = element_text(size = 12, face = "bold", hjust = 0),
    plot.subtitle   = element_text(size = 9, color = "grey30"),
    axis.text.y     = element_blank(),
    axis.ticks.y    = element_blank(),
    axis.text.x     = element_text(color = "black"),
    legend.position = "bottom",
    legend.title    = element_text(size = 9, face = "bold"),
    legend.text     = element_text(size = 8.5)
  )

# Panel 1C: 200-Iteration Marker-Dropout Bootstrap Stability
degs_boot <- degs_eval %>%
  dplyr::mutate(
    Boot_Pct  = ifelse(is.na(Prob_Stable_0.2), "NA", sprintf("%.0f%%", Prob_Stable_0.2 * 100)),
    Pass_Flag = ifelse(!is.na(Prob_Stable_0.2) & Prob_Stable_0.2 >= 0.80,
                       "Pass (>=80% < 0.2)", "Fail (<80% < 0.2)")
  )

p1C <- ggplot(degs_boot, aes(y = Gene)) +
  annotate("rect", xmin = 0, xmax = 0.2, ymin = -Inf, ymax = Inf,
           fill = "#00A087FF", alpha = 0.08) +
  geom_vline(xintercept = 0.2, linetype = "dashed", color = "#00A087FF", linewidth = 0.7) +
  geom_vline(xintercept = 0.5, linetype = "dashed", color = "#E64B35FF", linewidth = 0.7) +
  geom_errorbarh(aes(xmin = Boot_CCI_Lower, xmax = Boot_CCI_Upper, color = Pass_Flag),
                 height = 0.28, linewidth = 0.75) +
  geom_point(aes(x = Boot_CCI_Median, color = Pass_Flag), size = 2.6) +
  geom_text(aes(x = 1.03, label = Boot_Pct, color = Pass_Flag),
            hjust = 0, size = 3.0, fontface = "bold", show.legend = FALSE) +
  scale_color_manual(
    values = c("Pass (>=80% < 0.2)" = "#E64B35FF", "Fail (<80% < 0.2)" = "#3C5488FF"),
    name   = "Bootstrap (200x)"
  ) +
  scale_x_continuous(limits = c(0, 1.18), breaks = c(0, 0.2, 0.5, 0.8, 1.0)) +
  theme_classic(base_size = 11.5) +
  labs(
    title    = "c   Marker-Dropout Bootstrap",
    subtitle = "Median & 95% range; % runs < 0.2",
    x        = "Bootstrap CCI Range (20% Dropout)",
    y        = NULL
  ) +
  theme(
    plot.title      = element_text(size = 12, face = "bold", hjust = 0),
    plot.subtitle   = element_text(size = 9, color = "grey30"),
    axis.text.y     = element_blank(),
    axis.ticks.y    = element_blank(),
    axis.text.x     = element_text(color = "black"),
    legend.position = "bottom",
    legend.title    = element_text(size = 9, face = "bold"),
    legend.text     = element_text(size = 8.5)
  )

fig1_master <- (p1A | p1B | p1C) +
  plot_layout(widths = c(1.25, 1.05, 1.05)) +
  plot_annotation(
    title    = "Composition-Aware Differential Expression Sensitivity Analysis (edgeR CADE / CADE-ILR)",
    subtitle = sprintf("AIDA Asian PBMC Cohort (n = %d complete-case donors; adjusted for Age, Sex, Ethnicity, Batch)",
                       unique(final_cade_edger$N_Donors)[1]),
    theme    = theme(
      plot.title    = element_text(size = 14, face = "bold"),
      plot.subtitle = element_text(size = 10, color = "grey30")
    )
  )

ggsave(file.path(fig_dir, "Figure_CADE_edgeR_Fig1_Master_3Panel.pdf"),
       plot = fig1_master, width = 15.5, height = 6.8, device = cairo_pdf)

# ------------------------------------------------------------------------------
# FIGURE 2: COORDINATE GEOMETRY DIAGNOSTIC (RAW WEIGHTS CCI vs. ILR CCI)
# ------------------------------------------------------------------------------
df_quad <- final_cade_edger %>%
  dplyr::filter(!is.na(CCI_Primary) & !is.na(CCI_Primary_ILR)) %>%
  dplyr::mutate(
    Quad_Status = dplyr::case_when(
      Robust_Cell_Intrinsic == TRUE              ~ "Concordant Robust Cell-Intrinsic",
      CCI_Primary < 0.2 & CCI_Primary_ILR < 0.2  ~ "Concordant Low CCI (<0.2)",
      CCI_Primary < 0.2 & CCI_Primary_ILR >= 0.2 ~ "Collinearity-Masked (Rescued by ILR)",
      TRUE                                       ~ "Composition-Sensitive in Both"
    )
  )

rho_coord <- cor(df_quad$CCI_Primary, df_quad$CCI_Primary_ILR, method = "spearman")

p2_quad <- ggplot(df_quad, aes(x = CCI_Primary, y = CCI_Primary_ILR)) +
  annotate("rect", xmin = 0, xmax = 0.2, ymin = 0, ymax = 0.2,
           fill = "#00A087FF", alpha = 0.12) +
  geom_abline(slope = 1, intercept = 0, linetype = "dotted", color = "grey50") +
  geom_vline(xintercept = 0.2, linetype = "dashed", color = "#00A087FF", linewidth = 0.7) +
  geom_hline(yintercept = 0.2, linetype = "dashed", color = "#00A087FF", linewidth = 0.7) +
  geom_point(aes(color = Quad_Status, size = FDR_Unadj < 0.05), alpha = 0.8) +
  geom_text_repel(
    data = df_quad %>% dplyr::filter(FDR_Unadj < 0.05 | Robust_Cell_Intrinsic == TRUE),
    aes(label = Gene, fontface = ifelse(Robust_Cell_Intrinsic, "bold.italic", "italic")),
    size = 3.3, max.overlaps = 20, box.padding = 0.35
  ) +
  scale_color_manual(
    values = c(
      "Concordant Robust Cell-Intrinsic"      = "#E64B35FF",
      "Concordant Low CCI (<0.2)"             = "#00A087FF",
      "Collinearity-Masked (Rescued by ILR)"  = "#4DBBD5FF",
      "Composition-Sensitive in Both"         = "grey65"
    ),
    name = "Coordinate Concordance"
  ) +
  scale_size_manual(values = c("FALSE" = 1.6, "TRUE" = 3.4),
                    labels = c("Background", "Unadjusted DEG (FDR < 0.05)"),
                    name   = "Baseline Status") +
  theme_classic(base_size = 12) +
  labs(
    title    = "Compositional Coordinate Geometry Diagnostic: Raw Simplex Weights vs. ILR Balances",
    subtitle = sprintf("Condition number reduced from %.1f (Raw) to %.2f (ILR); Spearman rho = %.3f across %d evaluable genes",
                       cade_raw_curr$condition_number, cade_ilr_curr$condition_number, rho_coord, nrow(df_quad)),
    x        = "Raw Closed-Weight CCI (CADE-lite)",
    y        = "Orthonormal Balance CCI (CADE-ILR)"
  ) +
  theme(
    plot.title      = element_text(size = 13, face = "bold"),
    plot.subtitle   = element_text(size = 9.5, color = "grey30"),
    legend.position = "right"
  )

ggsave(file.path(fig_dir, "Figure_CADE_edgeR_Fig2_Raw_vs_ILR_Quadrant.pdf"),
       plot = p2_quad, width = 10.5, height = 7.2, device = cairo_pdf)

# ------------------------------------------------------------------------------
# FIGURE 3: NESTED COVARIATE & BMI ROBUSTNESS HEATMAP (ALL 4 EDGER MODELS)
# ------------------------------------------------------------------------------
df_hm <- degs_eval %>%
  dplyr::select(
    Gene,
    `1. Baseline\n(Demo + Batch)`  = logFC_Unadj,
    `2. + Raw Weights\n(CADE-lite)` = logFC_Adj,
    `3. + ILR Balances\n(CADE-ILR)` = logFC_Adj_ILR,
    `4. + ILR & BMI\n(Extended)`    = logFC_Adj_ILR_BMI
  ) %>%
  tidyr::pivot_longer(cols = -Gene, names_to = "Model", values_to = "logFC")

# Join FDR values to overlay significance stars inside each heatmap tile
df_fdr_hm <- degs_eval %>%
  dplyr::select(
    Gene,
    `1. Baseline\n(Demo + Batch)`  = FDR_Unadj,
    `2. + Raw Weights\n(CADE-lite)` = FDR_Adj,
    `3. + ILR Balances\n(CADE-ILR)` = FDR_Adj_ILR,
    `4. + ILR & BMI\n(Extended)`    = FDR_Adj_ILR_BMI
  ) %>%
  tidyr::pivot_longer(cols = -Gene, names_to = "Model", values_to = "FDR")

df_hm_full <- df_hm %>%
  dplyr::left_join(df_fdr_hm, by = c("Gene", "Model")) %>%
  dplyr::mutate(
    Stars = dplyr::case_when(
      is.na(FDR)  ~ "",
      FDR < 0.001 ~ "***",
      FDR < 0.01  ~ "**",
      FDR < 0.05  ~ "*",
      TRUE        ~ ""
    ),
    Tile_Label = ifelse(Stars != "", sprintf("%.2f\n%s", logFC, Stars), sprintf("%.2f", logFC)),
    logFC_Cap  = pmax(pmin(logFC, 1.2), -1.2)
  )

p3_hm <- ggplot(df_hm_full, aes(x = Model, y = Gene, fill = logFC_Cap)) +
  geom_tile(color = "white", linewidth = 0.7) +
  geom_text(aes(label = Tile_Label), size = 3.2, fontface = "bold", lineheight = 0.85) +
  scale_fill_gradient2(
    low      = "#3C5488FF",
    mid      = "#F7F7F7",
    high     = "#E64B35FF",
    midpoint = 0,
    limits   = c(-1.2, 1.2),
    name     = expression(bold("edgeR " * log[2] * "FC"))
  ) +
  theme_classic(base_size = 12) +
  labs(
    title    = "Multi-Model Covariate & Composition Robustness Matrix",
    subtitle = "Stability of smoking-associated edgeR log2FC across composition & BMI adjustments (* FDR<0.05, ** <0.01, *** <0.001)",
    x        = NULL,
    y        = NULL
  ) +
  theme(
    plot.title      = element_text(size = 13, face = "bold"),
    plot.subtitle   = element_text(size = 9.5, color = "grey30"),
    axis.text.y     = element_text(face = "bold.italic", size = 10.5, color = "black"),
    axis.text.x     = element_text(face = "bold", size = 10, color = "black"),
    legend.position = "right"
  )

ggsave(file.path(fig_dir, "Figure_CADE_edgeR_Fig3_Covariate_Robustness_Heatmap.pdf"),
       plot = p3_hm, width = 9.2, height = 7.2, device = cairo_pdf)

# ------------------------------------------------------------------------------
# FIGURE 4: MARKER-DERIVED LINEAGE WEIGHTS ACROSS SMOKING GROUPS (QC CONTEXT)
# ------------------------------------------------------------------------------
df_weights_plot <- as.data.frame(weights_mat) %>%
  dplyr::mutate(DCP_ID = rownames(weights_mat)) %>%
  dplyr::inner_join(donor_meta %>% dplyr::select(DCP_ID, past_present), by = "DCP_ID") %>%
  tidyr::pivot_longer(cols = -c(DCP_ID, past_present),
                      names_to = "Lineage", values_to = "Relative_Weight") %>%
  dplyr::mutate(Lineage = gsub("_", " ", Lineage))

p4_weights <- ggplot(df_weights_plot, aes(x = past_present, y = Relative_Weight, fill = past_present)) +
  geom_violin(trim = TRUE, alpha = 0.35, color = NA) +
  geom_boxplot(width = 0.25, outlier.shape = NA, alpha = 0.85, color = "black") +
  facet_wrap(~ Lineage, scales = "free_y", ncol = 4) +
  scale_fill_manual(values = npg_smoking, name = "Smoking Status") +
  theme_classic(base_size = 11.5) +
  labs(
    title    = "Marker-Derived Relative PBMC Lineage Weights (CADE-lite Input)",
    subtitle = "Softmax-normalized HCA lineage marker scores across Never, Former, and Current Asian smokers",
    x        = NULL,
    y        = "Relative Composition Weight (Softmax)"
  ) +
  theme(
    plot.title       = element_text(size = 13.5, face = "bold"),
    plot.subtitle    = element_text(size = 9.5, color = "grey30"),
    strip.background = element_rect(fill = "grey92", color = "black", linewidth = 0.5),
    strip.text       = element_text(face = "bold", size = 10),
    axis.text.x      = element_text(angle = 35, hjust = 1, face = "bold", color = "black"),
    legend.position  = "none"
  )

ggsave(file.path(fig_dir, "Figure_CADE_edgeR_Fig4_Lineage_Weights_QC.pdf"),
       plot = p4_weights, width = 12.5, height = 6.5, device = cairo_pdf)

cat(sprintf("All 4 Nature-grade PDF figures saved inside '%s/'!\n", fig_dir))