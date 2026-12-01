################################################################################
# PROJECT:     AIDA-Smoking-Signature (https://github.com/AC1-2020/AIDA-Smoking-Signature)
# SCRIPT:      Run_AIDA_L1_NonZero_Module_Regression_and_Plots.R
# DESCRIPTION: End-to-end single-cell and donor-level workflow for:
#              1. Cohort & cluster quality control (N = 588 Asian donors).
#              2. Gene module scoring (Seurat::AddModuleScore) & per-module
#                 non-zero cell detection (raw/normalized expression > 0).
#              3. Donor-level covariate-adjusted 3-way linear regression
#                 (Current vs. Never, Former vs. Never, Current vs. Former)
#                 to eliminate single-cell pseudo-replication.
#              4. Publication-grade visualizations (Violin+Boxplots, 3-Way
#                 Forest Plots, and Masked Split UMAPs) & summary CSV tables.
# INPUT:       Full AIDA v2 Seurat Object ("aida-v2-final-26.rds")
################################################################################

# ==============================================================================
# 0. LOAD REQUIRED PACKAGES
# ==============================================================================
suppressPackageStartupMessages({
  library(Seurat)     # Single-cell data structures & AddModuleScore
  library(Matrix)     # Sparse matrix operations (colSums) for fast gene detection
  library(dplyr)      # Data manipulation and donor-level aggregation
  library(tidyr)      # Data reshaping utilities
  library(ggplot2)    # Publication-grade plotting
  library(patchwork)  # Multi-panel plot composition
  library(broom)      # Tidy extraction of linear model estimates & 95% CIs
  library(rlang)      # Tidy evaluation helpers
})

# ==============================================================================
# 1. CONFIGURATION, OUTPUT DIRECTORIES & VISUAL PALETTE
# ==============================================================================
# Path to input AIDA Seurat object (update if running from a different directory)
input_rds <- "aida-v2-final-26.rds"

# Create structured output directory tree for tables and vector/raster figures
out_dir <- "AIDA_NonZero_Module_L1_Publication_Results"
dir.create(out_dir, showWarnings = FALSE)
dir.create(file.path(out_dir, "Violin_Boxplots"), showWarnings = FALSE)
dir.create(file.path(out_dir, "Forest_Plots"), showWarnings = FALSE)
dir.create(file.path(out_dir, "Masked_UMAPs"), showWarnings = FALSE)

# Standardized color-blind-friendly palette across all figures
smoking_colors <- c(
  "Never"   = "#377EB8",  # Blue
  "Former"  = "#4DAF4A",  # Green
  "Current" = "#E41A1C"   # Red
)

# Minimum number of cells required per donor within each Annotation_Level1 compartment
MIN_CELLS_PER_DONOR <- 70

cat("Loading full AIDA Seurat object (aida-v2-final-26.rds)...\n")
AIDA <- readRDS(input_rds)
DefaultAssay(AIDA) <- "RNA"

# ==============================================================================
# 2. COHORT QUALITY CONTROL & METADATA SANITIZATION (N = 588 ASIAN DONORS)
# ==============================================================================
cat("Applying strict cohort and cluster QC filters...\n")

meta <- AIDA@meta.data
meta$barcode_name <- rownames(meta)

# Standardize data types and trim whitespace across clinical/technical covariates
meta <- meta %>%
  dplyr::mutate(
    Age               = as.numeric(Age),
    Sex               = trimws(as.character(Sex)),
    Ethnicity         = trimws(as.character(Ethnicity)),
    Batch             = trimws(as.character(Batch)),
    past_present      = trimws(as.character(past_present)),
    Annotation_Level1 = trimws(as.character(Annotation_Level1)),
    Annotation_Level4 = trimws(as.character(Annotation_Level4))
  )

# Step 2A: Retain Asian ancestry cohort (exclude European/Caucasian controls)
#          and retain only donors with complete 3-tier smoking classifications
valid_smoking <- c("Never", "Former", "Current")
meta <- meta %>%
  dplyr::filter(!Ethnicity %in% c("European", "Caucasian")) %>%
  dplyr::filter(past_present %in% valid_smoking)

# Step 2B: Remove technical artifacts, doublets, low-quality clusters, platelets,
#          and CD34+ hematopoietic stem/progenitor cells across annotation levels
exclude_patterns <- "^flagged_|^lagged_|_unknown$|^Platelet$|^CD34_HSPC$"
meta <- meta %>%
  dplyr::filter(
    !is.na(Annotation_Level1),
    !grepl(exclude_patterns, Annotation_Level1),
    !grepl(exclude_patterns, Annotation_Level4)
  )

# Step 2C: Enforce minimum sequencing depth of >= 800 total clean PBMCs per donor
donor_totals <- meta %>%
  dplyr::group_by(DCP_ID) %>%
  dplyr::summarise(total_pbmcs = dplyr::n(), .groups = "drop") %>%
  dplyr::filter(total_pbmcs >= 800)

# Set factor levels explicitly ("Never" as baseline reference for regression)
meta_clean <- meta %>%
  dplyr::filter(DCP_ID %in% donor_totals$DCP_ID) %>%
  dplyr::mutate(
    past_present = factor(past_present, levels = c("Never", "Former", "Current")),
    Sex          = factor(Sex),
    Ethnicity    = factor(Ethnicity),
    Batch        = factor(Batch)
  )

# Subset Seurat object to QC-passed cells and release raw object to conserve RAM
AIDA_clean <- subset(AIDA, cells = meta_clean$barcode_name)
AIDA_clean@meta.data <- meta_clean[colnames(AIDA_clean), , drop = FALSE]
rm(AIDA, meta)
gc()

n_donors_total <- length(unique(AIDA_clean$DCP_ID))
cat(sprintf("Retained %d cells across %d quality-controlled Asian donors.\n",
            ncol(AIDA_clean), n_donors_total))
cat("Cell counts per Annotation_Level1:\n")
print(table(AIDA_clean$Annotation_Level1))

# ==============================================================================
# 3. GENE MODULE SCORING & PER-MODULE NON-ZERO CELL DETECTION
# ==============================================================================
# Curated transcriptional gene signatures (official HGNC symbols)
gene_modules <- list(
  Type_I_IFN           = c("ISG15", "IFI44L", "IFI44", "IFIT1", "IFIT3", "MX1", "MX2", "OAS1", "RSAD2"),
  Type_II_IFN          = c("GBP1", "GBP2", "IRF1", "STAT1", "IDO1", "PSMB9", "HLA-DRA", "CXCL9", "CXCL10"),
  Cytotoxicity         = c("GZMB", "GZMA", "PRF1", "GNLY", "NKG7", "GZMH", "FGFBP2", "KLRG1"),
  Exhaustion           = c("PDCD1", "TIGIT", "LAG3", "HAVCR2", "CTLA4", "TOX", "PRDM1"),
  Senescence           = c("CDKN2A", "CDKN1A", "GLB1"),
  Th17_Sig             = c("RORC", "IL17A", "CCR6"),
  Treg_Score           = c("FOXP3", "IL2RA", "IKZF2"),
  Pro_inflamm          = c("IL1B", "IL6", "TNF", "IL12B", "CXCL8"),
  TLR_signaling        = c("TLR4", "TLR2", "CD14", "NFKB1", "RELA", "IRAK1", "TRAF6"),
  Antigen_Presentation = c("HLA-A", "HLA-B", "HLA-C", "HLA-DRA", "HLA-DRB1", "HLA-DPB1", "HLA-DQB1")
)

# Intersect module gene lists with features present in the RNA assay
DefaultAssay(AIDA_clean) <- "RNA"
gene_modules <- lapply(gene_modules, function(x) intersect(x, rownames(AIDA_clean)))
gene_modules <- gene_modules[sapply(gene_modules, length) > 0]
score_names  <- names(gene_modules)

# Compute background-subtracted module scores across all clean cells (ctrl = 30 bins)
cat("Computing AddModuleScore across all clean AIDA cells...\n")
AIDA_clean <- AddModuleScore(
  object   = AIDA_clean,
  features = gene_modules,
  name     = "ModScore_",
  ctrl     = 30
)

# Extract normalized RNA expression matrix (Seurat v5 layer syntax)
rna_data <- GetAssayData(AIDA_clean, assay = "RNA", layer = "data")

# Map clean module names and flag "non-zero cells" (>= 1 module gene expressed > 0)
# to prevent zero-inflation from collapsing single-cell distributions
for (i in seq_along(score_names)) {
  m_name <- score_names[i]
  genes  <- gene_modules[[m_name]]
  
  AIDA_clean@meta.data[[m_name]] <- AIDA_clean@meta.data[[paste0("ModScore_", i)]]
  
  det_vec <- if (length(genes) > 1) {
    Matrix::colSums(rna_data[genes, , drop = FALSE] > 0) > 0
  } else {
    as.numeric(rna_data[genes, ]) > 0
  }
  AIDA_clean@meta.data[[paste0("NonZero_", m_name)]] <- det_vec
}

# Extract metadata and UMAP embeddings, then free the sparse expression matrix
meta_all <- AIDA_clean@meta.data
has_umap <- "umap" %in% names(AIDA_clean@reductions)
if (has_umap) {
  umap_all <- as.data.frame(Embeddings(AIDA_clean, reduction = "umap"))
  colnames(umap_all)[1:2] <- c("UMAP_1", "UMAP_2")
  umap_all <- umap_all[rownames(meta_all), , drop = FALSE]
}

rm(AIDA_clean, rna_data)
gc()

# ==============================================================================
# 4. HELPER FUNCTION: DONOR-LEVEL 3-WAY COVARIATE-ADJUSTED REGRESSION
# ==============================================================================
#' Fit multivariable linear models on donor-averaged non-zero module scores
#' across all three pairwise smoking contrasts (Current vs. Never, Former vs.
#' Never, and Current vs. Former), adjusting for Age, Sex, Ethnicity, and Batch.
#'
#' @param df_donor     Data frame with one row per donor (DCP_ID) and Mean_Score
#' @param lineage_name Character label of the Annotation_Level1 compartment
#' @param mod_name     Character label of the transcriptional module
#' @return             A tibble of raw and variance-standardized regression results
run_three_way_lm <- function(df_donor, lineage_name, mod_name) {
  # Remove missing covariates and drop unused factor levels to avoid rank deficiency
  df_donor <- df_donor %>%
    dplyr::filter(
      !is.na(Mean_Score), !is.na(past_present),
      !is.na(Age), !is.na(Sex), !is.na(Ethnicity), !is.na(Batch)
    ) %>%
    dplyr::mutate(
      past_present = droplevels(factor(past_present, levels = c("Never", "Former", "Current"))),
      Sex          = droplevels(factor(Sex)),
      Ethnicity    = droplevels(factor(Ethnicity)),
      Batch        = droplevels(factor(Batch))
    )
  
  # Require all 3 smoking groups and at least 15 donors for stable estimation
  if (nlevels(df_donor$past_present) < 3 || nrow(df_donor) < 15) return(NULL)
  
  # Dynamically include multi-level covariates in the model formula
  covars <- c("past_present", "Age")
  if (nlevels(df_donor$Sex) > 1)       covars <- c(covars, "Sex")
  if (nlevels(df_donor$Ethnicity) > 1) covars <- c(covars, "Ethnicity")
  if (nlevels(df_donor$Batch) > 1)     covars <- c(covars, "Batch")
  
  fml <- as.formula(paste("Mean_Score ~", paste(covars, collapse = " + ")))
  
  # Model Fit 1: Reference = Never -> extracts Current_vs_Never & Former_vs_Never
  fit_never <- tryCatch(lm(fml, data = df_donor), error = function(e) NULL)
  if (is.null(fit_never)) return(NULL)
  
  res_never <- broom::tidy(fit_never, conf.int = TRUE) %>%
    dplyr::filter(term %in% c("past_presentCurrent", "past_presentFormer")) %>%
    dplyr::mutate(
      Contrast = ifelse(term == "past_presentCurrent", "Current_vs_Never", "Former_vs_Never")
    )
  
  # Model Fit 2: Re-level Reference = Former -> extracts Current_vs_Former
  df_donor$past_present <- relevel(df_donor$past_present, ref = "Former")
  fit_former <- tryCatch(lm(fml, data = df_donor), error = function(e) NULL)
  if (is.null(fit_former)) return(NULL)
  
  res_former <- broom::tidy(fit_former, conf.int = TRUE) %>%
    dplyr::filter(term == "past_presentCurrent") %>%
    dplyr::mutate(Contrast = "Current_vs_Former")
  
  # Compute inter-donor standard deviation for variance-standardized effect sizes (Beta / SD)
  donor_sd <- sd(df_donor$Mean_Score, na.rm = TRUE)
  if (is.na(donor_sd) || donor_sd == 0) donor_sd <- 1
  
  dplyr::bind_rows(res_never, res_former) %>%
    dplyr::transmute(
      Annotation_Level1 = lineage_name,
      Module            = mod_name,
      Contrast          = Contrast,
      N_Donors          = nrow(df_donor),
      Donor_Mean_SD     = donor_sd,
      Beta_Raw          = estimate,
      SE_Raw            = std.error,
      CI_Low_Raw        = conf.low,
      CI_High_Raw       = conf.high,
      Beta_Std_SD       = estimate / donor_sd,
      CI_Low_Std_SD     = conf.low / donor_sd,
      CI_High_Std_SD    = conf.high / donor_sd,
      P_Value           = p.value
    )
}

# ==============================================================================
# 5. MAIN ANALYSIS & VISUALIZATION LOOP ACROSS ANNOTATION_LEVEL1 LINEAGES
# ==============================================================================
lineages <- sort(unique(meta_all$Annotation_Level1))
cat(sprintf("\nLooping over %d Annotation_Level1 cell types: %s\n",
            length(lineages), paste(lineages, collapse = ", ")))

all_sparsity_stats <- list()
all_reg_results    <- list()

for (lin in lineages) {
  cat(sprintf("\n==================== Processing Annotation_Level1: %s ====================\n", lin))
  
  idx_lin  <- which(meta_all$Annotation_Level1 == lin)
  meta_lin <- meta_all[idx_lin, , drop = FALSE]
  if (has_umap) umap_lin <- umap_all[idx_lin, , drop = FALSE]
  
  # Enforce >= 70 cells per donor within this specific Annotation_Level1 compartment
  qualifying_donors <- meta_lin %>%
    dplyr::group_by(DCP_ID) %>%
    dplyr::summarise(n_lin_cells = dplyr::n(), .groups = "drop") %>%
    dplyr::filter(n_lin_cells >= MIN_CELLS_PER_DONOR) %>%
    dplyr::pull(DCP_ID)
  
  if (length(qualifying_donors) < 15) {
    message(sprintf("Skipping %s: fewer than 15 donors with >= %d cells.", lin, MIN_CELLS_PER_DONOR))
    next
  }
  
  keep_cells <- meta_lin$DCP_ID %in% qualifying_donors
  meta_lin   <- meta_lin[keep_cells, , drop = FALSE]
  if (has_umap) umap_lin <- umap_lin[keep_cells, , drop = FALSE]
  
  cat(sprintf("  Retained %d cells across %d qualifying donors (>= %d cells/donor).\n",
              nrow(meta_lin), length(qualifying_donors), MIN_CELLS_PER_DONOR))
  
  lin_nonzero_long <- list()
  lin_stats_list   <- list()
  lin_reg_list     <- list()
  
  for (m_name in score_names) {
    det_col <- paste0("NonZero_", m_name)
    is_nz   <- meta_lin[[det_col]]
    scores  <- meta_lin[[m_name]]
    
    pct_nz    <- mean(is_nz, na.rm = TRUE) * 100
    nz_scores <- scores[is_nz]
    
    # Require >= 30 non-zero expressing cells in this lineage to evaluate the module
    if (length(nz_scores) < 30) {
      message(sprintf("  Skipping module %s in %s (<30 non-zero cells).", m_name, lin))
      next
    }
    
    # 5A. Record single-cell sparsity and distribution scale metrics (All vs. Non-Zero)
    lin_stats_list[[m_name]] <- tibble::tibble(
      Annotation_Level1 = lin,
      Module            = m_name,
      Total_Cells       = length(scores),
      NonZero_Cells     = length(nz_scores),
      Pct_NonZero_Cells = round(pct_nz, 2),
      AllCells_Median   = median(scores, na.rm = TRUE),
      AllCells_IQR      = IQR(scores, na.rm = TRUE),
      NonZero_Min       = min(nz_scores, na.rm = TRUE),
      NonZero_Max       = max(nz_scores, na.rm = TRUE),
      NonZero_Median    = median(nz_scores, na.rm = TRUE),
      NonZero_IQR       = IQR(nz_scores, na.rm = TRUE),
      NonZero_Mean      = mean(nz_scores, na.rm = TRUE),
      NonZero_SD        = sd(nz_scores, na.rm = TRUE)
    )
    
    # 5B. Isolate non-zero expressing cells for violin/boxplots & donor averaging
    df_nz_cells <- meta_lin[is_nz, c("DCP_ID", "past_present", "Age", "Sex", "Ethnicity", "Batch", m_name)] %>%
      dplyr::rename(Score = !!rlang::sym(m_name)) %>%
      dplyr::mutate(
        Module      = m_name,
        Pct_NonZero = round(pct_nz, 1),
        Facet_Label = sprintf("%s\n(%.1f%% non-zero cells)", gsub("_", " ", m_name), pct_nz)
      )
    lin_nonzero_long[[m_name]] <- df_nz_cells
    
    # 5C. Aggregate non-zero cell scores to donor-level means & run 3-way regression
    df_donor_mod <- df_nz_cells %>%
      dplyr::group_by(DCP_ID, past_present, Age, Sex, Ethnicity, Batch) %>%
      dplyr::summarise(
        Mean_Score      = mean(Score, na.rm = TRUE),
        N_NonZero_Donor = dplyr::n(),
        .groups         = "drop"
      )
    
    reg_out <- run_three_way_lm(df_donor_mod, lin, m_name)
    if (!is.null(reg_out)) {
      lin_reg_list[[m_name]] <- reg_out
    }
  }
  
  if (length(lin_reg_list) == 0) next
  
  # Apply Benjamini-Hochberg FDR correction across modules within each contrast
  df_lin_reg <- dplyr::bind_rows(lin_reg_list) %>%
    dplyr::group_by(Contrast) %>%
    dplyr::mutate(
      FDR_BH = p.adjust(P_Value, method = "BH"),
      Sig_Label = dplyr::case_when(
        FDR_BH < 0.001 ~ "***",
        FDR_BH < 0.01  ~ "**",
        FDR_BH < 0.05  ~ "*",
        P_Value < 0.05 ~ "#",
        TRUE           ~ "ns"
      )
    ) %>%
    dplyr::ungroup()
  
  df_lin_stats <- dplyr::bind_rows(lin_stats_list)
  all_sparsity_stats[[lin]] <- df_lin_stats
  all_reg_results[[lin]]    <- df_lin_reg
  
  safe_lin <- gsub("[^A-Za-z0-9_]", "_", lin)
  
  # ----------------------------------------------------------------------------
  # VISUALIZATION A: NON-ZERO VIOLIN + BOXPLOT + SUBSAMPLED JITTER + DONOR FDR
  # ----------------------------------------------------------------------------
  plot_df <- dplyr::bind_rows(lin_nonzero_long)
  
  # Subsample up to 800 cells per group/module for visual clarity and compact PDF size
  set.seed(42)
  jitter_df <- plot_df %>%
    dplyr::group_by(past_present, Facet_Label) %>%
    dplyr::slice_sample(n = 800) %>%
    dplyr::ungroup()
  
  facet_lookup <- plot_df %>% dplyr::distinct(Module, Facet_Label)
  
  # Format donor-level BH-FDR banners to display above each facet
  annot_df <- df_lin_reg %>%
    dplyr::inner_join(facet_lookup, by = "Module") %>%
    dplyr::filter(Contrast %in% c("Current_vs_Never", "Former_vs_Never")) %>%
    dplyr::mutate(
      Contrast_Short = ifelse(Contrast == "Current_vs_Never", "Curr vs Nev", "Form vs Nev"),
      Stat_Str = ifelse(FDR_BH < 0.05,
                        sprintf("%s: q=%.2g (%s)", Contrast_Short, FDR_BH, Sig_Label),
                        sprintf("%s: ns", Contrast_Short))
    ) %>%
    dplyr::group_by(Facet_Label) %>%
    dplyr::summarise(Donor_Stats = paste(Stat_Str, collapse = " | "), .groups = "drop")
  
  y_tops <- plot_df %>%
    dplyr::group_by(Facet_Label) %>%
    dplyr::summarise(
      y_q99 = quantile(Score, 0.995, na.rm = TRUE),
      y_q01 = quantile(Score, 0.005, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    dplyr::left_join(annot_df, by = "Facet_Label") %>%
    dplyr::mutate(y_pos = y_q99 + 0.08 * (y_q99 - y_q01))
  
  p_vln_box <- ggplot(plot_df, aes(x = past_present, y = Score, fill = past_present)) +
    geom_violin(trim = TRUE, alpha = 0.35, scale = "width", color = NA) +
    geom_jitter(data = jitter_df, color = "grey45", alpha = 0.22, size = 0.35, width = 0.18) +
    geom_boxplot(outlier.shape = NA, width = 0.22, fill = "white", color = "black", linewidth = 0.55) +
    geom_text(
      data = y_tops,
      aes(x = 2, y = y_pos, label = Donor_Stats),
      inherit.aes = FALSE, size = 2.9, fontface = "bold", color = "grey20"
    ) +
    facet_wrap(~ Facet_Label, scales = "free_y", ncol = 3) +
    scale_fill_manual(values = smoking_colors) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.16))) +
    theme_classic(base_size = 12) +
    labs(
      title    = sprintf("AIDA %s (Annotation Level 1): Non-Zero Cell Module Distributions", gsub("_", " ", lin)),
      subtitle = sprintf("Cells with >=1 detected module gene (donors >= %d cells). Banners show donor-level covariate-adjusted BH-FDR.", MIN_CELLS_PER_DONOR),
      y        = "Module Score (Non-Zero Expressing Cells)",
      x        = NULL
    ) +
    theme(
      plot.title       = element_text(size = 15, face = "bold"),
      plot.subtitle    = element_text(size = 10, color = "grey30", margin = margin(b = 10)),
      strip.background = element_rect(fill = "grey94", color = "black", linewidth = 0.5),
      strip.text       = element_text(size = 10.5, face = "bold"),
      axis.text.x      = element_text(size = 11, face = "bold", color = "black"),
      axis.text.y      = element_text(size = 9.5, color = "black"),
      axis.title.y     = element_text(size = 12, face = "bold"),
      legend.position  = "none"
    )
  
  ggsave(
    filename = file.path(out_dir, "Violin_Boxplots", paste0("NonZero_ViolinBox_L1_", safe_lin, ".pdf")),
    plot     = p_vln_box,
    width    = 14,
    height   = 11,
    device   = "pdf"
  )
  
  # ----------------------------------------------------------------------------
  # VISUALIZATION B: THREE-WAY COMPARATIVE FOREST PLOT (STANDARDIZED BETA_SD)
  # ----------------------------------------------------------------------------
  df_forest <- df_lin_reg %>%
    dplyr::mutate(
      Clean_Module = gsub("_", " ", Module),
      Contrast_Label = factor(
        Contrast,
        levels = c("Current_vs_Never", "Former_vs_Never", "Current_vs_Former"),
        labels = c("Current vs. Never", "Former vs. Never", "Current vs. Former")
      ),
      Sig_Tier = dplyr::case_when(
        FDR_BH < 0.05  ~ "Significant (FDR < 0.05)",
        P_Value < 0.05 ~ "Nominal (P < 0.05)",
        TRUE           ~ "Non-Significant (NS)"
      ),
      Sig_Tier = factor(Sig_Tier, levels = c("Significant (FDR < 0.05)", "Nominal (P < 0.05)", "Non-Significant (NS)")),
      FDR_Tag = dplyr::case_when(
        FDR_BH < 0.001 ~ sprintf("q=%.1e ***", FDR_BH),
        FDR_BH < 0.01  ~ sprintf("q=%.3f **", FDR_BH),
        FDR_BH < 0.05  ~ sprintf("q=%.3f *", FDR_BH),
        P_Value < 0.05 ~ sprintf("p=%.3f", P_Value),
        TRUE           ~ ""
      )
    )
  
  # Order modules along the y-axis by Current vs. Never standardized effect size
  mod_order <- df_forest %>%
    dplyr::filter(Contrast_Label == "Current vs. Never") %>%
    dplyr::arrange(Beta_Std_SD) %>%
    dplyr::pull(Clean_Module)
  df_forest$Clean_Module <- factor(df_forest$Clean_Module, levels = unique(c(mod_order, df_forest$Clean_Module)))
  
  forest_cols <- c(
    "Significant (FDR < 0.05)" = "#E41A1C",
    "Nominal (P < 0.05)"       = "#FF7F00",
    "Non-Significant (NS)"     = "#7570B3"
  )
  
  p_forest_3way <- ggplot(df_forest, aes(x = Beta_Std_SD, y = Clean_Module, color = Sig_Tier)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey30", linewidth = 0.7) +
    geom_errorbarh(aes(xmin = CI_Low_Std_SD, xmax = CI_High_Std_SD), height = 0.28, linewidth = 0.75) +
    geom_point(size = 2.8) +
    geom_text(aes(x = CI_High_Std_SD, label = FDR_Tag),
              hjust = -0.15, size = 3.0, fontface = "bold", show.legend = FALSE) +
    facet_wrap(~ Contrast_Label, ncol = 3, scales = "free_x") +
    scale_color_manual(values = forest_cols, name = "Significance Tier") +
    scale_x_continuous(expand = expansion(mult = c(0.1, 0.35))) +
    theme_classic(base_size = 12) +
    labs(
      title    = sprintf("AIDA %s (Annotation Level 1): Three-Way Signature Forest Plot", gsub("_", " ", lin)),
      subtitle = "Donor-averaged non-zero scores adjusted for Age, Sex, Ethnicity, and Batch (Standardized Beta / SD + 95% CI)",
      x        = "Standardized Effect Size (Beta / SD_donor)",
      y        = NULL
    ) +
    theme(
      plot.title         = element_text(size = 14, face = "bold"),
      plot.subtitle      = element_text(size = 9.5, color = "grey30", margin = margin(b = 10)),
      strip.background   = element_rect(fill = "grey94", color = "black", linewidth = 0.5),
      strip.text         = element_text(size = 11, face = "bold"),
      axis.text.y        = element_text(size = 10.5, face = "bold", color = "black"),
      axis.text.x        = element_text(size = 9.5, color = "black"),
      axis.title.x       = element_text(size = 11, face = "bold", margin = margin(t = 8)),
      panel.grid.major.y = element_line(color = "grey94", linewidth = 0.4),
      legend.position    = "bottom"
    )
  
  ggsave(
    filename = file.path(out_dir, "Forest_Plots", paste0("ThreeWay_ForestPlot_L1_", safe_lin, ".pdf")),
    plot     = p_forest_3way,
    width    = 14,
    height   = 6.5,
    device   = "pdf"
  )
  
  # ----------------------------------------------------------------------------
  # VISUALIZATION C: MASKED SPLIT UMAPS (ZERO CELLS GREYED OUT IN BACKGROUND)
  # ----------------------------------------------------------------------------
  if (has_umap) {
    umap_base <- cbind(umap_lin, meta_lin)
    
    for (m_name in score_names) {
      det_col <- paste0("NonZero_", m_name)
      pct_nz  <- df_lin_stats$Pct_NonZero_Cells[df_lin_stats$Module == m_name]
      if (length(pct_nz) == 0) next
      
      df_u <- umap_base %>%
        dplyr::mutate(
          Is_NonZero = .data[[det_col]],
          Raw_Score  = .data[[m_name]]
        )
      
      # Winsorize color scale to 5th-95th percentiles strictly within non-zero cells
      nz_vals <- df_u$Raw_Score[df_u$Is_NonZero]
      q_low   <- quantile(nz_vals, 0.05, na.rm = TRUE)
      q_high  <- quantile(nz_vals, 0.95, na.rm = TRUE)
      if (q_low >= q_high) {
        q_low  <- min(nz_vals, na.rm = TRUE)
        q_high <- max(nz_vals, na.rm = TRUE)
      }
      
      # Z-order ensures non-zero expressing cells render above greyed-out zero cells
      df_u <- df_u %>%
        dplyr::mutate(
          Plot_Score = ifelse(Is_NonZero, pmin(pmax(Raw_Score, q_low), q_high), NA_real_)
        ) %>%
        dplyr::arrange(Is_NonZero, Plot_Score)
      
      p_umap_masked <- ggplot() +
        geom_point(
          data  = df_u %>% dplyr::filter(!Is_NonZero),
          aes(x = UMAP_1, y = UMAP_2),
          color = "grey90", size = 0.35, alpha = 0.5
        ) +
        geom_point(
          data  = df_u %>% dplyr::filter(Is_NonZero),
          aes(x = UMAP_1, y = UMAP_2, color = Plot_Score),
          size  = 0.55, alpha = 0.85
        ) +
        facet_wrap(~ past_present, ncol = 3) +
        scale_color_gradientn(
          colors = c("#FEE08B", "#FDAE61", "#F46D43", "#D73027", "#A50026"),
          name   = "Non-Zero Module Score\n(q5–q95 scaled)"
        ) +
        theme_void(base_size = 13) +
        labs(
          title    = sprintf("AIDA %s — %s Enrichment (Non-Zero Cells Highlighted)",
                             gsub("_", " ", lin), gsub("_", " ", m_name)),
          subtitle = sprintf("Grey = 0 detected module genes; Colored = %.1f%% non-zero cells (5th–95th percentile scale)", pct_nz)
        ) +
        theme(
          plot.background  = element_rect(fill = "white", color = NA),
          panel.background = element_rect(fill = "white", color = "grey85", linewidth = 0.5),
          plot.title       = element_text(size = 16, face = "bold", hjust = 0.5, margin = margin(b = 4)),
          plot.subtitle    = element_text(size = 11, color = "grey30", hjust = 0.5, margin = margin(b = 12)),
          strip.text       = element_text(size = 14, face = "bold", margin = margin(b = 8, t = 4)),
          legend.position  = "bottom",
          legend.title     = element_text(size = 11, face = "bold"),
          legend.text      = element_text(size = 10),
          legend.key.width = unit(1.8, "cm"),
          panel.spacing    = unit(1.2, "lines"),
          plot.margin      = margin(15, 15, 15, 15)
        )
      
      umap_base_name <- file.path(out_dir, "Masked_UMAPs", paste0("Masked_SplitUMAP_L1_", safe_lin, "_", m_name))
      ggsave(paste0(umap_base_name, ".pdf"), plot = p_umap_masked, width = 15, height = 6.2, device = "pdf")
      ggsave(paste0(umap_base_name, ".png"), plot = p_umap_masked, width = 15, height = 6.2, dpi = 300)
    }
  }
  
  # Safely release per-lineage temporary plotting objects
  suppressWarnings(rm(plot_df, jitter_df, df_u, umap_base))
  gc()
}

# ==============================================================================
# 6. EXPORT SUPPLEMENTARY TABLES & COMBINED CROSS-LINEAGE 2D FOREST GRID
# ==============================================================================
final_sparsity_df <- dplyr::bind_rows(all_sparsity_stats)
final_reg_df      <- dplyr::bind_rows(all_reg_results) %>%
  dplyr::left_join(
    final_sparsity_df %>% dplyr::select(
      Annotation_Level1, Module, Total_Cells, NonZero_Cells,
      Pct_NonZero_Cells, NonZero_Median, NonZero_IQR
    ),
    by = c("Annotation_Level1", "Module")
  )

write.csv(final_sparsity_df, file.path(out_dir, "Table1_AIDA_L1_NonZero_Sparsity_and_Scale_Metrics.csv"), row.names = FALSE)
write.csv(final_reg_df,      file.path(out_dir, "Table2_AIDA_L1_DonorLevel_3Way_Regression_NonZero_Modules.csv"), row.names = FALSE)

if (nrow(final_reg_df) > 0) {
  df_grid <- final_reg_df %>%
    dplyr::mutate(
      Clean_Lineage = gsub("_", " ", Annotation_Level1),
      Clean_Module  = gsub("_", " ", Module),
      Contrast_Label = factor(
        Contrast,
        levels = c("Current_vs_Never", "Former_vs_Never", "Current_vs_Former"),
        labels = c("Current vs. Never", "Former vs. Never", "Current vs. Former")
      ),
      Sig_Tier = dplyr::case_when(
        FDR_BH < 0.05  ~ "Significant (FDR < 0.05)",
        P_Value < 0.05 ~ "Nominal (P < 0.05)",
        TRUE           ~ "Non-Significant (NS)"
      ),
      Sig_Tier = factor(Sig_Tier, levels = c("Significant (FDR < 0.05)", "Nominal (P < 0.05)", "Non-Significant (NS)")),
      FDR_Tag = dplyr::case_when(
        FDR_BH < 0.001 ~ sprintf("q=%.1e", FDR_BH),
        FDR_BH < 0.05  ~ sprintf("q=%.3f", FDR_BH),
        P_Value < 0.05 ~ sprintf("p=%.3f", P_Value),
        TRUE           ~ ""
      )
    )
  
  p_combined_grid <- ggplot(df_grid, aes(x = Beta_Std_SD, y = Clean_Module, color = Sig_Tier)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey30", linewidth = 0.65) +
    geom_errorbarh(aes(xmin = CI_Low_Std_SD, xmax = CI_High_Std_SD), height = 0.28, linewidth = 0.7) +
    geom_point(size = 2.4) +
    geom_text(aes(label = FDR_Tag), vjust = -0.9, size = 2.5, fontface = "bold", show.legend = FALSE) +
    facet_grid(Clean_Lineage ~ Contrast_Label, scales = "free_x") +
    scale_color_manual(
      values = c("Significant (FDR < 0.05)" = "#E41A1C", "Nominal (P < 0.05)" = "#FF7F00", "Non-Significant (NS)" = "#7570B3"),
      name   = "Significance Tier"
    ) +
    scale_x_continuous(expand = expansion(mult = c(0.14, 0.20))) +
    theme_bw(base_size = 12) +
    labs(
      title    = "AIDA Cohort: Cross-Lineage (Annotation Level 1) Non-Zero Signature Shifts",
      subtitle = "2D Grid across all Annotation_Level1 compartments (rows) and three smoking contrasts (columns); adjusted for Age, Sex, Ethnicity, Batch",
      x        = "Standardized Effect Size (Beta / SD_donor + 95% CI)",
      y        = NULL
    ) +
    theme(
      plot.title         = element_text(size = 15, face = "bold"),
      plot.subtitle      = element_text(size = 10, color = "grey30", margin = margin(b = 12)),
      strip.background   = element_rect(fill = "grey92", color = "black", linewidth = 0.65),
      strip.text.x       = element_text(size = 11.5, face = "bold"),
      strip.text.y       = element_text(size = 11, face = "bold", angle = 0),
      axis.text.y        = element_text(size = 9.5, face = "bold", color = "black"),
      panel.grid.major.y = element_line(color = "grey92", linewidth = 0.4),
      panel.grid.major.x = element_blank(),
      panel.grid.minor   = element_blank(),
      legend.position    = "bottom"
    )
  
  n_lin <- length(unique(df_grid$Clean_Lineage))
  ggsave(
    filename  = file.path(out_dir, "Forest_Plots", "ThreeWay_ForestPlot_All_Annotation_Level1_CombinedGrid.pdf"),
    plot      = p_combined_grid,
    width     = 14.5,
    height    = max(8, n_lin * 2.8 + 2.2),
    device    = "pdf",
    limitsize = FALSE
  )
}

cat("\n==============================================================================\n")
cat("FULL AIDA ANNOTATION_LEVEL1 PIPELINE COMPLETE! Results saved in:\n")
cat(sprintf("  -> %s/\n", out_dir))
cat("==============================================================================\n")