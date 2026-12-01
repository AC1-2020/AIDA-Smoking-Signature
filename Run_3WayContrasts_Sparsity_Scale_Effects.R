################################################################################
# PROJECT:     AIDA-Smoking-Signature (https://github.com/AC1-2020/AIDA-Smoking-Signature)
# SCRIPT:      Run_3WayContrasts_Sparsity_Scale_Effects.R
# DESCRIPTION: Fine-grained single-cell sparsity, distribution scale, and
#              donor-level 3-way regression workflow across Annotation_Level3
#              and Annotation_Level4 immune subsets (AIDA v2, N = 588 Asian donors).
#
#              Workflow Steps:
#              1. Cohort QC & metadata sanitization (N = 588 Asian donors, >=800 cells).
#              2. Compute 10 transcriptional module scores (Seurat::AddModuleScore)
#                 and per-cell raw/normalized detection flags (>0 expression).
#              3. Enforce >= 70 cells per donor within each Annotation_Level3 and
#                 Annotation_Level4 subset, and require >= 5 donors per smoking group.
#              4. Quantify single-cell sparsity (% gene detected, % score > 0) and
#                 scale/variance (Min, Max, Mean, SD, Median, IQR).
#              5. Fit donor-level covariate-adjusted OLS models across all three
#                 pairwise smoking contrasts (Current vs. Never, Former vs. Never,
#                 Current vs. Former), reporting raw Beta, 95% CI, variance-
#                 standardized effect sizes (Beta / Donor_SD), and BH-FDR.
#              6. Export master supplementary CSV and 3-way dual-panel PDFs.
# INPUT:       Full AIDA v2 Seurat Object ("aida-v2-final-26.rds")
################################################################################

# ==============================================================================
# 0. LOAD REQUIRED PACKAGES & CONFIGURE OUTPUT DIRECTORY
# ==============================================================================
suppressPackageStartupMessages({
  library(Seurat)     # Single-cell object handling & AddModuleScore
  library(Matrix)     # Sparse matrix operations (colSums) for fast gene detection
  library(dplyr)      # Data manipulation and donor-level aggregation
  library(tidyr)      # Data reshaping utilities
  library(broom)      # Tidy extraction of linear model estimates & 95% CIs
  library(ggplot2)    # Publication-grade plotting
  library(patchwork)  # Multi-panel figure composition
  library(rlang)      # Tidy evaluation (.data pronoun)
})

# Create structured output directory for tables and vector PDF figures
out_dir <- "Reviewer3_3Way_Sparsity_Scale_Results"
dir.create(out_dir, showWarnings = FALSE)

# Minimum cells required per donor within each Annotation_Level3 / Level4 subset
MIN_CELLS_PER_DONOR <- 70

# ==============================================================================
# 1. LOAD SEURAT OBJECT & APPLY COHORT QC (N = 588 ASIAN DONORS)
# ==============================================================================
cat("1. Loading AIDA Seurat object and applying cohort QC...\n")
AIDA <- readRDS("aida-v2-final-26.rds")

meta <- AIDA@meta.data
meta$barcode_name <- rownames(meta)

# Standardize demographic, technical, and annotation metadata columns
meta <- meta %>%
  dplyr::mutate(
    Age               = as.numeric(Age),
    Sex               = trimws(as.character(Sex)),
    Ethnicity         = trimws(as.character(Ethnicity)),
    Batch             = trimws(as.character(Batch)),
    past_present      = trimws(as.character(past_present)),
    Annotation_Level3 = trimws(as.character(Annotation_Level3)),
    Annotation_Level4 = trimws(as.character(Annotation_Level4))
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

# Subset Seurat object to QC-passed cells and release raw object memory
AIDA_clean <- subset(AIDA, cells = meta_clean$barcode_name)
AIDA_clean@meta.data <- meta_clean[colnames(AIDA_clean), , drop = FALSE]
rownames(AIDA_clean@meta.data) <- AIDA_clean@meta.data$barcode_name
rm(AIDA, meta)
gc()

# Extract one-row-per-donor covariate table
donor_covars <- meta_clean %>%
  dplyr::select(DCP_ID, Country, Ethnicity, Age, Sex, Batch, past_present) %>%
  dplyr::distinct(DCP_ID, .keep_all = TRUE)

cat(sprintf("Analytical Cohort: %d cells across %d unique donors.\n",
            ncol(AIDA_clean), nrow(donor_covars)))

# ==============================================================================
# 2. COMPUTE 10 MODULE SCORES & DETECTION INDICATORS ON RNA ASSAY
# ==============================================================================
cat("2. Computing 10 transcriptional module scores and non-zero detection rates...\n")
DefaultAssay(AIDA_clean) <- "RNA"

# Curated transcriptional signatures (official HGNC gene symbols)
gene_modules <- list(
  "Type_I_IFN"       = c("ISG15", "IFI44L", "IFI44", "IFIT1", "IFIT3", "MX1", "MX2", "OAS1", "RSAD2", "IFI6"),
  "Type_II_IFN"      = c("GBP1", "GBP2", "IRF1", "STAT1", "IDO1", "PSMB9", "HLA-DRA", "CXCL9", "CXCL10"),
  "HSP_Stress"       = c("HSPA1A", "HSPA1B", "HSP90AA1", "HSPH1", "DNAJB1", "HSPE1"),
  "Senescence"       = c("CDKN2A", "CDKN1A", "GLB1", "TP53", "CCL2", "IL6", "MMP3"),
  "Cytotoxicity"     = c("GZMB", "GZMA", "PRF1", "GNLY", "NKG7", "GZMH", "FGFBP2", "KLRG1"),
  "Exhaustion"       = c("PDCD1", "TIGIT", "LAG3", "HAVCR2", "CTLA4", "TOX", "PRDM1"),
  "Th17_Signature"   = c("RORC", "IL17A", "CCR6", "IL23R", "STAT3"),
  "TLR_Signaling"    = c("TLR2", "TLR4", "MYD88", "IRAK1", "TRAF6", "NFKB1"),
  "Pro_Inflammatory" = c("IL1B", "TNF", "IL6", "CXCL8", "CCL3", "CCL4", "NLRP3"),
  "Treg_Signature"   = c("FOXP3", "IL2RA", "IKZF2", "CTLA4", "TIGIT")
)

# Intersect module gene lists with features present in the RNA assay
gene_modules_present <- lapply(gene_modules, function(g) intersect(g, rownames(AIDA_clean)))
gene_modules_present <- gene_modules_present[sapply(gene_modules_present, length) > 0]
module_names <- names(gene_modules_present)

# Compute background-subtracted module scores (ctrl = 30 expression bins)
AIDA_clean <- AddModuleScore(
  object   = AIDA_clean,
  features = gene_modules_present,
  name     = "Rev3Mod_",
  ctrl     = 30
)

# Extract normalized RNA data matrix (Seurat v5 layer syntax)
rna_data <- GetAssayData(AIDA_clean, assay = "RNA", layer = "data")

# Map clean module names and record binary detection (>= 1 module gene > 0)
for (i in seq_along(module_names)) {
  m_name <- module_names[i]
  genes  <- gene_modules_present[[m_name]]
  
  AIDA_clean@meta.data[[m_name]] <- AIDA_clean@meta.data[[paste0("Rev3Mod_", i)]]
  
  AIDA_clean@meta.data[[paste0("Detected_", m_name)]] <- if (length(genes) > 1) {
    Matrix::colSums(rna_data[genes, , drop = FALSE] > 0) > 0
  } else {
    as.numeric(rna_data[genes, ]) > 0
  }
}

# Extract scored metadata table and free large single-cell objects to conserve RAM
meta_scored <- AIDA_clean@meta.data
rm(AIDA_clean, rna_data, meta_clean)
gc()

# ==============================================================================
# 3. FUNCTION: EVALUATE SPARSITY, SCALE, VARIANCE & 3-WAY DONOR-LEVEL EFFECTS
#    Enforcing minimum 70 cells per donor per subset (Annotation_Level3 & Level4)
# ==============================================================================
#' Quantify single-cell sparsity, distribution scale, and donor-level 3-way
#' covariate-adjusted smoking effects across all qualifying subsets in an
#' annotation tier.
#'
#' @param meta_df     Cell-level metadata containing module scores & detection flags
#' @param covar_df    One-row-per-donor demographic & technical covariate table
#' @param annot_col   Metadata column name ("Annotation_Level3" or "Annotation_Level4")
#' @param level_label Output label for the annotation tier
#' @param min_cells   Minimum cells required per donor within each cell subset
#' @return            A tibble of sparsity, scale, and 3-way regression statistics
analyze_level_sparsity_and_3way_effects <- function(meta_df, covar_df, annot_col,
                                                    level_label, min_cells = 70) {
  cat(sprintf("\n3. Analyzing %s across 3 pairwise contrasts (min %d cells/donor)...\n",
              annot_col, min_cells))
  
  # Exclude technical, low-quality, unknown, platelet, and progenitor clusters
  all_clusters <- unique(meta_df[[annot_col]])
  clean_clusters <- sort(all_clusters[
    !is.na(all_clusters) &
    !grepl("^flagged_|^lagged_|_unknown$|^Platelet$|^CD34_HSPC$", all_clusters)
  ])
  
  results_list <- list()
  
  for (ct in clean_clusters) {
    sub_ct <- meta_df %>% dplyr::filter(.data[[annot_col]] == ct)
    
    # Step 3A: Enforce >= min_cells (70) per donor within this specific cell subset
    valid_donors <- sub_ct %>%
      dplyr::group_by(DCP_ID) %>%
      dplyr::summarise(n_ct = dplyr::n(), .groups = "drop") %>%
      dplyr::filter(n_ct >= min_cells)
    
    if (nrow(valid_donors) < 15) next
    
    sub_ct_filt <- sub_ct %>% dplyr::filter(DCP_ID %in% valid_donors$DCP_ID)
    
    # Step 3B: Aggregate single-cell module scores to donor-level means
    #          (eliminates single-cell pseudo-replication)
    donor_means <- sub_ct_filt %>%
      dplyr::group_by(DCP_ID) %>%
      dplyr::summarise(
        dplyr::across(dplyr::all_of(module_names), \(x) mean(x, na.rm = TRUE)),
        .groups = "drop"
      ) %>%
      dplyr::inner_join(covar_df, by = "DCP_ID")
    
    # Require all 3 smoking groups (Never, Former, Current) with >= 5 donors each
    grp_counts <- table(donor_means$past_present)
    if (!all(c("Never", "Former", "Current") %in% names(grp_counts)) ||
        any(grp_counts[c("Never", "Former", "Current")] < 5)) next
    
    for (m_name in module_names) {
      sc_vec  <- sub_ct_filt[[m_name]]
      det_vec <- sub_ct_filt[[paste0("Detected_", m_name)]]
      
      # Step 3C: Single-Cell Sparsity, Scale & Variance Metrics
      n_cells_total <- length(sc_vec)
      pct_gene_det  <- mean(det_vec, na.rm = TRUE) * 100
      pct_score_pos <- mean(sc_vec > 0, na.rm = TRUE) * 100
      sc_min        <- min(sc_vec, na.rm = TRUE)
      sc_max        <- max(sc_vec, na.rm = TRUE)
      sc_mean       <- mean(sc_vec, na.rm = TRUE)
      sc_sd         <- sd(sc_vec, na.rm = TRUE)
      sc_median     <- median(sc_vec, na.rm = TRUE)
      sc_iqr        <- IQR(sc_vec, na.rm = TRUE)
      
      # Step 3D: Donor-Level Covariate-Adjusted 3-Way Contrasts
      df_mod <- donor_means %>%
        dplyr::select(Score = dplyr::all_of(m_name), past_present, Age, Sex, Ethnicity, Batch) %>%
        na.omit() %>%
        droplevels()
      
      if (length(unique(df_mod$past_present)) < 3) next
      
      # Compute inter-donor SD for unitless variance-standardized effect sizes (Beta / SD)
      donor_sd <- sd(df_mod$Score, na.rm = TRUE)
      if (is.na(donor_sd) || donor_sd == 0) donor_sd <- 1
      
      # Dynamically retain multi-level covariates to avoid rank deficiency
      covars <- c("Age", "Sex", "Ethnicity", "Batch")
      active_covars <- covars[sapply(df_mod[covars], function(x) length(unique(x)) > 1)]
      fml <- as.formula(paste0("Score ~ past_present + ", paste(active_covars, collapse = " + ")))
      
      # Model Fit 1: Reference = "Never" -> Current vs. Never & Former vs. Never
      df_mod$past_present <- factor(df_mod$past_present, levels = c("Never", "Former", "Current"))
      fit_never <- tryCatch(lm(fml, data = df_mod), error = function(e) NULL)
      if (is.null(fit_never)) next
      
      res_never <- broom::tidy(fit_never, conf.int = TRUE) %>%
        dplyr::filter(term %in% c("past_presentCurrent", "past_presentFormer")) %>%
        dplyr::mutate(Contrast = ifelse(term == "past_presentCurrent", "Current_vs_Never", "Former_vs_Never"))
      
      # Model Fit 2: Re-level Reference = "Former" -> Current vs. Former
      df_mod$past_present <- factor(df_mod$past_present, levels = c("Former", "Never", "Current"))
      fit_former <- tryCatch(lm(fml, data = df_mod), error = function(e) NULL)
      if (is.null(fit_former)) next
      
      res_former <- broom::tidy(fit_former, conf.int = TRUE) %>%
        dplyr::filter(term == "past_presentCurrent") %>%
        dplyr::mutate(Contrast = "Current_vs_Former")
      
      # Combine all 3 contrasts for this cell subset & transcriptional signature
      res_all_3 <- dplyr::bind_rows(res_never, res_former) %>%
        dplyr::transmute(
          Annotation_Level       = level_label,
          CellType               = ct,
          Signature              = m_name,
          Contrast               = Contrast,
          N_Qualifying_Donors    = nrow(df_mod),
          N_Current_Donors       = sum(df_mod$past_present == "Current"),
          N_Former_Donors        = sum(df_mod$past_present == "Former"),
          N_Never_Donors         = sum(df_mod$past_present == "Never"),
          N_Cells_Analyzed       = n_cells_total,
          Pct_Cells_GeneDetected = round(pct_gene_det, 2),
          Pct_Cells_Score_Pos    = round(pct_score_pos, 2),
          SC_Scale_Range         = sprintf("[%.3f, %.3f]", sc_min, sc_max),
          SC_Mean                = sc_mean,
          SC_SD                  = sc_sd,
          SC_Median              = sc_median,
          SC_IQR                 = sc_iqr,
          Donor_Mean_SD          = donor_sd,
          Beta                   = estimate,
          SE                     = std.error,
          CI_95_Low              = conf.low,
          CI_95_High             = conf.high,
          Std_Beta_SD_Units      = estimate / donor_sd,
          Std_CI_Low             = conf.low / donor_sd,
          Std_CI_High            = conf.high / donor_sd,
          P_Value                = p.value
        )
      
      results_list[[length(results_list) + 1]] <- res_all_3
    }
  }
  
  if (length(results_list) == 0) return(tibble::tibble())
  
  # Apply Benjamini-Hochberg FDR independently within each pairwise contrast
  dplyr::bind_rows(results_list) %>%
    dplyr::group_by(Contrast) %>%
    dplyr::mutate(FDR_BH = p.adjust(P_Value, method = "BH")) %>%
    dplyr::ungroup()
}

# Execute across both Annotation_Level3 and Annotation_Level4 tiers
res_L3 <- analyze_level_sparsity_and_3way_effects(
  meta_scored, donor_covars, "Annotation_Level3", "Annotation_Level3", min_cells = MIN_CELLS_PER_DONOR
)
res_L4 <- analyze_level_sparsity_and_3way_effects(
  meta_scored, donor_covars, "Annotation_Level4", "Annotation_Level4", min_cells = MIN_CELLS_PER_DONOR
)

df_master_rev3 <- dplyr::bind_rows(res_L3, res_L4) %>%
  dplyr::arrange(Annotation_Level, Contrast, FDR_BH)

out_csv <- file.path(out_dir, "Supplementary_Table_ModuleScore_3Way_Sparsity_Scale_Effects.csv")
write.csv(df_master_rev3, out_csv, row.names = FALSE)
cat(sprintf("\nSaved Master 3-Way Table: %s\n", out_csv))

# ==============================================================================
# 4. VISUALIZATION: 3-WAY COMPARATIVE SPARSITY & STANDARDIZED EFFECT PLOT
# ==============================================================================
cat("4. Generating 3-way publication-grade PDF visualizations...\n")

#' Render dual-panel diagnostic figure combining:
#'   Panel A: Single-cell non-zero detection rate heatmap (% cells >= 1 gene > 0)
#'   Panel B: 3-way faceted dot-heatmap of variance-standardized smoking effects
plot_rev3_3way_diagnostics <- function(df_sub, level_title, out_pdf) {
  df_p <- df_sub %>%
    dplyr::mutate(
      Clean_CT  = gsub("_", " ", CellType),
      Clean_Sig = gsub("_", " ", Signature),
      Contrast_Label = factor(
        Contrast,
        levels = c("Current_vs_Never", "Former_vs_Never", "Current_vs_Former"),
        labels = c("Current vs. Never", "Former vs. Never", "Current vs. Former")
      ),
      Sig_Flag  = dplyr::case_when(
        FDR_BH < 0.05  ~ "FDR < 0.05",
        P_Value < 0.05 ~ "Nominal P < 0.05",
        TRUE           ~ "NS"
      ),
      Sig_Flag  = factor(Sig_Flag, levels = c("FDR < 0.05", "Nominal P < 0.05", "NS"))
    )
  
  # Panel A: Single-cell detection rate heatmap (shared across contrasts)
  df_sparsity_unique <- df_p %>%
    dplyr::distinct(Clean_CT, Clean_Sig, Pct_Cells_GeneDetected)
  
  p_sparsity <- ggplot(df_sparsity_unique, aes(x = Clean_Sig, y = Clean_CT, fill = Pct_Cells_GeneDetected)) +
    geom_tile(color = "white", linewidth = 0.4) +
    geom_text(aes(label = sprintf("%.0f%%", Pct_Cells_GeneDetected)), size = 2.6, color = "black") +
    scale_fill_gradientn(
      colours = c("#F7FBFF", "#6BAED6", "#08519C"),
      limits  = c(0, 100),
      name    = "% Cells Expressing\n>=1 Signature Gene"
    ) +
    theme_minimal(base_size = 11) +
    labs(
      title = "A. Single-Cell Detection Rate",
      x     = NULL,
      y     = NULL
    ) +
    theme(
      plot.title      = element_text(size = 12, face = "bold"),
      axis.text.x     = element_text(angle = 40, hjust = 1, face = "bold", color = "black", size = 9),
      axis.text.y     = element_text(face = "bold", color = "black", size = 9.5),
      panel.grid      = element_blank(),
      legend.position = "bottom"
    )
  
  # Panel B: 3-Way Faceted Variance-Standardized Effect Plot
  p_std_3way <- ggplot(df_p, aes(x = Clean_Sig, y = Clean_CT)) +
    geom_point(aes(size = abs(Std_Beta_SD_Units), fill = Std_Beta_SD_Units, color = Sig_Flag),
               shape = 21, stroke = 1.0) +
    facet_wrap(~ Contrast_Label, ncol = 3) +
    scale_fill_gradient2(
      low = "#3C5488FF", mid = "white", high = "#E64B35FF", midpoint = 0,
      name = "Standardized Beta\n(Donor SD Units)"
    ) +
    scale_color_manual(
      values = c("FDR < 0.05" = "black", "Nominal P < 0.05" = "grey45", "NS" = "grey85"),
      name   = "Significance"
    ) +
    scale_size_continuous(range = c(1.2, 5.5), name = "|Standardized Beta|") +
    theme_bw(base_size = 11) +
    labs(
      title = "B. Variance-Standardized Smoking Effect Sizes Across All Three Comparisons",
      x     = NULL,
      y     = NULL
    ) +
    theme(
      plot.title       = element_text(size = 12, face = "bold"),
      strip.background = element_rect(fill = "grey92", color = "black", linewidth = 0.6),
      strip.text       = element_text(size = 10.5, face = "bold"),
      axis.text.x      = element_text(angle = 40, hjust = 1, face = "bold", color = "black", size = 8.5),
      axis.text.y      = element_blank(),
      axis.ticks.y     = element_blank(),
      legend.position  = "bottom"
    )
  
  n_ct  <- length(unique(df_p$Clean_CT))
  fig_h <- max(6.8, n_ct * 0.36 + 3.0)
  
  p_comb <- (p_sparsity | p_std_3way) +
    plot_layout(widths = c(1.15, 2.85)) +
    plot_annotation(
      title    = sprintf("%s: Signature Detection Sparsity & 3-Way Standardized Effect Sizes", level_title),
      subtitle = sprintf("Donors with >= %d cells per subset; donor-level linear models adjusted for Age, Sex, Ethnicity & Batch",
                         MIN_CELLS_PER_DONOR),
      theme    = theme(
        plot.title    = element_text(size = 14, face = "bold"),
        plot.subtitle = element_text(size = 10, color = "grey30")
      )
    )
  
  ggsave(out_pdf, plot = p_comb, width = 18, height = fig_h, device = "pdf", limitsize = FALSE)
  cat(sprintf("Saved 3-Way PDF: %s\n", out_pdf))
}

if (nrow(res_L3) > 0) {
  plot_rev3_3way_diagnostics(
    res_L3, "Annotation Level 3",
    file.path(out_dir, "Figure_Reviewer3_3Way_Sparsity_and_StdEffects_L3.pdf")
  )
}
if (nrow(res_L4) > 0) {
  plot_rev3_3way_diagnostics(
    res_L4, "Annotation Level 4",
    file.path(out_dir, "Figure_Reviewer3_3Way_Sparsity_and_StdEffects_L4.pdf")
  )
}