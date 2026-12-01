################################################################################
# PROJECT:     AIDA-Smoking-Signature (https://github.com/AC1-2020/AIDA-Smoking-Signature)
# SCRIPT:      Run_Smoking_Ethnicity_Interaction_ANCOVA.R
# DESCRIPTION: Tiered Type-III ANCOVA pipeline testing whether smoking-associated
#              shifts in log10-transformed immune cell proportions vary across
#              Asian ethnicities (Smoking x Ethnicity interaction) while
#              controlling for Age and Sex (AIDA v2, N = 588 Asian donors).
#
#              Workflow Steps:
#              1. Metadata sanitization, exclusion of European controls & invalid
#                 smoking records, and droplevels() pruning of empty factor levels.
#              2. Donor-level sequencing depth QC (>= 800 total clean cells/donor).
#              3. Complete donor x cell-type proportion matrix with zero-count
#                 completion and variance-stabilizing log10(Proportion + 1e-6).
#              4. Tiered Type-III ANCOVA (car::Anova with sum-to-zero contrasts):
#                 - Tier 1 (Interaction Model): Fitted when all Smoking x Ethnicity
#                   cells have >= 2 donors (Log10Prop ~ Age + Sex + past_present * Ethnicity).
#                 - Tier 2 (Additive Fallback): Fitted when sparse strata (e.g.,
#                   Thai cohort with 0 Current smokers) prevent interaction estimation
#                   (Log10Prop ~ Age + Sex + Ethnicity + past_present).
#              5. Benjamini-Hochberg FDR adjustment & CSV export.
# INPUT:       `df_AIDA_metadata` in R environment (or "aida_v2_metadata_final25.csv")
# OUTPUT:      "Interaction_ANCOVA_Results/Smoking_Ethnicity_Interaction_Analysis_ANCOVA.csv"
################################################################################

# ==============================================================================
# 0. LOAD REQUIRED PACKAGES & CONFIGURE OUTPUT DIRECTORY
# ==============================================================================
suppressPackageStartupMessages({
  library(dplyr)   # Data manipulation, grouping, and table joins
  library(tidyr)   # Zero-count donor x cell-type grid completion (tidyr::complete)
  library(car)     # Type-III Analysis of Covariance (car::Anova)
  library(rlang)   # Tidy evaluation helpers (!!rlang::sym)
})

# Enforce sum-to-zero contrasts required for exact Type-III ANOVA main-effect F-tests
old_contrasts <- options(contrasts = c("contr.sum", "contr.poly"))
on.exit(options(old_contrasts), add = TRUE)

# Create structured output directory
out_dir <- "Interaction_ANCOVA_Results"
dir.create(out_dir, showWarnings = FALSE)

# Load metadata from disk if `df_AIDA_metadata` is not already in the workspace
if (!exists("df_AIDA_metadata")) {
  meta_file <- "aida_v2_metadata_final25.csv"
  if (!file.exists(meta_file)) {
    stop("Object `df_AIDA_metadata` not found in workspace and 'aida_v2_metadata_final25.csv' not found on disk.")
  }
  df_AIDA_metadata <- read.csv(meta_file, stringsAsFactors = FALSE)
}

# ==============================================================================
# 1. QC STEP A: STRICT METADATA CLEANING & LEVEL PRUNING
# ==============================================================================
cat("1. Cleaning metadata, excluding European controls, and pruning ghost factor levels...\n")

cell_type_col    <- "Annotation_Level3"
valid_smoking    <- c("Never", "Former", "Current")
exclude_patterns <- "^flagged_|^lagged_|_unknown$|^Platelet$|^CD34_HSPC$"

df_filtered <- df_AIDA_metadata %>%
  dplyr::mutate(
    Age          = as.numeric(Age),
    Sex          = trimws(as.character(Sex)),
    past_present = trimws(as.character(past_present)),
    Ethnicity    = trimws(as.character(Ethnicity)),
    CellType_Tmp = trimws(as.character(.data[[cell_type_col]]))
  ) %>%
  # Exclude non-Asian controls, missing smoking categories, and technical clusters
  dplyr::filter(
    !Ethnicity %in% c("European", "Caucasian"),
    past_present %in% valid_smoking,
    !is.na(CellType_Tmp),
    !grepl(exclude_patterns, CellType_Tmp),
    !is.na(Age),
    !is.na(Sex)
  ) %>%
  dplyr::mutate(
    Sex          = factor(Sex),
    past_present = factor(past_present, levels = c("Never", "Former", "Current")),
    Ethnicity    = factor(Ethnicity)
  ) %>%
  # Critical: Remove unused factor levels ("ghost" levels) to prevent rank deficiency
  droplevels()

# ==============================================================================
# 2. QC STEP B: DONOR-LEVEL SEQUENCING DEPTH FILTERING (>= 800 CELLS)
# ==============================================================================
cat("2. Enforcing minimum sequencing depth (>= 800 clean cells per donor)...\n")

donor_counts <- df_filtered %>%
  dplyr::group_by(DCP_ID) %>%
  dplyr::summarise(total_cells = dplyr::n(), .groups = "drop") %>%
  dplyr::filter(total_cells >= 800)

df_filtered <- df_filtered %>%
  dplyr::filter(DCP_ID %in% donor_counts$DCP_ID) %>%
  droplevels()

# Extract one-row-per-donor demographic table
donor_meta <- df_filtered %>%
  dplyr::select(DCP_ID, Age, Sex, Ethnicity, past_present) %>%
  dplyr::distinct(DCP_ID, .keep_all = TRUE) %>%
  dplyr::inner_join(donor_counts, by = "DCP_ID")

cat(sprintf("   Retained %d cells across %d quality-controlled Asian donors.\n",
            nrow(df_filtered), nrow(donor_meta)))

# ==============================================================================
# 3. QC STEP C: COMPLETE CELL-TYPE PROPORTION MATRIX (WITH ZERO-COUNT DONORS)
# ==============================================================================
cat("3. Building complete donor x cell-type proportion matrix...\n")

vec_unique_celltypes <- sort(unique(df_filtered$CellType_Tmp))

# Count cells per donor and cell type, then expand across all donor x celltype pairs
# so donors with 0 cells of a rare subset receive count = 0 (Log10Prop = -6)
df_model_base <- df_filtered %>%
  dplyr::group_by(DCP_ID, CellType = CellType_Tmp) %>%
  dplyr::summarise(count = dplyr::n(), .groups = "drop") %>%
  tidyr::complete(
    DCP_ID   = donor_meta$DCP_ID,
    CellType = vec_unique_celltypes,
    fill     = list(count = 0)
  ) %>%
  dplyr::inner_join(donor_meta, by = "DCP_ID") %>%
  dplyr::mutate(
    Proportion = count / total_cells,
    Log10Prop  = log10(Proportion + 1e-6)  # Pseudocount prevents -Inf and stabilizes variance
  )

# ==============================================================================
# 4. TIERED TYPE-III ANCOVA & SMOKING x ETHNICITY INTERACTION PIPELINE
# ==============================================================================
cat("4. Running Tiered Type-III ANCOVA (Interaction Model with Additive Fallback)...\n")

interaction_results <- list()

for (str_celltype in vec_unique_celltypes) {
  df_cell <- df_model_base %>%
    dplyr::filter(CellType == str_celltype) %>%
    droplevels()
  
  # Diagnostic contingency check across Smoking Status x Ethnicity strata
  group_check <- table(df_cell$past_present, df_cell$Ethnicity)
  
  # QC Tier 1: Fit full interaction model only when all 3 smoking tiers and >= 2
  # ethnicities are present with >= 2 donors per Smoking x Ethnicity cell
  has_full_design <- (nrow(group_check) == 3) &&
                     (ncol(group_check) >= 2) &&
                     all(group_check >= 2)
  
  if (has_full_design) {
    fit_res <- tryCatch({
      fit       <- lm(Log10Prop ~ Age + Sex + past_present * Ethnicity, data = df_cell)
      anova_res <- car::Anova(fit, type = "III")
      
      data.frame(
        CellType      = str_celltype,
        N_Donors      = nrow(df_cell),
        N_Ethnicities = ncol(group_check),
        Method        = "Interaction_Model",
        Interaction_P = anova_res["past_present:Ethnicity", "Pr(>F)"],
        Smoking_P     = anova_res["past_present", "Pr(>F)"],
        Ethnicity_P   = anova_res["Ethnicity", "Pr(>F)"],
        stringsAsFactors = FALSE
      )
    }, error = function(e) NULL)
    
    if (!is.null(fit_res)) {
      interaction_results[[str_celltype]] <- fit_res
    }
    
  } else {
    # QC Tier 2: Additive Model fallback when sparse strata (e.g., Thai subcohort
    # with 0 Current smokers) preclude estimating the interaction term
    message(sprintf("   [Tier 2 Additive Fallback] %s — sparse Smoking x Ethnicity cell(s).", str_celltype))
    
    add_res <- tryCatch({
      fit_additive <- lm(Log10Prop ~ Age + Sex + Ethnicity + past_present, data = df_cell)
      anova_add    <- car::Anova(fit_additive, type = "III")
      
      data.frame(
        CellType      = str_celltype,
        N_Donors      = nrow(df_cell),
        N_Ethnicities = ncol(group_check),
        Method        = "Additive_Model",
        Interaction_P = NA_real_,
        Smoking_P     = anova_add["past_present", "Pr(>F)"],
        Ethnicity_P   = anova_add["Ethnicity", "Pr(>F)"],
        stringsAsFactors = FALSE
      )
    }, error = function(e) NULL)
    
    if (!is.null(add_res)) {
      interaction_results[[str_celltype]] <- add_res
    }
  }
}

# ==============================================================================
# 5. APPLY MULTIPLE-TESTING CORRECTION (BH-FDR) & EXPORT RESULTS
# ==============================================================================
df_interaction_final <- dplyr::bind_rows(interaction_results) %>%
  dplyr::mutate(
    Interaction_FDR_BH = p.adjust(Interaction_P, method = "BH"),
    Smoking_FDR_BH     = p.adjust(Smoking_P, method = "BH"),
    Ethnicity_FDR_BH   = p.adjust(Ethnicity_P, method = "BH")
  ) %>%
  dplyr::arrange(Interaction_P, Smoking_P)

cat("\n--- Top ANCOVA / Interaction Results Preview ---\n")
print(head(df_interaction_final, 10))

out_csv <- file.path(out_dir, "Smoking_Ethnicity_Interaction_Analysis_ANCOVA.csv")
write.csv(df_interaction_final, out_csv, row.names = FALSE)

cat(sprintf("\nAnalysis complete! Results saved to '%s'.\n", out_csv))