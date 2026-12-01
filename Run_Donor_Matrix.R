################################################################################
# PROJECT:     AIDA-Smoking-Signature (https://github.com/AC1-2020/AIDA-Smoking-Signature)
# SCRIPT:      Run_Donor_Matrix.R
# DESCRIPTION: Reconciles donor filtering steps from raw AIDA v2 metadata to the
#              final analytical cohort (N = 588 Asian donors across 7 national/
#              ethnic strata) and generates Supplementary Table 1:
#              - Raw metadata rows (N = 669) -> Unique donors (N = 625)
#              - Exclude European/Caucasian controls (n = 6) -> N = 619
#              - Exclude missing/unclassified smoking status (n = 31) -> N = 588
#              - Documents Thai subcohort composition (0 Current, 2 Former, 57 Never)
#              - Computes smoking-stratified age distributions (Mean ± SD) and
#                sex breakdown (% Male) per Country and Self-reported Ethnicity.
# INPUT:       Donor metadata CSV ("aida_v2_metadata_final26.csv")
# OUTPUT:      "Donor_Cohort_Summary_Results/Supplementary_Table_1_Donor_Matrix.csv"
################################################################################

# ==============================================================================
# 0. LOAD REQUIRED PACKAGES & CONFIGURE PATHS
# ==============================================================================
suppressPackageStartupMessages({
  library(dplyr)   # Data manipulation, deduplication, and grouped summaries
  library(tidyr)   # Data reshaping utilities
  library(tibble)  # Tidy data frame construction
})

# Relative input path (place metadata CSV in working directory or update path)
metadata_path <- "aida_v2_metadata_final25.csv"
if (!file.exists(metadata_path)) {
  stop(sprintf(
    "Metadata file '%s' not found in working directory (%s). Please update 'metadata_path'.",
    metadata_path, getwd()
  ))
}

# Create structured output directory
out_dir <- "Donor_Cohort_Summary_Results"
dir.create(out_dir, showWarnings = FALSE)

# ==============================================================================
# 1. READ & SANITIZE RAW METADATA
# ==============================================================================
cat("1. Reading raw AIDA donor metadata...\n")
meta <- read.csv(metadata_path, stringsAsFactors = FALSE)
cat(sprintf("   Total rows in raw metadata: %d\n", nrow(meta)))

# Deduplicate to unique biological donors (DCP_ID) and standardize field types
meta_clean <- meta %>%
  dplyr::distinct(DCP_ID, .keep_all = TRUE) %>%
  dplyr::mutate(
    Age          = as.numeric(Age),
    Sex          = trimws(as.character(Sex)),
    past_present = trimws(as.character(past_present)),
    Ethnicity    = trimws(as.character(Ethnicity)),
    Country      = trimws(as.character(Country))
  )

cat(sprintf("   Unique biological donors before exclusions: %d\n", nrow(meta_clean)))

# ==============================================================================
# 2. APPLY COHORT EXCLUSION CRITERIA & LOG ATTRITION COUNTS
# ==============================================================================
# Step 2A: Exclude non-Asian European/Caucasian reference controls
meta_asian <- meta_clean %>%
  dplyr::filter(!Ethnicity %in% c("European", "Caucasian"))

n_euro_excluded <- nrow(meta_clean) - nrow(meta_asian)
cat(sprintf("   Excluded European/Caucasian controls: %d (Remaining: %d)\n",
            n_euro_excluded, nrow(meta_asian)))

# Step 2B: Exclude donors with missing or unclassified smoking status
valid_smoking <- c("Never", "Former", "Current")
meta_final <- meta_asian %>%
  dplyr::filter(past_present %in% valid_smoking)

n_missing_smoking <- nrow(meta_asian) - nrow(meta_final)
cat(sprintf("   Excluded due to missing/unclassified smoking data: %d\n", n_missing_smoking))
cat(sprintf("   Final analytical cohort size: %d Asian donors\n", nrow(meta_final)))

# ==============================================================================
# 3. HELPER FUNCTIONS FOR STRATIFIED AGE & SEX FORMATTING
# ==============================================================================
#' Format "Mean ± SD" safely for vectors of length >= 1
format_mean_sd <- function(x) {
  x_valid <- x[!is.na(x)]
  if (length(x_valid) == 0) return("NA")
  if (length(x_valid) == 1) return(sprintf("%.1f ± NA", mean(x_valid)))
  sprintf("%.1f ± %.1f", mean(x_valid), sd(x_valid))
}

#' Format count and age distribution "n (Mean ± SD)" for a given smoking tier
#' Handles zero-count strata (e.g., Thai Current smokers, Indian Former smokers)
format_strata <- function(sub_df, status) {
  df_sub  <- sub_df %>% dplyr::filter(past_present == status)
  n_count <- nrow(df_sub)
  if (n_count == 0) {
    return("0 (NA)")
  }
  sprintf("%d (%s)", n_count, format_mean_sd(df_sub$Age))
}

# ==============================================================================
# 4. GENERATE DONOR SUMMARY MATRIX BY COUNTRY & SELF-REPORTED ETHNICITY
# ==============================================================================
cat("\n2. Computing smoking-stratified age and sex distributions...\n")

supp_table1 <- meta_final %>%
  dplyr::group_by(Country, Ethnicity) %>%
  dplyr::group_modify(~ {
    .d     <- .x
    n_tot  <- nrow(.d)
    n_male <- sum(.d$Sex == "Male", na.rm = TRUE)
    
    tibble::tibble(
      `Total Donors`                        = n_tot,
      `Current Smokers [n (Age Mean ± SD)]` = format_strata(.d, "Current"),
      `Former Smokers [n (Age Mean ± SD)]`  = format_strata(.d, "Former"),
      `Never Smokers [n (Age Mean ± SD)]`   = format_strata(.d, "Never"),
      `Overall Mean Age ± SD`               = format_mean_sd(.d$Age),
      `Sex (% Male)`                        = sprintf("%.1f%% (%d/%d)", (n_male / n_tot) * 100, n_male, n_tot)
    )
  }) %>%
  dplyr::ungroup() %>%
  dplyr::rename(`Self-reported Ethnicity` = Ethnicity)

# ==============================================================================
# 5. APPEND OVERALL COHORT SUMMARY ROW
# ==============================================================================
n_tot_all  <- nrow(meta_final)
n_male_all <- sum(meta_final$Sex == "Male", na.rm = TRUE)

total_row <- tibble::tibble(
  Country                               = "Total / Overall",
  `Self-reported Ethnicity`             = "All Asian Populations",
  `Total Donors`                        = n_tot_all,
  `Current Smokers [n (Age Mean ± SD)]` = format_strata(meta_final, "Current"),
  `Former Smokers [n (Age Mean ± SD)]`  = format_strata(meta_final, "Former"),
  `Never Smokers [n (Age Mean ± SD)]`   = format_strata(meta_final, "Never"),
  `Overall Mean Age ± SD`               = format_mean_sd(meta_final$Age),
  `Sex (% Male)`                        = sprintf("%.1f%% (%d/%d)", (n_male_all / n_tot_all) * 100, n_male_all, n_tot_all)
)

supp_table1_final <- dplyr::bind_rows(supp_table1, total_row)

# Display formatted summary table in console
cat("\n--- Supplementary Table 1 Preview ---\n")
print(as.data.frame(supp_table1_final))

# ==============================================================================
# 6. EXPORT SUPPLEMENTARY TABLE 1 (BASE R write.csv FOR PORTABILITY)
# ==============================================================================
output_filename <- file.path(out_dir, "Supplementary_Table_1_Donor_Matrix.csv")
write.csv(supp_table1_final, output_filename, row.names = FALSE)

cat(sprintf("\nDone! Supplementary Table 1 saved to '%s'.\n", output_filename))