################################################################################
# PROJECT:     AIDA-Smoking-Signature (https://github.com/AC1-2020/AIDA-Smoking-Signature)
# SCRIPT:      Run_Pseudobulk_DEG_and_GO_GSEA_AllLineages.R
# DESCRIPTION: Multi-lineage donor-level pseudobulk differential gene expression
#              (edgeR) and Gene Ontology Biological Process GSEA (clusterProfiler::gseGO)
#              across all 5 major PBMC compartments: B, CD4T, CD8T, NK, and Myeloid.
#
#              Workflow Steps:
#              1. Loops over B, CD4T, CD8T, NK, and Myeloid compartments (loads
#                 compartment-specific integrated RDS files, or subsets from
#                 "aida-v2-final-26.rds" via Annotation_Level1 if needed).
#              2. Identifies clean Annotation_Level3 subsets (> 5,000 cells;
#                 excludes flagged_, _unknown, Platelet, and CD34_HSPC clusters).
#              3. Aggregates raw single-cell UMI counts to donor-level pseudobulk
#                 matrices (DCP_ID) via sparse matrix multiplication.
#              4. Fits covariate-adjusted edgeR NB-GLMs (~ Sex + Age + Ethnicity
#                 + past_present) for Current vs. Never and Former vs. Never.
#              5. Generates Volcano plots (FDR < 0.1 & |logFC| > 0.5), split UMAP
#                 FeaturePlots (top 3 DEGs), and symbol-based GO-BP GSEA dotplots/CSVs.
#              6. Consolidates all DEGs, GSEA pathways, logs, and cross-lineage
#                 summary figures into a single master directory.
################################################################################

# ==============================================================================
# 0. LOAD REQUIRED PACKAGES & CONFIGURE LINEAGE INPUTS
# ==============================================================================
suppressPackageStartupMessages({
  library(Seurat)           # Single-cell object handling & UMAP FeaturePlot
  library(Matrix)           # Sparse matrix multiplication for fast pseudobulk aggregation
  library(edgeR)            # TMM normalization & Negative Binomial GLM differential expression
  library(limma)            # Rank-deficiency pruning (limma::nonEstimable)
  library(dplyr)            # Data manipulation and summary aggregation
  library(ggplot2)          # Publication-grade plotting
  library(ggrepel)          # Non-overlapping gene labels on Volcano plots
  library(clusterProfiler)  # Symbol-based GO Gene Set Enrichment Analysis (gseGO)
  library(enrichplot)       # GSEA dotplot visualization
  library(org.Hs.eg.db)     # Human genome annotation database
})

# Set global RNG seed for reproducible GSEA permutation testing
set.seed(42)

# Map each major compartment to its corresponding Seurat RDS file
# (Update filenames/paths if stored in a specific subdirectory)
lineage_rds_files <- list(
  "B"       = "smoking_B_umap-past-present_.RDS",
  "CD4T"    = "smoking_CD4T_umap-past-present_.RDS",
  "CD8T"    = "smoking_CD8T_umap-past-present_.RDS",
  "NK"      = "smoking_NK_umap-past-present_.RDS",
  "Myeloid" = "smoking_Myeloid_umap-past-present_.RDS"
)

# Optional fallback: full AIDA Seurat object if individual lineage RDS files are not present
full_aida_rds <- "aida-v2-final-26.rds"
lineage_l1_map <- list(
  "B"       = c("B"),
  "CD4T"    = c("CD4+_T", "CD4T", "T"),
  "CD8T"    = c("CD8+_T", "CD8T", "T"),
  "NK"      = c("NK"),
  "Myeloid" = c("Myeloid")
)

# Minimum cell-count threshold per Annotation_Level3 subset
MIN_CELLS_PER_SUBSET <- 5000

# Create master output directory
out_dir <- "Pseudobulk_DEG_GSEA_AllLineages_Results"
dir.create(out_dir, showWarnings = FALSE)

# Initialize global collectors across all 5 lineages
pipeline_log     <- data.frame(
  Lineage = character(), CellType = character(), Comparison = character(),
  Status = character(), Message = character(), stringsAsFactors = FALSE
)
master_deg_list  <- list()
master_gsea_list <- list()

comparisons <- list(
  "current_vs_never" = c("Current", "Never"),
  "former_vs_never"  = c("Former", "Never")
)

exclude_patterns <- "^flagged_|^lagged_|_unknown$|^Platelet$|^CD34_HSPC$"

# ==============================================================================
# 1. OUTER LOOP: ITERATE OVER B, CD4T, CD8T, NK, AND MYELOID COMPARTMENTS
# ==============================================================================
for (lineage_name in names(lineage_rds_files)) {
  cat("\n######################################################################\n")
  cat(sprintf("STARTING LINEAGE COMPARTMENT: %s\n", lineage_name))
  cat("######################################################################\n")
  
  rds_path <- lineage_rds_files[[lineage_name]]
  seurat_obj <- NULL
  
  # Load lineage-specific RDS if available; otherwise subset from full AIDA object
  if (file.exists(rds_path)) {
    cat(sprintf("Loading lineage RDS: %s...\n", rds_path))
    seurat_obj <- readRDS(rds_path)
  } else if (file.exists(full_aida_rds)) {
    cat(sprintf("Lineage RDS '%s' not found; subsetting %s from '%s'...\n",
                rds_path, lineage_name, full_aida_rds))
    if (!exists("AIDA_FULL")) {
      AIDA_FULL <- readRDS(full_aida_rds)
    }
    l1_targets <- lineage_l1_map[[lineage_name]]
    seurat_obj <- subset(AIDA_FULL, Annotation_Level1 %in% l1_targets)
    # Disambiguate CD4 vs CD8 if Annotation_Level1 groups all T cells under "T"
    if (lineage_name == "CD4T" && "Annotation_Level2" %in% colnames(seurat_obj@meta.data)) {
      seurat_obj <- subset(seurat_obj, grepl("^CD4|Treg", Annotation_Level2))
    } else if (lineage_name == "CD8T" && "Annotation_Level2" %in% colnames(seurat_obj@meta.data)) {
      seurat_obj <- subset(seurat_obj, grepl("^CD8", Annotation_Level2))
    }
  } else {
    msg <- sprintf("Neither '%s' nor '%s' found on disk. Skipping %s.",
                   rds_path, full_aida_rds, lineage_name)
    warning(msg)
    pipeline_log <- rbind(
      pipeline_log,
      data.frame(Lineage = lineage_name, CellType = "All", Comparison = "All",
                 Status = "Skipped", Message = msg, stringsAsFactors = FALSE)
    )
    next
  }
  
  DefaultAssay(seurat_obj) <- "RNA"
  
  # Create lineage-specific output subdirectories
  lin_dir <- file.path(out_dir, lineage_name)
  dir.create(lin_dir, showWarnings = FALSE)
  dir.create(file.path(lin_dir, "DEG_Tables"), showWarnings = FALSE)
  dir.create(file.path(lin_dir, "Volcano_Plots"), showWarnings = FALSE)
  dir.create(file.path(lin_dir, "FeaturePlots"), showWarnings = FALSE)
  dir.create(file.path(lin_dir, "GSEA_GO"), showWarnings = FALSE)
  
  # Identify clean Annotation_Level3 subsets exceeding the minimum cell threshold
  cell_counts <- table(seurat_obj$Annotation_Level3)
  cells_to_analyze <- names(cell_counts)[
    cell_counts > MIN_CELLS_PER_SUBSET &
    !is.na(names(cell_counts)) &
    !grepl(exclude_patterns, names(cell_counts))
  ]
  
  cat(sprintf("[%s] Retained %d Annotation_Level3 subsets (> %d cells): %s\n",
              lineage_name, length(cells_to_analyze), MIN_CELLS_PER_SUBSET,
              paste(cells_to_analyze, collapse = ", ")))
  
  # ============================================================================
  # 2. INNER LOOP: PROCESS EACH QUALIFYING ANNOTATION_LEVEL3 CELL SUBSET
  # ============================================================================
  for (cell_type in cells_to_analyze) {
    cat("\n==========================================================\n")
    cat(sprintf("[%s] PROCESSING CELL TYPE: %s\n", lineage_name, cell_type))
    cat("==========================================================\n")
    
    file_prefix <- gsub("[^A-Za-z0-9_]", "_", cell_type)
    
    tryCatch({
      # Subset Seurat object to target Annotation_Level3 cell population
      sub_obj <- subset(seurat_obj, Annotation_Level3 == cell_type)
      DefaultAssay(sub_obj) <- "RNA"
      
      # Extract raw UMI counts (compatible with both Seurat v5 and v3/v4)
      counts_matrix <- tryCatch(
        GetAssayData(object = sub_obj, assay = "RNA", layer = "counts"),
        error = function(e) GetAssayData(object = sub_obj, assay = "RNA", slot = "counts")
      )
      
      metadata <- sub_obj@meta.data
      metadata$DCP_ID <- trimws(as.character(metadata$DCP_ID))
      
      # Fast sparse matrix aggregation: sum UMI counts per donor (DCP_ID)
      donor_factor <- factor(metadata$DCP_ID)
      design_agg   <- Matrix::sparse.model.matrix(~ 0 + donor_factor)
      colnames(design_agg) <- levels(donor_factor)
      pb_counts    <- as.matrix(counts_matrix %*% design_agg)
      
      cat(sprintf("  Pseudobulk Matrix Size: %d genes x %d donors\n",
                  nrow(pb_counts), ncol(pb_counts)))
      
      # Build donor-level metadata table and sanitize covariates
      pb_metadata <- metadata %>%
        dplyr::distinct(DCP_ID, .keep_all = TRUE) %>%
        dplyr::select(DCP_ID, past_present, Sex, Age, Ethnicity) %>%
        dplyr::mutate(
          Age          = as.numeric(Age),
          Sex          = trimws(as.character(Sex)),
          Ethnicity    = trimws(as.character(Ethnicity)),
          past_present = trimws(as.character(past_present))
        ) %>%
        dplyr::filter(!is.na(Age), !is.na(Sex), !is.na(Ethnicity), !is.na(past_present))
      
      rownames(pb_metadata) <- pb_metadata$DCP_ID
      
      # Synchronize sample order between pseudobulk counts and donor metadata
      common      <- intersect(colnames(pb_counts), rownames(pb_metadata))
      pb_counts   <- pb_counts[, common, drop = FALSE]
      pb_metadata <- pb_metadata[common, , drop = FALSE]
      
      # --- PAIRWISE SMOKING COMPARISON LOOP ---
      for (comp_name in names(comparisons)) {
        tryCatch({
          group_target <- comparisons[[comp_name]][1]
          group_ref    <- comparisons[[comp_name]][2]
          
          message(sprintf("  -> [%s | %s] Running Comparison: %s vs %s",
                          lineage_name, cell_type, group_target, group_ref))
          
          comp_metadata <- pb_metadata %>%
            dplyr::filter(past_present %in% c(group_target, group_ref)) %>%
            droplevels()
          
          if (length(unique(comp_metadata$past_present)) < 2) {
            stop("Fewer than 2 smoking groups present in subset.")
          }
          
          comp_counts <- pb_counts[, rownames(comp_metadata), drop = FALSE]
          
          # Initialize edgeR DGEList, filter lowly expressed genes, and apply TMM normalization
          y    <- edgeR::DGEList(counts = comp_counts)
          keep <- edgeR::filterByExpr(y, group = comp_metadata$past_present)
          y    <- y[keep, , keep.lib.sizes = FALSE]
          y    <- edgeR::calcNormFactors(y, method = "TMM")
          
          # Set Never smokers as reference level so positive logFC = higher in smokers
          comp_metadata$past_present <- factor(
            comp_metadata$past_present,
            levels = c(group_ref, group_target)
          )
          
          # Include multi-level covariates dynamically and prune rank-deficient columns
          covars        <- c("Sex", "Age", "Ethnicity")
          active_covars <- covars[sapply(comp_metadata[covars], function(x) length(unique(x)) > 1)]
          fml           <- as.formula(paste("~", paste(c(active_covars, "past_present"), collapse = " + ")))
          design        <- model.matrix(fml, data = comp_metadata)
          
          ne_cols <- limma::nonEstimable(design)
          if (!is.null(ne_cols)) {
            design <- design[, !colnames(design) %in% ne_cols, drop = FALSE]
          }
          
          # Estimate dispersion, fit NB-GLM, and run Likelihood Ratio Test on smoking status
          target_coef <- paste0("past_present", group_target)
          y   <- edgeR::estimateDisp(y, design)
          fit <- edgeR::glmFit(y, design)
          lrt <- edgeR::glmLRT(fit, coef = target_coef)
          
          # Extract full DEG table (topTags automatically computes BH-adjusted FDR)
          res <- edgeR::topTags(lrt, n = Inf)$table
          res$gene          <- rownames(res)
          res$Lineage       <- lineage_name
          res$CellType      <- cell_type
          res$Comparison    <- comp_name
          res$IsSignificant <- (res$FDR < 0.1) & (abs(res$logFC) > 0.5)
          
          key_id <- paste0(lineage_name, "_", file_prefix, "_", comp_name)
          master_deg_list[[key_id]] <- res
          
          write.csv(
            res,
            file = file.path(lin_dir, "DEG_Tables", paste0("DEG_", file_prefix, "_", comp_name, ".csv")),
            row.names = FALSE
          )
          
          # --- VISUALIZATION 1: VOLCANO PLOT ---
          res$PlotSig <- ifelse(res$IsSignificant, "Significant (FDR < 0.1, |logFC| > 0.5)", "NS")
          p_volc <- ggplot(res, aes(x = logFC, y = -log10(PValue), color = PlotSig)) +
            geom_point(alpha = 0.5, size = 1.2) +
            scale_color_manual(
              values = c("NS" = "grey70", "Significant (FDR < 0.1, |logFC| > 0.5)" = "#E41A1C"),
              name   = NULL
            ) +
            ggrepel::geom_text_repel(
              data = head(res[res$IsSignificant, ], 12),
              aes(label = gene),
              size = 3.2, fontface = "bold.italic", max.overlaps = 20, show.legend = FALSE
            ) +
            theme_minimal(base_size = 11) +
            labs(
              title    = sprintf("[%s] %s — %s", lineage_name, gsub("_", " ", cell_type), gsub("_", " ", comp_name)),
              subtitle = "Pseudobulk edgeR LRT adjusted for Sex, Age, and Ethnicity",
              x        = expression(log[2] * " Fold Change"),
              y        = expression(-log[10] * "(P-value)")
            ) +
            theme(legend.position = "bottom")
          
          ggsave(
            filename = file.path(lin_dir, "Volcano_Plots", paste0("Volcano_", file_prefix, "_", comp_name, ".png")),
            plot     = p_volc, width = 7, height = 5.5, dpi = 300
          )
          
          # --- VISUALIZATION 2: TOP 3 DEGS SPLIT UMAP FEATUREPLOT ---
          top_3 <- res %>% dplyr::arrange(FDR) %>% head(3) %>% dplyr::pull(gene)
          if (length(top_3) > 0 && "umap" %in% names(sub_obj@reductions)) {
            p_fp <- FeaturePlot(sub_obj, features = top_3, ncol = 3, split.by = "past_present")
            ggsave(
              filename = file.path(lin_dir, "FeaturePlots", paste0("FeaturePlot_", file_prefix, "_", comp_name, ".png")),
              plot     = p_fp, width = 12, height = 4.5, dpi = 300
            )
          }
          
          # --- FUNCTIONAL ENRICHMENT: SYMBOL-BASED GO BIOLOGICAL PROCESS GSEA ---
          gene_list <- -log10(pmax(res$PValue, 1e-300)) * sign(res$logFC)
          names(gene_list) <- res$gene
          gene_list <- sort(gene_list + seq_along(gene_list) * 1e-12, decreasing = TRUE)
          
          gse <- clusterProfiler::gseGO(
            geneList     = gene_list,
            ont          = "BP",
            OrgDb        = org.Hs.eg.db,
            keyType      = "SYMBOL",
            pvalueCutoff = 0.05,
            seed         = TRUE,
            verbose      = FALSE
          )
          
          if (!is.null(gse) && nrow(gse@result) > 0) {
            gse_df <- as.data.frame(gse)
            gse_df$Lineage    <- lineage_name
            gse_df$CellType   <- cell_type
            gse_df$Comparison <- comp_name
            master_gsea_list[[key_id]] <- gse_df
            
            p_gse <- enrichplot::dotplot(gse, showCategory = 12) +
              ggtitle(sprintf("[%s] GO-BP GSEA: %s (%s)",
                              lineage_name, gsub("_", " ", cell_type), gsub("_", " ", comp_name)))
            
            ggsave(
              filename = file.path(lin_dir, "GSEA_GO", paste0("GSEA_GO_", file_prefix, "_", comp_name, ".png")),
              plot     = p_gse, width = 9.5, height = 7, dpi = 300
            )
            write.csv(
              gse_df,
              file = file.path(lin_dir, "GSEA_GO", paste0("GSEA_Results_", file_prefix, "_", comp_name, ".csv")),
              row.names = FALSE
            )
          }
          
          pipeline_log <- rbind(
            pipeline_log,
            data.frame(Lineage = lineage_name, CellType = cell_type, Comparison = comp_name,
                       Status = "Success", Message = "Done", stringsAsFactors = FALSE)
          )
          
        }, error = function(e) {
          pipeline_log <<- rbind(
            pipeline_log,
            data.frame(Lineage = lineage_name, CellType = cell_type, Comparison = comp_name,
                       Status = "Error", Message = as.character(e$message), stringsAsFactors = FALSE)
          )
        })
      }
    }, error = function(e) {
      pipeline_log <<- rbind(
        pipeline_log,
        data.frame(Lineage = lineage_name, CellType = cell_type, Comparison = "All",
                   Status = "Error", Message = as.character(e$message), stringsAsFactors = FALSE)
      )
    })
    
    # Free subset memory after each cell type
    suppressWarnings(rm(sub_obj, counts_matrix, pb_counts))
    gc()
  }
  
  # Free full lineage Seurat object before loading the next lineage
  suppressWarnings(rm(seurat_obj))
  gc()
}

if (exists("AIDA_FULL")) {
  rm(AIDA_FULL)
  gc()
}

# ==============================================================================
# 3. MASTER CONSOLIDATION & CROSS-LINEAGE SUMMARY VISUALIZATION
# ==============================================================================
if (length(master_deg_list) > 0) {
  final_deg_df <- dplyr::bind_rows(master_deg_list)
  write.csv(
    final_deg_df,
    file.path(out_dir, "Master_DEG_Results_All_Lineages_and_CellTypes.csv"),
    row.names = FALSE
  )
  
  summary_stats <- final_deg_df %>%
    dplyr::filter(IsSignificant) %>%
    dplyr::mutate(Lineage = factor(Lineage, levels = c("B", "CD4T", "CD8T", "NK", "Myeloid"))) %>%
    dplyr::group_by(Lineage, CellType, Comparison) %>%
    dplyr::summarise(Count = dplyr::n(), .groups = "drop")
  
  if (nrow(summary_stats) > 0) {
    p_sum <- ggplot(summary_stats, aes(x = CellType, y = Count, fill = Comparison)) +
      geom_bar(stat = "identity", position = "dodge") +
      facet_grid(~ Lineage, scales = "free_x", space = "free_x") +
      scale_fill_manual(
        values = c("current_vs_never" = "#E41A1C", "former_vs_never" = "#4DAF4A"),
        labels = c("Current vs. Never", "Former vs. Never")
      ) +
      theme_bw(base_size = 11.5) +
      theme(
        strip.background = element_rect(fill = "grey92", color = "black"),
        strip.text       = element_text(face = "bold", size = 11),
        axis.text.x      = element_text(angle = 45, hjust = 1, face = "bold"),
        legend.position  = "bottom"
      ) +
      labs(
        title    = "Significant Pseudobulk DEGs Across All 5 PBMC Lineages",
        subtitle = "Thresholds: BH-FDR < 0.1 and |log2FC| > 0.5 (edgeR LRT adjusted for Sex, Age, Ethnicity)",
        x        = NULL,
        y        = "Number of Significant DEGs"
      )
    
    ggsave(
      filename = file.path(out_dir, "Summary_DEG_Counts_Across_Lineages.png"),
      plot     = p_sum, width = 14, height = 6.5, dpi = 300
    )
  }
}

if (length(master_gsea_list) > 0) {
  final_gsea_df <- dplyr::bind_rows(master_gsea_list)
  write.csv(
    final_gsea_df,
    file.path(out_dir, "Master_GSEA_GO_BP_All_Lineages_and_CellTypes.csv"),
    row.names = FALSE
  )
}

write.csv(pipeline_log, file.path(out_dir, "pipeline_execution_log.csv"), row.names = FALSE)
message(sprintf("PROCESS COMPLETE across all 5 lineages. Results saved inside '%s/'.", out_dir))