# ==============================================================
# 🧬 Load Seurat object and perform cell cycle scoring
# ==============================================================

# Load required packages
library(Seurat)
library(ggplot2)
library(patchwork)

# --------------------------------------------------------------
# 1️⃣  Set working directory and load Seurat object
# --------------------------------------------------------------

# Load Seurat object
# (replace 'my_seurat_object.rds' with your file name)
seurat_obj <- readRDS("Protocol paper_withD5Mgel_noD0.rds")

#---------------------------------------------------------------
# In the exported rds file from Trailmaker, All custom cell sets right now show up as separate metadata 
#tracks rather than being grouped together under one "custom cell sets column. First, let's fix that.
#---------------------------------------------------------------
library(dplyr)
library(purrr)
# Find all columns that start with "custom_cellset-"
custom_cols <- grep("^custom_cellset-", colnames(seurat_obj@meta.data), value = TRUE)
seurat_obj@meta.data[, custom_cols] <- lapply(seurat_obj@meta.data[, custom_cols, drop = FALSE], as.logical)


seurat_obj$custom_cellset <- apply(
  seurat_obj@meta.data[, custom_cols, drop = FALSE],
  1,
  function(x) {
    true_cols <- names(x)[which(x)]
    if (length(true_cols) == 0) {
      return("Unassigned")
    } else {
      # Take the first TRUE if multiple
      return(gsub("custom_cellset-", "", true_cols[1]))
    }
  }
)

# Check the new column
table(seurat_obj$custom_cellset)

# Extract the UMAP reduction object to get the same exact UMAP after cell cycle scoring
umap_reduction <- seurat_obj@reductions$umap

# Optionally save it as an RDS file
saveRDS(umap_reduction, "original_umap_reduction.rds")

#replace ensembl IDs with gene symbols when you plot your feature plots
library(org.Hs.eg.db)

# Clean Ensembl IDs
ensembl_ids <- rownames(seurat_obj)
ensembl_ids_clean <- gsub("\\..*$", "", ensembl_ids)

# Map Ensembl → symbols
symbols <- mapIds(
  org.Hs.eg.db,
  keys = ensembl_ids_clean,
  column = "SYMBOL",
  keytype = "ENSEMBL",
  multiVals = "first"
)

# Keep Ensembl for missing
symbols[is.na(symbols)] <- ensembl_ids_clean[is.na(symbols)]

# Make unique
symbols_unique <- make.unique(symbols)

# Create a mapping table
gene_map <- data.frame(
  ensembl = ensembl_ids,
  symbol = symbols_unique,
  stringsAsFactors = FALSE
)

#plot your feature plots
# Your genes of interest
genes_of_interest <- c("SOX2", "TBXT", "CDX2", "WNT3A", "MSGN1", "TBX6", "HES7", "DLL1", "DLL3", "LFNG", "MESP2", "RIPPLY2", "FOXC2", "MEOX1", "PAX3", "UNCX", "TBX18", "TCF15")

# Map to Ensembl IDs in your object
ensembl_to_plot <- gene_map$ensembl[match(genes_of_interest, gene_map$symbol)]

# Remove any NAs if a symbol was not found
ensembl_to_plot <- ensembl_to_plot[!is.na(ensembl_to_plot)]

# Generate individual plots
plots <- lapply(seq_along(ensembl_to_plot), function(i) {
  FeaturePlot(
    seurat_obj,
    features = ensembl_to_plot[i],
    reduction = "umap",
    pt.size = 3,
    min.cutoff = "q05",
    max.cutoff = "q95",
    raster = TRUE
  ) +
    ggtitle(genes_of_interest[i]) + scale_color_gradientn(
      colors = c("gray95", "purple", "purple4")  # light grey → light purple → dark purple
    ) + theme_void() +     # replace title with gene symbol
    theme(legend.position = "none", plot.title = element_text(hjust = 0.5)) +
    scale_color_gradientn(colors = c("gray95", "purple", "purple4")
    )    
})


# Combine plots into a grid (6 columns here)
wrap_plots(plots, ncol = 6)
