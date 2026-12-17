# ==============================================================
# 🧬 Load Seurat object and perform cell cycle scoring
# ==============================================================

# Load required packages
library(Seurat)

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

Idents(seurat_obj) <- seurat_obj@meta.data$custom_cellset

table(Idents(seurat_obj))

de_unknown <- FindMarkers(
  seurat_obj,
  ident.1 = "Late somite",     # the cellset of interest (unknown)
  ident.2 = NULL,          # compare to all other clusters combined
  only.pos = FALSE,        # get both up and down regulated
  min.pct = 0.1,           # gene expressed in at least 10% of cells
  logfc.threshold = 0,     # no fold-change cutoff
  test.use = "wilcox"      # standard Wilcoxon rank-sum test
)

clean_ids <- sub("\\..*$", "", rownames(de_unknown))

#replace ensembl IDs with gene symbols in the de result.
if (!requireNamespace("org.Hs.eg.db", quietly = TRUE))
  BiocManager::install("org.Hs.eg.db")

library(org.Hs.eg.db)

# Convert Ensembl IDs to gene symbols
symbols <- mapIds(
  org.Hs.eg.db,
  keys = clean_ids,
  column = "SYMBOL",
  keytype = "ENSEMBL",
  multiVals = "first"
)

# Replace rownames with gene symbols such that there's no duplicates in rownames (that gives an error)
new_rownames <- ifelse(is.na(symbols), clean_ids, symbols)
new_rownames <- make.unique(new_rownames)

rownames(de_unknown) <- new_rownames

head(rownames(de_unknown))


#submet all significant genes from your DE analysis
sig_genes <- subset(de_unknown, p_val_adj < 0.05)

up_genes   <- subset(sig_genes, avg_log2FC > 0)
down_genes <- subset(sig_genes, avg_log2FC < 0)

write.csv(sig_genes, "DE_LateSomiteCellSet_vs_all.csv", row.names = TRUE)
write.csv(up_genes, "DE_SomiteCellSet_upregulated.csv", row.names = TRUE)
write.csv(down_genes, "DE_SomiteCellSet_downregulated.csv", row.names = TRUE)
