# Load Seurat
library(Seurat)
library(ggplot2)

# Set working directory to where your Seurat object is located
setwd("~/OneDrive - University of Calgary/Chu_Lab_Shared_Projects/PranavSR/Single cell RNA sequencing/Porcine TLS/F20CH5 Day4")

# Load the Seurat object
seurat_obj <- readRDS("pigTLS_D4_Mgel_F20CH5_manualannot.rds")

# Check the object
seurat_obj

Reductions(seurat_obj)

DimPlot(
  seurat_obj,
  reduction = "umap"
)

colnames(seurat_obj@meta.data)

DimPlot(
  seurat_obj,
  reduction = "umap",
  group.by = "manual_celltype",
  label = TRUE,
  repel = TRUE
)

manual_colors <- c(
  "Somite" = "#296e86",
  "Caudal neural progenitor" = "#9BC0E5",
  "Neural tube" = "#bccb80"
)


DimPlot(
  seurat_obj,
  reduction = "umap",
  group.by = "manual_celltype",
  cols = manual_colors,
  label = TRUE,
  repel = TRUE
)

###########################################################
#Frequency plot
library(dplyr)
library(ggplot2)

# =========================
# 1. MANUAL CELL TYPES
# =========================

manual_freq <- seurat_obj@meta.data %>%
  count(manual_celltype) %>%
  mutate(
    percent = n / sum(n) * 100
  )

seuratcluster_freq <- seurat_obj@meta.data %>%
  count(merged_clusters) %>%
  mutate(
    percent = n / sum(n) * 100
  )

ggplot(
  manual_freq ,
  aes(
    x = "All cells",
    y = percent,
    fill = manual_celltype
  )
) +
  geom_col(
    width = 0.6,
    color = "black",
    linewidth = 0.3
  ) +
  geom_text(
    aes(
      label = ifelse(percent > 3, paste0(round(percent, 1), "%"), "")
    ),
    position = position_stack(vjust = 0.5),
    size = 4
  ) +
  scale_fill_manual(values = manual_colors) +
  labs(
    x = NULL,
    y = "Percentage of total cells",
    fill = "Cell type"
  ) +
  scale_y_continuous(
    limits = c(0, 100),
    expand = c(0, 0)
  ) +
  theme_classic()
#######################################################

FeaturePlot(
  seurat_obj,
  features = "HOXB9",
  reduction = "umap",
  min.cutoff = "q05",
  max.cutoff = "q95",
  order = TRUE
)

##########################################################
#for a grid of all feature plot
library(Seurat)
library(ggplot2)
library(patchwork)

DefaultAssay(seurat_obj) <- "RNA"

# Continuous colour gradient:
# zero/low expression = light grey
# high expression = dark purple
feature_cols <- c("gray80", "purple4")

# Function to make plots consistent
make_feature_plot <- function(gene) {
  
  FeaturePlot(
    seurat_obj,
    features = gene,
    reduction = "umap",
    cols = feature_cols,
    order = TRUE,
    
    # Keep zero expression as true grey
    min.cutoff = 0,
    
    # Prevent a few extreme cells from dominating the colour scale
    max.cutoff = "q95",
    
    pt.size = 0.5
  ) +
    ggtitle(gene) +
    theme(
      plot.title = element_text(
        hjust = 0.5,
        face = "italic",
        size = 12
      ),
      axis.title = element_blank(),
      axis.text = element_blank(),
      axis.ticks = element_blank()
    )
}

# Row 3 - Somite-associated markers
p1 <- make_feature_plot("MEOX1")
p2 <- make_feature_plot("PAX3")
p3 <- make_feature_plot("TCF15")
p4 <- make_feature_plot("ALDH1A2")

# Row 2 - Neural tube-associated markers
p5 <- make_feature_plot("PAX6")
p6 <- make_feature_plot("HES5")
p7 <- make_feature_plot("IRX3")

# Row 1 - Caudal progenitor-associated markers
p8  <- make_feature_plot("SOX2")
p9  <- make_feature_plot("CDX2")
p10 <- make_feature_plot("FGF8")

p11  <- make_feature_plot("TBXT")
p12  <- make_feature_plot("TBX6")
p13  <- make_feature_plot("HES7")
p14  <- make_feature_plot("DLL1")
p15  <- make_feature_plot("RIPPLY2")
p16  <- make_feature_plot("MESP2")

# Assemble grid
feature_grid <-
  ((p8 | p9 | p10 | plot_spacer()) /
     (p5 | p6 | p7 | plot_spacer()) /
     (p1 | p2 | p3 | p4)) +
  plot_layout(guides = "collect") &
  theme(
    legend.position = "right"
  )

feature_grid_1 <-
  ((p11 | p12 | plot_spacer()) /
     (p13 | p14 | plot_spacer()) /
     (p15 | p16 | plot_spacer())) +
  plot_layout(guides = "collect") &
  theme(
    legend.position = "right"
  )

feature_grid_1
##########################################################
#HOX cluster heatmap separated by seurat clusters

# Use RNA expression
DefaultAssay(seurat_obj) <- "RNA"

# Get all HOX genes present in the object
hox_genes <- grep(
  "^HOX[A-D][0-9]+$",
  rownames(seurat_obj),
  value = TRUE
)

# Order genes biologically:
# HOXA1 -> HOXA13
# HOXB1 -> HOXB13
# HOXC1 -> HOXC13
# HOXD1 -> HOXD13

hox_family <- sub("^HOX([A-D]).*", "\\1", hox_genes)
hox_number <- as.numeric(sub("^HOX[A-D]", "", hox_genes))

hox_genes <- hox_genes[
  order(
    match(hox_family, c("A", "B", "C", "D")),
    hox_number
  )
]

# See genes that will be plotted
hox_genes

p <- DoHeatmap(
  seurat_obj,
  features = hox_genes,
  group.by = "seurat_clusters",
  slot = "data",
  group.bar = TRUE,
  label = FALSE,
  draw.lines = FALSE,
  raster = TRUE,
  disp.min = 0,
  disp.max = 3,
  size = 4
)

# Apply inferno colour scale
p +
  scale_fill_viridis_c(
    option = "inferno",
    direction = 1,
    limits = c(0, 3),
    name = "Expression"
  ) +
  theme(
    axis.text.y = element_text(size = 9),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank()
  )
######################################################################
#HOX cluster feature plot grid

library(Seurat)
library(ggplot2)
library(patchwork)

DefaultAssay(seurat_obj) <- "RNA"

# ------------------------------------------------------------
# Get all HOX genes present in the dataset
# ------------------------------------------------------------
hox_genes <- grep(
  "^HOX[A-D][0-9]+$",
  rownames(seurat_obj),
  value = TRUE
)

# ------------------------------------------------------------
# Order genes numerically within each HOX family
# HOXA1 -> HOXA13, then HOXB..., HOXC..., HOXD...
# ------------------------------------------------------------
hox_family <- sub("^HOX([A-D]).*", "\\1", hox_genes)
hox_number <- as.numeric(sub("^HOX[A-D]", "", hox_genes))

hox_genes <- hox_genes[
  order(
    match(hox_family, c("A", "B", "C", "D")),
    hox_number
  )
]

# Check gene order
hox_genes

# ------------------------------------------------------------
# Colour gradient:
# zero/low expression = light grey
# high expression = dark purple
# ------------------------------------------------------------
feature_cols <- c("gray80", "purple4")

# ------------------------------------------------------------
# Generate individual FeaturePlots
# keep.scale = "feature" lets each HOX gene use its own range
# ------------------------------------------------------------
plots <- FeaturePlot(
  seurat_obj,
  features = hox_genes,
  reduction = "umap",
  combine = FALSE,
  order = TRUE,
  keep.scale = "feature",
  min.cutoff = 0,
  max.cutoff = "q95",
  cols = feature_cols,
  pt.size = 0.25
)

# ------------------------------------------------------------
# Clean up plot appearance
# ------------------------------------------------------------
plots <- lapply(plots, function(p) {
  p +
    theme(
      axis.title = element_blank(),
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      panel.border = element_blank(),
      plot.title = element_text(
        size = 10,
        face = "bold",
        hjust = 0.5
      )
    )
})

# ------------------------------------------------------------
# Separate by HOX family
# ------------------------------------------------------------
plots_A <- plots[grep("^HOXA", hox_genes)]
plots_B <- plots[grep("^HOXB", hox_genes)]
plots_C <- plots[grep("^HOXC", hox_genes)]
plots_D <- plots[grep("^HOXD", hox_genes)]

# ------------------------------------------------------------
# Determine largest row length
# ------------------------------------------------------------
max_cols <- max(
  length(plots_A),
  length(plots_B),
  length(plots_C),
  length(plots_D)
)

# ------------------------------------------------------------
# Pad shorter rows with blank spaces
# ------------------------------------------------------------
pad_row <- function(x, n) {
  c(
    x,
    rep(list(plot_spacer()), n - length(x))
  )
}

plots_A <- pad_row(plots_A, max_cols)
plots_B <- pad_row(plots_B, max_cols)
plots_C <- pad_row(plots_C, max_cols)
plots_D <- pad_row(plots_D, max_cols)

# ------------------------------------------------------------
# Assemble 4-row HOX grid
# ------------------------------------------------------------
hox_grid <-
  (
    wrap_plots(plots_A, nrow = 1) /
      wrap_plots(plots_B, nrow = 1) /
      wrap_plots(plots_C, nrow = 1) /
      wrap_plots(plots_D, nrow = 1)
  ) +
  plot_layout(guides = "collect") &
  theme(
    legend.position = "right"
  )

hox_grid

#######################################################################
# Create a new cell-type annotation column
seurat_obj$CellType_manual <- NA

seurat_obj$CellType_manual[
  seurat_obj$seurat_clusters %in% c("1", "3", "6")
] <- "Somite"

seurat_obj$CellType_manual[
  seurat_obj$seurat_clusters %in% c("2", "5", "7")
] <- "Caudal neural progenitors"

seurat_obj$CellType_manual[
  seurat_obj$seurat_clusters %in% c("4")
] <- "Neural tube progenitors"


DimPlot(
  seurat_obj,
  reduction = "umap",
  group.by = "CellType_manual",
  label = TRUE,
  repel = TRUE
)

#######################################################################
#Remake the HOX cluster heatmap with this manual cell type annotation

library(Seurat)
library(ComplexHeatmap)
library(circlize)
library(viridis)
library(grid)

DefaultAssay(seurat_obj) <- "RNA"

# ============================================================
# 1. Set desired cell-type order
# ============================================================

seurat_obj$manual_celltype <- factor(
  seurat_obj$manual_celltype,
  levels = c(
    "Somite",
    "Neural tube",
    "Caudal neural progenitor"
  )
)

# ============================================================
# 2. Define HOX genes in A -> B -> C -> D order
#    and numerically from 1 -> 13 within each family
# ============================================================

hox_order <- c(
  paste0("HOXA", 1:13),
  paste0("HOXB", 1:13),
  paste0("HOXC", 1:13),
  paste0("HOXD", 1:13)
)

# Keep only HOX genes actually present in the Seurat object
hox_order <- hox_order[
  hox_order %in% rownames(seurat_obj)
]

# ============================================================
# 3. Calculate average expression by manual cell type
# ============================================================

avg_hox <- AverageExpression(
  seurat_obj,
  features = hox_order,
  group.by = "manual_celltype",
  assays = "RNA",
  layer = "data",
  verbose = FALSE
)$RNA

# ============================================================
# 4. Force exact gene and cell-type order
# ============================================================

avg_hox <- avg_hox[
  hox_order,
  c(
    "Somite",
    "Neural tube",
    "Caudal neural progenitor"
  ),
  drop = FALSE
]

# ============================================================
# 5. Z-score each HOX gene across the three cell types
# ============================================================

avg_hox_scaled <- t(
  scale(t(avg_hox))
)

# Remove genes with zero variance / NA after scaling
avg_hox_scaled <- avg_hox_scaled[
  complete.cases(avg_hox_scaled),
  ,
  drop = FALSE
]

# ============================================================
# 6. Create symmetric VIRIDIS colour scale
#
#    Low expression  = dark purple
#    Intermediate    = blue / teal / green
#    High expression = yellow
# ============================================================

lim <- max(
  abs(avg_hox_scaled),
  na.rm = TRUE
)

col_fun <- circlize::colorRamp2(
  seq(-lim, lim, length.out = 100),
  viridis::viridis(100, option = "D")
)

# ============================================================
# 7. Assign each gene to HOXA / HOXB / HOXC / HOXD
#    so we can introduce gaps between the families
# ============================================================

hox_group <- sub(
  "(HOX[ABCD]).*",
  "\\1",
  rownames(avg_hox_scaled)
)

hox_group <- factor(
  hox_group,
  levels = c(
    "HOXA",
    "HOXB",
    "HOXC",
    "HOXD"
  )
)

# ============================================================
# 8. Generate heatmap
# ============================================================

hox_heatmap <- Heatmap(
  avg_hox_scaled,
  
  name = "Z-score",
  col = col_fun,
  
  # Preserve our manual ordering
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  
  # Separate HOXA, HOXB, HOXC and HOXD
  row_split = hox_group,
  row_gap = unit(5, "mm"),
  
  # Do not show separate HOXA / HOXB / etc. titles
  row_title = NULL,
  
  # Gene names on left
  row_names_side = "left",
  
  # Cell-type names underneath
  column_names_side = "bottom",
  
  row_names_gp = gpar(
    fontsize = 10
  ),
  
  column_names_gp = gpar(
    fontsize = 11
  ),
  
  column_names_rot = 45,
  
  column_title = "HOX expression by cell type",
  
  # Horizontal colour scale like your example
  heatmap_legend_param = list(
    title = "Z-score",
    direction = "horizontal",
    legend_width = unit(5, "cm"),
    title_position = "topcenter"
  )
)

# ============================================================
# 9. Draw heatmap with the VIRIDIS legend underneath
# ============================================================

draw(
  hox_heatmap,
  heatmap_legend_side = "bottom"
)

#############################################################
#Generate a HOX cluster heatmap separated by leiden cluster ordered anterior -> posterior

DefaultAssay(seurat_obj) <- "RNA"

# Desired Leiden cluster order
cluster_order <- c("3", "1", "6", "7", "4", "2", "5")

# Create an ordered cluster variable
seurat_obj$Leiden_ordered <- factor(
  as.character(seurat_obj$seurat_clusters),
  levels = cluster_order
)

# Define HOX gene order
hox_order <- c(
  paste0("HOXA", 1:13),
  paste0("HOXB", 1:13),
  paste0("HOXC", 1:13),
  paste0("HOXD", 1:13)
)

# Keep only genes actually present
hox_order <- hox_order[hox_order %in% rownames(seurat_obj)]

# Calculate average expression for each Leiden cluster
avg_hox_cluster <- AverageExpression(
  seurat_obj,
  features = hox_order,
  group.by = "Leiden_ordered",
  assays = "RNA",
  layer = "data",
  verbose = FALSE
)$RNA

colnames(avg_hox_cluster) <- sub(
  "^g(?=[0-9]+$)",
  "",
  colnames(avg_hox_cluster),
  perl = TRUE
)

# Force exact left-to-right cluster order
avg_hox_cluster <- avg_hox_cluster[
  ,
  cluster_order,
  drop = FALSE
]

# Force HOX genes into desired order
avg_hox_cluster <- avg_hox_cluster[
  hox_order,
  ,
  drop = FALSE
]

avg_hox_scaled_cluster <- t(
  scale(t(avg_hox_cluster))
)

# Remove genes with no variation across clusters
avg_hox_scaled_cluster <- avg_hox_scaled_cluster[
  complete.cases(avg_hox_scaled_cluster),
  ,
  drop = FALSE
]

lim <- max(
  abs(avg_hox_scaled_cluster),
  na.rm = TRUE
)

col_fun <- colorRamp2(
  seq(-lim, lim, length.out = 100),
  inferno(100)
)

hox_group <- sub(
  "(HOX[ABCD]).*",
  "\\1",
  rownames(avg_hox_scaled_cluster)
)

hox_group <- factor(
  hox_group,
  levels = c("HOXA", "HOXB", "HOXC", "HOXD")
)

Heatmap(
  avg_hox_scaled_cluster,
  
  name = "Z-score",
  col = col_fun,
  
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  
  # Gaps between HOXA, HOXB, HOXC and HOXD
  row_split = hox_group,
  row_gap = grid::unit(2, "mm"),
  row_title = NULL,
  
  # Labels
  row_names_side = "left",
  column_names_side = "bottom",
  
  row_names_gp = grid::gpar(fontsize = 10),
  column_names_gp = grid::gpar(fontsize = 11),
  
  column_names_rot = 0,
  
  column_title = "HOX expression by Leiden cluster"
)

################################################################
#heatmap for genes of interest separated by cell type clusters

DefaultAssay(seurat_obj) <- "RNA"

# Genes in the exact top-to-bottom order you want
marker_genes <- c(
  "SOX2",
  "CDX2",
  "FGF8",
  "PAX6",
  "HES5",
  "IRX3",
  "TBXT",
  "TBX6",
  "HES7",
  "DLL1",
  "LFNG",
  "MESP2",
  "MEOX1",
  "PAX3",
  "TCF15",
  "ALDH1A2"
)

# Keep only genes actually present in the object
marker_genes_present <- marker_genes[
  marker_genes %in% rownames(seurat_obj)
]

# Check if anything is missing
setdiff(marker_genes, marker_genes_present)

avg_markers <- AverageExpression(
  seurat_obj,
  features = marker_genes_present,
  group.by = "CellType_manual",
  assays = "RNA",
  layer = "data",
  verbose = FALSE
)$RNA

avg_markers <- avg_markers[
  marker_genes_present,
  c(
    "Caudal neural progenitors",
    "Neural tube progenitors",
    "Somite"
  ),
  drop = FALSE
]

avg_markers_scaled <- t(
  scale(t(avg_markers))
)

# Remove genes with no variation across the three groups
avg_markers_scaled <- avg_markers_scaled[
  complete.cases(avg_markers_scaled),
  ,
  drop = FALSE
]

lim <- max(
  abs(avg_markers_scaled),
  na.rm = TRUE
)

col_fun <- colorRamp2(
  seq(-lim, lim, length.out = 100),
  inferno(100)
)

Heatmap(
  avg_markers_scaled,
  
  name = "Z-score",
  col = col_fun,
  
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  
  row_names_side = "left",
  column_names_side = "bottom",
  
  row_names_gp = grid::gpar(fontsize = 10),
  column_names_gp = grid::gpar(fontsize = 11),
  
  column_names_rot = 45,
  
  column_title = "Marker expression by cell type"
)

###########################################################
#Heatmap plot for all somitogenesis genes separated by leiden clusters

DefaultAssay(seurat_obj) <- "RNA"

# Genes in exact top-to-bottom order
marker_genes <- c(
  "SOX2",
  "CDX2",
  "FGF8",
  "PAX6",
  "HES5",
  "IRX3",
  "TBXT",
  "TBX6",
  "HES7",
  "DLL1",
  "LFNG",
  "MESP2",
  "MEOX1",
  "PAX3",
  "TCF15",
  "ALDH1A2"
)

# Keep only genes present in the dataset
marker_genes_present <- marker_genes[
  marker_genes %in% rownames(seurat_obj)
]

# Check whether any requested genes are missing
setdiff(marker_genes, marker_genes_present)

# Desired Leiden/Seurat cluster order
cluster_order <- c("5","2","7","4","6","1","3")

# Make an ordered clustering variable
seurat_obj$Cluster_ordered <- factor(
  as.character(seurat_obj$seurat_clusters),
  levels = cluster_order
)

# Average expression by cluster
avg_markers_cluster <- AverageExpression(
  seurat_obj,
  features = marker_genes_present,
  group.by = "Cluster_ordered",
  assays = "RNA",
  layer = "data",
  verbose = FALSE
)$RNA

colnames(avg_markers_cluster) <- sub(
  "^g(?=[0-9]+$)",
  "",
  colnames(avg_markers_cluster),
  perl = TRUE
)

# Force exact row and column order
avg_markers_cluster <- avg_markers_cluster[
  marker_genes_present,
  cluster_order,
  drop = FALSE
]

avg_markers_scaled_cluster <- t(
  scale(t(avg_markers_cluster))
)

# Remove genes with zero variance, if any
avg_markers_scaled_cluster <- avg_markers_scaled_cluster[
  complete.cases(avg_markers_scaled_cluster),
  ,
  drop = FALSE
]

lim <- max(
  abs(avg_markers_scaled_cluster),
  na.rm = TRUE
)

col_fun <- colorRamp2(
  seq(-lim, lim, length.out = 100),
  inferno(100)
)

Heatmap(
  avg_markers_scaled_cluster,
  
  name = "Z-score",
  col = col_fun,
  
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  
  row_names_side = "left",
  column_names_side = "bottom",
  
  row_names_gp = grid::gpar(fontsize = 10),
  column_names_gp = grid::gpar(fontsize = 11),
  
  column_names_rot = 0,
  
  column_title = "Marker expression by Leiden cluster"
)

###########################################################
#dot plot for somitogenesis genes separated by cell type clusters

DotPlot(
  seurat_obj,
  features = rev(marker_genes_present),
  group.by = "Cluster_ordered",
  assay = "RNA",
  scale = TRUE,
  dot.scale = 7
) +
  coord_flip() +
  
  # Inferno colour scale
  scale_color_gradientn(
    colours = inferno(100, end = 0.90),
    name = "Average\nExpression"
  ) +
  
  labs(
    x = NULL,
    y = NULL,
    size = "Percent\nexpressed"
  ) +
  
  theme_classic() +
  
  theme(
    axis.text.x = element_text(
      size = 11,
      angle = 0,
      hjust = 0.5
    ),
    axis.text.y = element_text(
      size = 10,
      face = "italic"
    ),
    axis.title = element_blank(),
    legend.title = element_text(size = 10),
    legend.text = element_text(size = 9)
  )

###########################################################
#dotplot of somitogenesis separated by cell type clusters

DefaultAssay(seurat_obj) <- "RNA"

# Genes in exact top-to-bottom order
marker_genes <- c(
  "SOX2",
  "CDX2",
  "FGF8",
  "PAX6",
  "HES5",
  "IRX3",
  "TBXT",
  "TBX6",
  "HES7",
  "DLL1",
  "LFNG",
  "MESP2",
  "MEOX1",
  "PAX3",
  "TCF15",
  "ALDH1A2"
)

# Keep only genes present
marker_genes_present <- marker_genes[
  marker_genes %in% rownames(seurat_obj)
]

# Force cell-type order
seurat_obj$CellType_manual <- factor(
  seurat_obj$CellType_manual,
  levels = c(
    "Caudal neural progenitors",
    "Neural tube progenitors",
    "Somite"
  )
)

# Dot plot
DotPlot(
  seurat_obj,
  features = rev(marker_genes_present),
  group.by = "CellType_manual",
  assay = "RNA",
  scale = TRUE,
  dot.scale = 8
) +
  coord_flip() +
  
  scale_color_gradientn(
    colours = inferno(100, end = 0.95),
    name = "Average\nExpression"
  )+
  
  labs(
    x = NULL,
    y = NULL,
    size = "Percent\nExpressed"
  ) +
  
  theme_classic() +
  
  theme(
    axis.text.x = element_text(
      size = 11,
      angle = 45,
      hjust = 1
    ),
    
    axis.text.y = element_text(
      size = 11,
      face = "italic"
    ),
    
    axis.title = element_blank(),
    
    legend.title = element_text(size = 10),
    legend.text = element_text(size = 9)
  )


############################################################
#Dot plot for somitogenesis genes by cell type clusters
library(Seurat)
library(ggplot2)
library(viridis)

DefaultAssay(seurat_obj) <- "RNA"

# Genes in exact top-to-bottom order
marker_genes <- c(
  "SOX2",
  "CDX2",
  "FGF8",
  "PAX6",
  "HES5",
  "IRX3",
  "TBXT",
  "TBX6",
  "HES7",
  "DLL1",
  "LFNG",
  "MESP2",
  "MEOX1",
  "PAX3",
  "TCF15",
  "ALDH1A2"
)

# Keep only genes actually present in the dataset
marker_genes_present <- marker_genes[
  marker_genes %in% rownames(seurat_obj)
]

# Check whether any genes are missing
setdiff(marker_genes, marker_genes_present)

# Set exact cell-type order
seurat_obj$manual_celltype <- factor(
  seurat_obj$manual_celltype,
  levels = c(
    "Caudal neural progenitor",
    "Neural tube",
    "Somite"
  )
)

# Generate DotPlot
p <- DotPlot(
  seurat_obj,
  features = rev(marker_genes_present),
  group.by = "manual_celltype",
  assay = "RNA",
  scale = TRUE,
  dot.scale = 8
) +
  coord_flip() +
  
  # Viridis colour scale:
  # purple = low expression
  # green/yellow = high expression
  scale_color_gradientn(
    colours = inferno(100, end = 0.90),,
    name = "Average\nExpression"
  ) +
  
  labs(
    x = NULL,
    y = NULL,
    size = "Percent\nExpressed"
  ) +
  
  theme_classic() +
  
  theme(
    axis.text.x = element_text(
      size = 11,
      angle = 45,
      hjust = 1
    ),
    
    axis.text.y = element_text(
      size = 11,
      face = "italic"
    ),
    
    axis.title = element_blank(),
    
    legend.title = element_text(
      size = 10
    ),
    
    legend.text = element_text(
      size = 9
    )
  )

p

########################################################
#Export DE analysis of every cell type against all other cell types
#to show gene expression specifically enriched/depleted in that cell type

library(Seurat)
library(dplyr)
library(writexl)

# ============================================================
# 1. Set RNA assay
# ============================================================

DefaultAssay(seurat_obj) <- "RNA"

# ============================================================
# 2. Confirm the three cell-type identities
# ============================================================

table(seurat_obj$manual_celltype)

seurat_obj$manual_celltype <- factor(
  seurat_obj$manual_celltype,
  levels = c(
    "Somite",
    "Neural tube",
    "Caudal neural progenitor"
  )
)

# Set manual cell type as the active identity
Idents(seurat_obj) <- "manual_celltype"

# ============================================================
# 3. Differential expression:
#    each cell type versus ALL other cells
#
#    logfc.threshold = 0:
#    do not pre-filter genes based on fold change
#
#    min.pct = 0:
#    do not pre-filter based on percentage expressed
#
#    return.thresh = 1:
#    retain all tested genes rather than only significant genes
# ============================================================

DE_somite <- FindMarkers(
  seurat_obj,
  ident.1 = "Somite",
  ident.2 = NULL,
  assay = "RNA",
  slot = "data",
  test.use = "wilcox",
  only.pos = FALSE,
  logfc.threshold = 0,
  min.pct = 0,
  return.thresh = 1
)

DE_neuraltube <- FindMarkers(
  seurat_obj,
  ident.1 = "Neural tube",
  ident.2 = NULL,
  assay = "RNA",
  slot = "data",
  test.use = "wilcox",
  only.pos = FALSE,
  logfc.threshold = 0,
  min.pct = 0,
  return.thresh = 1
)

DE_caudal <- FindMarkers(
  seurat_obj,
  ident.1 = "Caudal neural progenitor",
  ident.2 = NULL,
  assay = "RNA",
  slot = "data",
  test.use = "wilcox",
  only.pos = FALSE,
  logfc.threshold = 0,
  min.pct = 0,
  return.thresh = 1
)

# ============================================================
# 4. Move gene names from row names into an explicit column
# ============================================================

DE_somite <- DE_somite %>%
  tibble::rownames_to_column("gene")

DE_neuraltube <- DE_neuraltube %>%
  tibble::rownames_to_column("gene")

DE_caudal <- DE_caudal %>%
  tibble::rownames_to_column("gene")

# ============================================================
# 5. Add comparison labels
# ============================================================

DE_somite$comparison <-
  "Somite vs all other cell types"

DE_neuraltube$comparison <-
  "Neural tube vs all other cell types"

DE_caudal$comparison <-
  "Caudal neural progenitor vs all other cell types"

# ============================================================
# 6. Sort genes
#
#    Positive avg_log2FC = enriched in the cell type of interest
#    Negative avg_log2FC = depleted relative to other cells
# ============================================================

DE_somite <- DE_somite %>%
  arrange(p_val_adj, desc(avg_log2FC))

DE_neuraltube <- DE_neuraltube %>%
  arrange(p_val_adj, desc(avg_log2FC))

DE_caudal <- DE_caudal %>%
  arrange(p_val_adj, desc(avg_log2FC))

# ============================================================
# 7. Add a simple direction column
# ============================================================

DE_somite <- DE_somite %>%
  mutate(
    direction = ifelse(
      avg_log2FC > 0,
      "Enriched in Somite",
      "Depleted in Somite"
    )
  )

DE_neuraltube <- DE_neuraltube %>%
  mutate(
    direction = ifelse(
      avg_log2FC > 0,
      "Enriched in Neural tube",
      "Depleted in Neural tube"
    )
  )

DE_caudal <- DE_caudal %>%
  mutate(
    direction = ifelse(
      avg_log2FC > 0,
      "Enriched in Caudal neural progenitor",
      "Depleted in Caudal neural progenitor"
    )
  )

# ============================================================
# 8. Reorder columns for supplementary-data readability
# ============================================================

DE_somite <- DE_somite %>%
  select(
    gene,
    comparison,
    direction,
    everything()
  )

DE_neuraltube <- DE_neuraltube %>%
  select(
    gene,
    comparison,
    direction,
    everything()
  )

DE_caudal <- DE_caudal %>%
  select(
    gene,
    comparison,
    direction,
    everything()
  )

# ============================================================
# 9. Export ONE Excel workbook containing THREE worksheets
# ============================================================

write_xlsx(
  list(
    "Somite" = DE_somite,
    "Neural tube" = DE_neuraltube,
    "Caudal neural progenitor" = DE_caudal
  ),
  path = "Porcine_TLS_celltype_DE.xlsx"
)