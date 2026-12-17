#we're mapping the organoid data onto the existing embryo_trunk dataset UMAP so that we don't have to run UMAP again

library(Seurat)
library(org.Hs.eg.db)
library(AnnotationDbi)

embryo   <- readRDS("GSE157329_trunk.rds")
organoid <- readRDS("Protocol paper_withD5Mgel_noD0.rds")


embryo$dataset   <- "Embryo_trunk"
organoid$dataset <- "Organoid"

ens <- rownames(organoid)
ens <- sub("\\..*$", "", ens)

symbols <- mapIds(
  org.Hs.eg.db,
  keys     = ens,
  keytype  = "ENSEMBL",
  column   = "SYMBOL"
)

# Replace NA symbols with original Ensembl IDs
symbols[is.na(symbols)] <- ens[is.na(symbols)]

# Ensure uniqueness
symbols <- make.unique(symbols)


counts <- GetAssayData(
  organoid,
  layer = "counts"
)

rownames(counts) <- symbols

organoid[["RNA"]] <- CreateAssayObject(counts = counts)

DefaultAssay(organoid) <- "RNA"

organoid <- UpdateSeuratObject(organoid)

DefaultAssay(organoid) <- "RNA"

#organoid <- NormalizeData(organoid, verbose = FALSE)
#organoid <- FindVariableFeatures(organoid, nfeatures = 3000, verbose = FALSE)
#organoid <- ScaleData(organoid, verbose = FALSE)
#organoid <- RunPCA(organoid, npcs = 30, verbose = FALSE)

common.genes <- intersect(
  rownames(embryo),
  rownames(organoid)
)


embryo   <- subset(embryo, features = common.genes)
organoid <- subset(organoid, features = common.genes)

#re-process embryo dataset with only common genes
DefaultAssay(embryo) <- "RNA"

embryo <- NormalizeData(embryo, verbose = FALSE)
embryo <- FindVariableFeatures(embryo, nfeatures = 5000, verbose = FALSE)
embryo <- ScaleData(embryo, verbose = FALSE)
embryo <- RunPCA(embryo, npcs = 30, verbose = FALSE)

# Compute UMAP once; return.model is critical for projection
embryo <- RunUMAP(
  embryo,
  dims = 1:30,
  return.model = TRUE
)

#re-process organoid dataset with only common genes
DefaultAssay(organoid) <- "RNA"

organoid <- NormalizeData(organoid, verbose = FALSE)
organoid <- FindVariableFeatures(organoid, nfeatures = 5000, verbose = FALSE)
organoid <- ScaleData(organoid, verbose = FALSE)
organoid <- RunPCA(organoid, npcs = 30, verbose = FALSE)

features_use <- intersect(
  VariableFeatures(embryo),
  VariableFeatures(organoid)
)

length(features_use)

write.csv(features_use, "overlapping genes used to find transfer anchors.csv", row.names = FALSE, quote = FALSE)

features_union <- union(
  VariableFeatures(embryo),
  VariableFeatures(organoid)
)

length(features_union)

# Find anchors
anchors <- FindTransferAnchors(
  reference = embryo,
  query     = organoid,
  features  = features_use,
  reduction = "pcaproject",
  reference.reduction = "pca", 
  dims      = 1:20
)

# Map organoid dataset onto embryo dataset
organoid_mapped <- MapQuery(
  anchorset = anchors,
  query = organoid,
  reference = embryo,
  refdata = list(final_annotation = "final_annotation"),  # <- maps embryo$final_annotation onto query
  reference.reduction = "pca",
  reduction.model = "umap"
)

head(organoid_mapped$predicted.final_annotation)
unique(organoid_mapped$predicted.final_annotation)

saveRDS(organoid_mapped, file = "organoid_mapped_onEmbryoUMAP.rds")

#if you want to reload this organoid mapped object in a fresh session just to re-do downstream visualization.
#if continuing from the earlier session, then ignore.
organoid_mapped <- readRDS("organoid_mapped_onEmbryoUMAP.rds")

#VISUALIZATION
library(ggplot2)
library(dplyr) 

# First, set the embeddings to use the embryo UMAP
organoid_mapped <- SetIdent(organoid_mapped, value = "predicted.final_annotation")

# Extract UMAP coordinates for embryo and mapped organoid
embryo_umap <- Embeddings(embryo, "umap")
organoid_umap <- Embeddings(organoid_mapped, "ref.umap")  # mapped onto embryo UMAP

# Combine into a single data frame for plotting
plot_df <- rbind(
  data.frame(UMAP_1 = embryo_umap[,1],
             UMAP_2 = embryo_umap[,2],
             Dataset = "Embryo",
             CellType = embryo$final_annotation),  # or whatever column has embryo cell types
  data.frame(UMAP_1 = organoid_umap[,1],
             UMAP_2 = organoid_umap[,2],
             Dataset = "Organoid",
             CellType = organoid_mapped$predicted.final_annotation)
)

# Plot
ggplot(plot_df, aes(x = UMAP_1, y = UMAP_2, color = Dataset)) +
  geom_point(alpha = 0.6, size = 1, shape = 16) +  # all circles
  scale_color_manual(values = c("Embryo" = "lightgrey", "Organoid" = "purple")) +
  theme_classic() +
  labs(title = "Organoid cells mapped onto embryo UMAP", color = "Dataset")

# Define relevant cell types you want to highlight
relevant_celltypes <- c("sclerotome.early","sclerotome.late","dermomyotome","aPSM","NMP","pPSM","myotome-1","myotome-2","syndetome","chondrogenic progenitors",
                        "migrating hypaxial muscle-1","migrating hypaxial muscle-2")

legend_order <- c(
  "NMP",
  "pPSM",
  "aPSM",
  "sclerotome.early",
  "sclerotome.late",
  "dermomyotome",
  "myotome",
  "migrating hypaxial muscle",
  "syndetome",
  "chondrogenic progenitors",
  "Other"
)

# Create a new column for color
plot_df$Highlight <- factor(
  dplyr::case_when(
    plot_df$CellType %in% c("myotome-1", "myotome-2") ~ "myotome",
    plot_df$CellType %in% c("migrating hypaxial muscle-1",
                            "migrating hypaxial muscle-2") ~ "migrating hypaxial muscle",
    plot_df$CellType %in% relevant_celltypes ~ plot_df$CellType,
    TRUE ~ "Other"
  ),
  levels = legend_order
)

# Define colors: relevant types get colors, others grey
highlight_colors <- c(
  # Sclerotome / cartilage
  "sclerotome.early"         = "#1B9E77",
  "sclerotome.late"          = "#004D40",
  "chondrogenic progenitors" = "#A6CEE3",
  
  # Muscle lineage
  "dermomyotome"             = "#7570B3",
  "myotome"                  = "#E31A1C",
  "migrating hypaxial muscle"= "#FF7F00",
  
  # PSM / progenitors
  "aPSM"                     = "#33A02C",
  "pPSM"                     = "#B2DF8A",
  "NMP"                      = "#1F78B4",
  
  # Tendon
  "syndetome"                = "#6A3D9A",
  
  # Background
  "Other"                    = "grey85"
)

# Plot
ggplot(plot_df, aes(UMAP_1, UMAP_2, color = Highlight)) +
  geom_point(alpha = 0.6, size = 0.5) +
  scale_color_manual(
    values = highlight_colors,
    drop = FALSE,
    guide = guide_legend(
      override.aes = list(size = 4, alpha = 1)
    )
  ) +
  theme_classic() +
  labs(
    title = "Highlighted relevant cell types on embryo UMAP",
    color = "Cell Type"
  )