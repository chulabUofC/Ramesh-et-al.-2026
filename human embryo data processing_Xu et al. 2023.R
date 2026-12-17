library(Seurat)
library(Matrix)
library(data.table)

counts <- readMM("GSE157329_raw_counts.mtx.gz")

genes <- fread("GSE157329_gene_annotate.txt.gz", header = TRUE)

cells <- fread("GSE157329_cell_annotate.txt.gz")

head(genes)

rownames(counts) <- genes$gene_short_name

rownames(counts) <- make.unique(genes$gene_short_name)

head(cells)

rownames(cells) <- cells$cell_id

colnames(counts) <- rownames(cells)

dim(counts)
dim(cells)

counts <- as(counts, "CsparseMatrix")

#The size of this matrix is too big on the computer memory. so just subset the trunk data and only work with that
#The bigger reason for only choosing "trunk" dataset is because it's the most relevant in terms of the cell types that somitoid is modelling
colnames(cells)
table(cells$final_annotation)

cells_trunk <- cells[cells$dissection_part == "trunk", ]
nrow(cells_trunk)

counts_trunk <- counts[, cells_trunk$cell_id]

cells_trunk <- cells_trunk[, .(
  cell_id,
  final_annotation,
  stage,
  embryo,
  sample
)]

rownames(cells_trunk) <- cells_trunk$cell_id
cells_trunk$cell_id <- NULL

seurat_obj <- CreateSeuratObject(
  counts = counts_trunk,
  project = "GSE157329_trunk"
)
seurat_obj <- AddMetaData(
  seurat_obj,
  metadata = cells_trunk
)


seurat_obj

seurat_obj[["percent.mt"]] <- PercentageFeatureSet(
  seurat_obj,
  pattern = "^MT-"
)

VlnPlot(
  seurat_obj,
  features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
  ncol = 3
)

#ADJUST ACCORDING TO THE ABOVE GRAPHS.
seurat_obj <- subset(
  seurat_obj,
  subset = percent.mt < 20 &
    nFeature_RNA > 200 &
    nFeature_RNA < 6000
)

seurat_obj <- NormalizeData(seurat_obj)
seurat_obj <- FindVariableFeatures(seurat_obj)
seurat_obj <- ScaleData(seurat_obj)
seurat_obj <- RunPCA(seurat_obj)
seurat_obj <- RunUMAP(seurat_obj, dims = 1:30)

saveRDS(seurat_obj, file = "GSE157329_trunk.rds")

# By final annotation (cell type)
DimPlot(seurat_obj, group.by = "final_annotation", label = TRUE)

# By developmental stage
DimPlot(seurat_obj, group.by = "stage")

#Let's extract the percentage of cells that express/co-express certain markers
counts_mat <- GetAssayData(seurat_obj, slot = "counts")

# Convert to logical: expressed = count > 0
sox2_expr <- counts_mat["SOX2", ] > 0
tbxt_expr <- counts_mat["TBXT", ] > 0
cdx2_expr <- counts_mat["CDX2", ] > 0
meox1_expr <- counts_mat["MEOX1", ] > 0
hes7_expr <- counts_mat["HES7", ] > 0

double_positive <- sox2_expr & tbxt_expr

percent_double_positive <- sum(hes7_expr) / ncol(counts_mat) * 100
percent_double_positive
