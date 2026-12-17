if (!requireNamespace("clusterProfiler", quietly = TRUE))
  BiocManager::install("clusterProfiler")

library(clusterProfiler)
library(org.Hs.eg.db)

install.packages("openxlsx")   # if not already installed
library(openxlsx)

sigs<-read.table("DEgenelist_UnknownCellSet",header=T, sep="\t")

rownames(sigs) <- sigs$GeneID
sigs <- sigs[, -1]


#filter for genes that have log2FoldChnage > 0.5 which will give us positive values
# Positive values mean upregulated genes and Upregulated GO terms
genes_to_test<- rownames(sigs[sigs$logFC>0.15,])
genes_to_test

####  Run GO analysis 
# ketype is symbol- our genes to test as gene names, this can be GeneID or others depending on your dataset
# BP IS biological process, can use other arguments for molecular function MF or CC
GO_results1 <- enrichGO(genes_to_test, OrgDb = "org.Hs.eg.db", keyType = "SYMBOL", ont ="BP" )
GO_results_df <- as.data.frame(GO_results1)
write.xlsx(GO_results_df, "GOterms_upregulatedFemale.xlsx", rowNames = FALSE)

# See top 20 GO terms, adjust number of terms
plot(barplot(GO_results1, showCategory = 20, font.size = 8))


# Perform GO enrichment analysis
GO_results1 <- enrichGO(gene         = genes_to_test, 
                        OrgDb        = org.Hs.eg.db, 
                        keyType      = "SYMBOL", 
                        ont          = "BP", 
                        pAdjustMethod = "BH", 
                        qvalueCutoff = 0.05,
                        readable     = TRUE)

# Convert results to a data frame
GO_results_df2 <- as.data.frame(GO_results1)

# Plot the results
# If you are using clusterProfiler's barplot function, ensure that it is loaded or use the full namespace
dotplot <- dotplot(GO_results1, showCategory = 20, font.size = 8)
print(dotplot)


###########DOWNREGULATED


#filtering genes from sigs that have a Log2FoldChnage < 0.5 for negative values
#therefore downregulated GOterms
genes_to_test2<- rownames(sigs[sigs$logFC<0.15,])
genes_to_test2
GO_results2 <- enrichGO(genes_to_test2, OrgDb = "org.Hs.eg.db", keyType = "SYMBOL", ont ="BP" )
as.data.frame(GO_results2)

GO_results_df3 <- as.data.frame(GO_results2)
write.xlsx(GO_results_df3, "GOterms_UpregulatedMale.xlsx", rowNames = FALSE)

plot(barplot(GO_results2, showCategory = 20, font.size = 8))

GO_results2 <- enrichGO(gene         = genes_to_test2, 
                        OrgDb        = org.Hs.eg.db, 
                        keyType      = "SYMBOL", 
                        ont          = "BP", 
                        pAdjustMethod = "BH", 
                        qvalueCutoff = 0.05,
                        readable     = TRUE)

# Convert results to a data frame
GO_results_df <- as.data.frame(GO_results2)

# Plot the results
# If you are using clusterProfiler's barplot function, ensure that it is loaded or use the full namespace
dotplot <- dotplot(GO_results2, showCategory = 20, font.size = 8)
print(dotplot)