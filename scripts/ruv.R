library(data.table)
library(tidyverse)
library(RUVSeq)
library(DESeq2)
library(EnhancedVolcano)
library(RColorBrewer)

setwd("/Volumes/Extreme SSD/work_bidmc/PPMI/GI/kml/PD_20260416/de/ruv")

counts <- fread("/Volumes/Extreme SSD/work_bidmc/PPMI/rnaseq/PPMI_BL_rna_chr22_coding.tsv") %>%
  mutate(Symbol = make.unique(hgnc_symbol)) %>%
  column_to_rownames("Symbol") %>%
  select(-c(hgnc_symbol, GENEID, Geneid))
metadata <- fread("/Volumes/Extreme SSD/work_bidmc/PPMI/GI/kml/PD_20260416/pheno_GIclusters.tsv") %>%
  mutate(PATNO = paste0("PP-", PATNO, "-BLM0T1"),
         clusters = factor(clusters)) %>%
  filter(PATNO %in% colnames(counts)) %>%
  column_to_rownames("PATNO")
keep.id <- rownames(metadata)
counts <- counts %>%
  select({{keep.id}})

all(rownames(metadata) == colnames(counts))

# control proteins (important!)
ctl_genes <- names(sort(apply(counts, 1, var)))[1:200] #Use lowest-variance proteins as pseudo-controls

# create a SeqExpressionSet object
set <- newSeqExpressionSet(as.matrix(counts),
                           phenoData = data.frame(metadata$clusters, row.names = colnames(counts)))
# Normalize
set <- betweenLaneNormalization(set, which = "upper")

# check if correction worked
colors <- brewer.pal(8, "Set2")
png("pca.png")
plotPCA(set, ntop = 15000, col = c("#377EB8", "#FFD92F"), label = F)
dev.off()

# Apply RUVg (remove unwanted variation)
for (k in 6:10) {
  set_ruv <- RUVg(set,
                  cIdx = ctl_genes,
                  k = k)   # number of unwanted factors

  png(paste0("pca_ruv_", k, ".png"))
  p <- plotPCA(set_ruv, col = c("#377EB8", "#FFD92F"), label = F)
  print(p)
  dev.off()
}

# Extract corrected factors
W <- pData(set_ruv)[, grep("W_", colnames(pData(set_ruv)))]
head(W)



# Use in DESeq2
pheno_ruv <- pData(set_ruv) %>%
  mutate(SEX = factor(metadata$SEX[match(rownames(pData(set_ruv)), rownames(metadata))]),
         age_at_visit = metadata$age_at_visit[match(rownames(pData(set_ruv)), rownames(metadata))],
         duration_yrs = metadata$duration_yrs[match(rownames(pData(set_ruv)), rownames(metadata))],
         subgroup_2 = factor(metadata$subgroup_2[match(rownames(pData(set_ruv)), rownames(metadata))]))
dds <- DESeqDataSetFromMatrix(countData = counts(set_ruv),
                              colData = pheno_ruv,
                              design = ~ metadata.clusters + SEX + age_at_visit + duration_yrs + subgroup_2 + W_1 + W_2 + W_3)

dds <- DESeq(dds)

res <- results(dds, alpha = 0.05)
summary(res)
res2 <- lfcShrink(dds, coef = "metadata.clusters_B_vs_A", type = "apeglm")
summary(res2)

res2 <- res2[order(res2$padj),]
head(res2)
results <- res2[order(res2$padj),]
results <- data.frame(Gene=rownames(results), results)
write.table(results, "DE_kml_PD_rna_ruv.tsv", 
            sep = '\t', quote = F, row.names = F)

# Volcano plot
n <- table(metadata$clusters)

png("volcano_kml_PD_rna_ruv.png", res = 300, height = 2500, width = 2500)
EnhancedVolcano(results, FCcutoff = 0.5, pCutoff = 0.05,
                lab = results$Gene,
                drawConnectors = TRUE,
                x = 'log2FoldChange',
                y = 'padj',
                ylab = "-Log10(adj.P)",
                xlim = c(min(results$log2FoldChange, na.rm = TRUE) - 0.5, max(results$log2FoldChange, na.rm = TRUE) + 0.5),
                ylim = c(0, max(-log10(results$padj), na.rm = TRUE) + 1),
                title = paste0("DEGs between Cluster A (n = ", n[1], ") vs. Cluster B (n = ", n[2], ")"),
                subtitle = "")
dev.off()
