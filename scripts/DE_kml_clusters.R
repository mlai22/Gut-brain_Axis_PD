library(data.table)
library(tidyverse)
library(sva)
library(limma)
library(DESeq2)
library(EnhancedVolcano)

setwd("/Volumes/ExtremeSSD/work_bidmc/PPMI/GI/kml/PD_20260416")

df <- read.csv("pheno_GIclusters.tsv", sep = '\t') %>%
  mutate(SEX = factor(SEX),
         clusters = factor(clusters),
         subgroup_2 = factor(subgroup_2, levels = c('sPD', 'GBA', 'LRRK2', 'SNCA')))
df_longit <- read.csv("/Volumes/ExtremeSSD/work_bidmc/PPMI/metadata/PPMI_Curated_Data_Cut_Public_20260319/20260316-Table 1.tsv", sep = '\t')
df_longit <- merge(df_longit, df[, c('PATNO', 'clusters')], by = "PATNO")

###############################################################################
#                               Transcriptomics                               #
###############################################################################
rna_count <- fread("/Volumes/ExtremeSSD/work_bidmc/PPMI/rnaseq/PPMI_BL_rna_chr22_coding.tsv", sep = '\t') %>%
  mutate(Symbol = make.unique(hgnc_symbol)) %>%
  column_to_rownames("Symbol") %>%
  select(-c(hgnc_symbol, GENEID, Geneid))

df_rna <- df %>%
  mutate(PATNO = paste0("PP-", PATNO, "-BLM0T1"))
rna_count <- rna_count[, which(colnames(rna_count) %in% df_rna$PATNO)]
rna_count <- rna_count[, order(colnames(rna_count))] 

df_rna <- df_rna %>%
  filter(PATNO %in% colnames(rna_count)) %>%
  arrange(PATNO) %>%
  column_to_rownames("PATNO")

all(rownames(df_rna) == colnames(rna_count))

############ Surrogate Variable Analysis (SVA) ############ 
dds <- DESeqDataSetFromMatrix(countData = rna_count,
                              colData = df_rna,
                              design = ~ clusters + SEX + age_at_visit + duration_yrs + subgroup_2 + LEDD)
# pre-filtering: removing rows in which there are very few reads
keep <- rowSums(counts(dds) >= 10) >= ncol(dds)*0.2
dds <- dds[keep,]

# estimate size factors
dds <- estimateSizeFactors(dds)

vsd <- vst(dds, blind = TRUE)
mat <- assay(vsd)

# # extract normalized counts
# norm_counts <- counts(dds, normalized = TRUE)
# mat <- log2(norm_counts + 1)

mod  <- model.matrix(~ clusters + SEX + age_at_visit + duration_yrs + subgroup_2, data = colData(dds))
mod0 <- model.matrix(~ SEX + age_at_visit + duration_yrs + subgroup_2, data = colData(dds))

n.sv <- num.sv(mat, mod, method = "leek")
n.sv

# estimate the surrogate variables
svobj <- svaseq(mat, mod, mod0, n.sv = n.sv)

df.sv <- cbind(df_rna, svobj$sv)
colnames(df.sv)[194:(194+n.sv-1)] <- paste0("SV", 1:n.sv)
dds <- DESeqDataSetFromMatrix(countData = rna_count,
                              colData = df.sv,
                              design = ~ clusters + SEX + age_at_visit + duration_yrs + subgroup_2 + LEDD + SV1 + SV2)


# speed up
library("BiocParallel")
register(MulticoreParam(4))

dds <- DESeq(dds)

res <- results(dds, contrast = c("clusters", "B", "A"), alpha = 0.05)
summary(res)
res2 <- lfcShrink(dds, coef = "clusters_B_vs_A", type = "apeglm")
summary(res2)

results <- res2[order(res2$padj),]
results <- data.frame(Gene=rownames(results), results)
write.table(results, "de/sva/DE_kml_PD_rna_sva.tsv", sep = '\t', quote = F, row.names = F)


n <- table(df.sv$clusters)

png("de/sva/volcano_kml_PD_rna_sva.png", res = 300, height = 2500, width = 2500)
EnhancedVolcano(results, FCcutoff = 0, pCutoff = 0.05,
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

# png("de/sva/temp2.png", res = 300, height = 2500, width = 2500)
# plotPCA(vst(dds), intgroup = "clusters", ntop = 15000)
# dev.off()

###############################################################################
#                             End: Transcriptomics                            #
###############################################################################

###############################################################################
#                                Metabolomics                                 #
###############################################################################
dat5 <- fread("/Volumes/ExtremeSSD/work_bidmc/PPMI/metabolomics_PPMI180/Metabolomic_Analysis/Metabolomic_Analysis_of_LRRK2_PD_5_of_5.csv") %>% as.data.frame()

# select UNITS:adjusted_area_ratio
metabolomics <- dat5 %>% filter(UNITS == 'adjusted_area_ratio') %>% 
  arrange(PATNO, CLINICAL_EVENT) %>%
  select(PATNO, CLINICAL_EVENT, TESTNAME, TESTVALUE) %>%
  spread(TESTNAME, TESTVALUE) %>% # reshape the data from long to wide
  distinct(PATNO, .keep_all = T) #607

df_metabolomics <- metabolomics %>%
  column_to_rownames("PATNO") %>%
  select(-CLINICAL_EVENT) #607x298

# QC: exclude metabolites with > 20% missing values
count <- apply(df_metabolomics, 2, function(x){
  sum(is.na(x))
})
metabolics_qc <- df_metabolomics[, -which(count > nrow(df_metabolomics)*0.5)] #607x290
metabolics_qc <- log2(metabolics_qc + 1)

library(impute)
temp <- t(metabolics_qc) %>% as.matrix()
imputed_data <- impute.knn(temp, k = 10)$data %>%
  as.data.frame() %>% t()


# update the age at visit due to the different visit time
df2 <- merge(metabolomics[, 1:2], df, by = "PATNO") %>% #284
  mutate(subgroup_2 = factor(subgroup_2, levels = c("sPD", "GBA", "LRRK2"))) 
df2$LEDD_at_visit <- df_longit$LEDD[match(interaction(df2$PATNO, df2$CLINICAL_EVENT), interaction(df_longit$PATNO, df_longit$EVENT_ID))]
df2$age_at_visit <- df_longit$age_at_visit[match(interaction(df2$PATNO, df2$CLINICAL_EVENT), interaction(df_longit$PATNO, df_longit$EVENT_ID))]
df2$duration_yrs <- df_longit$duration_yrs[match(interaction(df2$PATNO, df2$CLINICAL_EVENT), interaction(df_longit$PATNO, df_longit$EVENT_ID))]
# write.table(df2, "/Volumes/Extreme SSD/work_bidmc/PPMI/GI/kml/PD_20260416/de/metadata_metabolomics.tsv",
#             sep = '\t', quote = F, row.names = F)

df3 <- df2 %>%
  filter(!is.na(LEDD_at_visit)) %>%
  arrange(as.character(PATNO)) #259

metabolics_qc <- metabolics_qc[rownames(metabolics_qc) %in% df3$PATNO,] %>%
  arrange(rownames(.))

all(rownames(df3) == rownames(metabolics_qc))

n <- table(df3$clusters)

source("/Volumes/ExtremeSSD/work_bidmc/scripts/DE/DE_limma.R")
mod <- model.matrix(~ clusters-1 + SEX + age_at_visit + duration_yrs + subgroup_2 + LEDD_at_visit, data = df3)
colnames(mod) <- c('A', 'B', 'Male', 'age_at_visit', 'duration_yrs', 'GBA', 'LRRK2', 'LEDD_at_visit')
res <- de_func(model = mod, feature = metabolics_qc, contrasts = "B-A", 
        table.out = "de/DE_kml_PD_metabolomics.tsv")

png("de/volcano_kml_PD_metabolomics.png", res = 300, height = 2500, width = 2500)
EnhancedVolcano(res$results, FCcutoff = 0, pCutoff = 0.01,
                lab = res$results$Symbol,
                drawConnectors = TRUE,
                x = 'logFC',
                y = 'P.Value',
                ylab = "-Log10(P)",
                xlim = c(min(res$results$logFC, na.rm = TRUE) - 0.5, max(res$results$logFC, na.rm = TRUE) + 0.5),
                ylim = c(0, max(-log10(res$results$P.Value), na.rm = TRUE) + 0.1),
                title = paste0("Dysregulated metabolites \n between Cluster A (n = ", n[1], ") vs. Cluster B (n = ", n[2], ")"),
                subtitle = "")
dev.off()

###############################################################################
#                             End: Metabolomics                               #
###############################################################################

###############################################################################
#                               Urine Proteomics                              #
###############################################################################
urine_proteomics <- fread("/Volumes/ExtremeSSD/work_bidmc/PPMI/proteomics/Urine_Proteomics/DF2_log2_pc4.tsv", sep = '\t')
df_proteomics <- as.data.frame(urine_proteomics[, -c(1:9)])
rownames(df_proteomics) <- urine_proteomics$PATNO

expr <- normalizeBetweenArrays(t(df_proteomics), method = "none")

# simple median imputation per protein
expr_imp <- expr
for (i in 1:nrow(expr_imp)) {
  expr_imp[i, is.na(expr_imp[i, ])] <- median(expr_imp[i, ], na.rm = TRUE)
}

df2 <- merge(urine_proteomics[, c(1, 6:9)], df, by = "PATNO") %>% #445
  mutate(subgroup_2 = factor(subgroup_2, levels = c("sPD", "GBA", "LRRK2"))) %>%
  column_to_rownames("PATNO")

df_proteomics <- expr_imp[, colnames(expr_imp) %in% rownames(df2)]

all(colnames(df_proteomics) == rownames(df2))

##### SVA #####
mod  <- model.matrix(~ clusters + SEX + age_at_visit + duration_yrs + subgroup_2, data = df2)
mod0 <- model.matrix(~ SEX + age_at_visit + duration_yrs + subgroup_2, data = df2)

n.sv <- num.sv(df_proteomics, mod, method = "leek")
n.sv

# estimate the surrogate variables
svobj <- svaseq(df_proteomics, mod, mod0, n.sv = n.sv)

df2 <- cbind(df2, svobj$sv)
colnames(df2)[ncol(df2)] <- "SV1"

n <- table(df2$clusters)

source("/Volumes/ExtremeSSD/work_bidmc/scripts/DE/DE_limma.R")
mod <- model.matrix(~ clusters-1 + age_at_visit + SEX + duration_yrs + subgroup_2 + LEDD + SV1, data = df2)
colnames(mod)[1:7] <- c('A', 'B', 'age_at_visit', 'Male', 'duration_yrs', 'GBA', 'LRRK2')
res <- de_func(model = mod, feature = t(df_proteomics), contrasts = "B-A", 
               table.out = "de/sva/DE_kml_PD_urine_sva.tsv")
res$results$Symbol <- gsub("\\;.*|\\_.*", "", res$results$Symbol)
# no significant urine proteins

png("de/sva/volcano_kml_PD_urine_sva.png", res = 300, height = 2500, width = 2500)
EnhancedVolcano(res$results, FCcutoff = 0, pCutoff = 0.01,
                lab = res$results$Symbol,
                drawConnectors = TRUE,
                x = 'logFC',
                y = 'P.Value',
                ylab = "-Log10(P)",
                xlim = c(min(res$results$logFC, na.rm = TRUE) - 0.5, max(res$results$logFC, na.rm = TRUE) + 0.5),
                ylim = c(0, max(-log10(res$results$P.Value), na.rm = TRUE) + 0.1),
                title = paste0("Dysregulated urine proteins \n between Cluster A (n = ", n[1], ") vs. Cluster B (n = ", n[2], ")"),
                subtitle = "")
dev.off()

###############################################################################
#                             End: Urine Proteomics                           #
###############################################################################

###############################################################################
#                               CSF Proteomics                                #
###############################################################################
anno <- read.csv('/Volumes/ExtremeSSD/work_bidmc/PPMI/proteomics/p151/Proteomic_Analysis/PPMI_Project_151_pqtl_Analysis_-Table 1.csv')
proteomics <- fread('/Volumes/ExtremeSSD/work_bidmc/PPMI/proteomics/p151/Proteomic_Analysis/proteomics_220621.tsv', sep = '\t', check.names = F, header = T)
proteomics <- as.data.frame(proteomics)
rownames(proteomics) <- proteomics$PATNO
proteomics <- proteomics[, -1]
probe_human <- anno %>% 
  filter(SOMA_SEQ_ID %in% colnames(proteomics) & ORGANISM == "Human") %>% 
  distinct(SOMA_SEQ_ID)
proteomics_human <- proteomics[, probe_human[, 1]] #1158x4779
name_symbol <- anno[match(colnames(proteomics_human), anno[, 'SOMA_SEQ_ID']), 'TARGET_GENE_SYMBOL'] #4779 SOMAmers targeting 4102 unique proteins
colnames(proteomics_human) <- name_symbol

### PCA for all probes of proteins
pc_protein <- read.csv("/Volumes/ExtremeSSD/work_bidmc/PPMI/proteomics/p151/Proteomic_Analysis/Proteomics_PC.tsv", sep = '\t')
# pc_protein <- prcomp(t(proteomics_human), scale = T)
# pc4_protein <- pc_protein$rotation[, 1:4]
# pc4_protein <- cbind("PATNO"=proteomics_df[, 1], pc4_protein)

# merge PCs with phenotype
df2 <- merge(pc_protein, df, by = "PATNO") #574
n <- table(df2$clusters)

# extract common IDs in proteomics and phenotype
df_proteomics <- proteomics_human[rownames(proteomics_human) %in% df2$PATNO,]

all(rownames(df_proteomics) == df2$PATNO)

source("/Volumes/ExtremeSSD/work_bidmc/scripts/DE/DE_limma.R")
mod <- model.matrix(~ clusters-1 + age_at_visit + SEX + duration_yrs + subgroup_2 + LEDD + PC1 + PC2 + PC3 + PC4, data = df2)
colnames(mod)[1:8] <- c('A', 'B', 'age_at_visit', 'Male', 'duration_yrs', 'GBA', 'LRRK2', 'SNCA')
res <- de_func(model = mod, feature = df_proteomics, contrasts = "B-A", 
               table.out = "de/DE_kml_PD_csf.tsv")
# no significant proteins

png("de/volcano_kml_PD_csf.png", res = 300, height = 2500, width = 2500)
EnhancedVolcano(res$results, FCcutoff = 0, pCutoff = 0.01,
                lab = res$results$ID,
                drawConnectors = TRUE,
                x = 'logFC',
                y = 'P.Value',
                ylab = "-Log10(P)",
                xlim = c(min(res$results$logFC, na.rm = TRUE) - 0.5, max(res$results$logFC, na.rm = TRUE) + 0.5),
                ylim = c(0, max(-log10(res$results$P.Value), na.rm = TRUE) + 0.1),
                title = paste0("Dysregulated CSF proteins \n between Cluster A (n = ", n[1], ") vs. Cluster B (n = ", n[2], ")"),
                subtitle = "")
dev.off()


###############################################################################
#                           End: CSF Proteomics                               #
###############################################################################

csf <- fread("/Volumes/ExtremeSSD/work_bidmc/PPMI/GI/kml/PD_20260416/de/DE_kml_PD_csf.tsv") %>%
  filter(P.Value < 0.01)
urine <- fread("/Volumes/ExtremeSSD/work_bidmc/PPMI/GI/kml/PD_20260416/de/DE_kml_PD_urine.tsv") %>%
  mutate(ID = gsub("\\;.*|\\_.*", "", Symbol)) %>%
  filter(P.Value < 0.01)
WB_rna <- fread("/Volumes/ExtremeSSD/work_bidmc/PPMI/GI/kml/PD_20260416/de/DE_kml_PD_rna.tsv") %>%
  filter(padj < 0.05) 

intersect(csf$ID, urine$ID)
intersect(csf$ID, WB_rna$Gene)
intersect(urine$ID, WB_rna$Gene)


library(VennDiagram)

v <- venn.diagram(x = list(csf$ID, urine$ID, WB_rna$Gene),
                  category.names = c('CSF', 'Urine', 'WB_rna'),
                  filename = NULL,
                  cex=1.5,
                  cat.pos = c(-35, 35, 180),
                  cat.dist = c(0.025, 0.05, 0.025),
                  margin = 0.05,
                  col = c("#440154ff", "#21908dff", "#EFC000FF"),
                  fill = c("#440154ff", "#21908dff", "#EFC000FF"))
 
png("de/venn_csf_urine_rna.tiff", res = 300, width = 1500, height = 1500)
grid.newpage()
grid.draw(v)
dev.off()
