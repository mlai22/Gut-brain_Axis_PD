# install.packages("~/clv_0.3-2.5.tar", repos = NULL, type = "source")
# install.packages("~/longitudinalData_2.4.7.tar", repos = NULL, type = "source")
# install.packages("~/kml_2.5.0.tar", repos = NULL, type = "source")

library(kml)
library(data.table)
library(tidyverse)

set.seed(20260416)
# load("/Volumes/Extreme SSD/work_bidmc/PPMI/SCOPA-AUT/kml/cldGI.Rdata")

pheno <- read.csv("/Volumes/Extreme SSD/work_bidmc/PPMI/metadata/PPMI_Curated_Data_Cut_Public_20260319/20260316-Table 1.tsv", sep = '\t') %>%
  filter(!is.na(scopa_gi)) %>%
  mutate(COHORT_2 = ifelse(COHORT == 1, "PD",
                           ifelse(COHORT == 2, "HC",
                                  ifelse(COHORT == 3, "SWEDD", "Prodromal")))) %>%
  filter(COHORT_2 %in% c("PD", "HC")) %>%
  mutate(subgroup_2 = ifelse(COHORT_2 == "HC", "HC",
                             ifelse(str_detect(subgroup, "LRRK2"), "LRRK2",
                                    ifelse(str_detect(subgroup, "GBA"), "GBA",
                                           ifelse(subgroup == "SNCA", "SNCA", 
                                                  ifelse(subgroup == "Sporadic PD", "sPD", NA)))))) %>%
  filter(!is.na(subgroup_2)) %>%
  mutate(subgroup_2 = factor(subgroup_2, levels = c("HC", "GBA", "LRRK2", "SNCA", "sPD")))

### Data preparation
pheno_wide <- pheno %>%
  select(PATNO, EVENT_ID, scopa_gi) %>%
  filter(EVENT_ID %in% c("BL", "V04", "V06", "V08", "V10", "V12")) %>%
  pivot_wider(names_from = "EVENT_ID", values_from = "scopa_gi") %>%
  mutate(n_miss_visits = rowSums(is.na(.))) %>%
  filter(n_miss_visits < 5 & !is.na(BL)) %>% # exclude 136 samples
  select(-n_miss_visits)

### Impute missing values
GI_imputation <- as.data.frame(imputation(as.matrix(pheno_wide[, -1])))
GI_imputation <- round(GI_imputation)
colnames(GI_imputation) <- paste0("GI_", colnames(GI_imputation))
GI_imputation$PATNO <- pheno_wide$PATNO


# merge phenotype at baseline
pheno_BL <- pheno %>%
  filter(EVENT_ID == "BL")
pheno_BL <- merge(pheno_BL, GI_imputation, by = 'PATNO') %>%
  mutate(log2_ptau = log2(ptau + 1),
         log2_tau = log2(tau + 1),
         log2_asyn = log2(asyn + 1),
         log2_abeta = log2(abeta + 1))

# check GI at BL is the same
all(pheno_BL$scopa_gi == pheno_BL$GI_BL)

# extract PD cases
df_PD <- pheno_BL %>%
  filter(COHORT_2 == "PD") # 1319 samples

###### KML ###### 
setwd("/Volumes/ExtremeSSD/work_bidmc/PPMI/GI/kml/PD_20260416")

cldGI_PD <- cld(df_PD, timeInData = 184:189, time = c(0, 12, 24, 36, 48, 60))
cldGI_PD

### Build optimal cluster with three redrawings
kml(cldGI_PD, nbRedrawing = 20, toPlot = 'none')

# tiff("GI_kml_clusters.tiff")
# kml(cldGI_PD, nbClusters = 2, nbRedrawing = 20, toPlot = 'both')
# dev.off()
# 
# ### Explore results
# # check the best number of clusters
# tiff("GI_criterions.tiff")
# plotAllCriterion(cldGI_PD)
# dev.off()

# load("cldGI_PD.Rdata")

### See the best partition
tiff("GI_best_partition_PD.tiff", res = 200, width = 1800, height = 1000)
try(choice(cldGI_PD))
dev.off()

df_PD$clusters <- getClusters(cldGI_PD, 2)
write.table(df_PD, "pheno_GIclusters.tsv", sep = '\t', quote = F, row.names = F)


df_PD <- read.csv("pheno_GIclusters.tsv", sep = '\t')

table(df_PD$clusters)
table(df_PD$clusters, df_PD$SEX)
table(df_PD$clusters, df_PD$subgroup_2)
table(df_PD$clusters, df_PD$APOE)
table(df_PD$clusters, df_PD$APOE_e4)
chisq.test(table(df_PD$clusters, df_PD$SEX))
chisq.test(table(df_PD$clusters, df_PD$subgroup_2))
chisq.test(table(df_PD$clusters, df_PD$APOE))
chisq.test(table(df_PD$clusters, df_PD$APOE_e4))

summary <- function(data, x){
  sum_stat <- data %>% group_by(clusters) %>% 
    summarise(Mean = mean({{x}}, na.rm = T), SD = sd({{x}}, na.rm = T), 
              Median = median({{x}}, na.rm = T),
              Q1 = quantile({{x}}, 0.25, na.rm = T),
              Q3 = quantile({{x}}, 0.75, na.rm = T))
  return(sum_stat)
}
summary(df_PD, LEDD)
t.test(LEDD ~ clusters, data = df_PD)$p.value
wilcox.test(scopa_gi ~ clusters, data = df_PD)$p.value

ks.test(df_PD$LEDD[df_PD$clusters == "A"], df_PD$LEDD[df_PD$clusters == "B"])


png("LEDD_dist_clustsers.png", res = 300, width = 1500, height = 1500)
ggplot(df_PD, aes(x = LEDD, fill = clusters))+
  geom_density(alpha = 0.5) +
  theme_minimal()
dev.off()

