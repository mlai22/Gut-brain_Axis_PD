library(data.table)
library(tidyverse)

wgs <- read.table("/Volumes/ExtremeSSD/work_bidmc/PPMI/PPMI_WGS/v4release/wgs_PPMI_12.psam")

pheno_BL <- read.csv("/Volumes/ExtremeSSD/work_bidmc/PPMI/metadata/PPMI_Curated_Data_Cut_Public_20260319/20260316-Table 1.tsv", sep = '\t') %>%
  filter(EVENT_ID == "BL") %>%
  filter(!is.na(scopa_gi)) %>%
  mutate(COHORT_2 = ifelse(COHORT == 1, "PD",
                           ifelse(COHORT == 2, "HC",
                                  ifelse(COHORT == 3, "SWEDD", "Prodromal")))) %>%
  # filter(COHORT_2 %in% c("PD", "HC")) %>%
  # mutate(subgroup_2 = ifelse(COHORT_2 == "HC", "HC",
  #                            ifelse(str_detect(subgroup, "LRRK2"), "LRRK2",
  #                                   ifelse(str_detect(subgroup, "GBA"), "GBA",
  #                                          ifelse(subgroup == "SNCA", "SNCA", 
  #                                                 ifelse(subgroup == "Sporadic PD", "sPD", NA)))))) %>%
  # filter(!is.na(subgroup_2)) %>%
  # mutate(subgroup_2 = factor(subgroup_2, levels = c("HC", "GBA", "LRRK2", "SNCA", "sPD"))) %>%
  mutate(`#FID` = paste0("PP-", PATNO),
         IID = paste0("PP-", PATNO))

# genetic PCs
gPC <- fread("/Volumes/ExtremeSSD/work_bidmc/PPMI/PPMI_WGS/v4release/plink2.eigenvec")

# merge pheno and gPC
df <- merge(pheno_BL, gPC[, 1:12], by = c('#FID', 'IID'))

# covariates
df <- df[order(as.numeric(gsub("PP-", "", df$`#FID`))),]
covariate <- df %>% 
  select(`#FID`, IID, age_at_visit, SEX, LEDD, PC1, PC2, PC3, PC4, PC5, PC6, PC7, PC8, PC9, PC10) #1254
write.table(covariate, "/Volumes/ExtremeSSD/work_bidmc/PPMI/GI/gwas/20260520/covariates.txt", sep = '\t', quote = F, row.names = F)

# phenotype
GI_pheno <- df %>%
  mutate(GI_class = ifelse(scopa_gi >= 2, 2, 1)) %>%
  select(`#FID`, IID, GI_class) #1254
write.table(GI_pheno, "/Volumes/ExtremeSSD/work_bidmc/PPMI/GI/gwas/20260520/pheno.txt", sep = '\t', quote = F, row.names = F)



