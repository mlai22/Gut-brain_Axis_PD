library(cutpointr)

pheno_BL <- read.csv("/Volumes/Extreme SSD/work_bidmc/PPMI/metadata/PPMI_Curated_Data_Cut_Public_20260319/20260316-Table 1.tsv", sep = '\t') %>%
  filter(EVENT_ID == "BL") %>%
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

######### Find a cut off point to discriminate PD and HC #########
set.seed(20260415)
cp <- cutpointr(pheno_BL, scopa_gi, COHORT_2,
                boot_runs = 5000, boot_stratify = TRUE)
summary(cp)



