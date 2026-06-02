library(tidyverse)
library(ggplot2)
library(RColorBrewer)

# brewer.pal(8, "Set1")
# "#E41A1C" "#377EB8" "#4DAF4A" "#984EA3" "#FF7F00" "#FFFF33" "#A65628" "#F781BF"
# "#66C2A5" "#FC8D62" "#8DA0CB" "#E78AC3" "#A6D854" "#FFD92F" "#E5C494" "#B3B3B3"
# "#8DD3C7" "#FFFFB3" "#BEBADA" "#FB8072" "#80B1D3" "#FDB462" "#B3DE69" "#FCCDE5"
setwd("/Volumes/ExtremeSSD/work_bidmc/PPMI/GI/kml/PD_20260416")

dat <- read.csv("pheno_GIclusters.tsv", sep = '\t') %>%
  pivot_longer(cols = c("GI_BL", "GI_V04", "GI_V06", "GI_V08", "GI_V10", "GI_V12"),
               names_to = "Visit", values_to = "GI_at_visit") %>%
  mutate(Months = ifelse(Visit == "GI_BL", 0, 
                         ifelse(Visit == "GI_V04", 12,
                                ifelse(Visit == "GI_V06", 24,
                                       ifelse(Visit == "GI_V08", 36,
                                              ifelse(Visit == "GI_V10", 48,
                                                     ifelse(Visit == "GI_V12", 60, "NA"))))))) %>%
  mutate(Months = as.numeric(Months)) %>%
  select(PATNO, clusters, Visit, Months, GI_at_visit) %>%
  group_by(clusters, Months) %>%
  summarise(mean_GI_at_visit = mean(GI_at_visit, na.rm = T), 
            sd_GI_at_visit = sd(GI_at_visit, na.rm = T), .groups = "drop")

library(lme4)
library(lmerTest)
library(ggeffects)
library(RColorBrewer)
library(tidyverse)
library(broom.mixed) # output a table from lmer results

setwd("/Volumes/ExtremeSSD/work_bidmc/PPMI/GI/kml/PD_20260416")

color <- brewer.pal(8, "Dark2")

kml_cluster <- read.csv("pheno_GIclusters.tsv", sep = '\t') %>%
  select(PATNO, clusters)

pheno <- read.csv("/Volumes/ExtremeSSD/work_bidmc/PPMI/metadata/PPMI_Curated_Data_Cut_Public_20260319/20260316-Table 1.tsv", sep = '\t') %>%
  filter(!is.na(scopa_gi)) %>%
  mutate(COHORT_2 = ifelse(COHORT == 1, "PD",
                           ifelse(COHORT == 2, "HC",
                                  ifelse(COHORT == 3, "SWEDD", "Prodromal")))) %>%
  filter(COHORT_2 == "PD") %>%
  mutate(subgroup_2 = ifelse(str_detect(subgroup, "LRRK2"), "LRRK2",
                             ifelse(str_detect(subgroup, "GBA"), "GBA",
                                    ifelse(subgroup == "SNCA", "SNCA", 
                                           ifelse(subgroup == "Sporadic PD", "sPD", NA))))) %>%
  filter(!is.na(subgroup_2)) %>%
  mutate(subgroup_2 = factor(subgroup_2, levels = c("sPD", "GBA", "LRRK2", "SNCA"))) %>%
  filter(EVENT_ID %in% c('BL', 'V04', 'V06', 'V08', 'V10', 'V12')) %>%
  mutate(Months = ifelse(EVENT_ID == "BL", 0, 
                         ifelse(EVENT_ID == "V04", 12,
                                ifelse(EVENT_ID == "V06", 24,
                                       ifelse(EVENT_ID == "V08", 36,
                                              ifelse(EVENT_ID == "V10", 48,
                                                     ifelse(EVENT_ID == "V12", 60, "NA"))))))) %>%
  mutate(Months = as.numeric(Months))

pheno2 <- merge(pheno, kml_cluster, by = "PATNO")


list <- c('updrs1_score', 'updrs2_score', 'updrs3_score', 'moca', 'MIA_CAUDATE_BILAT', 'MIA_PUTAMEN_BILAT', 'MIA_STRIATUM_BILAT')
name <- c('UPDRS-I', 'UPDRS-II', 'UPDRS-III', 'MoCA', 'Caudate', 'Putamen', 'Striatum')


##### linear mixed model #####
lmm <- lmer(scopa_gi ~ SEX + age_at_visit + duration_yrs + LEDD*clusters + Months*clusters + (1|PATNO), data = pheno2)
summary(lmm)

pred.lmm <- ggpredict(lmm, terms = c("Months", "clusters")) %>%
  as.data.frame() %>%
  rename(Months = x, clusters = group)

obs <- pheno2 %>%
  group_by(Months, clusters) %>%
  summarise(obsv = mean(scopa_gi, na.rm = T))

df <- merge(pred.lmm, obs, by = c("Months", "clusters"))


png("GI_best_partition_PD_pred.png", res = 300, height = 1000, width = 1500)
ggplot(data = dat, aes(x = Months, y = mean_GI_at_visit, group = clusters, color = clusters))+
  geom_errorbar(aes(ymin = mean_GI_at_visit-sd_GI_at_visit, ymax = mean_GI_at_visit+sd_GI_at_visit), 
                width = 0.7)+
  geom_line()+
  geom_point()+
  scale_x_continuous(breaks = seq(0, 60, 12))+
  scale_color_manual(values = c("#377EB8", "#FFD92F"))+
  geom_line(data = df, aes(Months, predicted, colour = clusters), linetype = "dashed")+
  geom_ribbon(data = df, aes(x = Months, ymin = conf.low, ymax = conf.high, fill = clusters),
              alpha = 0.3, colour = NA, inherit.aes = FALSE)+
  scale_color_manual(values = c("A" = "#377EB8",
                                "B" = "#FFD92F"))+
  scale_fill_manual(values = c("A" = "#377EB8",
                               "B" = "#FFD92F"))+
  # geom_point(data = pheno2, aes(x = Months, y = scopa_gi, colour = clusters, alpha = 0.3))+
  # guides(alpha = "none")+
  ylab("GI scale")+
  theme_classic()
dev.off()




# png("lmm/lmm_PD_GI.png", res = 300, width = 2000, height = 1500)
# p <- ggplot(df, aes(Months, predicted, colour = clusters))+
#   geom_line()+
#   # facet_wrap(~ group)+
#   geom_ribbon(aes(ymin = conf.low, ymax = conf.high, fill = clusters),
#               alpha = 0.3, colour = NA)+
#   scale_color_manual(values = c("A" = "#377EB8",
#                                 "B" = "#FFD92F"))+
#   scale_fill_manual(values = c("A" = "#377EB8",
#                                "B" = "#FFD92F"))+
#   geom_point(data = pheno2, aes(x = Months, y = scopa_gi, colour = clusters, alpha = 0.3))+
#   guides(alpha = "none")+
#   # geom_line(aes(x = Months, y = obsv, group = clusters, colour = clusters),
#   #           linetype = "dashed")+
#   # scale_color_npg_adaptive()+
#   # scale_fill_npg_adaptive()+
#   xlab("Months")+
#   ylab("GI")+
#   theme(legend.position = "right",
#         axis.title = element_text(size = 18),
#         axis.text = element_text(size = 18))
# print(p)
# dev.off()

