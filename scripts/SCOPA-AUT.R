library(data.table)
library(tidyverse)
library(ggpubr)
library(RColorBrewer)

color <- brewer.pal(8, "Dark2")
# "#1B9E77" "#D95F02" "#7570B3" "#E7298A" "#66A61E" "#E6AB02" "#A6761D" "#666666"

# check GI score at BL for each cohort
pheno_BL <- read.csv("/Volumes/ExtremeSSD/work_bidmc/PPMI/metadata/PPMI_Curated_Data_Cut_Public_20260319/20260316-Table 1.tsv", sep = '\t') %>%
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
  

# Age at visit
pheno_BL %>% group_by(subgroup_2) %>%
  summarise(mean(age_at_visit, na.rm = T), sd(age_at_visit, na.rm = T))
mod <- aov(age_at_visit ~ subgroup_2, data = pheno_BL)
summary(mod)

# LEDD
pheno_BL %>% group_by(subgroup_2) %>%
  summarise(mean(LEDD, na.rm = T), sd(LEDD, na.rm = T))
mod <- aov(LEDD ~ subgroup_2, data = pheno_BL)
summary(mod)

# Sex
table(pheno_BL$SEX, pheno_BL$subgroup_2)
chisq.test(table(pheno_BL$SEX, pheno_BL$subgroup_2))$p.value

# GI score
pheno_BL %>% group_by(subgroup_2) %>%
  summarise(median = median(scopa_gi),
            q1 = quantile(scopa_gi, probs = 0.25),
            q3 = quantile(scopa_gi, probs = 0.75))
kruskal.test(scopa_gi ~ subgroup_2, data = pheno_BL)$p.value

# Disease duration
pheno_BL %>% group_by(subgroup_2) %>%
  summarise(mean(duration_yrs, na.rm = T), sd(duration_yrs, na.rm = T))

temp_df <- pheno_BL %>%
  filter(subgroup_2 != "HC")
mod <- aov(duration_yrs ~ subgroup_2, data = temp_df)
summary(mod)
summary(mod)[[1]][["Pr(>F)"]][1]

# UPDRS-I, II, III, MoCA
pheno_BL %>% group_by(subgroup_2) %>%
  summarise(median = median(moca, na.rm = T),
            q1 = quantile(moca, probs = 0.25, na.rm = T),
            q3 = quantile(moca, probs = 0.75, na.rm = T))
kruskal.test(moca ~ subgroup_2, data = pheno_BL)$p.value

#Caudate, putamen, striatum
pheno_BL %>% group_by(subgroup_2) %>%
  summarise(mean(MIA_STRIATUM_BILAT, na.rm = T), sd(MIA_STRIATUM_BILAT, na.rm = T))
mod <- aov(MIA_STRIATUM_BILAT ~ subgroup_2, data = pheno_BL)
summary(mod)
summary(mod)[[1]][["Pr(>F)"]][1]



png("/Volumes/Extreme SSD/work_bidmc/PPMI/GI/BL_GI_cohort.png", res = 300, width = 1500, height = 1500)
# my_comparisons <- list(c('GBA', 'HC'), c('LRRK2', 'HC'), c('SNCA', 'HC'), c('sPD', 'HC'), 
#                        c('GBA', 'LRRK2'), c('GBA', 'SNCA'), c('GBA', 'sPD'),
#                        c('LRRK2', 'SNCA'), c('LRRK2', 'sPD'),
#                        c('SNCA', 'sPD'))
n <- table(pheno_BL$subgroup_2)
stat.test <- data.frame(group1 = c(rep('HC', 4), 'GBA', 'SNCA'),
                        group2 = c('GBA', 'LRRK2', 'SNCA', 'sPD', 'sPD', 'sPD'),
                        pval = c(wilcox.test(pheno_BL$scopa_gi[pheno_BL$subgroup_2 == 'HC'], pheno_BL$scopa_gi[pheno_BL$subgroup_2 == 'GBA'])$p.value,
                                 wilcox.test(pheno_BL$scopa_gi[pheno_BL$subgroup_2 == 'HC'], pheno_BL$scopa_gi[pheno_BL$subgroup_2 == 'LRRK2'])$p.value,
                                 wilcox.test(pheno_BL$scopa_gi[pheno_BL$subgroup_2 == 'HC'], pheno_BL$scopa_gi[pheno_BL$subgroup_2 == 'SNCA'])$p.value,
                                 wilcox.test(pheno_BL$scopa_gi[pheno_BL$subgroup_2 == 'HC'], pheno_BL$scopa_gi[pheno_BL$subgroup_2 == 'sPD'])$p.value,
                                 # wilcox.test(pheno_BL$scopa_gi[pheno_BL$subgroup_2 == 'GBA'], pheno_BL$scopa_gi[pheno_BL$subgroup_2 == 'LRRK2'])$p.value,
                                 # wilcox.test(pheno_BL$scopa_gi[pheno_BL$subgroup_2 == 'GBA'], pheno_BL$scopa_gi[pheno_BL$subgroup_2 == 'SNCA'])$p.value,
                                 wilcox.test(pheno_BL$scopa_gi[pheno_BL$subgroup_2 == 'GBA'], pheno_BL$scopa_gi[pheno_BL$subgroup_2 == 'sPD'])$p.value,
                                 # wilcox.test(pheno_BL$scopa_gi[pheno_BL$subgroup_2 == 'LRRK2'], pheno_BL$scopa_gi[pheno_BL$subgroup_2 == 'SNCA'])$p.value,
                                 # wilcox.test(pheno_BL$scopa_gi[pheno_BL$subgroup_2 == 'LRRK2'], pheno_BL$scopa_gi[pheno_BL$subgroup_2 == 'sPD'])$p.value,
                                 wilcox.test(pheno_BL$scopa_gi[pheno_BL$subgroup_2 == 'SNCA'], pheno_BL$scopa_gi[pheno_BL$subgroup_2 == 'sPD'])$p.value))
stat.test$pval <- signif(stat.test$pval, digits = 3)
ggviolin(pheno_BL, x="subgroup_2", y = "scopa_gi", color = "subgroup_2",
         # palette = c("#00AFBB", "#E7B800", "#FC4E07"),
         palette = color[1:5],
         xlab = "PD status", ylab = "GI severity",
         add = "boxplot", , legend = "none")+
  stat_pvalue_manual(stat.test, y.position = 15, step.increase = 0.1, label = "pval", size = 3)+
  scale_x_discrete(labels = paste0(names(n), "\n(n = ", n, ")"))+
  # stat_compare_means(comparisons = my_comparisons)+
  font("xy.text", size = 10)+
  font("xylab", size = 10)
dev.off()






# Generate violin plots
df4 <- df_BL[, c('mean_striatum', 'class')]
df4$mean_striatum <- as.numeric(df4$mean_striatum)
df4 <- df4[complete.cases(df4),]
n <- table(df4$class)

tiff("/Volumes/Extreme SSD/work_bidmc/PPMI/SCOPA-AUT/DE_BL_cutoff/GI_class2_striatum.tiff", res = 300, height = 1500, width = 1500)
ggviolin(df4, x="class", y="mean_striatum", combine = T, 
         color="class",
         add = "boxplot")+
  ylab("mean_striatum")+
  scale_x_discrete(labels=c("High" = paste0("High \n (n = ", n[2], ")"),
                            "Low" = paste0("Low \n (n = ", n[1], ")")))+
  # stat_compare_means()
  stat_compare_means(method = "t.test")
# stat_compare_means(method = "t.test", label.y = 5000)
dev.off()







df_longit <- read.csv("/Volumes/Extreme SSD/work_bidmc/PPMI/meta_data/LONI_phenotype_longitudinal.tsv", sep = '\t')

#### remove IDs only has BL
ID_filterout_only_BL <- df_longit %>% 
  filter(complete.cases(GI)) %>%
  filter(!is.na(time) & time %in% c(0, 12, 24, 36, 48, 60)) %>%
  count(PATNO) %>% filter(n > 1)
GI_longit_filterout_only_BL <- df_longit %>% 
  filter(PATNO %in% ID_filterout_only_BL$PATNO) %>%
  filter(!is.na(time) & time %in% c(0, 12, 24, 36, 48, 60)) %>%
  arrange(PATNO, EVENT_ID)
GI_longit_filterout_only_BL %>% group_by(PATNO) %>% filter(EVENT_ID == "BL") %>% dim() #1729

# phenotype
# pheno_kml <- read.csv("/Volumes/Extreme SSD/work_bidmc/PPMI/SCOPA-AUT/kml/PD/df_PD.tsv", sep = '\t') %>%
#   mutate(AGE_AT_BL = AGE_AT_VISIT)
df_PD <- merge(GI_longit_filterout_only_BL,
               pheno_BL[, c("PATNO", "COHORT", "AGE_AT_BL", "SEX", "type_mutation", "duration_yrs")], 
               by = "PATNO") %>%
  filter(COHORT == "PD" & !is.na(type_mutation)) %>%
  arrange(PATNO, EVENT_ID) %>%
  mutate(SEX = factor(SEX), GI = factor(GI, ordered = T),
         type_mutation = factor(type_mutation, levels = c("sPD", "GBA", "LRRK2", "SNCA")))

# linear mixed model for ordinal outcome
library(ordinal)
library(ggeffects)

df_PD$GI <- factor(df_PD$GI, ordered = T)

lmm <- clmm(GI ~ SEX + duration_yrs + AGE_AT_BL + type_mutation + time*clusters + (1|PATNO), data = df_PD)
summary(lmm)
pred.lmm <- ggpredict(lmm, terms = c("time", "clusters"))


##### linear mixed model #####
library(lme4)
library(lmerTest)

df_PD$GI <- as.numeric(df_PD$GI)
lmm <- lmer(GI ~ SEX + AGE_AT_BL + duration_yrs + type_mutation + time*type_mutation + (1|PATNO), data = df_PD)
summary(lmm)
pred.lmm <- ggpredict(lmm, terms = c("time", "type_mutation"))

#' Adaptive palette (discrete).
#' Create a discrete palette which will use the first n colors from
#' the supplied color values, and interpolate after n.
adaptive_pal <- function(values) {
  force(values)
  function(n = 10) {
    if (n <= length(values)) {
      values[seq_len(n)]
    } else {
      colorRampPalette(values, alpha = TRUE)(n)
    }
  }
}

pal_npg_adaptive <- function(palette = c("nrc"), alpha = 1) {
  palette <- match.arg(palette)
  
  if (alpha > 1L | alpha <= 0L) stop("alpha must be in (0, 1]")
  
  raw_cols <- ggsci:::ggsci_db$"npg"[[palette]]
  raw_cols_rgb <- col2rgb(raw_cols)
  alpha_cols <- rgb(
    raw_cols_rgb[1L, ], raw_cols_rgb[2L, ], raw_cols_rgb[3L, ],
    alpha = alpha * 255L, names = names(raw_cols),
    maxColorValue = 255L
  )
  
  adaptive_pal(unname(alpha_cols))
}

scale_color_npg_adaptive <- function(palette = c("nrc"), alpha = 1, ...) {
  palette <- match.arg(palette)
  discrete_scale("colour", "npg", pal_npg_adaptive(palette, alpha), ...)
}

scale_fill_npg_adaptive <- function(palette = c("nrc"), alpha = 1, ...) {
  palette <- match.arg(palette)
  discrete_scale("fill", "npg", pal_npg_adaptive(palette, alpha), ...)
}

# library(RColorBrewer)
# brewer.pal(n = 8, "Dark2")
# "#1B9E77" "#D95F02" "#7570B3" "#E7298A" "#66A61E" "#E6AB02" "#A6761D" "#666666"

df_PD$group <- df_PD$type_mutation

tiff("/Volumes/Extreme SSD/work_bidmc/PPMI/GI/kml/PD/lmm_PD_mutations.tiff", res = 300, width = 2500, height = 1500)
ggplot(pred.lmm, aes(x, predicted, colour = group))+
  geom_line()+
  facet_wrap(~ group)+
  geom_ribbon(aes(ymin = conf.low, ymax = conf.high, fill = group),
              alpha = 0.3, colour = NA)+
  scale_color_manual(values = c("GBA"="#D95F02",
                                "LRRK2"="#E6AB02",
                                "sPD"="#1B9E77",
                                "SNCA"="violetred3"))+
  scale_fill_manual(values = c("GBA"="#D95F02",
                               "LRRK2"="#E6AB02",
                               "sPD"="#1B9E77",
                               "SNCA"="violetred3"))+
  # scale_color_manual(values = c("Healthy Control" = "darkgreen",
  #                               "GBA1_PD"="coral3",
  #                               "GBA1_Prodromal"="chocolate",
  #                               "LRRK2_PD"="brown4",
  #                               "LRRK2_Prodromal"="brown1",
  #                               "nomut_PD"="royalblue4",
  #                               "nomut_Prodromal"="royalblue1",
  #                               "SNCA_PD"="violetred3",
  #                               "SNCA_Prodromal"="violetred1"))+
  # scale_fill_manual(values = c("Healthy Control" = "darkgreen",
  #                              "GBA1_PD"="coral3",
#                              "GBA1_Prodromal"="chocolate",
#                              "LRRK2_PD"="brown4",
#                              "LRRK2_Prodromal"="brown1",
#                              "nomut_PD"="royalblue4",
#                              "nomut_Prodromal"="royalblue1",
#                              "SNCA_PD"="violetred3",
#                              "SNCA_Prodromal"="violetred1"))+
geom_point(data = df_PD, aes(x = time, y = GI, colour = group, alpha = 0.3))+
  # scale_color_npg_adaptive()+
  # scale_fill_npg_adaptive()+
  xlab("Months")+
  ylab("GI severity")+
  theme(legend.position = "none",
        axis.title = element_text(size = 20),
        axis.text = element_text(size = 20),
        strip.text = element_text(size=20))
dev.off()

###




# BL_GI_PD
df4 <- df2 %>% filter(EVENT_ID.x == "BL" & COHORT_DEFINITION == "Parkinson's Disease") #1447
quantiles <- quantile(df4$GI, probs = c(0.25, 0.75))
df5 <- df4[df4$GI >=4 | df4$GI <= 1,] #1009
df5$high <- ifelse(df5$GI >= 4, "high", "low")
temp <- read.csv("/Volumes/Extreme SSD/work_bidmc/PPMI/pheno/Bruno/PPMI_2022-0001_Serrano-Fernandez_snapshot.csv")
df5 <- merge(df5, temp[, c('PATNO', 'asyn')], by = "PATNO", all.x = T)
df5$log2_ptau <- log2(df5$p.Tau+1)
df5$log2_ttau <- log2(df5$Tau+1)
df5$log2_asyn <- log2(df5$asyn+1)
df5$log2_abeta <- log2(df5$Abeta+1)

### build a model for the association between GI and clinical features
df5$GI_group <- ifelse(df5$high == "high", "1", "0")
mod <- glm(log2_abeta ~ sex + age_at_baseline + type_mutation + GI_group, data = df5, family = "gaussian")
summary(mod)

######################################################################
df <- df5[, c('mean_striatum', 'high')]
df <- df[complete.cases(df),]
n <- table(df$high)

tiff("/Volumes/Extreme SSD/work_bidmc/PPMI/SCOPA-AUT/DE_BL_cutoff/GI_q1_q4_striatum.tiff", res = 300, height = 1500, width = 1500)
ggviolin(df, x="high", y="mean_striatum", combine = T, 
         color="high",
         add = "boxplot")+
  scale_x_discrete(labels=c("high" = paste0("High \n (n = ", n[1], ")"),
                            "low" = paste0("Low \n (n = ", n[2], ")")))+
  stat_compare_means(method = "t.test")
# stat_compare_means(method = "t.test", label.y = 5000)
dev.off()






# Ordinal logistic regression model
## UPDRS-I, UPDRS-II, UPDRS-III, and MoCA
df_BL <- df_PD %>% filter(EVENT_ID == "BL") #837

df_BL$class <- ifelse(df_BL$scopa_gi >= 2, "High", "Low")
df_BL$class <- factor(df_BL$class, levels = c("Low", "High"))

df_BL$updrs1_score <- factor(as.numeric(df_BL$updrs1_score), ordered = T)
olm <- polr(updrs1_score ~ SEX + age_at_visit + type_mutation + class, data = df_BL)
summary(olm)

ctable <- coef(summary(olm))
p <- pnorm(abs(ctable[, "t value"]), lower.tail = F) * 2
ctable <- cbind(ctable, "p-value" = p)
ctable

ci <- confint(olm)
ci

# linear regression model
## imaging data and CSF biomarkers
df_BL$mean_caudate <- as.numeric(df_BL$mean_caudate)
df_BL$mean_putamen <- as.numeric(df_BL$mean_putamen)
df_BL$mean_striatum <- as.numeric(df_BL$mean_striatum)
df_BL$log2_ptau <- log2(as.numeric(df_BL$ptau) + 1)
df_BL$log2_ttau <- log2(as.numeric(df_BL$tau) + 1)
df_BL$log2_asyn <- log2(as.numeric(df_BL$asyn) + 1)
df_BL$log2_abeta <- log2(as.numeric(df_BL$abeta) + 1)

mod <- glm(mean_striatum ~ as.factor(SEX) + age_at_visit + type_mutation + class, data = df_BL, family = "gaussian")
summary(mod)







