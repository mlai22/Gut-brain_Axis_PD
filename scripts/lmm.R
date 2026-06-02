# linear mixed model
# library(ordinal)
library(lme4)
library(lmerTest)
library(ggeffects)
library(RColorBrewer)
library(tidyverse)
library(broom.mixed) # output a table from lmer results


color <- brewer.pal(8, "Dark2")
# "#1B9E77" "#D95F02" "#7570B3" "#E7298A" "#66A61E" "#E6AB02" "#A6761D" "#666666"

setwd("/Volumes/ExtremeSSD/work_bidmc/PPMI/GI")

# longitudinal clinical features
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

pheno %>%
  group_by(subgroup_2, Months) %>%
  count()

##### linear mixed model #####
lmm <- lmer(scopa_gi ~ SEX + age_at_visit + duration_yrs + LEDD + Months*subgroup_2 + (1|PATNO), data = pheno)
summary(lmm)

out.table <- lmm %>%
  tidy() %>% write.table(., "lmm_mutations.tsv", sep = '\t', row.names = F, quote = F)

pred.lmm <- ggpredict(lmm, terms = c("Months", "subgroup_2"))

#' Adaptive palette (discrete).
#'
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

pheno$group <- pheno$subgroup_2
sz <- pheno %>% count(subgroup_2, Months)

png("lmm_PD_mutations.png", res = 300, width = 2500, height = 1500)
ggplot(pred.lmm, aes(x, predicted, colour = group))+
  geom_line()+
  facet_wrap(~ group)+
  geom_ribbon(aes(ymin = conf.low, ymax = conf.high, fill = group),
              alpha = 0.3, colour = NA)+
  scale_color_manual(values = c("GBA" = color[2],
                                "LRRK2" = color[3],
                                "SNCA" = color[4],
                                "sPD"= color[5]))+
  scale_fill_manual(values = c("GBA" = color[2],
                               "LRRK2" = color[3],
                               "SNCA" = color[4],
                               "sPD"= color[5]))+
  geom_point(data = pheno, aes(x = Months, y = scopa_gi, colour = group, alpha = 0.3))+
  # scale_color_npg_adaptive()+
  # scale_fill_npg_adaptive()+
  xlab("Months")+
  ylab("GI severity")+

  theme(legend.position = "none",
        axis.title = element_text(size = 15),
        axis.text = element_text(size = 15),
        strip.text = element_text(size = 15))
dev.off()




# ##### linear mixed model for ordinal response #####
# pheno_long_merge$GI <- factor(pheno_long_merge$GI, ordered = T)
# pheno_long_merge <- pheno_long_merge[complete.cases(pheno_long_merge[, "GI"]),]
# 
# lmm_ord <- clmm(GI ~ time*clusters + (1|PATNO), data = pheno_long_merge)
# summary(lmm_ord)
