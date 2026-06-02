library(tidyverse)
library(ggpubr)

setwd("/Volumes/Extreme SSD/work_bidmc/PPMI/GI/kml/PD_20260416")

df_PD <- read.csv("/Volumes/Extreme SSD/work_bidmc/PPMI/GI/kml/PD_20260416/pheno_GIclusters.tsv", sep = '\t')

t.test(MIA_CAUDATE_BILAT ~ clusters, data = df_PD)$p.value
t.test(MIA_PUTAMEN_BILAT ~ clusters, data = df_PD)$p.value
t.test(MIA_STRIATUM_BILAT ~ clusters, data = df_PD)$p.value


df <- df_PD %>% select(clusters, MIA_STRIATUM_BILAT) %>%
  filter(complete.cases(.))
n <- table(df$clusters)

stat.test <- data.frame(group1 = "A",
                        group2 = "B",
                        pval = signif(t.test(MIA_STRIATUM_BILAT ~ clusters, data = df_PD)$p.value, digits = 3))

png("violin_BL_striatum.png", res = 300, height = 1500, width = 1500)
ggviolin(df_PD, x="clusters", y="MIA_STRIATUM_BILAT", combine = T,
         ylim = c(0, max(df_PD$MIA_STRIATUM_BILAT, na.rm = T)+0.5),
         color="clusters", palette = c("#377EB8", "#FFD92F"),
         add = "boxplot")+
  xlab("Cluster")+
  ylab("Striatum")+
  scale_x_discrete(labels=c("A" = paste0("Cluster A (Low GI) \n (n = ", n[1], ")"),
                            "B" = paste0("Cluster B (High GI) \n (n = ", n[2], ")")))+
  stat_compare_means(method = "t.test", label.y = max(df_PD$MIA_STRIATUM_BILAT, na.rm = T)+0.5, size = 5)+
  # stat_pvalue_manual(stat.test, y.position = 5, label = "pval", size = 5)+
  theme(axis.title = element_text(size = 16),
        axis.text = element_text(size = 16),
        legend.position = "none")

dev.off()


