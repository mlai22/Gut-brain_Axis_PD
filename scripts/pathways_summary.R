library(tidyverse)
library(enrichR) 

setwd("/Volumes/ExtremeSSD/work_bidmc/PPMI/GI/kml/PD_20260416/de/sva/pathways")

# dbs <- listEnrichrDbs()
# dbs <- dbs[grep("KEGG|GO", dbs$libraryName),]
dbs <- c("KEGG_2026", "GO_Biological_Process_2026", "GO_Cellular_Component_2026", "GO_Molecular_Function_2026")

pathway_enrichr <- function(list, dbs, plot.out, plot.title, table.out){
  res <- enrichr(list, dbs)
  
  # visualize enriched pathways
  for(i in 1:length(dbs)){
    # output tables
    write.table(res[[i]], paste0(table.out, "/", dbs[i], "_up.tsv"), sep = '\t', quote = F, row.names = F)
    
    # Generate figures
    tiff(paste0(plot.out, "/", dbs[i], "_up.tiff"), res = 300, height = 1500, width = 2500)
    p <- plotEnrich(res[[i]], showTerms = 10, numChar = 50, 
                    y = "Count", orderBy = "P.value",
                    title = plot.title)
    print(p)
    dev.off()
  }
}

de_res <- read.csv("/Volumes/ExtremeSSD/work_bidmc/PPMI/GI/kml/PD_20260416/de/sva/de_kml_PD_rna_sva.tsv", sep = '\t')
down <- de_res %>%
  filter(padj < 0.05 & log2FoldChange < 0) %>%
  pull(Gene) #429
up <- de_res %>%
  filter(padj < 0.05 & log2FoldChange > 0) %>%
  pull(Gene) #84

pathway_enrichr(list = up, 
                dbs = dbs, 
                plot.out = ".", 
                plot.title = "", 
                table.out = ".")


# Summarize GO terms
fn <- list.files(".", pattern = "up.tsv", full.names = T)
dbs <- c("BP", "CC", "MF", "KEGG")

df <- NULL
for(i in 1:4){
  dat <- read.csv(fn[i], sep = '\t') %>%
    filter(P.value < 0.05) %>%
    mutate(database = dbs[i]) %>%
    head(n = 10)
  df <- rbind(df, dat)
}

df <- df %>%
  mutate(database = factor(database, levels = c("MF", "CC", "BP", "KEGG"))) %>%
  arrange(database, desc(P.value))

png("summary_pathways_up.png", res = 300, height = 1500, width = 3500)
ggplot(df, aes(x = fct_inorder(Term), y = -log10(P.value), fill = fct_rev(database)))+
  geom_bar(stat = "identity", position = "dodge")+
  coord_flip()+
  xlab("GO term")+
  ylab("P-value")+
  guides(fill = guide_legend(title = "Module"))
dev.off()


