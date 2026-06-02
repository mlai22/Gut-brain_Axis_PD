library(ltm)
library(tidyverse)

gi <- read.csv("/Volumes/ExtremeSSD/work_bidmc/PPMI/metadata/LONI/SCOPA-AUT_20Dec2023.csv") %>%
  filter(EVENT_ID == "BL") %>%
  select(SCAU1, SCAU2, SCAU3, SCAU4, SCAU5, SCAU6, SCAU7) %>%
  filter(complete.cases(.))
colnames(gi) <- paste("Item", 1:7)

# Cronbach’s alpha test
cronbach.alpha(data = gi, CI = TRUE, B = 5000)
