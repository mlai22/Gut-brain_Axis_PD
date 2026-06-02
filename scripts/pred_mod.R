library(glmnet)
library(ROCR)
library(pROC)
library(tidyverse)
library(caret)
# library(vip) # Variable Importance Plots

set.seed(123)

pheno <- read.csv("/Volumes/ExtremeSSD/work_bidmc/PPMI/metadata/PPMI_Curated_Data_Cut_Public_20260319/20260316-Table 1.tsv", sep = '\t') %>%
  filter(!is.na(scopa_gi) & EVENT_ID == "BL") %>%
  mutate(COHORT_2 = ifelse(COHORT == 1, "PD",
                           ifelse(COHORT == 2, "HC",
                                  ifelse(COHORT == 3, "SWEDD", "Prodromal")))) %>%
  filter(COHORT_2 %in% c("HC", "PD")) %>%
  mutate(subgroup_2 = ifelse(subgroup == "Healthy Control", "HC",
                             ifelse(str_detect(subgroup, "LRRK2"), "LRRK2",
                                    ifelse(str_detect(subgroup, "GBA"), "GBA",
                                           ifelse(subgroup == "SNCA", "SNCA", 
                                                  ifelse(subgroup == "Sporadic PD", "sPD", NA)))))) %>%
  filter(!is.na(subgroup_2)) %>%
  mutate(subgroup_2 = factor(subgroup_2, levels = c("HC", "sPD", "GBA", "LRRK2", "SNCA")))

# SAA analysis
saa <- read.csv("/Volumes/ExtremeSSD/work_bidmc/PPMI/metadata/LONI/SAA_Biospecimen_Analysis_Results_20Apr2026.csv")
saa_BL <- saa %>% filter(CLINICAL_EVENT == "BL" & SAA_Status != "Inconclusive") %>%
  arrange(PATNO, SAA_Status, SAAMethod) %>%
  distinct(PATNO, .keep_all = T) #3560

df <- merge(pheno, saa_BL, by = "PATNO") # 1532

############## Build models with clinical/imaging covariates ##############
pheno_df <- df %>% 
  filter(complete.cases(age_at_visit, SEX.x, MIA_PUTAMEN_BILAT, SAA_Status, scopa_gi)) %>%
  mutate(SEX.x = ifelse(SEX.x == "Male", 1, 0),
         SAA01 = ifelse(SAA_Status == 'Positive', 1, 0),
         COHORT = ifelse(COHORT.y == "PD", 1, 0),
         PUTAMEN = MIA_PUTAMEN_BILAT)

model <- function(pheno_df, alpha, output){
  ##### splitting data into training and test data
  split <- rbinom(nrow(pheno_df), 1, 0.7)
  pheno_train <- pheno_df[split == 1,] %>%
    select(COHORT, age_at_visit, SEX.x, PUTAMEN, SAA01, scopa_gi)
  pheno_test <- pheno_df[split == 0,] %>%
    select(COHORT, age_at_visit, SEX.x, PUTAMEN, SAA01, scopa_gi)
  
  ##### training data
  train_x <- as.matrix(pheno_train[, -1])
  train_y <- pheno_train$COHORT
  #### test data
  test_x <- as.matrix(pheno_test[, -1])
  test_y <- pheno_test$COHORT
  
  cv <- cv.glmnet(train_x, train_y, family = 'binomial', alpha = alpha)
  fit <- glmnet(train_x, train_y, family = 'binomial', alpha = alpha, lambda = cv$lambda.min)
  markers <- names(coef(fit)[which(coef(fit) != 0),])[-1]
  print(markers)
 
  # evaluation on test data
  score <- predict(fit, test_x, type = 'response')
  class <- predict(fit, test_x, type = 'class')
  label <- test_y
  dataframe <- list(score, label)
  names(dataframe) <- c('score', 'label')
  dataframe2 <- data.frame(class=as.factor(class), label=as.factor(label))
  cm <- confusionMatrix(dataframe2$class, dataframe2$label, positive = '1')

  pred <- prediction(dataframe$score, dataframe$label)
  perf_roc <- performance(pred, 'tpr', 'fpr')
  perf_auc <- performance(pred, "auc")
  perf_pr <- performance(pred, "prec", "rec")
  perf_prauc <- performance(pred, "aucpr")
  
  auc <- unlist(slot(perf_auc, "y.values"))
  prauc <- unlist(slot(perf_prauc, "y.values"))
  f1 <- cm[['byClass']]['F1']
  
  return(list(cm, 
              auc=round(auc, 3), prauc=round(prauc, 3), f1=round(f1, 3),
              perf_roc=perf_roc))
}

model2 <- function(pheno_df, alpha, output){
  ##### splitting data into training and test data
  split <- rbinom(nrow(pheno_df), 1, 0.7)
  pheno_train <- pheno_df[split == 1,] %>%
    select(COHORT, age_at_visit, SEX.x, PUTAMEN, SAA01)
  pheno_test <- pheno_df[split == 0,] %>%
    select(COHORT, age_at_visit, SEX.x, PUTAMEN, SAA01)
  
  ##### training data
  train_x <- as.matrix(pheno_train[, -1])
  train_y <- pheno_train$COHORT
  #### test data
  test_x <- as.matrix(pheno_test[, -1])
  test_y <- pheno_test$COHORT
  
  cv <- cv.glmnet(train_x, train_y, family = 'binomial', alpha = alpha)
  fit <- glmnet(train_x, train_y, family = 'binomial', alpha = alpha, lambda = cv$lambda.min)
  markers <- names(coef(fit)[which(coef(fit) != 0),])[-1]
  print(markers)
  
  # evaluation on test data
  score <- predict(fit, test_x, type = 'response')
  class <- predict(fit, test_x, type = 'class')
  label <- test_y
  dataframe <- list(score, label)
  names(dataframe) <- c('score', 'label')
  dataframe2 <- data.frame(class=as.factor(class), label=as.factor(label))
  cm <- confusionMatrix(dataframe2$class, dataframe2$label, positive = '1')
  
  pred <- prediction(dataframe$score, dataframe$label)
  perf_roc <- performance(pred, 'tpr', 'fpr')
  perf_auc <- performance(pred, "auc")
  perf_pr <- performance(pred, "prec", "rec")
  perf_prauc <- performance(pred, "aucpr")
  
  auc <- unlist(slot(perf_auc, "y.values"))
  prauc <- unlist(slot(perf_prauc, "y.values"))
  f1 <- cm[['byClass']]['F1']
  
  return(list(cm, 
              auc=round(auc, 3), prauc=round(prauc, 3), f1=round(f1, 3),
              perf_roc=perf_roc))
}

model3 <- function(pheno_df, alpha, output){
  ##### splitting data into training and test data
  split <- rbinom(nrow(pheno_df), 1, 0.7)
  pheno_train <- pheno_df[split == 1,] %>%
    select(COHORT, age_at_visit, SEX.x, PUTAMEN, scopa_gi)
  pheno_test <- pheno_df[split == 0,] %>%
    select(COHORT, age_at_visit, SEX.x, PUTAMEN, scopa_gi)
  
  ##### training data
  train_x <- as.matrix(pheno_train[, -1])
  train_y <- pheno_train$COHORT
  #### test data
  test_x <- as.matrix(pheno_test[, -1])
  test_y <- pheno_test$COHORT
  
  cv <- cv.glmnet(train_x, train_y, family = 'binomial', alpha = alpha)
  fit <- glmnet(train_x, train_y, family = 'binomial', alpha = alpha, lambda = cv$lambda.min)
  markers <- names(coef(fit)[which(coef(fit) != 0),])[-1]
  print(markers)
  
  # evaluation on test data
  score <- predict(fit, test_x, type = 'response')
  class <- predict(fit, test_x, type = 'class')
  label <- test_y
  dataframe <- list(score, label)
  names(dataframe) <- c('score', 'label')
  dataframe2 <- data.frame(class=as.factor(class), label=as.factor(label))
  cm <- confusionMatrix(dataframe2$class, dataframe2$label, positive = '1')
  
  pred <- prediction(dataframe$score, dataframe$label)
  perf_roc <- performance(pred, 'tpr', 'fpr')
  perf_auc <- performance(pred, "auc")
  perf_pr <- performance(pred, "prec", "rec")
  perf_prauc <- performance(pred, "aucpr")
  
  auc <- unlist(slot(perf_auc, "y.values"))
  prauc <- unlist(slot(perf_prauc, "y.values"))
  f1 <- cm[['byClass']]['F1']
  
  return(list(cm, 
              auc=round(auc, 3), prauc=round(prauc, 3), f1=round(f1, 3),
              perf_roc=perf_roc))
}

model4 <- function(pheno_df, alpha, output){
  ##### splitting data into training and test data
  split <- rbinom(nrow(pheno_df), 1, 0.7)
  pheno_train <- pheno_df[split == 1,] %>%
    select(COHORT, age_at_visit, SEX.x, SAA01)
  pheno_test <- pheno_df[split == 0,] %>%
    select(COHORT, age_at_visit, SEX.x, SAA01)
  
  ##### training data
  train_x <- as.matrix(pheno_train[, -1])
  train_y <- pheno_train$COHORT
  #### test data
  test_x <- as.matrix(pheno_test[, -1])
  test_y <- pheno_test$COHORT
  
  cv <- cv.glmnet(train_x, train_y, family = 'binomial', alpha = alpha)
  fit <- glmnet(train_x, train_y, family = 'binomial', alpha = alpha, lambda = cv$lambda.min)
  markers <- names(coef(fit)[which(coef(fit) != 0),])[-1]
  print(markers)
  
  # evaluation on test data
  score <- predict(fit, test_x, type = 'response')
  class <- predict(fit, test_x, type = 'class')
  label <- test_y
  dataframe <- list(score, label)
  names(dataframe) <- c('score', 'label')
  dataframe2 <- data.frame(class=as.factor(class), label=as.factor(label))
  cm <- confusionMatrix(dataframe2$class, dataframe2$label, positive = '1')
  
  pred <- prediction(dataframe$score, dataframe$label)
  obj <- roc(dataframe$label, as.numeric(dataframe$score), ci=TRUE, plot=FALSE)
  ciobj <- ci.se(obj, specificities=seq(0, 1, l=25))
  dat.ci <- data.frame(x = as.numeric(rownames(ciobj)),
                       lower = ciobj[, 1],
                       upper = ciobj[, 3])
  perf_roc <- performance(pred, 'tpr', 'fpr')
  perf_auc <- performance(pred, "auc")
  perf_pr <- performance(pred, "prec", "rec")
  perf_prauc <- performance(pred, "aucpr")
  
  auc <- unlist(slot(perf_auc, "y.values"))
  prauc <- unlist(slot(perf_prauc, "y.values"))
  f1 <- cm[['byClass']]['F1']
  
  return(list(cm, 
              auc=round(auc, 3), prauc=round(prauc, 3), f1=round(f1, 3),
              perf_roc=perf_roc,
              obj = obj,
              dat.ci = dat.ci))
}

model5 <- function(pheno_df, alpha, output){
  ##### splitting data into training and test data
  split <- rbinom(nrow(pheno_df), 1, 0.7)
  pheno_train <- pheno_df[split == 1,] %>%
    select(COHORT, age_at_visit, SEX.x, scopa_gi)
  pheno_test <- pheno_df[split == 0,] %>%
    select(COHORT, age_at_visit, SEX.x, scopa_gi)
  
  ##### training data
  train_x <- as.matrix(pheno_train[, -1])
  train_y <- pheno_train$COHORT
  #### test data
  test_x <- as.matrix(pheno_test[, -1])
  test_y <- pheno_test$COHORT
  
  cv <- cv.glmnet(train_x, train_y, family = 'binomial', alpha = alpha)
  fit <- glmnet(train_x, train_y, family = 'binomial', alpha = alpha, lambda = cv$lambda.min)
  markers <- names(coef(fit)[which(coef(fit) != 0),])[-1]
  print(markers)
  
  # evaluation on test data
  score <- predict(fit, test_x, type = 'response')
  class <- predict(fit, test_x, type = 'class')
  label <- test_y
  dataframe <- list(score, label)
  names(dataframe) <- c('score', 'label')
  dataframe2 <- data.frame(class=as.factor(class), label=as.factor(label))
  cm <- confusionMatrix(dataframe2$class, dataframe2$label, positive = '1')
  
  pred <- prediction(dataframe$score, dataframe$label)
  obj <- roc(dataframe$label, as.numeric(dataframe$score), ci=TRUE, plot=FALSE)
  ciobj <- ci.se(obj, specificities=seq(0, 1, l=25))
  dat.ci <- data.frame(x = as.numeric(rownames(ciobj)),
                       lower = ciobj[, 1],
                       upper = ciobj[, 3])
  perf_roc <- performance(pred, 'tpr', 'fpr')
  perf_auc <- performance(pred, "auc")
  perf_pr <- performance(pred, "prec", "rec")
  perf_prauc <- performance(pred, "aucpr")
  
  auc <- unlist(slot(perf_auc, "y.values"))
  prauc <- unlist(slot(perf_prauc, "y.values"))
  f1 <- cm[['byClass']]['F1']
  
  return(list(cm, 
              auc=round(auc, 3), prauc=round(prauc, 3), f1=round(f1, 3),
              perf_roc=perf_roc,
              obj = obj,
              dat.ci = dat.ci))
}

model6 <- function(pheno_df, alpha, output){
  ##### splitting data into training and test data
  split <- rbinom(nrow(pheno_df), 1, 0.7)
  pheno_train <- pheno_df[split == 1,] %>%
    select(COHORT, age_at_visit, SEX.x, PUTAMEN)
  pheno_test <- pheno_df[split == 0,] %>%
    select(COHORT, age_at_visit, SEX.x, PUTAMEN)
  
  ##### training data
  train_x <- as.matrix(pheno_train[, -1])
  train_y <- pheno_train$COHORT
  #### test data
  test_x <- as.matrix(pheno_test[, -1])
  test_y <- pheno_test$COHORT
  
  cv <- cv.glmnet(train_x, train_y, family = 'binomial', alpha = alpha)
  fit <- glmnet(train_x, train_y, family = 'binomial', alpha = alpha, lambda = cv$lambda.min)
  markers <- names(coef(fit)[which(coef(fit) != 0),])[-1]
  print(markers)
  
  # evaluation on test data
  score <- predict(fit, test_x, type = 'response')
  class <- predict(fit, test_x, type = 'class')
  label <- test_y
  dataframe <- list(score, label)
  names(dataframe) <- c('score', 'label')
  dataframe2 <- data.frame(class=as.factor(class), label=as.factor(label))
  cm <- confusionMatrix(dataframe2$class, dataframe2$label, positive = '1')
  
  pred <- prediction(dataframe$score, dataframe$label)
  perf_roc <- performance(pred, 'tpr', 'fpr')
  perf_auc <- performance(pred, "auc")
  perf_pr <- performance(pred, "prec", "rec")
  perf_prauc <- performance(pred, "aucpr")
  
  auc <- unlist(slot(perf_auc, "y.values"))
  prauc <- unlist(slot(perf_prauc, "y.values"))
  f1 <- cm[['byClass']]['F1']
  
  return(list(cm, 
              auc=round(auc, 3), prauc=round(prauc, 3), f1=round(f1, 3),
              perf_roc=perf_roc))
}

model7 <- function(pheno_df, alpha, output){
  ##### splitting data into training and test data
  split <- rbinom(nrow(pheno_df), 1, 0.7)
  pheno_train <- pheno_df[split == 1,] %>%
    select(COHORT, age_at_visit, SEX.x, SAA01, scopa_gi)
  pheno_test <- pheno_df[split == 0,] %>%
    select(COHORT, age_at_visit, SEX.x, SAA01, scopa_gi)
  
  ##### training data
  train_x <- as.matrix(pheno_train[, -1])
  train_y <- pheno_train$COHORT
  #### test data
  test_x <- as.matrix(pheno_test[, -1])
  test_y <- pheno_test$COHORT
  
  cv <- cv.glmnet(train_x, train_y, family = 'binomial', alpha = alpha)
  fit <- glmnet(train_x, train_y, family = 'binomial', alpha = alpha, lambda = cv$lambda.min)
  markers <- names(coef(fit)[which(coef(fit) != 0),])[-1]
  print(markers)
  
  # evaluation on test data
  score <- predict(fit, test_x, type = 'response')
  class <- predict(fit, test_x, type = 'class')
  label <- test_y
  dataframe <- list(score, label)
  names(dataframe) <- c('score', 'label')
  dataframe2 <- data.frame(class=as.factor(class), label=as.factor(label))
  cm <- confusionMatrix(dataframe2$class, dataframe2$label, positive = '1')
  
  pred <- prediction(dataframe$score, dataframe$label)
  obj <- roc(dataframe$label, as.numeric(dataframe$score), ci=TRUE, plot=FALSE)
  ciobj <- ci.se(obj, specificities=seq(0, 1, l=25))
  dat.ci <- data.frame(x = as.numeric(rownames(ciobj)),
                       lower = ciobj[, 1],
                       upper = ciobj[, 3])
  perf_roc <- performance(pred, 'tpr', 'fpr')
  perf_auc <- performance(pred, "auc")
  perf_pr <- performance(pred, "prec", "rec")
  perf_prauc <- performance(pred, "aucpr")
  
  auc <- unlist(slot(perf_auc, "y.values"))
  prauc <- unlist(slot(perf_prauc, "y.values"))
  f1 <- cm[['byClass']]['F1']
  
  return(list(cm, 
              auc=round(auc, 3), prauc=round(prauc, 3), f1=round(f1, 3),
              perf_roc=perf_roc,
              obj = obj,
              dat.ci = dat.ci))
}

### Elastic-Net
fit <- model(pheno_df, alpha=0.5, output="")
fit
roc <- fit$perf_roc
auc <- fit$auc
prauc <- fit$prauc
f1 <- fit$f1

fit2 <- model2(pheno_df, alpha=0.5, output="")
fit2
roc2 <- fit2$perf_roc
auc2 <- fit2$auc
prauc2 <- fit2$prauc
f1_2 <- fit2$f1

fit3 <- model3(pheno_df, alpha=0.5, output="")
fit3
roc3 <- fit3$perf_roc
auc3 <- fit3$auc
prauc3 <- fit3$prauc
f1_3 <- fit3$f1

fit4 <- model4(pheno_df, alpha=0.5, output="")
fit4
roc4 <- fit4$perf_roc
auc4 <- fit4$auc
prauc4 <- fit4$prauc
f1_4 <- fit4$f1

fit5 <- model5(pheno_df, alpha=0.5, output="")
fit5
roc5 <- fit5$perf_roc
auc5 <- fit5$auc
prauc5 <- fit5$prauc
f1_5 <- fit5$f1

fit6 <- model6(pheno_df, alpha=0.5, output="")
fit6
roc6 <- fit6$perf_roc
auc6 <- fit6$auc
prauc6 <- fit6$prauc
f1_6 <- fit6$f1

fit7 <- model7(pheno_df, alpha=0.5, output="")
fit7
roc7 <- fit7$perf_roc
auc7 <- fit7$auc
prauc7 <- fit7$prauc
f1_7 <- fit7$f1


############### ROC curves ###############
library(RColorBrewer)
colors <- brewer.pal(6, "Dark2")

png("/Volumes/ExtremeSSD/work_bidmc/PPMI/SAA/pred_model/roc_HCPD_GI3.png", res = 300, width = 1500, height = 1500)

# plot(roc, col = colors[1], lwd = 2)
# plot(roc2, col = colors[2], lwd = 2, add = T)
# plot(roc3, col = colors[3], lwd = 2, add = T)
# plot(roc4, col = colors[1], lwd = 2)
# plot(roc5, col = colors[2], lwd = 2, add = T)
# plot(roc6, col = colors[6], lwd = 2, add = T)
# plot(roc7, col = colors[3], lwd = 2, add = T)

ggroc(list(fit4$obj, fit5$obj, fit7$obj)) +
  scale_colour_manual(values = colors[1:3])+
  geom_abline(slope = 1, intercept = 1, linetype = "dashed", alpha = 0.7, color = "grey")+
  geom_ribbon(data = fit4$dat.ci, aes(x = x, ymin = lower, ymax = upper), fill = colors[1], alpha= 0.2, inherit.aes = F)+
  geom_ribbon(data = fit5$dat.ci, aes(x = x, ymin = lower, ymax = upper), fill = colors[2], alpha= 0.2, inherit.aes = F)+
  geom_ribbon(data = fit7$dat.ci, aes(x = x, ymin = lower, ymax = upper), fill = colors[3], alpha= 0.2, inherit.aes = F)+
  xlab("1-Specificity") + ylab("Sensitivity")+
  theme_classic()+
  theme(legend.position = "inside",
        legend.position.inside = c(0.7, 0.15))+
  scale_color_manual(name = "",
                     values = colors[1:3],
                     labels = c(paste("SAA only AUC =", round(auc4, 3), "; F1 =", round(f1_4, 3)),
                                paste("GI only AUC =", round(auc5, 3), "; F1 =", round(f1_5, 3)),
                                paste("SAA+GI AUC =", round(auc7, 3), "; F1 =", round(f1_7, 3))))


# legend('bottomright', paste(c("SAA only",
#                               'GI only',
#                               "SAA+GI"),
#                             rep('AUC =', 3),
#                             c(round(auc4, 3), round(auc5, 3), round(auc7, 3)),
#                             ";",
#                             rep('F1 =', 3),
#                             c(round(f1_4, 3), round(f1_5, 3), round(f1_7, 3))),
#        col = colors, 
#        lwd = 2, bty = 'n', cex = 0.8)
dev.off()

# ############### ROC curves ###############
# tiff('/Users/meiyu/Desktop/work_bidmc/models/models_sPD/roc_sPD_CSFbiomarkers.tiff', res = 300, width = 2000, height = 2000)
# plot(roc0, col = "black", lwd = 1.5,
#      main = 'ROC curves for sPD vs controls \n Elastic-net logistic regression')
# plot(roc_updrs1, col = "steelblue", lwd = 1.5, add = T)
# plot(roc_updrs2, col = "green", lwd = 1.5, add = T)
# plot(roc_updrs3, col = "brown", lwd = 1.5, add = T)
# plot(roc_moca, col = "darkgreen", lwd = 1.5, add = T)
# plot(roc_STRIATUM, col = "darkviolet", lwd = 1.5, add = T)
# plot(roc_STRIATUM, col = "orange", lwd = 1.5, add = T)
# plot(roc_striatum, col = "deeppink", lwd = 1.5, add = T)
# abline(coef = c(0,1), col = 'gray')
# legend('bottomright', paste(c("sPD proteomic score:", 
#                               "UPDRS-I:", 'UPDRS-II:', 'UPDRS-III:', 'MoCA:', 'STRIATUM', 'STRIATUM', 'Striatum'),
#                             rep('AUC =', 7),
#                             c(round(auc0, 3), 
#                               round(auc_updrs1, 3), round(auc_updrs2, 3), round(auc_updrs3, 3), round(auc_moca, 3),
#                               round(auc_STRIATUM, 3), round(auc_STRIATUM, 3), round(auc_striatum, 3)),
#                             ";",
#                             rep('F1 =', 7),
#                             c(round(f10, 3), 
#                               round(f1_updrs1, 3), round(f1_updrs2, 3), round(f1_updrs3, 3), round(f1_moca, 3),
#                               round(f1_STRIATUM, 3), round(f1_STRIATUM, 3), round(f1_striatum, 3))),
#        col = c("black", "steelblue", "green", "brown", "darkgreen", "darkviolet", "orange", "deeppink"), 
#        lwd = 2, bty = 'n', cex = 1)
# dev.off()

############### ROC curves ###############
# tiff('/Users/meiyu/Desktop/work_bidmc/models/models_sPD/roc_sPD.tiff', res = 200, width = 1500, height = 1500)
# plot(roc0, col = "black", lwd = 1.5,
#      main = 'ROC curves for sPD vs controls \n Elastic-net logistic regression')
# plot(roc_ptau, col = "steelblue", lwd = 1.5, add = T)
# plot(roc_ttau, col = "green", lwd = 1.5, add = T)
# plot(roc_asyn, col = "brown", lwd = 1.5, add = T)
# plot(roc_abeta, col = "darkgreen", lwd = 1.5, add = T)
# abline(coef = c(0,1), col = 'gray')
# legend('bottomright', paste(c("sPD proteomic score:", 
#                               "p-tau:", 't-tau:', 'a-syn:', 'a-beta:'),
#                             rep('AUC =', 5),
#                             c(round(auc0, 3), 
#                               round(auc_ptau, 3), round(auc_ttau, 3), round(auc_asyn, 3), round(auc_abeta, 3)),
#                             ";",
#                             rep('F1 =', 5),
#                             c(round(f10, 3), 
#                               round(f1_ptau, 3), round(f1_ttau, 3), round(f1_asyn, 3), round(f1_abeta, 3))),
#        col = c("black", "steelblue", "green", "brown", "darkgreen"), 
#        lwd = 2, bty = 'n', cex = 1)
# dev.off()

# ############################## Adapat LASSO/Elastic-Net ############################## 
# adapt_model <- function(pheno_df, proteomic_df, init.alpha, alpha, gamma, output){
#   set.seed(123)
#   ##### splitting data into training and test data
#   split <- rbinom(nrow(proteomic_df), 1, 0.7)
#   proteomics_train <- proteomic_df[split == 1,]
#   proteomics_test <- proteomic_df[split == 0,]
#   pheno_train <- pheno_df[split == 1,]
#   pheno_test <- pheno_df[split == 0,]
#   
#   ##### training data
#   train_x <- cbind(proteomics_train, AGE=pheno_train$AGE_AT_VISIT, GENDER=pheno_train$SEX, 
#                    pheno_train[, c(49:52)])
#   train_x <- as.matrix(train_x)
#   train_y <- pheno_train[, 'Cohort'] - 1
#   #### test data
#   test_x <- cbind(proteomics_test, AGE=pheno_test$AGE_AT_VISIT, GENDER=pheno_test$SEX, 
#                   pheno_test[, c(49:52)])
#   test_x <- as.matrix(test_x)
#   test_y <- pheno_test[, 'Cohort'] - 1
#   
#   cv_init <- cv.glmnet(train_x, train_y, family = 'binomial', alpha = init.alpha)
#   coef_init <- coef(cv_init, s = cv_init$lambda.min)[-1]
#   cv <- cv.glmnet(train_x, train_y, family = 'binomial', alpha = alpha,
#                   penalty.factor = abs(coef_init)^(-gamma))
#   fit <- glmnet(train_x, train_y, family = 'binomial', alpha = alpha, lambda = cv$lambda.min,
#                 penalty.factor = abs(coef_init)^(-gamma))
#   markers <- names(coef(fit)[which(coef(fit) != 0),])[-1]
#   symbol <- anno[match(markers, anno[, 'SOMA_SEQ_ID']), 'TARGET_GENE_SYMBOL']
#   n_markers <- length(markers)
#   write.table(sort(symbol), output, sep = '\t', quote = F, row.names = F, col.names = F)
#   
#   # evaluation on test data
#   score <- predict(fit, test_x, type = 'response')
#   class <- predict(fit, test_x, type = 'class')
#   label <- ifelse(pheno_test[, 'Cohort'] == 2, '1', '0')
#   dataframe <- list(score, label)
#   names(dataframe) <- c('score', 'label')
#   dataframe2 <- data.frame(class=as.factor(class), label=as.factor(label))
#   cm <- confusionMatrix(dataframe2$class, dataframe2$label, positive = '1')
#   print(cm)
#   pred <- prediction(dataframe$score, dataframe$label)
#   perf_roc <- performance(pred, 'tpr', 'fpr')
#   perf_auc <- performance(pred, "auc")
#   perf_pr <- performance(pred, "prec", "rec")
#   perf_prauc <- performance(pred, "aucpr")
#   
#   auc <- unlist(slot(perf_auc, "y.values"))
#   prauc <- unlist(slot(perf_prauc, "y.values"))
#   f1 <- cm[['byClass']]['F1']
#   return(list(n_markers=n_markers, auc=round(auc, 3), prauc=round(prauc, 3), f1=round(f1, 3)))
# }
# 
# ### Adaptive LASSO 
# for (a in c(0, 0.1, 0.3, 0.5, 0.7, 0.9)){
#   fit <- adapt_model(pheno_df_sPD, proteomic_sPD, init.alpha=a, alpha=1, gamma=1,
#                      output="/Users/meiyu/Desktop/work_bidmc/models/models_sPD/sPD_proteins_adapt.lasso.txt")
#   print(fit)
# }
# 
# ### Adaptive Elastic-Net
# for (a in c(1, 0, seq(0.1, 1, by = 0.2))){
#   fit <- adapt_model(pheno_df_sPD, proteomic_sPD, init.alpha=a, alpha=0.3, gamma=1,
#                      output="/Users/meiyu/Desktop/work_bidmc/models/models_sPD/sPD_proteins_adapt.enet.txt")
#   print(fit)
# }
# 





