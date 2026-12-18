library(dplyr)
library(purrr)
library(survivalROC)
library(tidyr)
library(survival)

data7_risk<-readRDS("D:/STUDY/LEACH_LC/validation/code/basemodel/data7_risk_new.rds")


#========================调整基模型风险至5年==================================
risk_year_adjust <- function(predict_risk, ordinary_year, target_year){
  1-(1-predict_risk)^(target_year/ordinary_year)
}

data7_risk <- data7_risk %>%
  mutate(
    llpv3_5y=llpv3.5y,
    owl_5y=owl.5y,
    lcrs_5y=lcrs.5y,
    jphc_5y = risk_year_adjust(jphc.10y, 10, 5),
    plcoall2014_5y = risk_year_adjust(plcoall2014.6y, 6, 5),
    llpi_5y = risk_year_adjust(llpi.8.7y, 8.7, 5),
  )


base_models <- c(
  "llpv3_5y",
  "llpi_5y",
  "plcoall2014_5y",
  "owl_5y",
  "jphc_5y",
  "lcrs_5y"
)

colSums(is.na(data7_risk[, base_models]))
#=======================数据划分================================================
set.seed(20260608)
data_split <- data7_risk %>%
  mutate(
    split_group = sample(rep(c("train", "test"), length.out = n()))
  )
train_data <- data_split %>% filter(split_group == "train")
test_data  <- data_split %>% filter(split_group == "test")



saveRDS(train_data,file="D:/STUDY/LEACH_LC/validation/code/leach/train_data_new.rds")
saveRDS(test_data,file="D:/STUDY/LEACH_LC/validation/code/leach/test_data_new.rds")


