
remove.packages("mexhaz")
install.packages("D:/STUDY/LEACH_LC/validation/code/mexhaz_2.5.tar.gz", repos = NULL, type = "source", verbose = TRUE)
library(dplyr)
library(mexhaz)
x<-readRDS("D:/STUDY/data_preparation/data_final.rds")
x <- as.data.frame(x)
age <- ifelse(is.na(x[, 1]) == 0 & x[, 1] > 0, x[, 1], NA)
female <- ifelse(is.na(x[, 2]) == 0 & x[, 2] %in% c(0, 1), x[, 2], NA)
smkstatus <- ifelse(is.na(x[, 3]) == 0 & x[, 3] %in% c(0, 1, 2), x[, 3], NA)
smkyears <- ifelse(is.na(x[, 4]) == 0 & x[, 4] >= 0, x[, 4], NA)
smkyears[!is.na(smkstatus) & smkstatus == 0] <- 0
qtyears <- ifelse(is.na(x[, 5]) == 0 & x[, 5] >= 0, x[, 5], NA)
qtyears[!is.na(smkstatus) & (smkstatus == 2)] <- 0
qtyears[!is.na(smkstatus) & (smkstatus == 0)] <- NA
cpd <- ifelse(is.na(x[, 6]) == 0 & x[, 6] >= 0, x[, 6], NA)
cpd[!is.na(smkstatus) & smkstatus == 0] <- 0
race <- as.factor(ifelse(is.na(x[, 7]) == 0 & x[, 7] %in% c(0, 1, 2, 3), x[, 7], NA))
emp <- ifelse(is.na(x[, 8]) == 0 & x[, 8] %in% c(0, 1), x[, 8], NA)
fam.lung.trend <- ifelse(is.na(x[, 9]) == 0 & x[, 9] %in% c(0, 1, 2), x[, 9], NA)
bmi <- ifelse(is.na(x[, 10]) == 0 & x[, 10] > 0, x[, 10], NA)
edu <- ifelse(is.na(x[, 11]) == 0 & x[, 11] %in% c(0, 1, 2, 3, 4, 5, 6), x[, 11], NA)
pkyr.cat <- smkyears * cpd / 20
age.stopped <- ifelse(is.na(age - qtyears) == 0 & age - qtyears >= 0, age - qtyears, NA)
smoke.age.start <- ifelse(is.na(age - smkyears - qtyears) == 0 & age - smkyears - qtyears >= 0, age - smkyears - qtyears, NA)
asb <- ifelse(is.na(x[, 12]) == 0 & x[, 12] %in% c(0, 1), x[, 12], NA)
pneu <- ifelse(is.na(x[, 13]) == 0 & x[, 13] %in% c(0, 1), x[, 13], NA)
prior.cancer <- ifelse(is.na(x[, 14]) == 0 & x[, 14] %in% c(0, 1), x[, 14], NA)
fam.cancer.onset <- as.factor(ifelse(is.na(x[, 15]) == 0 & x[, 15] %in% c(0, 1, 2), x[, 15], NA))
copd <- ifelse(is.na(x[, 16]) == 0 & x[, 16] %in% c(0, 1), x[, 16], NA)
dust <- ifelse(is.na(x[, 17]) == 0 & x[, 17] %in% c(0, 1), x[, 17], NA)
fam.cancer <- ifelse(is.na(x[, 18]) == 0 & x[, 18] %in% c(0, 1), x[, 18], NA)
fam.smoke.cancer <- ifelse(is.na(x[, 19]) == 0 & x[, 19] %in% c(0, 1), x[, 19], NA)
no.hayfever <- ifelse(is.na(x[, 20]) == 0 & x[, 20] %in% c(0, 1), x[, 20], NA)
asian <- ifelse(is.na(x[, 21]) == 0 & x[, 21] %in% c(0, 1), x[, 21], NA)
islander <- ifelse(is.na(x[, 22]) == 0 & x[, 22] %in% c(0, 1), x[, 22], NA)
indian <- ifelse(is.na(x[, 23]) == 0 & x[, 23] %in% c(0, 1), x[, 23], NA)
ets <- ifelse(is.na(x[, 24]) == 0 & x[, 24] %in% c(0, 1), x[, 24], NA)
smkexp <- ifelse(is.na(x[, 25]) == 0 & x[, 25] >= 0, x[, 25], NA)
bron <- ifelse(is.na(x[, 26]) == 0 & x[, 26] %in% c(0, 1), x[, 26], NA)
activity <- ifelse(is.na(x[, 27]) == 0 & x[, 27] %in% c(0, 1, 2, 3), x[, 27], NA)
low.activity <- ifelse(is.na(x[, 28]) == 0 & x[, 28] %in% c(0, 1), x[, 28], NA)
diabetes <- ifelse(is.na(x[, 29]) == 0 & x[, 29] %in% c(0, 1), x[, 29], NA)
glucose <- ifelse(is.na(x[, 30]) == 0 & x[, 30] > 0, x[, 30], NA)
cough.daily <- ifelse(is.na(x[, 31]) == 0 & x[, 31] %in% c(0, 1), x[, 31], NA)
height <- ifelse(is.na(x[, 32]) == 0 & x[, 32] > 0, x[, 32], NA)
urban <- ifelse(is.na(x[, 33]) == 0 & x[, 33] %in% c(0, 1), x[, 33], NA)
frequent.cough <- ifelse(is.na(x[, 34]) == 0 & x[, 34] %in% c(0, 1), x[, 34], NA)
smk.into.lung <- ifelse(is.na(x[, 35]) == 0 & x[, 35] %in% c(0, 1), x[, 35], NA)

# Combine the processed data into a data frame for modeling
data <- data.frame(
  age = age,
  bmi = bmi,
  cpd = cpd,
  emp = emp,
  fam.lung.trend = fam.lung.trend,
  female = female,
  qtyears = qtyears,
  smkyears = smkyears,
  race = race,
  edu = edu,
  pkyr.cat = pkyr.cat,
  asb = asb,
  smoke.age.start = smoke.age.start,
  pneu = pneu,
  prior.cancer = prior.cancer,
  fam.cancer.onset = fam.cancer.onset,
  copd = copd,
  dust = dust,
  fam.cancer = fam.cancer,
  fam.smoke.cancer = fam.smoke.cancer,
  no.hayfever = no.hayfever,
  age.stopped = age.stopped,
  asian = asian,
  islander = islander,
  indian = indian,
  smkstatus = smkstatus,
  ets = ets,
  smkexp = smkexp,
  bron = bron,
  activity = activity,
  low.activity = low.activity,
  diabetes = diabetes,
  glucose = glucose,
  cough.daily = cough.daily,
  height = height,
  urban = urban,
  frequent.cough = frequent.cough,
  smk.into.lung = smk.into.lung
)



risk.jphc <- function(data){
  data$AgeCR <- (data$age-54)/9
  data$Sex <- 1*(data$female==0)
  breaks <- c(-Inf, 0, 15, 30, 45, 60, 75, Inf)
  labels <- c("(0-NonSmk)", "(0,15]", "(15,30]", "(30,45]", "(45,60]", "(60,75]", "75+")
  data$pkyr.cat[data$smkstatus==0]<-0
  data$CatV <- cut(data$pkyr.cat, breaks = breaks, labels = labels, right = TRUE)
  breaks <- c(-10, 1, 5, 10, 120)
  labels <- c("(-10,1]", "(1,5]", "(5,10]", "(10,120]")
  data$qtyears[data$smkstatus!=1]<-0
  data$CessCat4 <- cut(data$qtyears, breaks = breaks, labels = labels, right = TRUE)
  data$smoke.age.start[data$smkstatus==0]<-0
  data$Start<-data$smoke.age.start
  data$SmkYN<-1*(data$smkstatus!=0)
  Data<-select(data,AgeCR,Sex,CatV,CessCat4,Start,SmkYN)
  Pred<-data.frame(Cause1= numeric(0),Cause2= numeric(0))
  for(i in 1:nrow(Data)){
    Pred[i,] <-PredCumInc(ModLungCan,ModDeath,time.max=10,data.val=Data[i,])
  }

  Pred$Cause1
}
load("DataStr.RData")
load("ModDeath.RData")
load("ModLungCan.RData")
load("PredCumInc.RData")

start_row<-1
file_index<-1

library(foreach)
library(doParallel)
library(progress)

# 设置并行计算核心数
n_cores <- 4  
cl <- makeCluster(n_cores)
registerDoParallel(cl)

# 预先计算所有数据块的起始行和结束行
chunk_size <- 10000
total_rows <- nrow(data)      #总数据行数
chunks <- seq(1, total_rows, by = chunk_size)
n_chunks <- length(chunks)

# 创建进度条
pb <- progress_bar$new(
  format = "[:bar] :percent | 预计剩余: :eta",
  total = n_chunks,
  clear = FALSE,
  width = 60
)

# 并行处理每个数据块
foreach(j = seq_along(chunks),
        .export = c("risk.jphc", "data"),  # 导出自定义函数和数据
        .combine = c,
        .packages = c("dplyr","mexhaz")  # 添加risk.jphc依赖的包
) %dopar% {

  start_row <- chunks[j]
  end_row <- min(start_row + chunk_size - 1, total_rows)
  file_index <- j  # 每个块使用独立的文件索引

  # 核心计算
  data_chunk <- data[start_row:end_row, , drop = FALSE]

  results <- risk.jphc(data_chunk)

  # 保存结果（每个文件独立命名）
  save(results, file = paste0("r.jphc_0407_", file_index, ".RData"))

  # 清理内存
  rm(results)
  gc()

  # 返回进度信号
  j
}

 # 关闭并行集群
stopCluster(cl)


#整理导出结果
# 1) 加载所有分块结果
result_list <- list()
for (i in 1:80) {
  file_path <- paste0("r.jphc_0407_", i, ".RData")
  if (file.exists(file_path)) {
    load(file_path)
    result_list[[i]] <- results
    rm(results)
  } else {
    warning(paste("文件不存在:", file_path))
    result_list[[i]] <- NA
  }
}
# 2) 合并所有结果成一个向量
r_jphc_all <- unlist(result_list, use.names = FALSE)

# 3) 检查长度是否匹配
length(r_jphc_all)
nrow(data)

jphcrisk <- x %>%
  mutate(jphc.10y = r_jphc_all) %>% 
  select("idcard","jphc.10y")



saveRDS(jphcrisk,file='jphcrisk.rds')
