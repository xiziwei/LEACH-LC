library(dplyr)
library(lubridate)
library(ggplot2)
library(ggpubr)
library(scales)


# =======================1. 读取数据并定义绘图主题================================
baseline <- readRDS("D:/STUDY/LEACH_LC/validation/code/data_preparation/baseline.rds")
ct_final <- readRDS("D:/STUDY/LEACH_LC/validation/code/data_preparation/ct_final.rds")

theme_egraphics <- theme_pubr() +
  theme(
    axis.title.y = element_text(margin = margin(r = 15)),
    axis.title.x = element_text(margin = margin(t = 15)),
    axis.title   = element_text(size = 13, face = "bold"),
    axis.line    = element_line(linewidth = 0.6, color = "black"),
    axis.ticks   = element_line(linewidth = 0.3),
    axis.ticks.length = unit(.15, "cm"),
    axis.text    = element_text(size = 10),
    plot.margin  = margin(.2, .2, .2, .2, "cm")
  )


# 2. 标准化变量类型=======================================
baseline <- baseline %>%
  mutate(
    birthday = as.Date(birthday),
    record_time = as.Date(record_time),
    lung_ca_date = as.Date(lung_ca_date),
    medical_time = as.Date(medical_time),
    death_date= as.Date(death_date),
    age = as.numeric(age),
    ht_time   = as.Date(ht_time),
    dm_time   = as.Date(dm_time),
    copd_time = as.Date(copd_time),
    fqz_time  = as.Date(fqz_time),
    mz_time   = as.Date(mz_time),
    fy_time   = as.Date(fy_time),
    xc_time   = as.Date(xc_time),
    ca_time   = as.Date(ca_time),
    bmi       = as.numeric(bmi)
  )


# 3. 纳排筛选：基线数据 -> data3-===============================================
## 3.1 判断基线时是否已有既往病史记录---------------------
n_nomedical_history <- baseline %>%
  filter(medical_time > record_time) %>% 
  nrow()

tmp <- baseline %>%
  filter(!is.na(record_time), !is.na(medical_time), medical_time > record_time) %>%
  mutate(
    gap_days  = as.numeric(medical_time - record_time),
    gap_month = gap_days / 30.44,
    gap_year  = gap_days / 365.25,
    gap_window = case_when(
      gap_days <= 30   ~ "0-30天",
      gap_days <= 90   ~ "31-90天",
      gap_days <= 180  ~ "91-180天",
      gap_days <= 365  ~ "181天-1年",
      gap_days <= 730  ~ "1-2年",
      TRUE             ~ ">2年"
    )
  )
# 直方图（按年）
ggplot(tmp, aes(x = gap_year)) +
  geom_histogram(binwidth = 1, fill = "#4E79A7", color = "white") +
  labs(
    title = "The time interval distribution of medical time after record time",
    x = "Interval (years)",
    y = "Number"
  ) +
  theme_minimal()

ecdf_df <- tmp %>%
  arrange(gap_year) %>%
  mutate(cum_n = row_number())

ggplot(ecdf_df, aes(x = gap_year, y = cum_n)) +
  geom_step(color = "#E15759", linewidth = 1) +
  scale_x_continuous(labels = comma) +
  scale_y_continuous(labels = comma) +
  labs(
    title = "Cumulative number of interval time",
    x = "Interval(years)",
    y = "Cumulative number"
  ) +
  theme_minimal()

medical_time_abnormal <- baseline %>%
  filter(medical_time<=as.Date("2000-01-01")) %>% 
  nrow()


data1 <- baseline %>% 
  filter(
    medical_time <= record_time %m+% years(5),
    medical_time<= as.Date("2024-12-31"),
    medical_time >= as.Date("2000-01-01")
  ) %>% 
  mutate(
    setup_time = if_else(
      medical_time <= record_time,
      as.Date(record_time),
      as.Date(medical_time)
    )
  ) %>% 
  filter(is.na(death_date)|death_date>setup_time) %>% 
  mutate(age = as.numeric(time_length(interval(birthday, setup_time), "years")))# 记得检查建组前死亡和年龄！！！

## 3.2 建组时间纳入标准-------------
n_after_2024 <- data1 %>%
  filter(setup_time > as.Date("2024-12-31")) %>%
  nrow()

n_before_2010 <- data1 %>%
  filter(setup_time < as.Date("2010-01-01")) %>%
  nrow()

data2 <- data1 %>%
  filter(
    setup_time >= as.Date("2010-01-01"),
    setup_time <= as.Date("2024-12-31")
  )

## 3.3 排除基线时或基线前已患肺癌者(此时的基线为setup time，若过去不存在就诊记录，则基线拉至未来五年的首次就诊时间）------------------
n_prevent_lc_before_setup_time <- data1 %>%
  filter(!is.na(lung_ca_date), setup_time >= lung_ca_date) %>%
  nrow()
n_prevent_lc_before_record_time<- data1 %>%
  filter(!is.na(lung_ca_date), record_time >= lung_ca_date) %>%
  nrow()
data3 <- data2 %>%
  filter(is.na(lung_ca_date) | setup_time < lung_ca_date)


## 3.4 初始原始变量完整性和异常值筛选 --------------------------- 
req_raw <- c("age", "sex", "smoke_status", "bmi", "education","packyear")


data4 <- data3 %>%
  filter(if_all(all_of(req_raw), ~ !is.na(.))) %>% 
  group_by(idcard) %>% 
  arrange(ca_time) %>% 
  dplyr::slice(1) %>%
  ungroup()
bmi_cut <- quantile(data4$bmi, probs = c(0.01, 0.99), na.rm = TRUE)
data4 <- data4 %>%
  filter(
    height >= 120,
    height <= 220,
    bmi >= bmi_cut[1],
    bmi <= bmi_cut[2]
  )

## 3.4 将变量重新编码为模型可用格式-----------------------
data5 <- data4 %>% 
  mutate(age=as.numeric(age),
         gender=as.numeric(ifelse(sex==1,0,1)),
         smoking_status=as.numeric(case_when(
           smoke_status==2 ~ 0,        #从不吸烟
           smoke_status%in%c(1,4) ~ 2, #吸烟
           smoke_status==3 ~ 1         #既往吸烟
         )),
         year_smoked=as.numeric(case_when(
           smoke_status==2 ~ NA,
           smoke_status%in%c(1,4) ~ as.numeric(age)-as.numeric(smoke_age),
           smoke_status==3 ~ as.numeric(quit_time_age)-as.numeric(smoke_age))),
         years_quit=as.numeric(case_when(
           smoke_status%in%c(1,2,4) ~ NA,
           smoke_status==3 ~ as.numeric(age)-as.numeric(quit_time_age))),
         cpd=as.numeric(ifelse(smoke_status==1|smoke_status==4,daily_smokers,
                               ifelse(smoke_status==3,his_smokers,0))),
         race=3,
         fqz=as.numeric(ifelse(!is.na(fqz_time)&fqz_time<=record_time,1,0)),
         fam_num=0,
         bmi=as.numeric(bmi),
         edu=as.numeric(case_when(
           education == 10 ~ 6,   # 研究生
           education %in% c(20,30) ~ 5,   # 大学本（专）科
           education %in% c(40, 50, 60) ~ 2,  # 中专/技校/高中
           education == 70 ~ 1,               # 初中
           education %in% c(80, 90) ~ 0,      # 小学/文盲或半文盲
           education == 97 ~ NA_real_,        # 不详 -> 缺失
           TRUE ~ NA_real_
         )),
         asbestos=0,
         fy=as.numeric(ifelse(!is.na(fy_time)&fy_time<=record_time,1,0)),
         ca=as.numeric(ifelse(!is.na(ca_time)&ca_time<=record_time,1,0)),
         fam_his=0,
         copd=as.numeric(ifelse(!is.na(copd_time)&copd_time<=record_time,1,0)),
         dust=NA,
         relatives_with_ca=NA,
         relatives_with_lc=0,
         hay_fever=NA,
         asian=1,
         islander=0,
         american=0,
         envir=NA,
         indoor=NA,
         mz=as.numeric(ifelse(!is.na(mz_time)&mz_time<=record_time ,1,0)),
         activity = as.numeric(case_when(
           # 0 = 无体力活动/极少活动
           exercise_freq == 4 ~ 0,
           
           # 3 = >=5 次/周 且 >=30 分钟/次
           exercise_freq %in% c(1, 2) & exercise_time %in% c(2, 3) ~ 3,
           
           # 2 = 3-4 次/周 且 >=30 分钟/次
           # 或 >=5 次/周 且 <30 分钟/次
           exercise_freq == 3 & exercise_time %in% c(2, 3) ~ 2,
           exercise_freq %in% c(1, 2) & exercise_time == 1 ~ 2,
           
           # 1 = 低活动：1-2 次/周、1-3 天/月，或 <=4 次/周且 <30 分钟/次
           exercise_freq %in% c(5, 6) ~ 1,
           exercise_freq == 3 & exercise_time == 1 ~ 1,
           
           TRUE ~ NA_real_
         )),

        
         exercise = as.numeric(case_when(
           # 0 = 达到每周至少3次、每次至少30分钟
           exercise_freq %in% c(1, 2, 3) & exercise_time %in% c(2, 3) ~ 0,
           # 1 = 少于每周3次、每次30分钟
           exercise_freq %in% c(4, 5, 6) ~ 1,
           exercise_time == 1 ~ 1,
           TRUE ~ NA_real_
         )),
         dm=as.numeric(ifelse(!is.na(dm_time)&dm_time<=record_time,1,0)),
         fg=NA,
         cough=NA,
         height=as.numeric(height),
         urban=1,
         cough_freq=0,
         inhalation=1) %>% 
  select('age','gender','smoking_status','year_smoked','years_quit','cpd','race','fqz','fam_num','bmi','edu','asbestos','fy','ca',
         'fam_his','copd','dust','relatives_with_ca','relatives_with_lc','hay_fever','asian','islander','american','envir','indoor','mz','activity',
         'exercise','dm','fg','cough','height','urban','cough_freq','inhalation','idcard','record_time','medical_time','setup_time',
         "packyear","death_date","lead_death_code","lead_death","cause_death_code","cause_death","flag",
         "patholo_type","lung_ca","lung_ca_source","lung_ca_icd","lung_ca_name","lung_ca_date") %>% 
  filter(if_all(all_of(c("age", "gender", "smoking_status", "bmi","height", "edu","cpd","exercise","activity")), ~ !is.na(.)))



#4. 构建研究结局和随访时间====================================

end_date <- as.Date("2025-12-31")

km_data <- data5 %>%
  transmute(
    idcard,
    setup_time,
    
    # 肺癌事件日期：需发生在基线之后且不晚于行政随访截止日
    lung_event_date = if_else(
      !is.na(lung_ca_date) &
        lung_ca_date >= setup_time &
        lung_ca_date <= end_date,
      lung_ca_date, as.Date(NA)
    ),
    
    # 死亡删失日期：需发生在基线之后且不晚于行政随访截止日
    death_censor_date = if_else(
      !is.na(death_date) &
        death_date >= setup_time &
        death_date <= end_date,
      death_date, as.Date(NA)
    ),
    
    # 事件指示变量：仅当肺癌发生在死亡删失前时计为事件
    event = case_when(
      !is.na(lung_event_date) &
        (is.na(death_censor_date) | lung_event_date <= death_censor_date) ~ 1L,
      TRUE ~ 0L
    ),
    
    # 随访结束日期：发生事件则取事件日期，否则取死亡日期或行政截止日期
    fup_end = case_when(
      event == 1L ~ lung_event_date,
      !is.na(death_censor_date) ~ death_censor_date,
      TRUE ~ end_date
    ),
    
    # 总随访时间
    follow_up_days  = as.numeric(fup_end - setup_time),
    follow_up_years = follow_up_days / 365.25,
    
    # 5年内发生肺癌
    lung_cancer_5y = case_when(
      event == 1L & follow_up_years <= 5 ~ 1L,
      TRUE ~ 0L
    ),
    
    # 将随访时间截断在5年
    follow_up_5y = ifelse(follow_up_years >= 5, 5, follow_up_years)
  ) %>%
  select(
    idcard, event, fup_end, follow_up_days, follow_up_years,
    lung_cancer_5y, follow_up_5y
  )

data6 <- data5 %>% 
  left_join(km_data,by='idcard')




#5. 合并基线后的 CT 随访信息---------------------
data7 <- data6 %>%
  left_join(ct_final %>% select(-record_time), by = "idcard")

saveRDS(data7,file="D:/STUDY/LEACH_LC/validation/code/data_preparation/data7_new.rds")



data8<- data7 %>% 
  filter(medical_time<=record_time)
saveRDS(data8,file="D:/STUDY/LEACH_LC/validation/code/data_preparation/data8.rds")

#6. 数据描述================================================
#6.1 建组时间分布 ------
# 直方图（按年）
plot_df <- data_final %>%
  transmute(
    medical_time = as.Date(medical_time),
    record_time  = as.Date(record_time),
    setup_year   = year(as.Date(setup_time)),
    med_vs_record = case_when(
      is.na(medical_time) | is.na(record_time) ~ "Missing",
      medical_time < record_time ~ "medical_time < record_time",
      TRUE ~ "medical_time >= record_time"
    )
  ) %>%
  count(setup_year, med_vs_record, name = "n") %>%
  arrange(med_vs_record, setup_year) %>%
  group_by(med_vs_record) %>%
  mutate(cum_n = cumsum(n)) %>%
  ungroup()

# 看“累计堆叠”
ggplot(plot_df, aes(x = setup_year, y = cum_n, fill = med_vs_record)) +
  geom_area(alpha = 0.7) +
  labs(
    title = "累计人数堆叠图",
    x = "Year",
    y = "Cumulative number",
    fill = "Strata"
  ) +
  theme_minimal()

# 6.2 训练集数据------
train_data <- data_final %>%
  filter(setup_time<=as.Date('2015-12-31'))
test_data <- data_final %>% 
  filter(setup_time>=as.Date('2016-01-01'))

saveRDS(train_data,file="train_data_before_2016.rds")
saveRDS(test_data,file="test_data_after_2016.rds")

#5. 表1======================================================


##4.1. 准备数据----------------------

table1_dat <- data_final %>%
  mutate(packyear=as.numeric(packyear)) %>% 
  mutate(
    smoke_group = case_when(
      smoking_status == 0 ~ "Never smokers",
      smoking_status %in% c(1, 2) ~ "Ever smokers",
      TRUE ~ NA_character_
    ),
    smoke_group = factor(smoke_group, levels = c("Ever smokers", "Never smokers")),
    
    sex_label = case_when(
      gender == 0 ~ "Men",
      gender == 1 ~ "Women",
      TRUE ~ NA_character_
    ),
    
    smoking_status_label = case_when(
      smoking_status == 0 ~ "Never smokers",
      smoking_status == 1 ~ "Former smokers",
      smoking_status == 2 ~ "Current smokers",
      TRUE ~ NA_character_
    ),
    
    edu_cat = case_when(
      edu %in% c(0, 1) ~ "Less than high school",
      edu == 2 ~ "High school graduation",
      edu %in% c(4, 5) ~ "College degree",
      edu == 6 ~ "Higher than college degree",
      TRUE ~ NA_character_
    ),
    
    age_cat = case_when(
      age >= 18 & age <= 29 ~ "18–29",
      age >= 30 & age <= 39 ~ "30–39",
      age >= 40 & age <= 49 ~ "40–49",
      age >= 50 & age <= 59 ~ "50–59",
      age >= 60 & age <= 69 ~ "60–69",
      age >= 70 & age <= 79 ~ "70–79",
      age >= 80 & age <= 85 ~ "80–85",
      TRUE ~ NA_character_
    ),
    
    # 开始吸烟年龄：如果你 data_final 里已有 smoke_age，建议直接改成 smoke_age
    age_start_smoking = case_when(
      smoking_status %in% c(1, 2) ~ age - year_smoked - ifelse(smoking_status == 1, years_quit, 0),
      TRUE ~ NA_real_
    )
  )

# 4.2. 辅助函数--------------------------------

fmt_n <- function(x) {
  format(sum(x, na.rm = TRUE), big.mark = ",")
}

fmt_cat <- function(x, level, denom = length(x)) {
  n <- sum(x == level, na.rm = TRUE)
  paste0(format(n, big.mark = ","), " (", sprintf("%.1f", 100 * n / denom), "%)")
}

fmt_missing <- function(x, denom = length(x)) {
  n <- sum(is.na(x))
  paste0(format(n, big.mark = ","), " (", sprintf("%.1f", 100 * n / denom), "%)")
}

fmt_median_iqr <- function(x, digits = 1) {
  x <- x[!is.na(x)]
  if (length(x) == 0) return("/")
  q <- quantile(x, probs = c(0.25, 0.5, 0.75), na.rm = TRUE)
  paste0(
    format(round(q[2], digits), nsmall = digits),
    " (",
    format(round(q[1], digits), nsmall = digits),
    "–",
    format(round(q[3], digits), nsmall = digits),
    ")"
  )
}

fmt_incidence <- function(event, py) {
  cases <- sum(event == 1, na.rm = TRUE)
  pt <- sum(py, na.rm = TRUE)
  if (is.na(pt) || pt == 0) return("NA")
  sprintf("%.2f", cases / pt * 100000)
}
fmt_n_pct <- function(x, denom = length(x)) {
  n <- sum(x, na.rm = TRUE)
  paste0(format(n, big.mark = ","), " (", sprintf("%.1f", 100 * n / denom), "%)")
}

make_col <- function(dat, smoker_subset = c("all", "ever", "never")) {
  smoker_subset <- match.arg(smoker_subset)
  n_all <- nrow(dat)
  dat_smoker <- if (smoker_subset == "all") dat else if (smoker_subset == "ever") dat %>% filter(smoking_status %in% c(1,2)) else dat %>% filter(smoking_status == 0)
  ct_done <- if_else(!is.na(dat$ct_total_n) & dat$ct_total_n > 0, 1, 0, missing = NA_integer_)
  tibble(
    Characteristic = c(
      "No. of Cases in 5 years","Incidence (cases per 100 000 person-years)",
      "Age, years","18–29","30–39","40–49","50–59","60–69","70–79","80–85","Median (IQR)",
      "Sex","Men","Women",
      "BMI, kg/m²","Median (IQR)","Missing",
      "Follow-up duration, years, median (IQR)",
      "Education level","Less than high school","High school graduation","College degree","Higher than college degree","Missing",
      "Smoking status (%)","Never smokers","Former smokers","Current smokers",
      "Age of initiation of smoking, years, median (IQR)",
      "Smoking duration, years, median (IQR)",
      "Cigarettes per day, median (IQR)",
      "Pack-years, median (IQR)",
      "Duration since quitting, years, median (IQR)",
      "COPD history (%)","Yes","No",
      "chronic bronchitis history (%)","Yes","No",
      "emphysema history (%)","Yes","No",
      "DM history (%)","Yes","No",
      "Cancer history (%)","Yes","No",
      "CT (%)","Yes","No"
    ),
    value = c(
      format(sum(dat$event == 1, na.rm = TRUE), big.mark = ","),
      fmt_incidence(dat$event, dat$follow_up_years),
      "",
      fmt_cat(dat$age_cat, "18–29", n_all), fmt_cat(dat$age_cat, "30–39", n_all), fmt_cat(dat$age_cat, "40–49", n_all),
      fmt_cat(dat$age_cat, "50–59", n_all), fmt_cat(dat$age_cat, "60–69", n_all), fmt_cat(dat$age_cat, "70–79", n_all), fmt_cat(dat$age_cat, "80–85", n_all),
      fmt_median_iqr(dat$age, 0),
      "",
      fmt_cat(dat$sex_label, "Men", n_all), fmt_cat(dat$sex_label, "Women", n_all),
      "",
      fmt_median_iqr(dat$bmi, 1), fmt_missing(dat$bmi, n_all),
      fmt_median_iqr(dat$follow_up_years, 1),
      "",
      fmt_cat(dat$edu_cat, "Less than high school", n_all), fmt_cat(dat$edu_cat, "High school graduation", n_all),
      fmt_cat(dat$edu_cat, "College degree", n_all), fmt_cat(dat$edu_cat, "Higher than college degree", n_all), fmt_missing(dat$edu_cat, n_all),
      "",
      fmt_cat(dat$smoking_status_label, "Never smokers", n_all), fmt_cat(dat$smoking_status_label, "Former smokers", n_all), fmt_cat(dat$smoking_status_label, "Current smokers", n_all),
      fmt_median_iqr(dat_smoker$age_start_smoking, 0),
      fmt_median_iqr(dat_smoker$year_smoked, 0),
      fmt_median_iqr(dat_smoker$cpd, 0),
      fmt_median_iqr(dat_smoker$packyear, 1),
      if (smoker_subset == "never") "/" else fmt_median_iqr(dat %>% filter(smoking_status == 1) %>% pull(years_quit), 1),
      "",
      fmt_cat(dat$copd, 1, n_all), fmt_cat(dat$copd, 0, n_all),
      "",
      fmt_cat(dat$mz, 1, n_all), fmt_cat(dat$mz, 0, n_all),
      "",
      fmt_cat(dat$fqz, 1, n_all), fmt_cat(dat$fqz, 0, n_all),
      "",
      fmt_cat(dat$dm, 1, n_all), fmt_cat(dat$dm, 0, n_all),
      "",
      fmt_cat(dat$ca, 1, n_all), fmt_cat(dat$ca, 0, n_all),
      "",
      fmt_cat(ct_done, 1, n_all), fmt_cat(ct_done, 0, n_all)
    
    )
  )
}

# 4.4 生成表1------------------------------

tab_total <- make_col(table1_dat, "all") %>%
  rename(`Total` = value)

tab_train <- make_col(table1_dat %>% filter(setup_time<=as.Date('2015-12-31')), "all") %>%
  rename(`train` = value)

tab_test <- make_col(table1_dat %>% filter(setup_time>as.Date('2015-12-31')), "all") %>%
  rename(`test` = value)

tab_ever <- make_col(filter(table1_dat, smoke_group == "Ever smokers"), "ever") %>%
  rename(`Ever smokers` = value)

tab_never <- make_col(filter(table1_dat, smoke_group == "Never smokers"), "never") %>%
  rename(`Never smokers` = value)

table1 <- tab_total %>%
  mutate("Ever smokers" = tab_ever$`Ever smokers`,
         "Never smokers" = tab_never$`Never smokers`) 

table2 <- tab_total %>% 
  mutate("Train"=tab_train$train,
         "Test"=tab_test$test)
write.csv(table1,file = "table1_0403.csv")
write.csv(table2,file = "table2.csv")

data_final <- data_final %>%
  left_join(ct_final %>% select(-record_time), by = "idcard")

sum(table1_dat$follow_up_years, na.rm = TRUE)


source_compare <- full_join(lung_ca_card, lung_ca_clinic, by = "idcard") %>%
  full_join(lung_ca_death, by = "idcard") %>%
  inner_join(data_final,by="idcard") %>% 
  mutate(
    in_card   = !is.na(card_date),
    in_clinic = !is.na(clinic_date),
    in_death  = !is.na(death_date_lc),
    
    source_group = case_when(
      in_card & !in_clinic & !in_death ~ "card_only",
      !in_card & in_clinic & !in_death ~ "clinic_only",
      !in_card & !in_clinic & in_death ~ "death_only",
      in_card & in_clinic & !in_death ~ "card_clinic",
      in_card & !in_clinic & in_death ~ "card_death",
      !in_card & in_clinic & in_death ~ "clinic_death",
      in_card & in_clinic & in_death ~ "card_clinic_death",
      TRUE ~ "none"
    )
  )

# 1. 三来源组合病例数
source_count <- source_compare %>% count(source_group)
source_count

# 2. 逐病例判断最早来源
source_compare_time <- source_compare %>%
  rowwise() %>%
  mutate(
    first_date = min(c(card_date, clinic_date, death_date_lc), na.rm = TRUE),
    earliest_source = case_when(
      !is.na(card_date) & card_date == first_date ~ "card",
      !is.na(clinic_date) & clinic_date == first_date ~ "clinic",
      !is.na(death_date_lc) & death_date_lc == first_date ~ "death",
      TRUE ~ NA_character_
    ),
    card_delay_days   = as.numeric(card_date - first_date),
    clinic_delay_days = as.numeric(clinic_date - first_date),
    death_delay_days  = as.numeric(death_date_lc - first_date)
  ) %>%
  ungroup()

# 3. 谁最早发现
source_compare_time %>%
  filter(source_group != "none") %>%
  count(earliest_source)

# 4. 临床与报卡
card_clinic_cases <- source_compare_time %>%
  filter(in_card, in_clinic) %>%
  mutate(
    diff_clinic_vs_card = as.numeric(clinic_date - card_date),
    earlier_clinic_vs_card = case_when(
      diff_clinic_vs_card < 0 ~ "clinical earlier",
      diff_clinic_vs_card > 0 ~ "card earlier",
      diff_clinic_vs_card == 0 ~ "same day"
    ),
    abs_diff_clinic_vs_card = abs(diff_clinic_vs_card)
  )

card_clinic_cases %>% count(earlier_clinic_vs_card)

# 5. 临床与死亡
clinic_death_cases <- source_compare_time %>%
  filter(in_clinic, in_death) %>%
  mutate(
    diff_clinic_vs_death = as.numeric(clinic_date - death_date_lc),
    earlier_clinic_vs_death = case_when(
      diff_clinic_vs_death < 0 ~ "clinical earlier",
      diff_clinic_vs_death > 0 ~ "death earlier",
      diff_clinic_vs_death == 0 ~ "same day"
    ),
    abs_diff_clinic_vs_death = abs(diff_clinic_vs_death)
  )

clinic_death_cases %>% count(earlier_clinic_vs_death)

# 6. 报卡与死亡
card_death_cases <- source_compare_time %>%
  filter(in_card, in_death) %>%
  mutate(
    diff_card_vs_death = as.numeric(card_date - death_date_lc),
    earlier_card_vs_death = case_when(
      diff_card_vs_death < 0 ~ "card earlier",
      diff_card_vs_death > 0 ~ "death earlier",
      diff_card_vs_death == 0 ~ "same day"
    ),
    abs_diff_card_vs_death = abs(diff_card_vs_death)
  )

card_death_cases %>% count(earlier_card_vs_death)
