setwd("D:/STUDY/data_preparation")
library(readr)
library(dplyr)
library(stringr)
library(tidyr)
library(lubridate)
# =========================================================
# 1. 读取原始数据--------------------------------------------
read_csv_chr <- function(file) {
  read_csv(
    file,
    locale = locale(encoding = "GB18030"),
    col_types = cols(.default = col_character())
  )
}

# 基线数据文件
baseline_list <- lapply(paste0("a", 1:10, ".csv"), read_csv_chr)
baseline <- bind_rows(baseline_list)
rm(baseline_list)

# 其他来源数据文件
family_his <- read_csv_chr("family_his.csv")
ht <- read_csv_chr("ht.csv")
dm <- read_csv_chr("dm.csv")
copd_fqz_mz <- read_csv_chr("copd_fqz_mz.csv")
fy_xc <- read_csv_chr("fy_xc.csv")
gyh_zfg_hbv_ca <- read_csv_chr("gyh_zfg_hbv_ca.csv")
ca_card <- read_csv_chr("ca_card.csv")
death_card <- read_csv_chr("death_card.csv")

# CT 数据文件
ct <- bind_rows(
  read_csv_chr("ct1.csv"),
  read_csv_chr("ct2.csv")
)


# 2. 死亡信息-----------------------------------------
death_card_unique <- death_card %>%
  group_by(idcard) %>%
  arrange(flag, .by_group = TRUE) %>%
  slice(1) %>%
  ungroup()

baseline <- baseline %>%
  left_join(death_card_unique, by = "idcard")

tmp <- baseline %>% 
  filter(!is.na(death_date)&!is.na(lung_ca_date)) %>% 
  filter(death_date<lung_ca_date) 
write.csv(tmp,file='tmp.csv')

# 3. 肺癌结局--------------------------------------------

# 3.1 肿瘤报卡来源
lung_ca_card <- ca_card %>%
  mutate(
    diagnosis_date = as.Date(diagnosis_date)
  ) %>%
  filter(!is.na(diagnosis_parts_code)) %>%
  filter(str_detect(diagnosis_parts_code, "C33|C34")) %>%
  group_by(idcard) %>%
  arrange(flag, diagnosis_date, .by_group = TRUE) %>%
  slice(1) %>%
  ungroup() %>%
  transmute(
    idcard,
    patholo_type,
    card_icd = diagnosis_parts_code,
    card_name = diagnosis_parts,
    card_date = diagnosis_date
  )
# 3.2 临床诊断来源
lung_ca_clinic <- gyh_zfg_hbv_ca %>%
  mutate(
    disease_time = as.Date(disease_time)
  ) %>%
  filter(!is.na(disease_name) | !is.na(icd10)) %>%
  filter(
    str_detect(icd10, "C33|C34")
  ) %>%
  group_by(idcard) %>%
  arrange(disease_time, .by_group = TRUE) %>%
  slice(1) %>%
  ungroup() %>%
  transmute(
    idcard,
    clinic_icd  = icd10,
    clinic_name = disease_name,
    clinic_date = disease_time
  )

# 3.3 死亡卡来源
lung_ca_death <- death_card %>%
  mutate(
    death_date = as.Date(death_date),
    lead_lung_ca  = str_detect(lead_death_code, "C33|C34"),
    cause_lung_ca = str_detect(cause_death_code, "C33|C34")
  ) %>%
  filter(lead_lung_ca | cause_lung_ca) %>%
  mutate(
    death_icd = case_when(
      lead_lung_ca  ~ lead_death_code,
      cause_lung_ca ~ cause_death_code,
      TRUE ~ NA_character_
    ),
    death_name = case_when(
      lead_lung_ca  ~ lead_death,
      cause_lung_ca ~ cause_death,
      TRUE ~ NA_character_
    )
  ) %>%
  group_by(idcard) %>%
  arrange(death_date, flag, .by_group = TRUE) %>%
  slice(1) %>%
  ungroup() %>%
  transmute(
    idcard,
    death_icd,
    death_name,
    death_date_lc = death_date
  )

# 3.4 合并三个来源
lung_ca <- baseline %>%
  select(idcard) %>%
  distinct() %>%
  left_join(lung_ca_card, by = "idcard") %>%
  left_join(lung_ca_clinic, by = "idcard") %>%
  left_join(lung_ca_death, by = "idcard") %>%
  mutate(
    lung_ca = if_else(
      !is.na(card_date) | !is.na(clinic_date) | !is.na(death_date_lc),
      1L, 0L
    ),
    lung_ca_source = case_when(
      !is.na(card_date) ~ "card",
      !is.na(clinic_date) ~ "clinical",
      !is.na(death_date_lc) ~ "death",
      TRUE ~ NA_character_
    ),
    lung_ca_icd = case_when(
      !is.na(card_date) ~ card_icd,
      !is.na(clinic_date) ~ clinic_icd,
      !is.na(death_date_lc) ~ death_icd,
      TRUE ~ NA_character_
    ),
    lung_ca_name = case_when(
      !is.na(card_date) ~ card_name,
      !is.na(clinic_date) ~ clinic_name,
      !is.na(death_date_lc) ~ death_name,
      TRUE ~ NA_character_
    ),
    lung_ca_date = case_when(
      !is.na(card_date) ~ card_date,
      !is.na(clinic_date) ~ clinic_date,
      !is.na(death_date_lc) ~ death_date_lc,
      TRUE ~ as.Date(NA)
    )
  ) %>%
  select(
    idcard,
    patholo_type,
    lung_ca,
    lung_ca_source,
    lung_ca_icd,
    lung_ca_name,
    lung_ca_date
  )

baseline <- baseline %>%
  select(-any_of(c("patholo_type", "lung_ca", "lung_ca_source","lung_ca_icd","lung_ca_name","lung_ca_date"))) %>% 
  left_join(lung_ca, by = "idcard") %>%
  mutate(lung_ca_date = as.Date(lung_ca_date))

table(baseline$lung_ca_source)

#另一种写法：时间优先
lung_ca <- bind_rows(
  lung_ca_card %>%
    transmute(
      idcard,
      source = "card",
      patholo_type = patholo_type,
      lung_ca_icd = card_icd,
      lung_ca_name = card_name,
      lung_ca_date = as.Date(card_date)
    ),
  
  lung_ca_clinic %>%
    transmute(
      idcard,
      source = "clinical",
      patholo_type = NA_character_,
      lung_ca_icd = clinic_icd,
      lung_ca_name = clinic_name,
      lung_ca_date = as.Date(clinic_date)
    ),
  
  lung_ca_death %>%
    transmute(
      idcard,
      source = "death",
      patholo_type = NA_character_,
      lung_ca_icd = death_icd,
      lung_ca_name = death_name,
      lung_ca_date = as.Date(death_date_lc)
    )
) %>%
  filter(!is.na(lung_ca_date)) %>%
  group_by(idcard) %>%
  arrange(lung_ca_date, .by_group = TRUE) %>%
  slice(1) %>%
  ungroup() %>%
  mutate(
    lung_ca = 1L,
    lung_ca_source = source
  ) %>%
  select(
    idcard,
    patholo_type,
    lung_ca,
    lung_ca_source,
    lung_ca_icd,
    lung_ca_name,
    lung_ca_date
  )

baseline <- baseline %>%
  select(-any_of(c("patholo_type", "lung_ca", "lung_ca_source","lung_ca_icd","lung_ca_name","lung_ca_date"))) %>% 
  left_join(lung_ca, by = "idcard") %>%
  mutate(lung_ca_date = as.Date(lung_ca_date))


table(baseline$lung_ca_source)

clinic_earlier_than_card <- lung_ca_card %>%
  select(idcard, card_date) %>%
  inner_join(
    lung_ca_clinic %>% select(idcard, clinic_date),
    by = "idcard"
  ) %>%
  mutate(
    card_date = as.Date(card_date),
    clinic_date = as.Date(clinic_date),
    diff_days = as.numeric(card_date - clinic_date)
  ) %>%
  filter(!is.na(card_date), !is.na(clinic_date), clinic_date < card_date) %>%
  arrange(desc(diff_days))


write.csv(clinic_earlier_than_card,file="clinic_earlier_than_card.csv")
# 4. 添加基线病史-----------------------------------------------

medical_record2 <- read_csv("medical_record2.csv")
baseline <- baseline %>%
  left_join(medical_record2, by = "idcard")

# 4.1 高血压
baseline <- baseline %>%
  left_join(ht, by = "idcard") %>%
  rename(
    ht_name = disease_name,
    ht_icd  = icd10,
    ht_time = disease_time
  )

# 4.2 糖尿病
baseline <- baseline %>%
  left_join(dm, by = "idcard") %>%
  rename(
    dm_name = disease_name,
    dm_icd  = icd10,
    dm_time = disease_time
  )

# 辅助函数：提取最早的疾病记录
get_earliest_disease <- function(data, condition) {
  data %>%
    filter({{ condition }}) %>%
    group_by(idcard) %>%
    arrange(disease_time, .by_group = TRUE) %>%
    slice(1) %>%
    ungroup()
}

# 4.3 慢阻肺
copd <- get_earliest_disease(
  copd_fqz_mz,
  str_detect(disease_name, "慢[^,;，；|\\s、/]*阻[^,;，；|\\s、/]*肺") |
    str_detect(disease_name, regex("COPD", ignore_case = TRUE)) |
    str_detect(icd10, "^J44")
)

baseline <- baseline %>%
  select(-any_of(c("copd_name", "copd_icd", "copd_time"))) %>%
  left_join(copd, by = "idcard") %>%
  rename(
    copd_name = disease_name,
    copd_icd  = icd10,
    copd_time = disease_time
  )

# 4.4 肺气肿
fqz <- get_earliest_disease(
  copd_fqz_mz,
  str_detect(disease_name, "肺气肿") |
    str_detect(icd10, "^J43")
)

baseline <- baseline %>%
  select(-any_of(c("fqz_name", "fqz_icd", "fqz_time"))) %>%
  left_join(fqz, by = "idcard") %>%
  rename(
    fqz_name = disease_name,
    fqz_icd  = icd10,
    fqz_time = disease_time
  )

# 4.5 慢性支气管炎
mz <- get_earliest_disease(
  copd_fqz_mz,
  str_detect(disease_name, "慢[^,;，；|\\s、/]*支") |
    str_detect(icd10, "^J4[1-2]")
)

baseline <- baseline %>%
  select(-any_of(c("mz_name", "mz_icd", "mz_time"))) %>%
  left_join(mz, by = "idcard") %>%
  rename(
    mz_name = disease_name,
    mz_icd  = icd10,
    mz_time = disease_time
  )

# 4.6 肺炎
fy <- get_earliest_disease(
  fy_xc,
  str_detect(disease_name, "肺炎") |
    str_detect(icd10, "^J1[2-8]")
)

baseline <- baseline %>%
  select(-any_of(c("fy_name", "fy_icd", "fy_time"))) %>%
  left_join(fy, by = "idcard") %>%
  rename(
    fy_name = disease_name,
    fy_icd  = icd10,
    fy_time = disease_time
  )

# 4.7 哮喘
xc <- get_earliest_disease(
  fy_xc,
  str_detect(disease_name, "哮喘") |
    str_detect(icd10, "^J45")
)

baseline <- baseline %>%
  select(-any_of(c("xc_name", "xc_icd", "xc_time"))) %>%
  left_join(xc, by = "idcard") %>%
  rename(
    xc_name = disease_name,
    xc_icd  = icd10,
    xc_time = disease_time
  )

#4.8 肿瘤

# 4.8.1. 来自肿瘤登记卡（ca_card）的肿瘤病史
# 保留所有肿瘤相关记录，并为每人保留最早一条
ca_card_hist <- ca_card %>%
  mutate(
    diagnosis_date = as.Date(diagnosis_date)
  ) %>%
  filter(!is.na(idcard)) %>%
  group_by(idcard) %>%
  arrange(diagnosis_date, flag, .by_group = TRUE) %>%
  slice(1) %>%
  ungroup() %>%
  transmute(
    idcard,
    ca_name_card = diagnosis_parts,
    ca_icd_card  = diagnosis_parts_code,
    ca_time_card = diagnosis_date
  )

# 4.8.2. 来自临床诊断表的肿瘤病史
# 按指定规则（SQL）筛选，并为每人保留最早一条
ca_clinic_hist <- gyh_zfg_hbv_ca %>%
  mutate(
    disease_time = as.Date(disease_time)
  ) %>%
  filter(
    str_detect(disease_name, "癌|恶性肿瘤|白血病|淋巴瘤|肉瘤|黑色素瘤|骨髓瘤") |
      str_detect(icd10, "^C|32\\.296|42\\.522|43\\.504|43\\.994|45\\.417|45\\.765|45\\.797|99\\.931|81\\.226|81\\.225|99\\.251")
  ) %>%
  group_by(idcard) %>%
  arrange(disease_time, .by_group = TRUE) %>%
  slice(1) %>%
  ungroup() %>%
  transmute(
    idcard,
    ca_name_cli = disease_name,
    ca_icd_cli  = icd10,
    ca_time_cli = disease_time
  )


# 4.8.3. 合并两个来源，形成统一的肿瘤病史
# 优先使用肿瘤登记卡；若无则使用临床来源
ca_history <- baseline %>%
  select(idcard) %>%
  distinct() %>%
  left_join(ca_card_hist, by = "idcard") %>%
  left_join(ca_clinic_hist, by = "idcard") %>%
  mutate(
    ca_name = if_else(!is.na(ca_time_card), ca_name_card, ca_name_cli),
    ca_icd  = if_else(!is.na(ca_time_card), ca_icd_card, ca_icd_cli),
    ca_time = if_else(!is.na(ca_time_card), ca_time_card, ca_time_cli)
  ) %>%
  select(idcard, ca_name, ca_icd, ca_time)

baseline <- baseline %>%
  select(-any_of(c("ca_name", "ca_icd", "ca_time"))) %>%
  left_join(ca_history, by = "idcard")
# 保存基线数据集
saveRDS(baseline, file = "baseline.rds")

# 5. 基线后的 CT 信息--------------------------------

ct <- ct %>%
  mutate(ct_time = as.Date(ct_time))

baseline_time <- baseline %>%
  select(idcard, record_time) %>%
  mutate(record_time = as.Date(record_time))

ct_final <- ct %>%
  left_join(baseline_time, by = "idcard") %>%
  filter(ct_time > record_time) %>%
  arrange(idcard, ct_time) %>%
  group_by(idcard) %>%
  mutate(
    ct_total_n = n(),
    ct_order = row_number()
  ) %>%
  filter(ct_order <= 10) %>%
  ungroup() %>%
  pivot_wider(
    id_cols = c(idcard, record_time, ct_total_n),
    names_from = ct_order,
    values_from = c(ct_name, ct_time),
    names_glue = "{.value}_{ct_order}"
  )

ordered_cols <- unlist(
  lapply(1:10, function(i) c(paste0("ct_name_", i), paste0("ct_time_", i)))
)

ct_final <- ct_final %>%
  select(idcard, record_time, ct_total_n, all_of(ordered_cols))

saveRDS(ct_final, file = "ct_final.rds")














