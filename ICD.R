colnames(wjj_1_participant)[c(1)] <- "ID"
colnames(wjj_2_participant)[c(1)] <- "ID"
colnames(wjj_3_participant)[c(1)] <- "ID"
colnames(ICD)[c(1)] <- "ID"
colnames(ICD)[c(2)] <- "DiagnoseICD10"
colnames(ICD)[c(3)] <- "DiagnoseICD9"
# 根据ID列进行左连接（保留data的所有行）
data_ICD <- merge(wjj_1_participant, wjj_2_participant, by = "ID", all.x = TRUE)
data_ICD <- merge(data_ICD, wjj_3_participant, by = "ID", all.x = TRUE)

rm(wjj_3_participant)

# 修改成array0-258，并转变为日期格式
# 首先，获取当前的列名
colnames_UKA_data <- colnames(ICD)
# 使用循环来更改列名
for (i in 122:168) {
  colnames_UKA_data[169 + i] <- paste0("array", i)
}
colnames(ICD) <- colnames_UKA_data
summary(ICD$diagnose259)
table(ICD$diagnose121)
ICD <- ICD[, -c(123:169)]
ICD <- ICD[, -c(123)]
# 尝试转换为日期格式
ICD <- ICD %>%
  mutate(across(starts_with("array"), ~ ymd(.x, quiet = TRUE)))

dataICDcopy <- ICD
ICD <- dataICDcopy
#根据现有的诊断时间拆分ICD诊断
ICD <- separate(
  ICD,
  col = DiagnoseICD9,
  into = paste0("diagnose", 122:168),
  sep = "\\|",
  fill = "right",
  remove = FALSE
)
# 首先，获取当前的列名
colnames_UKA_data <- colnames(ICD)
# 使用循环来更改列名
for (i in 1:47) {
  colnames_UKA_data[263 + i] <- paste0("Array", i)
}
colnames(data_ICD) <- colnames_UKA_data
# 尝试转换为日期格式
data_ICD <- data_ICD %>%
  mutate(across(starts_with("Array"), ~ ymd(.x, quiet = TRUE)))

dataICDcopy <- ICD
#根据现有的诊断时间拆分ICD诊断
data_ICD <- separate(
  data_ICD,
  col = DiagnoseICD9,
  into = paste0("Diagnose", 1:47),
  sep = "\\|",
  fill = "right",
  remove = FALSE
)

## 逐列合并
max_dx <- max(as.numeric(gsub("\\D", "",
                              names(dataICDcopy)[grepl("^diagnose\\d+$", names(dataICDcopy))])),
              na.rm = TRUE)
for (i in 1:max_dx) {
  col_dx  <- paste0("diagnose", i)     # 诊断列
  col_dt  <- paste0("array", i)        # 日期列
  col_out <- paste0("diagnose_time", i) # 结果列
  # 如果列不存在就建个 NA 列，防止报错
  if (!col_dx %in% names(dataICDcopy)) dataICDcopy[[col_dx]] <- NA
  if (!col_dt %in% names(dataICDcopy)) dataICDcopy[[col_dt]] <- NA
  # 合并：ICD|日期；任一为空则结果 NA
  dataICDcopy[[col_out]] <- ifelse(
    is.na(dataICDcopy[[col_dx]]) | dataICDcopy[[col_dx]] == "" | is.na(dataICDcopy[[col_dt]]),
    NA,
    paste0(dataICDcopy[[col_dx]], "|", dataICDcopy[[col_dt]])
  )
}
ICD <- ICD[, -c(349:356)]

new_df <- dataICDcopy[ , c(1,179:182)]
ICD <- merge(ICD, new_df, by = "ID", all.x = TRUE)

colnames(ICD)
# 查看第一行并转置为纵向显示（更易读）
ICD[1, ] %>% t() %>% as.data.frame()

library(dplyr)
install.packages("tidervse")
library(tidervse)
library(stringr)

#Base R方法（无需额外安装包）
# 目标ICD代码模式（以M17.0, M17.1, M17.9, 71536, 71516为例）
target_patterns <- c("^M17\\.0", "^M17\\.1", "^M17\\.9", "^71536", "^71516")
# 获取列索引
diag_cols <- grep("^diagnose\\d+$", names(ICD))
array_cols <- grep("^array\\d+$", names(ICD))
# 创建问题追踪列表
problem_rows <- list()
# 逐行处理
KneeOA_dates <- apply(ICD[, c(diag_cols, array_cols)], 1, function(row) {
  diag_values <- row[1:length(diag_cols)]
  array_values <- row[(length(diag_cols) + 1):length(row)]
  # 查找匹配位置
  matches <- grep(paste(target_patterns, collapse = "|"), diag_values)
  if (length(matches) > 0) {
    matched_dates <- array_values[matches]
    valid_dates <- matched_dates[!is.na(matched_dates)]
    # 检查是否全是NA
    if (length(valid_dates) == 0) {
      # 记录问题行信息
      problem_rows[[length(problem_rows) + 1]] <<- list(
        row_index = as.numeric(row["row_id"]),
        ID = as.numeric(row["ID"]),
        matched_codes = diag_values[matches],
        matched_dates = matched_dates,
        problem = "所有匹配的疾病代码对应的时间值均为NA"
      )
    }
    if (length(valid_dates) > 0) { min(valid_dates)} else {NA}} else { NA}})
# 添加结果列
ICD$KneeOA_T <- KneeOA_dates

# 查看问题行（如果有）
if (length(problem_rows) > 0) {
  problem_df <- bind_rows(problem_rows)
  print("以下行找到了匹配的疾病代码，但对应的时间值都是NA：")
  print(problem_df)
  # 也可以单独提取行号
  problem_row_numbers <- problem_df$row_index
  print("问题行号：")
  print(problem_row_numbers)
} else {
  print("没有发现问题行，所有匹配项都有有效的时间值")
}
ICD$KneeOA_all <- ifelse(!is.na(ICD$KneeOA_T), 1, 0)
sum(data$KneeOA_all)

#2023年8月31

library(dplyr)
library(stringr)

# 目标ICD代码模式
target_patterns <- c("^M17\\.0", "^M17\\.1", "^M17\\.9", "^71536", "^71516")
pattern_regex <- paste(target_patterns, collapse = "|")

# 验证方案1：检查每行的一致性
validation_results <- ICD %>%
  mutate(row_id = row_number()) %>%
  pivot_longer(
    cols = starts_with(c("diagnose", "array")),
    names_to = c(".value", "index"),
    names_pattern = "(diagnose|array)(\\d+)"
  ) %>%
  group_by(row_id, ID, KneeOA_T) %>%
  summarise(
    # 统计该行匹配的疾病代码数量
    matches_in_row = sum(str_detect(diagnose, pattern_regex), na.rm = TRUE),
    # 统计有效的匹配日期数量
    valid_dates = sum(str_detect(diagnose, pattern_regex) & !is.na(array), na.rm = TRUE),
    # 最早的匹配日期
    earliest_match = min(ifelse(str_detect(diagnose, pattern_regex), array, NA), na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    # 验证逻辑
    validation_status = case_when(
      # 情况1: KneeOA_T有值，但原始数据中没有匹配
      !is.na(KneeOA_T) & matches_in_row == 0 ~ "ERROR: 有日期但无匹配代码",
      
      # 情况2: KneeOA_T有值，但对应日期都是NA
      !is.na(KneeOA_T) & valid_dates == 0 ~ "ERROR: 有日期但无有效时间",
      
      # 情况3: KneeOA_T为NA，但原始数据中有有效匹配
      is.na(KneeOA_T) & valid_dates > 0 ~ "ERROR: 有有效匹配但日期为NA",
      
      # 情况4: KneeOA_T有值，但与计算的最早日期不符
      !is.na(KneeOA_T) & earliest_match != KneeOA_T ~ "WARNING: 日期不匹配",
      
      # 正常情况
      !is.na(KneeOA_T) & valid_dates > 0 ~ "OK: 正常",
      is.na(KneeOA_T) & matches_in_row == 0 ~ "OK: 无匹配",
      TRUE ~ "CHECK: 需检查"
    )
  )

# 查看验证结果统计
table(validation_results$validation_status)
rm(data2a)
# 显示有问题的行
problems <- validation_results %>%
  filter(str_detect(validation_status, "ERROR|WARNING"))

if (nrow(problems) > 0) {
  print("发现以下问题行：")
  print(problems)
} else {
  print("验证通过！所有行均正确。")
}


#提取基线KneeOA★★★★★★
# 先建结果列，默认 0
dataICDcopy$KneeOA <- 0L                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                            
# 逐行扫描
for (i in seq_len(nrow(dataICDcopy))) {
  # 把该行所有 diagnose_time* 列一次性拉成向量
  dx_vec <- unlist(dataICDcopy[i, grep("^diagnose_time", names(dataICDcopy), ignore.case = TRUE)])
  dx_vec <- dx_vec[!is.na(dx_vec)]          # 去掉 NA
  for (dx in dx_vec) {
    # 拆成 ICD 和日期
    parts <- strsplit(dx, "\\|")[[1]]
    icd   <- parts[1]
    d_dx  <- as.Date(parts[2])
    d_att <- as.Date(dataICDcopy$attendingdate[i])
    # 判断诊断且早于或等于 attendingdate
    if (grepl("^(M17\\.(0|1|9)|71536|71516)\\b", icd) && !is.na(d_dx) && !is.na(d_att) && d_dx <= d_att) {
      dataICDcopy$KneeOA[i] <- 1L
      break          # 找到一条就停
    }
  }
}
sum(dataICDcopy$KneeOA, na.rm = TRUE)
10102
# 提取全部KneeOA_all的行
dataICDcopy$KneeOA_all <- 0L
dataICDcopy$KneeOA_all <- as.integer(
  apply(
    dataICDcopy[ , grepl("^diagnose_time", names(dataICDcopy), ignore.case = TRUE) ], 1,
    function(x) any(grepl("^(M17\\.(0|1|9)|71536|71516)\\b", x, perl = TRUE))
  )
)
# 检查计数
sum(dataICDcopy$KneeOA_all, na.rm = TRUE)
42677

#提取基线SA ★★★★★★
dataICDcopy$SA <- 0L
for (i in seq_len(nrow(dataICDcopy))) {
  dx_vec <- unlist(dataICDcopy[i, grep("^diagnose_time", names(dataICDcopy))])
  dx_vec <- dx_vec[!is.na(dx_vec)]
  for (dx in dx_vec) {
    parts <- strsplit(dx, "\\|")[[1]]
    icd   <- parts[1]
    d_dx  <- as.Date(parts[2])
    d_att <- as.Date(dataICDcopy$attendingdate[i])
    if (grepl("G47\\.3\\b", icd) && !is.na(d_dx) && !is.na(d_att) && d_dx <= d_att) {
      dataICDcopy$SA[i] <- 1L
      break
    }
  }
}
sum(dataICDcopy$SA, na.rm = TRUE)
2477
# 提取全部SA_all
dataICDcopy$SA_all <- 0L
dataICDcopy$SA_all <- as.integer(
  apply(
    dataICDcopy[ , grepl("^diagnose_time", names(dataICDcopy)) ], 1,
    function(x) any(grepl("^G47\\.3\\b", x, perl = TRUE))
  )
)
sum(dataICDcopy$SA_all, na.rm = TRUE)
# 11064

#提取基线HBP
dataICDcopy$HBP <- 0
for (i in seq_len(nrow(dataICDcopy))) {
  dx_vec <- unlist(dataICDcopy[i, grep("^diagnose_time", names(dataICDcopy), ignore.case = TRUE)])
  dx_vec <- dx_vec[!is.na(dx_vec)]
  for (dx in dx_vec) {
    parts <- strsplit(dx, "\\|")[[1]]
    icd   <- parts[1]
    d_dx  <- as.Date(parts[2])
    d_att <- as.Date(dataICDcopy$attendingdate[i])
    if (grepl("(I1[0-3]|401|403)\\b", icd) && !is.na(d_dx) && !is.na(d_att) && d_dx <= d_att) {
      dataICDcopy$HBP[i] <- 1L
      break
    }
  }
}
# 检查计数
sum(dataICDcopy$HBP, na.rm = TRUE)
# 39903
#提取基线DM
dataICDcopy$DM <- 0
for (i in seq_len(nrow(dataICDcopy))) {
  dx_vec <- unlist(dataICDcopy[i, grep("^diagnose_time", names(dataICDcopy), ignore.case = TRUE)])
  dx_vec <- dx_vec[!is.na(dx_vec)]
  for (dx in dx_vec) {
    parts <- strsplit(dx, "\\|")[[1]]
    icd   <- parts[1]
    d_dx  <- as.Date(parts[2])
    d_att <- as.Date(dataICDcopy$attendingdate[i])
    # 检查诊断代码是否包含E10\E11\E12\E13\E14
    if (grepl("^E1[0-4]\\b", icd) && !is.na(d_dx) && !is.na(d_att) && d_dx <= d_att) {
      dataICDcopy$DM[i] <- 1L
      break
    }
  }
}
# 检查计数
sum(dataICDcopy$DM, na.rm = TRUE)
# 11101
#提取基线Depression
dataICDcopy$Depression <- 0
for (i in seq_len(nrow(dataICDcopy))) {
  dx_vec <- unlist(dataICDcopy[i, grep("^diagnose_time", names(dataICDcopy), ignore.case = TRUE)])
  dx_vec <- dx_vec[!is.na(dx_vec)]
  for (dx in dx_vec) {
    parts <- strsplit(dx, "\\|")[[1]]
    icd   <- parts[1]
    d_dx  <- as.Date(parts[2])
    d_att <- as.Date(dataICDcopy$attendingdate[i])
    # 检查诊断代码是否包含F32\F33
    if (grepl("^(F3[23]|3119|2962|2963|3090|3091)\\b", icd) && !is.na(d_dx) && !is.na(d_att) && d_dx <= d_att) {
      dataICDcopy$Depression[i] <- 1L
      break
    }
  }
}
sum(dataICDcopy$Depression, na.rm = TRUE)
# 4969

#提取基线CHD
dataICDcopy$CHD <- 0
for (i in seq_len(nrow(dataICDcopy))) {
  dx_vec <- unlist(dataICDcopy[i, grep("^diagnose_time", names(dataICDcopy), ignore.case = TRUE)])
  dx_vec <- dx_vec[!is.na(dx_vec)]
  for (dx in dx_vec) {
    parts <- strsplit(dx, "\\|")[[1]]
    icd   <- parts[1]
    d_dx  <- as.Date(parts[2])
    d_att <- as.Date(dataICDcopy$attendingdate[i])
    # 检查诊断代码是否包含I20-I25
    if (grepl("^(I2[0-5]|410|411|412|413|414)\\b", icd) && !is.na(d_dx) && !is.na(d_att) && d_dx <= d_att) {
      dataICDcopy$CHD[i] <- 1L
      break
    }
  }
}
sum(dataICDcopy$CHD, na.rm = TRUE)
# 20424

#提取基线HipOA★★★★★★
dataICDcopy$HipOA <- 0L
for (i in seq_len(nrow(dataICDcopy))) {
  dx_vec <- unlist(dataICDcopy[i, grep("^diagnose_time", names(dataICDcopy), ignore.case = TRUE)])
  dx_vec <- dx_vec[!is.na(dx_vec)]
  for (dx in dx_vec) {
    parts <- strsplit(dx, "\\|")[[1]]
    icd   <- parts[1]
    d_dx  <- as.Date(parts[2])
    d_att <- as.Date(dataICDcopy$attendingdate[i])
    if (grepl("^(M16\\.(0|1|9)|71535|71515)\\b", icd) && !is.na(d_dx) && !is.na(d_att) && d_dx <= d_att) {
      dataICDcopy$HipOA[i] <- 1L
      break
    }
  }
}
sum(dataICDcopy$HipOA, na.rm = TRUE)
5167
# 提取全部 HipOA_all
dataICDcopy$HipOA_all <- 0L
dataICDcopy$HipOA_all <- as.integer(
  apply(
    dataICDcopy[, grepl("^diagnose_time", names(dataICDcopy), ignore.case = TRUE)], 1,
    function(x) any(grepl("^(M16\\.(0|1|9)|71535|71515)\\b", x, perl = TRUE))
  )
)
sum(dataICDcopy$HipOA_all, na.rm = TRUE)
26810

#提取基线HandOA★★★★★★
dataICDcopy$HandOA <- 0L
for (i in seq_len(nrow(dataICDcopy))) {
  dx_vec <- unlist(dataICDcopy[i, grep("^diagnose_time", names(dataICDcopy), ignore.case = TRUE)])
  dx_vec <- dx_vec[!is.na(dx_vec)]
  for (dx in dx_vec) {
    parts <- strsplit(dx, "\\|")[[1]]
    icd   <- parts[1]
    d_dx  <- as.Date(parts[2])
    d_att <- as.Date(dataICDcopy$attendingdate[i])
    if (grepl("^((M15\\.[124]|M18\\.[019]|M19\\.(04|94))|71534|71514)\\b", icd) && !is.na(d_dx) && !is.na(d_att) && d_dx <= d_att) {
      dataICDcopy$HandOA[i] <- 1L
      break
    }
  }
}
sum(dataICDcopy$HandOA, na.rm = TRUE)
1040

# 提取全部HandOA
dataICDcopy$HandOA_all <- 0L
dataICDcopy$HandOA_all <- as.integer(
  apply(
    dataICDcopy[ , grepl("^diagnose_time", names(dataICDcopy), ignore.case = TRUE) ], 1,
    function(x) any(grepl("^((M15\\.[124]|M18\\.[019]|M19\\.(04|94))|71534|71514)\\b", x, perl = TRUE))
  )
)
sum(dataICDcopy$HandOA_all, na.rm = TRUE)
6517





