data_Mpro_1 <- subset(data_Mpro_1, KneeOA != 1)
data_Mpro_1 <- subset(data_Mpro_1, HipOA != 1)
data_Mpro_1 <- subset(data_Mpro_1, HandOA != 1)
sum(data_M$KneeOA_all==1)
sum(data_M$HipOA_all==1)
sum(data_M$HandOA_all==1)
# ── 0. 准备数据 ──
covariates <- c("Age", "CHD", "DM", "HBP", "Depression", "TDI", "Center",
                "Smoking", "Alcohol", "BMI", "Sex", "Qualification", "Ethnicity")

# 一次性筛选数据（避免循环内重复操作）
analysis_data <- data_Mpro_1 %>% select(all_of(covariates), KneeOA_followup, KneeOA_all, 39:289)

# 提取所有蛋白列名（2911个）
protein_cols <- names(analysis_data)[(length(covariates) + 3):ncol(analysis_data)]
# ── 1. 创建进度条 ──
cat("开始批量Cox回归分析...\n")
pb <- txtProgressBar(min = 0, max = length(protein_cols), style = 3)
# ── 2. 批量分析（基于你的lapply结构）──
cox_results_list <- lapply(seq_along(protein_cols), function(i) {
  protein <- protein_cols[i]
  setTxtProgressBar(pb, i)
  # 动态构建公式（避免硬编码）
  fml <- as.formula(paste0(
    "Surv(KneeOA_followup, KneeOA_all == 1) ~ `", protein, "` + ",
    paste(covariates, collapse = " + ")
  ))
  # 安全拟合：失败返回NA行
  fit <- tryCatch(coxph(fml, data = analysis_data), error = function(e) NULL)
  if (is.null(fit)) {
    return(tibble(Protein = protein, HR = NA_real_, HR_lower = NA_real_, HR_upper = NA_real_, p_value = NA_real_))
  }
  # 提取结果（保持你原来的方式）
  cox_summary <- summary(fit)
  tibble(
    Protein = protein,
    HR = cox_summary$coefficients[1, "exp(coef)"],
    HR_lower = exp(cox_summary$conf.int[1, 1]),
    HR_upper = exp(cox_summary$conf.int[1, 2]),
    p_value = cox_summary$coefficients[1, "Pr(>|z|)"]
  )
})
close(pb)
cat("分析完成！\n")
# ── 3. 合并结果 ──
cox_results_df <- bind_rows(cox_results_list)
# ── 4. 多重检验校正 ──
cox_results_df <- cox_results_df %>%
  filter(!is.na(p_value)) %>%
  mutate(
    p_fdr  = p.adjust(p_value, method = "fdr"),
    p_bonf = pmin(p_value * n(), 1)
  ) %>%
  arrange(p_value)
print(cox_results_df)
# ── 5. 导出结果 ──
write.xlsx(
  cox_results_df,"/Users/macbookair2025/desktop/数据/R_data/AllKneeOA代谢cox结果.xlsx")

covariates <- c("Age", "CHD", "DM", "HBP", "Depression", "TDI", "Center",
                "Smoking", "Alcohol", "BMI", "Sex", "Qualification", "Ethnicity")

# 一次性筛选数据（避免循环内重复操作）
analysis_data <- data_Mpro_1 %>% select(all_of(covariates), HipOA_followup, HipOA_all, 39:289)

# 提取所有蛋白列名（2911个）
protein_cols <- names(analysis_data)[(length(covariates) + 3):ncol(analysis_data)]
# ── 1. 创建进度条 ──
cat("开始批量Cox回归分析...\n")
pb <- txtProgressBar(min = 0, max = length(protein_cols), style = 3)
# ── 2. 批量分析（基于你的lapply结构）──
cox_results_list <- lapply(seq_along(protein_cols), function(i) {
  protein <- protein_cols[i]
  setTxtProgressBar(pb, i)
  # 动态构建公式（避免硬编码）
  fml <- as.formula(paste0(
    "Surv(HipOA_followup, HipOA_all == 1) ~ `", protein, "` + ",
    paste(covariates, collapse = " + ")
  ))
  # 安全拟合：失败返回NA行
  fit <- tryCatch(coxph(fml, data = analysis_data), error = function(e) NULL)
  if (is.null(fit)) {
    return(tibble(Protein = protein, HR = NA_real_, HR_lower = NA_real_, HR_upper = NA_real_, p_value = NA_real_))
  }
  # 提取结果（保持你原来的方式）
  cox_summary <- summary(fit)
  tibble(
    Protein = protein,
    HR = cox_summary$coefficients[1, "exp(coef)"],
    HR_lower = exp(cox_summary$conf.int[1, 1]),
    HR_upper = exp(cox_summary$conf.int[1, 2]),
    p_value = cox_summary$coefficients[1, "Pr(>|z|)"]
  )
})
close(pb)
cat("分析完成！\n")
# ── 3. 合并结果 ──
cox_results_df <- bind_rows(cox_results_list)
# ── 4. 多重检验校正 ──
cox_results_df <- cox_results_df %>%
  filter(!is.na(p_value)) %>%
  mutate(
    p_fdr  = p.adjust(p_value, method = "fdr"),
    p_bonf = pmin(p_value * n(), 1)
  ) %>%
  arrange(p_value)
print(cox_results_df)
# ── 5. 导出结果 ──
write.xlsx(
  cox_results_df,
  "/Users/macbookair2025/desktop/数据/R_data/AllHipOA代谢cox结果.xlsx")

# ── 0. 准备数据 ──
covariates <- c("Age", "CHD", "DM", "HBP", "Depression", "TDI", "Center",
                "Smoking", "Alcohol", "BMI", "Sex", "Qualification", "Ethnicity")

# 一次性筛选数据（避免循环内重复操作）
analysis_data <- data_Mpro_1 %>% select(all_of(covariates), HandOA_followup, HandOA_all, 39:289)

# 提取所有蛋白列名（2911个）
protein_cols <- names(analysis_data)[(length(covariates) + 3):ncol(analysis_data)]
# ── 1. 创建进度条 ──
cat("开始批量Cox回归分析...\n")
pb <- txtProgressBar(min = 0, max = length(protein_cols), style = 3)
# ── 2. 批量分析（基于你的lapply结构）──
cox_results_list <- lapply(seq_along(protein_cols), function(i) {
  protein <- protein_cols[i]
  setTxtProgressBar(pb, i)
  # 动态构建公式（避免硬编码）
  fml <- as.formula(paste0(
    "Surv(HandOA_followup, HandOA_all == 1) ~ `", protein, "` + ",
    paste(covariates, collapse = " + ")
  ))
  # 安全拟合：失败返回NA行
  fit <- tryCatch(coxph(fml, data = analysis_data), error = function(e) NULL)
  if (is.null(fit)) {
    return(tibble(Protein = protein, HR = NA_real_, HR_lower = NA_real_, HR_upper = NA_real_, p_value = NA_real_))
  }
  # 提取结果（保持你原来的方式）
  cox_summary <- summary(fit)
  tibble(
    Protein = protein,
    HR = cox_summary$coefficients[1, "exp(coef)"],
    HR_lower = exp(cox_summary$conf.int[1, 1]),
    HR_upper = exp(cox_summary$conf.int[1, 2]),
    p_value = cox_summary$coefficients[1, "Pr(>|z|)"]
  )
})
close(pb)
cat("分析完成！\n")
# ── 3. 合并结果 ──
cox_results_df <- bind_rows(cox_results_list)
# ── 4. 多重检验校正 ──
cox_results_df <- cox_results_df %>%
  filter(!is.na(p_value)) %>%
  mutate(
    p_fdr  = p.adjust(p_value, method = "fdr"),
    p_bonf = pmin(p_value * n(), 1)
  ) %>%
  arrange(p_value)
print(cox_results_df)
# ── 5. 导出结果 ──
write.xlsx(
  cox_results_df,
  "/Users/macbookair2025/desktop/数据/R_data/AllHandOA代谢cox结果.xlsx")
data_M <- data_Mpro
#"dozing"----------
data_M <- data_M %>%
  filter(dozing != "Do not know" & dozing != "Prefer not to answer")
data_M <- data_M %>% 
  mutate(
    dozing = case_when(
      dozing %in% c("All of the time", "Often") ~ "Often/All",
      TRUE                                      ~ dozing),
    dozing = factor(dozing,
                    levels = c("Never/rarely", "Sometimes", "Often/All")))
#-----------------
table(data_M$dozing, useNA = "ifany")
data_M_1 <- data_M
#分级0-1和5--------------------------------
data_M_1 <- data_M_1 %>% 
  mutate(
    Hope = case_when(
      dozing == "Often/All"~ "1",
      dozing == "Sometimes"~ "1",
      dozing == "Never/rarely"~ "0",
      TRUE       ~  NA_character_
    )) 
table(data_M_1$Hope, useNA = "ifany")
data_M_1 <- data_M_1 %>% 
  drop_na(Hope)
# 倾向得分匹配-----------
data_M_1$Hope <- as.numeric(as.character(data_M_1$Hope))
# 计算倾向性得分
ps_model <- glm(Hope ~ Age + TDI + Smoking + Alcohol + BMI + Sex + Qualification + Ethnicity + Center + HBP +DM+ CHD, 
                data = data_M_1, family = binomial)
# 查看倾向性得分
data_M_1$ps <- predict(ps_model, type = "response")
# 进行 1:2 匹配
match_out <- matchit(Hope ~ Age + TDI + Smoking + Alcohol + BMI + Sex + Qualification + Ethnicity + Center+ HBP +DM+ CHD, 
                     data = data_M_1, method = "nearest", ratio = 2)
# 查看匹配结果
matched_data <- match.data(match_out)
# 查看匹配后的样本数量
table(matched_data$Hope)
#--------------------
# 第一步
protein_cols <- names(data_M_1)[39:289]
m <- length(protein_cols)
P_results <- lapply(protein_cols, function(protein) {
  # 提取蛋白质数据
  protein_data <- matched_data %>% dplyr::select(Hope, all_of(protein))
  group1 <- protein_data %>% filter(Hope == 1) %>% pull(all_of(protein))
  group0 <- protein_data %>% filter(Hope == 0) %>% pull(all_of(protein))
  # 忽略含有 NA 的样本
  group1 <- na.omit(group1)
  group0 <- na.omit(group0)
  if (length(group1) < 2 || length(group0) < 2) {
    return(NULL)  # 如果某组样本量小于 2，返回 NULL
  }
  wilcox_test_result <- wilcox.test(group1, group0)
  # 计算中位数
  group1_median <- median(group1)
  group0_median <- median(group0)
  # 判断上调或下调
  regulation <- ifelse(group1_median > group0_median, "Upregulated", "Downregulated")
  # 提取结果
  tibble(
    Protein = protein,
    wilcox_stat = wilcox_test_result$statistic,
    p_value = wilcox_test_result$p.value,
    group1_median = group1_median,
    group0_median = group0_median,
    regulation = regulation
  )
})
P_results_df <- bind_rows(P_results)
P_results_df <- P_results_df %>%
  mutate(
    p_bonf = pmin(p_value * m, 1),        # Bonferroni 校正
    p_fdr  = p.adjust(p_value, method = "fdr")  # FDR 校正（BH法）
  )
print(P_results_df)
#--------------------
#打瞌睡-代谢 14784/7392
write_xlsx(P_results_df, "/Users/macbookair2025/desktop/数据/R_data/代谢组/MResult_嗜睡.xlsx")



data_M <- data_Mpro
#"Sleeptime_1"-------------
data_M <- data_M %>%
  filter(Sleeptime != "Do not know" & Sleeptime != "Prefer not to answer" & Sleeptime != "")
data_M <- data_M %>% 
  mutate(
    Sleeptime_num = as.numeric(as.character(Sleeptime)),   # 先真正变成数值
    Sleeptime_1 = case_when(
      is.na(Sleeptime_num)                ~ NA_character_,
      Sleeptime_num >= 7 & Sleeptime_num <= 9 ~ "Normal",
      Sleeptime_num >  9                  ~ "Normal",
      Sleeptime_num <  7                  ~ "Short"
    ),
    Sleeptime_1 = factor(Sleeptime_1,
                         levels = c("Normal", "Short"))
  )
#---------------
table(data_M$Sleeptime_1, useNA = "ifany")

data_M_1 <- data_M
#分级0-1和5--------------------------------
data_M_1 <- data_M_1 %>% 
  mutate(
    Hope = case_when(
      Sleeptime_1 == "Short"~ "1",
      Sleeptime_1 == "Normal"~ "0",
      TRUE       ~  NA_character_
    )) 
table(data_M_1$Hope, useNA = "ifany")
data_M_1 <- data_M_1 %>% 
  drop_na(Hope)
# 倾向得分匹配-----------
data_M_1$Hope <- as.numeric(as.character(data_M_1$Hope))
# 计算倾向性得分
ps_model <- glm(Hope ~ Age + TDI + Smoking + Alcohol + BMI + Sex + Qualification + Ethnicity + Center+ HBP +DM+ CHD, 
                data = data_M_1, family = binomial)
# 查看倾向性得分
data_M_1$ps <- predict(ps_model, type = "response")
# 进行 1:2 匹配
match_out <- matchit(Hope ~ Age + TDI + Smoking + Alcohol + BMI + Sex + Qualification + Ethnicity + Center+ HBP +DM+ CHD, 
                     data = data_M_1, method = "nearest", ratio = 2)
# 查看匹配结果
matched_data <- match.data(match_out)
# 查看匹配后的样本数量
table(matched_data$Hope)
#--------------------
# 第一步
protein_cols <- names(data_M_1)[39:289]
m <- length(protein_cols)
P_results <- lapply(protein_cols, function(protein) {
  # 提取蛋白质数据
  protein_data <- matched_data %>% dplyr::select(Hope, all_of(protein))
  group1 <- protein_data %>% filter(Hope == 1) %>% pull(all_of(protein))
  group0 <- protein_data %>% filter(Hope == 0) %>% pull(all_of(protein))
  # 忽略含有 NA 的样本
  group1 <- na.omit(group1)
  group0 <- na.omit(group0)
  if (length(group1) < 2 || length(group0) < 2) {
    return(NULL)  # 如果某组样本量小于 2，返回 NULL
  }
  wilcox_test_result <- wilcox.test(group1, group0)
  # 计算中位数
  group1_median <- median(group1)
  group0_median <- median(group0)
  # 判断上调或下调
  regulation <- ifelse(group1_median > group0_median, "Upregulated", "Downregulated")
  # 提取结果
  tibble(
    Protein = protein,
    wilcox_stat = wilcox_test_result$statistic,
    p_value = wilcox_test_result$p.value,
    group1_median = group1_median,
    group0_median = group0_median,
    regulation = regulation
  )
})
# 将结果转换为数据框
P_results_df <- bind_rows(P_results)
P_results_df <- P_results_df %>%
  mutate(
    p_bonf = pmin(p_value * m, 1),        # Bonferroni 校正
    p_fdr  = p.adjust(p_value, method = "fdr")  # FDR 校正（BH法）
  )
print(P_results_df)
#--------------------
#打瞌睡-代谢 14784/7392
write_xlsx(P_results_df, "/Users/macbookair2025/desktop/数据/R_data/代谢组/MResult_短睡all.xlsx")



data_M <- data_Mpro
#GetupMorning------------
data_M <- data_M %>%
  filter(GetupMorning != "Do not know" & GetupMorning != "Prefer not to answer" & GetupMorning != "")
data_M <- data_M %>% 
  mutate(
    GetupMorning = case_when(
      GetupMorning %in% c("Very easy", "Fairly easy") ~ "Easy",
      TRUE                                      ~ GetupMorning),
    GetupMorning = factor(GetupMorning,
                          levels = c("Easy", "Not very easy", "Not at all easy")))
#---------------
table(data_M$GetupMorning, useNA = "ifany")

data_M_1 <- data_M
#分级0-1和5--------------------------------
data_M_1 <- data_M_1 %>% 
  mutate(
    Hope = case_when(
      GetupMorning == "Not at all easy"~ "1",
      GetupMorning == "Easy"~ "0",
      TRUE       ~  NA_character_
    )) 
table(data_M_1$Hope, useNA = "ifany")
data_M_1 <- data_M_1 %>% 
  drop_na(Hope)
# 倾向得分匹配-----------
data_M_1$Hope <- as.numeric(as.character(data_M_1$Hope))
# 计算倾向性得分
ps_model <- glm(Hope ~ Age + TDI + Smoking + Alcohol + BMI + Sex + Qualification + Ethnicity + Center+ HBP +DM+ CHD, 
                data = data_M_1, family = binomial)
# 查看倾向性得分
data_M_1$ps <- predict(ps_model, type = "response")
# 进行 1:2 匹配
match_out <- matchit(Hope ~ Age + TDI + Smoking + Alcohol + BMI + Sex + Qualification + Ethnicity + Center+ HBP +DM+ CHD, 
                     data = data_M_1, method = "nearest", ratio = 2)
# 查看匹配结果
matched_data <- match.data(match_out)
# 查看匹配后的样本数量
table(matched_data$Hope)
#--------------------
# 第一步
protein_cols <- names(data_M_1)[39:289]
m <- length(protein_cols)
P_results <- lapply(protein_cols, function(protein) {
  # 提取蛋白质数据
  protein_data <- matched_data %>% dplyr::select(Hope, all_of(protein))
  group1 <- protein_data %>% filter(Hope == 1) %>% pull(all_of(protein))
  group0 <- protein_data %>% filter(Hope == 0) %>% pull(all_of(protein))
  # 忽略含有 NA 的样本
  group1 <- na.omit(group1)
  group0 <- na.omit(group0)
  if (length(group1) < 2 || length(group0) < 2) {
    return(NULL)  # 如果某组样本量小于 2，返回 NULL
  }
  wilcox_test_result <- wilcox.test(group1, group0)
  # 计算中位数
  group1_median <- median(group1)
  group0_median <- median(group0)
  # 判断上调或下调
  regulation <- ifelse(group1_median > group0_median, "Upregulated", "Downregulated")
  # 提取结果
  tibble(
    Protein = protein,
    wilcox_stat = wilcox_test_result$statistic,
    p_value = wilcox_test_result$p.value,
    group1_median = group1_median,
    group0_median = group0_median,
    regulation = regulation
  )
})
# 将结果转换为数据框
P_results_df <- bind_rows(P_results)
P_results_df <- P_results_df %>%
  mutate(
    p_bonf = pmin(p_value * m, 1),        # Bonferroni 校正
    p_fdr  = p.adjust(p_value, method = "fdr")  # FDR 校正（BH法）
  )
print(P_results_df)
#--------------------
#打瞌睡-代谢 14784/7392
write_xlsx(P_results_df, "/Users/macbookair2025/desktop/数据/R_data/代谢组/MResult_起床困难.xlsx")


data_M <- data_Mpro
#"Nap"-----
data_M <- data_M %>%
  filter(Nap != "Do not know" & Nap != "Prefer not to answer")
#-------------
table(data_M$Nap, useNA = "ifany")

data_M_1 <- data_M
#分级0-1和5--------------------------------
data_M_1 <- data_M_1 %>% 
  mutate(
    Hope = case_when(
      Nap == "Usually"~ "1",
      Nap == "Never/rarely"~ "0",
      TRUE       ~  NA_character_
    )) 
table(data_M_1$Hope, useNA = "ifany")
data_M_1 <- data_M_1 %>% 
  drop_na(Hope)
# 倾向得分匹配-----------
data_M_1$Hope <- as.numeric(as.character(data_M_1$Hope))
# 计算倾向性得分
ps_model <- glm(Hope ~ Age + TDI + Smoking + Alcohol + BMI + Sex + Qualification + Ethnicity + Center+ HBP +DM+ CHD, 
                data = data_M_1, family = binomial)
# 查看倾向性得分
data_M_1$ps <- predict(ps_model, type = "response")
# 进行 1:2 匹配
match_out <- matchit(Hope ~ Age + TDI + Smoking + Alcohol + BMI + Sex + Qualification + Ethnicity + Center+ HBP +DM+ CHD, 
                     data = data_M_1, method = "nearest", ratio = 2)
# 查看匹配结果
matched_data <- match.data(match_out)
# 查看匹配后的样本数量
table(matched_data$Hope)
#--------------------
# 第一步
protein_cols <- names(data_M_1)[39:289]
m <- length(protein_cols)
P_results <- lapply(protein_cols, function(protein) {
  # 提取蛋白质数据
  protein_data <- matched_data %>% dplyr::select(Hope, all_of(protein))
  group1 <- protein_data %>% filter(Hope == 1) %>% pull(all_of(protein))
  group0 <- protein_data %>% filter(Hope == 0) %>% pull(all_of(protein))
  # 忽略含有 NA 的样本
  group1 <- na.omit(group1)
  group0 <- na.omit(group0)
  if (length(group1) < 2 || length(group0) < 2) {
    return(NULL)  # 如果某组样本量小于 2，返回 NULL
  }
  wilcox_test_result <- wilcox.test(group1, group0)
  # 计算中位数
  group1_median <- median(group1)
  group0_median <- median(group0)
  # 判断上调或下调
  regulation <- ifelse(group1_median > group0_median, "Upregulated", "Downregulated")
  # 提取结果
  tibble(
    Protein = protein,
    wilcox_stat = wilcox_test_result$statistic,
    p_value = wilcox_test_result$p.value,
    group1_median = group1_median,
    group0_median = group0_median,
    regulation = regulation
  )
})
# 将结果转换为数据框
P_results_df <- bind_rows(P_results)
P_results_df <- P_results_df %>%
  mutate(
    p_bonf = pmin(p_value * m, 1),        # Bonferroni 校正
    p_fdr  = p.adjust(p_value, method = "fdr")  # FDR 校正（BH法）
  )
print(P_results_df)
#--------------------
#打瞌睡-代谢 14784/7392
write_xlsx(P_results_df, "/Users/macbookair2025/desktop/数据/R_data/代谢组/MResult_小睡.xlsx")



data_M <- data_Mpro
colnames(data_M)[c(10)] <- "Chronotype"
#"Chronotype"-------------
data_M <- data_M %>%
  filter(Chronotype != "Do not know" & Chronotype != "Prefer not to answer" & Chronotype != "")
#---------------
table(data_M$Chronotype, useNA = "ifany")

data_M_1 <- data_M
#分级0-1和5--------------------------------
data_M_1 <- data_M_1 %>% 
  mutate(
    Hope = case_when(
      Chronotype == "Definitely a 'morning' person"~ "1",
      Chronotype == "More a 'morning' than 'evening' person"~ "0",
      Chronotype == "More an 'evening' than a 'morning' person"~ "0",
      TRUE       ~  NA_character_
    )) 
table(data_M_1$Hope, useNA = "ifany")
data_M_1 <- data_M_1 %>% 
  drop_na(Hope)
# 倾向得分匹配-----------
covars_P2 <- c("Age", "TDI", "Smoking", "Alcohol", "BMI", "Sex", "Qualification", "Ethnicity", "Center")
data_M_1$Hope <- as.numeric(as.character(data_M_1$Hope))
# 计算倾向性得分
ps_model <- glm(Hope ~ Age + TDI + Smoking + Alcohol + BMI + Sex + Qualification + Ethnicity + Center+ HBP +DM+ CHD, 
                data = data_M_1, family = binomial)
# 查看倾向性得分
data_M_1$ps <- predict(ps_model, type = "response")
# 进行 1:2 匹配
match_out <- matchit(Hope ~ Age + TDI + Smoking + Alcohol + BMI + Sex + Qualification + Ethnicity + Center+ HBP +DM+ CHD, 
                     data = data_M_1, method = "nearest", ratio = 2)
# 查看匹配结果
matched_data <- match.data(match_out)
# 查看匹配后的样本数量
table(matched_data$Hope)
#--------------------
# 第一步
protein_cols <- names(data_M_1)[39:289]
m <- length(protein_cols)
P_results <- lapply(protein_cols, function(protein) {
  # 提取蛋白质数据
  protein_data <- matched_data %>% dplyr::select(Hope, all_of(protein))
  group1 <- protein_data %>% filter(Hope == 1) %>% pull(all_of(protein))
  group0 <- protein_data %>% filter(Hope == 0) %>% pull(all_of(protein))
  # 忽略含有 NA 的样本
  group1 <- na.omit(group1)
  group0 <- na.omit(group0)
  if (length(group1) < 2 || length(group0) < 2) {
    return(NULL)  # 如果某组样本量小于 2，返回 NULL
  }
  wilcox_test_result <- wilcox.test(group1, group0)
  # 计算中位数
  group1_median <- median(group1)
  group0_median <- median(group0)
  # 判断上调或下调
  regulation <- ifelse(group1_median > group0_median, "Upregulated", "Downregulated")
  # 提取结果
  tibble(
    Protein = protein,
    wilcox_stat = wilcox_test_result$statistic,
    p_value = wilcox_test_result$p.value,
    group1_median = group1_median,
    group0_median = group0_median,
    regulation = regulation
  )
})
# 将结果转换为数据框
P_results_df <- bind_rows(P_results)
P_results_df <- P_results_df %>%
  mutate(
    p_bonf = pmin(p_value * m, 1),        # Bonferroni 校正
    p_fdr  = p.adjust(p_value, method = "fdr")  # FDR 校正（BH法）
  )
print(P_results_df)
#--------------------
#打瞌睡-代谢 14784/7392
write_xlsx(P_results_df, "/Users/macbookair2025/desktop/数据/R_data/代谢组/MResult_晨型.xlsx")


data_M <- data_Mpro
colnames(data_M)[c(10)] <- "Chronotype"
#"Chronotype"-------------
data_M <- data_M %>%
  filter(Chronotype != "Do not know" & Chronotype != "Prefer not to answer" & Chronotype != "")
#---------------
table(data_M$Chronotype, useNA = "ifany")

data_M_1 <- data_M
#分级0-1和5--------------------------------
data_M_1 <- data_M_1 %>% 
  mutate(
    Hope = case_when(
      Chronotype == "Definitely an 'evening' person"~ "1",
      Chronotype == "More a 'morning' than 'evening' person"~ "0",
      Chronotype == "More an 'evening' than a 'morning' person"~ "0",
      TRUE       ~  NA_character_
    )) 
table(data_M_1$Hope, useNA = "ifany")
data_M_1 <- data_M_1 %>% 
  drop_na(Hope)
# 倾向得分匹配-----------
covars_P2 <- c("Age", "TDI", "Smoking", "Alcohol", "BMI", "Sex", "Qualification", "Ethnicity", "Center")
data_M_1$Hope <- as.numeric(as.character(data_M_1$Hope))
# 计算倾向性得分
ps_model <- glm(Hope ~ Age + TDI + Smoking + Alcohol + BMI + Sex + Qualification + Ethnicity + Center+ HBP +DM+ CHD, 
                data = data_M_1, family = binomial)
# 查看倾向性得分
data_M_1$ps <- predict(ps_model, type = "response")
# 进行 1:2 匹配
match_out <- matchit(Hope ~ Age + TDI + Smoking + Alcohol + BMI + Sex + Qualification + Ethnicity + Center+ HBP +DM+ CHD, 
                     data = data_M_1, method = "nearest", ratio = 2)
# 查看匹配结果
matched_data <- match.data(match_out)
# 查看匹配后的样本数量
table(matched_data$Hope)
#--------------------
# 第一步
protein_cols <- names(data_M_1)[39:289]
m <- length(protein_cols)
P_results <- lapply(protein_cols, function(protein) {
  # 提取蛋白质数据
  protein_data <- matched_data %>% dplyr::select(Hope, all_of(protein))
  group1 <- protein_data %>% filter(Hope == 1) %>% pull(all_of(protein))
  group0 <- protein_data %>% filter(Hope == 0) %>% pull(all_of(protein))
  # 忽略含有 NA 的样本
  group1 <- na.omit(group1)
  group0 <- na.omit(group0)
  if (length(group1) < 2 || length(group0) < 2) {
    return(NULL)  # 如果某组样本量小于 2，返回 NULL
  }
  wilcox_test_result <- wilcox.test(group1, group0)
  # 计算中位数
  group1_median <- median(group1)
  group0_median <- median(group0)
  # 判断上调或下调
  regulation <- ifelse(group1_median > group0_median, "Upregulated", "Downregulated")
  # 提取结果
  tibble(
    Protein = protein,
    wilcox_stat = wilcox_test_result$statistic,
    p_value = wilcox_test_result$p.value,
    group1_median = group1_median,
    group0_median = group0_median,
    regulation = regulation
  )
})
# 将结果转换为数据框
P_results_df <- bind_rows(P_results)
P_results_df <- P_results_df %>%
  mutate(
    p_bonf = pmin(p_value * m, 1),        # Bonferroni 校正
    p_fdr  = p.adjust(p_value, method = "fdr")  # FDR 校正（BH法）
  )
print(P_results_df)
#--------------------
#打瞌睡-代谢 14784/7392
write_xlsx(P_results_df, "/Users/macbookair2025/desktop/数据/R_data/代谢组/MResult_夜型.xlsx")


data_M <- data_Mpro
#"Snoring"-------------
data_M <- data_M %>%
  filter(Snoring != "Do not know" & Snoring != "Prefer not to answer")
#---------------
table(data_M$Snoring, useNA = "ifany")

data_M_1 <- data_M
#分级0-1和5--------------------------------
data_M_1 <- data_M_1 %>% 
  mutate(
    Hope = case_when(
      Snoring == "Yes"~ "1",
      Snoring == "No"~ "0",
      TRUE       ~  NA_character_
    )) 
table(data_M_1$Hope, useNA = "ifany")
data_M_1 <- data_M_1 %>% 
  drop_na(Hope)
# 倾向得分匹配-----------
data_M_1$Hope <- as.numeric(as.character(data_M_1$Hope))
# 计算倾向性得分
ps_model <- glm(Hope ~ Age + TDI + Smoking + Alcohol + BMI + Sex + Qualification + Ethnicity + Center+ HBP +DM+ CHD, 
                data = data_M_1, family = binomial)
# 查看倾向性得分
data_M_1$ps <- predict(ps_model, type = "response")
# 进行 1:1 匹配
match_out <- matchit(Hope ~ Age + TDI + Smoking + Alcohol + BMI + Sex + Qualification + Ethnicity + Center+ HBP +DM+ CHD, 
                     data = data_M_1, method = "nearest", ratio = 1)
# 查看匹配结果
matched_data <- match.data(match_out)
# 查看匹配后的样本数量
table(matched_data$Hope)
#--------------------
# 第一步
protein_cols <- names(data_M_1)[39:289]
m <- length(protein_cols)
P_results <- lapply(protein_cols, function(protein) {
  # 提取蛋白质数据
  protein_data <- matched_data %>% dplyr::select(Hope, all_of(protein))
  group1 <- protein_data %>% filter(Hope == 1) %>% pull(all_of(protein))
  group0 <- protein_data %>% filter(Hope == 0) %>% pull(all_of(protein))
  # 忽略含有 NA 的样本
  group1 <- na.omit(group1)
  group0 <- na.omit(group0)
  if (length(group1) < 2 || length(group0) < 2) {
    return(NULL)  # 如果某组样本量小于 2，返回 NULL
  }
  wilcox_test_result <- wilcox.test(group1, group0)
  # 计算中位数
  group1_median <- median(group1)
  group0_median <- median(group0)
  # 判断上调或下调
  regulation <- ifelse(group1_median > group0_median, "Upregulated", "Downregulated")
  # 提取结果
  tibble(
    Protein = protein,
    wilcox_stat = wilcox_test_result$statistic,
    p_value = wilcox_test_result$p.value,
    group1_median = group1_median,
    group0_median = group0_median,
    regulation = regulation
  )
})
# 将结果转换为数据框
P_results_df <- bind_rows(P_results)
P_results_df <- P_results_df %>%
  mutate(
    p_bonf = pmin(p_value * m, 1),        # Bonferroni 校正
    p_fdr  = p.adjust(p_value, method = "fdr")  # FDR 校正（BH法）
  )
print(P_results_df)
#--------------------
#打瞌睡-代谢 14784/7392
write_xlsx(P_results_df, "/Users/macbookair2025/desktop/数据/R_data/代谢组/MResult_打鼾.xlsx")


data_M <- data_Mpro
data_M <- data_M %>%
  filter(Sleeplessness != "Do not know" & Sleeplessness != "Prefer not to answer")
data_M_1 <- data_M
#分级0-1和5--------------------------------
data_M_1 <- data_M_1 %>% 
  mutate(
    Hope = case_when(
      Sleeplessness == "Usually"~ "1",
      Sleeplessness == "Sometimes"~ "0",
      Sleeplessness == "Never/rarely"~ "0",
      TRUE       ~  NA_character_
    )) 
table(data_M_1$Hope, useNA = "ifany")
data_M_1 <- data_M_1[!is.na(data_M_1$Hope), ]

# 倾向得分匹配-----------
data_M_1$Hope <- as.numeric(as.character(data_M_1$Hope))
# 计算倾向性得分
ps_model <- glm(Hope ~ Age + TDI + Smoking + Alcohol + BMI + Sex + Qualification + Ethnicity + Center+ HBP +DM+ CHD, 
                data = data_M_1, family = binomial)
# 查看倾向性得分
data_M_1$ps <- predict(ps_model, type = "response")
# 进行 1:2 匹配
match_out <- matchit(Hope ~ Age + TDI + Smoking + Alcohol + BMI + Sex + Qualification + Ethnicity + Center+ HBP +DM+ CHD, 
                     data = data_M_1, method = "nearest", ratio = 2)
# 查看匹配结果
matched_data <- match.data(match_out)
# 查看匹配后的样本数量
table(matched_data$Hope)
#--------------------
# 第一步
protein_cols <- names(data_M_1)[39:289]
m <- length(protein_cols)
P_results <- lapply(protein_cols, function(protein) {
  # 提取蛋白质数据
  protein_data <- matched_data %>% dplyr::select(Hope, all_of(protein))
  group1 <- protein_data %>% filter(Hope == 1) %>% pull(all_of(protein))
  group0 <- protein_data %>% filter(Hope == 0) %>% pull(all_of(protein))
  # 忽略含有 NA 的样本
  group1 <- na.omit(group1)
  group0 <- na.omit(group0)
  if (length(group1) < 2 || length(group0) < 2) {
    return(NULL)  # 如果某组样本量小于 2，返回 NULL
  }
  wilcox_test_result <- wilcox.test(group1, group0)
  # 计算中位数
  group1_median <- median(group1)
  group0_median <- median(group0)
  # 判断上调或下调
  regulation <- ifelse(group1_median > group0_median, "Upregulated", "Downregulated")
  # 提取结果
  tibble(
    Protein = protein,
    wilcox_stat = wilcox_test_result$statistic,
    p_value = wilcox_test_result$p.value,
    group1_median = group1_median,
    group0_median = group0_median,
    regulation = regulation
  )
})
# 将结果转换为数据框
P_results_df <- bind_rows(P_results)
P_results_df <- P_results_df %>%
  mutate(
    p_bonf = pmin(p_value * m, 1),        # Bonferroni 校正
    p_fdr  = p.adjust(p_value, method = "fdr")  # FDR 校正（BH法）
  )
print(P_results_df)
#--------------------
#打瞌睡-代谢 14784/7392
write_xlsx(P_results_df, "/Users/macbookair2025/desktop/数据/R_data/代谢组/MResult_失眠.xlsx")


data_M <- data_Mpro
table(data_M$SA, useNA = "ifany")
#  0     1 
# 267417   1224 

# 只保留需要的变量，减少内存
covars_P <- c("SA", "Age", "CHD", "DM", "HBP", "Depression", "TDI","MET_level",
              "Center", "Smoking", "Alcohol", "BMI", "Sex","Qualification", "Ethnicity")

ovars_P2 <- c("SA", "Age", "TDI", "Smoking", "Alcohol", "BMI", "Sex", "Qualification", "Ethnicity", "Center","HBP","DM","CHD")

# 取出蛋白列（39:289）和协变量
protein_cols <- names(data_M)[39:286]

# 选择所需的列
reg_df <- data_M %>% dplyr::select(all_of(covars_P2), all_of(protein_cols))

# SA人群的差异蛋白
m <- length(protein_cols)
P_results <- map_dfr(protein_cols, function(protein) {
  # 去掉该行任何 NA
  tmp <- reg_df %>% drop_na(all_of(c(protein, covars_P2)))
  if (nrow(tmp) < 2) return(NULL)
  
  fit <- lm(as.formula(paste(protein, "~ SA +", paste(covars_P2[-1], collapse = " + "))), data = tmp)
  tidy_fit <- tidy(fit) %>% filter(term == "SA")
  
  tibble(
    Protein = protein,
    beta = tidy_fit$estimate,
    p_raw = tidy_fit$p.value
  )
})

# 将结果转换为数据框
P_results_df <- bind_rows(P_results)

# Bonferroni 校正
P_results_df <- P_results_df %>% mutate(p_bonf = pmin(p_raw * m, 1)) %>%
  filter(p_bonf < 0.05)

print(P_results_df)
