table(data_Pro$Sex, useNA = "ifany")
table(data_Pro$Age, useNA = "ifany")
table(data_P$BMI_level, useNA = "ifany")
table(data_Pro$Ethnicity_2, useNA = "ifany")
table(data_P $Qualification, useNA = "ifany")
table(data_Pro$Smoking, useNA = "ifany")
table(data_P $Alcohol, useNA = "ifany")
table(data_Pro$TDI, useNA = "ifany")
table(data_Pro$Center, useNA = "ifany")
table(data_Pro$HBP, useNA = "ifany")
table(data_Pro$DM, useNA = "ifany")
table(data_Pro$Depression, useNA = "ifany")
table(data_Pro$Sleeplessness, useNA = "ifany")
# 创建二分类种族变量
data_Pro$Ethnicity_2 <- ifelse(data_Pro$Ethnicity == "White", "White", "Non-white")
table(data_Pro$DM, useNA = "ifany")
table(data_Pro$Ethnicity_2, data_Pro$KneeOA_all)

covariates <- c("Age", "CHD", "DM", "HBP", "TDI","Smoking", "Alcohol",
                "BMI_level", "Sex", "Qualification", "Ethnicity_2","Depression")

data_Pro <- data_Pro %>%
  mutate( AllOA = ifelse(KneeOA_all == 1 | HipOA_all == 1 | HandOA_all == 1, 1, 0),
    # 随访时间：发病者取最早发病时间，未发病取最长随访时间
    AllOA_followup = ifelse(AllOA == 1,
      pmin(KneeOA_followup, HipOA_followup, HandOA_followup, na.rm = TRUE),
      pmax(KneeOA_followup, HipOA_followup, HandOA_followup, na.rm = TRUE)) )
table(data_Pro$AllOA, useNA = "ifany")
# 一次性筛选数据（避免循环内重复操作）
analysis_data <- data_Pro %>% dplyr::select(all_of(covariates), AllOA_followup, AllOA, 44:2954)
# 提取所有蛋白列名（2911个）2954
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
    "Surv(AllOA_followup, AllOA == 1) ~ `", protein, "` + ",
    paste(covariates, collapse = " + ")
  ))
  # 安全拟合：失败返回NA行
  fit <- tryCatch(coxph(fml, data = analysis_data), error = function(e) NULL)
  if (is.null(fit)) {
    return(tibble(Protein = protein, HR = NA_real_, HR_lower = NA_real_, HR_upper = NA_real_, p_value = NA_real_))
  }
  # ✅ 改进：手动计算HR和95%CI，不依赖conf.int结构
  beta_coef <- coef(fit)[protein]  # 获取线性系数
  se_coef <- sqrt(diag(vcov(fit)))[protein]  # 获取标准误
  # 计算HR和95%CI（exp(beta ± 1.96*SE)）
  HR_val <- exp(beta_coef)
  HR_lower_val <- exp(beta_coef - 1.96 * se_coef)
  HR_upper_val <- exp(beta_coef + 1.96 * se_coef)
  # 计算p值（更稳健）
  z_stat <- beta_coef / se_coef
  p_val <- 2 * pnorm(-abs(z_stat))
  tibble(
    Protein = protein,
    HR = HR_val,
    HR_lower = HR_lower_val,
    HR_upper = HR_upper_val,
    p_value = p_val
  )
})
close(pb)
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
print(cox_results_df,n=10)
# ── 5. 导出结果 ──
write.xlsx(
  cox_results_df,
  "/Users/macbookair2025/desktop/数据/蛋白组/AllOAcox结果.xlsx")

data_Pro <- data_P_Met
# 一次性筛选数据（避免循环内重复操作）
analysis_data <- data_Pro %>% dplyr::select(all_of(covariates), KneeOA_followup, KneeOA_all, 44:2954)
# 提取所有蛋白列名（2911个）2954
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
  # ✅ 改进：手动计算HR和95%CI，不依赖conf.int结构
  beta_coef <- coef(fit)[protein]  # 获取线性系数
  se_coef <- sqrt(diag(vcov(fit)))[protein]  # 获取标准误
  # 计算HR和95%CI（exp(beta ± 1.96*SE)）
  HR_val <- exp(beta_coef)
  HR_lower_val <- exp(beta_coef - 1.96 * se_coef)
  HR_upper_val <- exp(beta_coef + 1.96 * se_coef)
  # 计算p值（更稳健）
  z_stat <- beta_coef / se_coef
  p_val <- 2 * pnorm(-abs(z_stat))
  tibble(
    Protein = protein,
    HR = HR_val,
    HR_lower = HR_lower_val,
    HR_upper = HR_upper_val,
    p_value = p_val
  )
})
close(pb)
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
print(cox_results_df,n=10)
# ── 5. 导出结果 ──
write.xlsx(
  cox_results_df,
  "/Users/macbookair2025/desktop/数据/蛋白组/AllKneeOAcox结果.xlsx")


analysis_data <- data_Pro %>% dplyr::select(all_of(covariates), HipOA_followup, HipOA_all, 44:2954)
protein_cols <- names(analysis_data)[(length(covariates) + 3):ncol(analysis_data)]
cat("开始批量Cox回归分析...\n")
pb <- txtProgressBar(min = 0, max = length(protein_cols), style = 3)
cox_results_list <- lapply(seq_along(protein_cols), function(i) {
  protein <- protein_cols[i]
  setTxtProgressBar(pb, i)
  fml <- as.formula(paste0(
    "Surv(HipOA_followup, HipOA_all == 1) ~ `", protein, "` + ",
    paste(covariates, collapse = " + ")
  ))
  fit <- tryCatch(coxph(fml, data = analysis_data), error = function(e) NULL)
  if (is.null(fit)) {
    return(tibble(Protein = protein, HR = NA_real_, HR_lower = NA_real_, HR_upper = NA_real_, p_value = NA_real_))
  }
  beta_coef <- coef(fit)[protein]  # 获取线性系数
  se_coef <- sqrt(diag(vcov(fit)))[protein]  # 获取标准误
  HR_val <- exp(beta_coef)
  HR_lower_val <- exp(beta_coef - 1.96 * se_coef)
  HR_upper_val <- exp(beta_coef + 1.96 * se_coef)
  z_stat <- beta_coef / se_coef
  p_val <- 2 * pnorm(-abs(z_stat))
  tibble(
    Protein = protein,
    HR = HR_val,
    HR_lower = HR_lower_val,
    HR_upper = HR_upper_val,
    p_value = p_val
  )
})
close(pb)
cox_results_df <- bind_rows(cox_results_list)
cox_results_df <- cox_results_df %>%
  filter(!is.na(p_value)) %>%
  mutate(
    p_fdr  = p.adjust(p_value, method = "fdr"),
    p_bonf = pmin(p_value * n(), 1)
  ) %>%
  arrange(p_value)
print(cox_results_df,n=10)
write.xlsx(cox_results_df,"/Users/macbookair2025/desktop/数据/蛋白组/AllHipOAcox结果.xlsx")



analysis_data <- data_Pro %>% dplyr::select(all_of(covariates), HandOA_followup, HandOA_all, 44:2954)
protein_cols <- names(analysis_data)[(length(covariates) + 3):ncol(analysis_data)]
cat("开始批量Cox回归分析...\n")
pb <- txtProgressBar(min = 0, max = length(protein_cols), style = 3)
cox_results_list <- lapply(seq_along(protein_cols), function(i) {
  protein <- protein_cols[i]
  setTxtProgressBar(pb, i)
  fml <- as.formula(paste0(
    "Surv(HandOA_followup, HandOA_all == 1) ~ `", protein, "` + ",
    paste(covariates, collapse = " + ")
  ))
  fit <- tryCatch(coxph(fml, data = analysis_data), error = function(e) NULL)
  if (is.null(fit)) {
    return(tibble(Protein = protein, HR = NA_real_, HR_lower = NA_real_, HR_upper = NA_real_, p_value = NA_real_))
  }
  beta_coef <- coef(fit)[protein]  # 获取线性系数
  se_coef <- sqrt(diag(vcov(fit)))[protein]  # 获取标准误
  HR_val <- exp(beta_coef)
  HR_lower_val <- exp(beta_coef - 1.96 * se_coef)
  HR_upper_val <- exp(beta_coef + 1.96 * se_coef)
  z_stat <- beta_coef / se_coef
  p_val <- 2 * pnorm(-abs(z_stat))
  tibble(
    Protein = protein,
    HR = HR_val,
    HR_lower = HR_lower_val,
    HR_upper = HR_upper_val,
    p_value = p_val)})
close(pb)
cox_results_df <- bind_rows(cox_results_list)
cox_results_df <- cox_results_df %>%
  filter(!is.na(p_value)) %>%
  mutate(
    p_fdr  = p.adjust(p_value, method = "fdr"),
    p_bonf = pmin(p_value * n(), 1)
  ) %>%
  arrange(p_value)
print(cox_results_df,n=10)
write.xlsx(
  cox_results_df,
  "/Users/macbookair2025/desktop/数据/蛋白组/AllHandOAcox结果.xlsx")


