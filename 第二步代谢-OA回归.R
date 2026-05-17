# ============================================
# 完整修正版：data.table兼容 + 类型安全
# ============================================
# 替换为你的实际删失时间变量名
# ========== 创建 General OA 变量 ==========

data_Mpro <- data_Mpro %>%
  mutate(
    General_OA = ifelse(KneeOA_all == 1 | HipOA_all == 1 | HandOA_all == 1, 1, 0),
    General_OA_followup = pmin(KneeOA_followup, HipOA_followup, HandOA_followup, na.rm = TRUE)
  )

# 检查结果
table(data_Mpro$General_OA, useNA = "ifany")
summary(data_Mpro$General_OA_followup)
data_Mpro <- data_Mpro %>%
  mutate(
    General_OA_followup = ifelse(General_OA == 0, 
                                 follow_up_time,  # 总随访时间/删失时间
                                 General_OA_followup)
  )
# 确保基础包加载
library(dplyr)

# 检查数据结构
cat("原始数据类型:", class(data_Mpro), "\n")
cat("处理后数据类型:", class(data_Mpro_processed), "\n")

# 统一转换为data.frame（确保不是data.table）
convert_to_df <- function(dt) {
  if ("data.table" %in% class(dt)) {
    cat("检测到data.table，转换为data.frame...\n")
    return(as.data.frame(dt))
  }
  return(dt)
}

data_Mpro <- convert_to_df(data_Mpro)
data_Mpro_processed <- convert_to_df(data_Mpro_processed)
# 修正的验证函数（完全避免data.table语法）
check_processing_safe <- function(df_before, df_after, start_col = 39, end_col = 289) {
  
  # 从列索引获取名称（最可靠方式）
  metab_names <- names(df_after)[start_col:end_col]
  cat(sprintf("验证 %d 个代谢物的处理结果...\n", length(metab_names)))
  
  # 循环计算每个代谢物的统计量（避免使用df[, col]方式）
  results <- lapply(metab_names, function(name) {
    # 获取数值向量并强制转换
    after_vals <- as.numeric(df_after[[name]])
    before_vals <- as.numeric(df_before[[name]])
    
    list(
      Metabolite = name,
      Mean = mean(after_vals, na.rm = TRUE),
      SD = sd(after_vals, na.rm = TRUE),
      NAs_After = sum(is.na(after_vals)),
      NAs_Before = sum(is.na(before_vals)),
      Outlier_rate = {
        med <- median(before_vals, na.rm = TRUE)
        iqr_val <- IQR(before_vals, na.rm = TRUE)
        if (is.na(med) || is.na(iqr_val) || iqr_val == 0) {
          0
        } else {
          outlier_count <- sum(before_vals < med - 4*iqr_val | 
                                 before_vals > med + 4*iqr_val, na.rm = TRUE)
          outlier_count / sum(!is.na(before_vals)) * 100
        }
      }
    )
  })
  
  # 转换为data.frame
  stats <- do.call(rbind, lapply(results, data.frame, stringsAsFactors = FALSE))
  
  # 输出汇总信息
  cat("\n=== 处理效果验证 ===\n")
  cat(sprintf("平均均值：%.4f（理想值：0）\n", mean(stats$Mean, na.rm = TRUE)))
  cat(sprintf("平均标准差：%.4f（理想值：1）\n", mean(stats$SD, na.rm = TRUE)))
  cat(sprintf("平均异常值率：%.2f%%\n", mean(stats$Outlier_rate, na.rm = TRUE)))
  cat(sprintf("新增NA值总数：%d\n", sum(stats$NAs_After) - sum(stats$NAs_Before)))
  
  # 识别问题代谢物
  problem_metabs <- stats[stats$SD < 0.5 | stats$SD > 2 | abs(stats$Mean) > 1, ]
  if (nrow(problem_metabs) > 0) {
    cat(sprintf("\n警告：发现%d个可能处理异常的代谢物\n", nrow(problem_metabs)))
    print(problem_metabs[, c("Metabolite", "Mean", "SD")])
  }
  
  return(stats)
}

# 重新运行验证（使用修复函数）
processing_stats <- check_processing_safe(data_Mpro, data_Mpro_processed)

# ============================================
# 修正的可视化函数（类型安全版）
# ============================================

plot_metabolite_safe <- function(before, after, col_name, sample_n = 1000) {
  # 使用列名安全提取并转换为向量
  before_vals <- as.numeric(before[[col_name]])
  after_vals <- as.numeric(after[[col_name]])
  # 移除NA
  before_vals <- before_vals[!is.na(before_vals)]
  after_vals <- after_vals[!is.na(after_vals)]
  # 检查是否有数据
  if (length(before_vals) == 0 || length(after_vals) == 0) {
    cat(sprintf("错误：'%s'无有效数据\n", col_name))
    return(invisible())}
  # 抽样
  if (length(before_vals) > sample_n) {
    set.seed(123)
    idx <- sample(1:length(before_vals), sample_n)
    before_vals <- before_vals[idx]
    after_vals <- after_vals[idx]}
  par(mfrow = c(1, 2))
  # 绘图前确保是数值向量
  hist(before_vals, 
       main = paste("处理前:", col_name), 
       xlab = "原始值", col = "lightblue", breaks = 30)
  hist(after_vals, 
       main = paste("处理后:", col_name), 
       xlab = "Z-score值", col = "lightgreen", breaks = 30)
  par(mfrow = c(1, 1))
}
# 获取正常代谢物列表
good_metabs <- processing_stats$Metabolite[
  processing_stats$SD > 0.5 & processing_stats$SD < 2
]
cat(sprintf("找到%d个正常代谢物\n", length(good_metabs)))
if (length(good_metabs) > 0) {
  # 可视化第一个正常代谢物
  plot_metabolite_safe(data_Mpro, data_Mpro_processed, good_metabs[1])
  
  # 批量可视化前3个
  for (i in 1:min(3, length(good_metabs))) {
    cat(sprintf("\n可视化: %s\n", good_metabs[i]))
    plot_metabolite_safe(data_Mpro, data_Mpro_processed, good_metabs[i])
  }
} else {
  cat("警告：未找到标准差正常的代谢物，请检查原始数据\n")
}
# 获取要删除的代谢物名称（SD=0的）
bad_metabs <- processing_stats$Metabolite[processing_stats$SD == 0]
# 从数据框中删除这些列（保留所有其他列）
data_Mpro <- data_Mpro_processed[, !names(data_Mpro_processed) %in% bad_metabs]
cat(sprintf("删除了%d个异常代谢物，剩余%d列\n", 
            length(bad_metabs), ncol(data_Mpro)))
cat(sprintf("剩余代谢物数：%d\n", 
            length(setdiff(names(data_Mpro_processed), names(data_Mpro)))))
#1. 提取第39-279列代谢物数据
metabolite_subset <- data_Mpro[, 39:279, drop = FALSE]
# 2. 计算每列的NA比例
na_rates <- sapply(metabolite_subset, function(x) mean(is.na(x)) * 100)
# 3. 筛选NA比例大于10%的列
high_na_metabs <- names(na_rates)[na_rates > 15]
# 4. 输出统计结果
cat(sprintf("\n=== NA比例检查（阈值：10%%）===\n"))
cat(sprintf("总代谢物列数：%d\n", length(na_rates)))
cat(sprintf("NA比例>10%%的列数：%d\n", length(high_na_metabs)))

# ── 0. 准备数据 ──
covariates <- c("Age", "CHD", "DM", "HBP", "Depression", "TDI",
                "Smoking", "Alcohol", "BMI_level", "Sex", "Qualification", "Ethnicity_2")
data_M_copy <- data_Mpro
data_Mpro <- subset(data_Mpro, KneeOA != 1)
data_Mpro <- subset(data_Mpro, HipOA != 1)
data_Mpro <- subset(data_Mpro, HandOA != 1)
data_Mpro$Ethnicity_2 <- ifelse(data_Mpro$Ethnicity == "White", "White", "Non-white")
# 合并Normal和Underweight
data_Mpro$BMI_level <- factor(
  ifelse(data_Mpro$BMI %in% c("Nor", "Und"), 
         "Normal_range", 
         as.character(data_Mpro$BMI)),  # 关键：as.character()保留原始标签
  levels = c("Normal_range", "Ove", "Obes"))
table(data_Mpro$BMI_level, useNA = "ifany")

# 一次性筛选数据（避免循环内重复操作）
analysis_data <- data_Mpro %>% dplyr::select(all_of(covariates), General_OA_followup, General_OA, 39:279)
# 提取所有蛋白列名（2911个）
protein_cols <- names(analysis_data)[(length(covariates) + 3):ncol(analysis_data)]
cat("开始批量Cox回归分析...\n")
pb <- txtProgressBar(min = 0, max = length(protein_cols), style = 3)
cox_results_list <- lapply(seq_along(protein_cols), function(i) {
  protein <- protein_cols[i]
  setTxtProgressBar(pb, i)
  fml <- as.formula(paste0(
    "Surv(General_OA_followup, General_OA == 1) ~ `", protein, "` + ",
    paste(covariates, collapse = " + ")
  ))
  # 安全拟合：失败返回NA行
  fit <- tryCatch(coxph(fml, data = analysis_data), error = function(e) NULL)
  if (is.null(fit)) {
    return(tibble(Protein = protein, HR = NA_real_, HR_lower = NA_real_, HR_upper = NA_real_, p_value = NA_real_))
  }
  cox_summary <- summary(fit)
  tibble(
    Protein = protein,
    HR = cox_summary$conf.int[1, "exp(coef)"],
    HR_lower = cox_summary$conf.int[1, "lower .95"],
    HR_upper = cox_summary$conf.int[1, "upper .95"],
    p_value = cox_summary$coefficients[1, "Pr(>|z|)"]
  )})
close(pb)
cat("分析完成！\n")
cox_results_df <- bind_rows(cox_results_list)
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
  cox_results_df,"/Users/macbookair2025/desktop/数据/代谢组/AllOA代谢cox结果.xlsx")

# 一次性筛选数据（避免循环内重复操作）
analysis_data <- data_Mpro %>% dplyr::select(all_of(covariates), HipOA_followup, HipOA_all, 39:279)
protein_cols <- names(analysis_data)[(length(covariates) + 3):ncol(analysis_data)]
# ── 1. 创建进度条 ──
cat("开始批量Cox回归分析...\n")
pb <- txtProgressBar(min = 0, max = length(protein_cols), style = 3)
cox_results_list <- lapply(seq_along(protein_cols), function(i) {
  protein <- protein_cols[i]
  setTxtProgressBar(pb, i)
  # 动态构建公式（避免硬编码）
  fml <- as.formula(paste0(
    "Surv(HipOA_followup, HipOA_all == 1) ~ `", protein, "` + ",
    paste(covariates, collapse = " + ")))
  fit <- tryCatch(coxph(fml, data = analysis_data), error = function(e) NULL)
  if (is.null(fit)) {
    return(tibble(Protein = protein, HR = NA_real_, HR_lower = NA_real_, HR_upper = NA_real_, p_value = NA_real_))}
  cox_summary <- summary(fit)
  tibble(
    Protein = protein,
    HR = cox_summary$conf.int[1, "exp(coef)"],
    HR_lower = cox_summary$conf.int[1, "lower .95"],
    HR_upper = cox_summary$conf.int[1, "upper .95"],
    p_value = cox_summary$coefficients[1, "Pr(>|z|)"]
  )})
close(pb)
cat("分析完成！\n")
cox_results_df <- bind_rows(cox_results_list)
cox_results_df <- cox_results_df %>%
  filter(!is.na(p_value)) %>%
  mutate(
    p_fdr  = p.adjust(p_value, method = "fdr"),
    p_bonf = pmin(p_value * n(), 1)
  ) %>%arrange(p_value)
print(cox_results_df)
# ── 5. 导出结果 ──
write.xlsx(cox_results_df,"/Users/macbookair2025/desktop/数据/代谢组/AllHipOA代谢cox结果.xlsx")






# 一次性筛选数据（避免循环内重复操作）
analysis_data <- data_Mpro %>% dplyr::select(all_of(covariates), HandOA_followup, HandOA_all, 39:279)
protein_cols <- names(analysis_data)[(length(covariates) + 3):ncol(analysis_data)]
cat("开始批量Cox回归分析...\n")
pb <- txtProgressBar(min = 0, max = length(protein_cols), style = 3)
cox_results_list <- lapply(seq_along(protein_cols), function(i) {
  protein <- protein_cols[i]
  setTxtProgressBar(pb, i)
  fml <- as.formula(paste0(
    "Surv(HandOA_followup, HandOA_all == 1) ~ `", protein, "` + ",
    paste(covariates, collapse = " + ") ))
  fit <- tryCatch(coxph(fml, data = analysis_data), error = function(e) NULL)
  if (is.null(fit)) {
    return(tibble(Protein = protein, HR = NA_real_, HR_lower = NA_real_, HR_upper = NA_real_, p_value = NA_real_))
  }
  cox_summary <- summary(fit)
  tibble(
    Protein = protein,
    HR = cox_summary$conf.int[1, "exp(coef)"],
    HR_lower = cox_summary$conf.int[1, "lower .95"],
    HR_upper = cox_summary$conf.int[1, "upper .95"],
    p_value = cox_summary$coefficients[1, "Pr(>|z|)"]
  )})
close(pb)
cat("分析完成！\n")
cox_results_df <- bind_rows(cox_results_list)
cox_results_df <- cox_results_df %>%
  filter(!is.na(p_value)) %>%
  mutate(
    p_fdr  = p.adjust(p_value, method = "fdr"),
    p_bonf = pmin(p_value * n(), 1)
  ) %>%arrange(p_value)
print(cox_results_df)

write.xlsx(cox_results_df,"/Users/macbookair2025/desktop/数据/代谢组/AllHandOA代谢cox结果.xlsx")

data_Mpro <- data_M_copy
analysis_data <- data_Mpro %>% dplyr::select(all_of(covariates), KneeOA_followup, KneeOA_all, 39:279)
protein_cols <- names(analysis_data)[(length(covariates) + 3):ncol(analysis_data)]
cat("开始批量Cox回归分析...\n")
pb <- txtProgressBar(min = 0, max = length(protein_cols), style = 3)
cox_results_list <- lapply(seq_along(protein_cols), function(i) {
  protein <- protein_cols[i]
  setTxtProgressBar(pb, i)
  fml <- as.formula(paste0(
    "Surv(KneeOA_followup, KneeOA_all == 1) ~ `", protein, "` + ",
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
    p_value = p_val  )})
close(pb)
cox_results_df <- bind_rows(cox_results_list)
cox_results_df <- cox_results_df %>%
  filter(!is.na(p_value)) %>%
  mutate(
    p_fdr  = p.adjust(p_value, method = "fdr"),
    p_bonf = pmin(p_value * n(), 1)  ) %>% arrange(p_value)
print(cox_results_df,n=17)
write.xlsx(
  cox_results_df,
  "/Users/macbookair2025/desktop/数据/代谢组/AllKneeOAcox结果.xlsx")





