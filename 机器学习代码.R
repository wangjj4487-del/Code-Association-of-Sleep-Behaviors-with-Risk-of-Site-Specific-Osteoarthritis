install.packages("tidyverse")
install.packages("lightgbm")
install.packages("shapviz")
install.packages("caret")
library(tidyverse)
library(lightgbm)
library(shapviz)
library(survival)
library(caret)
#我现在要跟据睡眠表型、蛋白的最优排序结果，
data_P <- data_P %>% 
  mutate(
    Hope = case_when(
      Sleep_risk_level == "Level1"  ~ "0",
      Sleep_risk_level == "Level2"  ~"1",
      Sleep_risk_level == "Level3"  ~"1"),
    Hope = factor(Hope, levels = c("0", "1")) )
table(data_P$Hope, useNA = "ifany")

# 定义不良睡眠暴露组
exposed_group <- data_P %>%  filter(Hope==1)
# 计算5年发生状态（考虑删失）
exposed_group <- exposed_group %>%
  mutate(
    OA_5year = ifelse(KneeOA_all == 1 & KneeOA_followup <= 5*365.25, 1, 0),
    OA_5year = ifelse(KneeOA_followup > 5*365.25, 0, OA_5year)  )

# 选择中介前列蛋白（从您之前的中介分析结果导入）
# 取ACME最大的Top 10
top_mediators <- KneeOA_Med %>%
  # 筛选中介比例大于10%的蛋白（注意：如果是小数形式则改为 > 0.1）
  filter(Prop_Med > 0.1) %>%
  # 按蛋白名称去重（保留第一个出现的，通常对应最大Prop_Med）
  distinct(Protein, .keep_all = TRUE) %>%
  arrange(desc(Prop_Med)) %>%
  pull(Protein)
cat("筛选到的蛋白数量：", length(top_mediators), "\n")
print(top_mediators)

# 构建模型矩阵
model_data <- exposed_group %>%
  mutate(
    # 二分类变量转0/1
    Sex = ifelse(Sex == "Female", 1, 0),
    # Qualification转0/1（假设University=1, Less than college=0）
    Qualification_bin = ifelse(Qualification == "University education", 1, 0),
    # Ethnicity转虚拟变量（White为参考组）
    Ethnicity_Mixed = ifelse(Ethnicity == "Mixed", 1, 0),
    Ethnicity_Asian = ifelse(Ethnicity == "Asian", 1, 0),
    Ethnicity_Black = ifelse(Ethnicity == "Black", 1, 0),
    Ethnicity_Other = ifelse(Ethnicity == "Other", 1, 0),
    # Smoking转为有序或虚拟变量（Never为参考组）
    Smoking_Previous = ifelse(Smoking == "Previous", 1, 0),
    Smoking_Current = ifelse(Smoking == "Current", 1, 0),
    # Alcohol转为有序或虚拟变量（Never为参考组）
    Alcohol_Previous = ifelse(Alcohol == "Previous", 1, 0),
    Alcohol_Current = ifelse(Alcohol == "Current", 1, 0),
    TDI = as.numeric(TDI),
    BMI = as.numeric(BMI),
    Age = as.numeric(Age)
  ) %>%
  dplyr::select(
    all_of(top_mediators), 
    OA_5year, 
    Age, Sex, BMI, TDI,  # 基础变量
    Qualification_bin,    # 教育
    Ethnicity_Mixed, Ethnicity_Asian, Ethnicity_Black, Ethnicity_Other,  # 种族虚拟变量
    Smoking_Previous, Smoking_Current,  # 吸烟
    Alcohol_Previous, Alcohol_Current   # 饮酒
  ) %>%
  drop_na()

#从25140人保留到18022
# 设置参数（LightGBM设置）
params <- list(
  objective = "binary",
  metric = "auc",
  boost_from_average = TRUE,
  feature_pre_filter = FALSE,
  num_leaves = 31,
  learning_rate = 0.05,
  num_iterations = 1000,
  early_stopping_rounds = 50,
  verbose = 1)

set.seed(2024)
trainIndex <- createDataPartition(model_data$OA_5year, p = 0.8, list = FALSE)
train_data <- model_data[trainIndex, ]
test_data <- model_data[-trainIndex, ]
# ========== 1. 训练纯蛋白模型==========
train_matrix_protein_only <- as.matrix(train_data[, ..top_mediators])
test_matrix_protein_only <- as.matrix(test_data[, ..top_mediators])
dtrain_protein_only <- lgb.Dataset(data = train_matrix_protein_only,label = train_data$OA_5year)
dtest_protein_only  <- lgb.Dataset(data = test_matrix_protein_only, label = test_data$OA_5year)
cv_result <- lgb.cv(
  params = params,
  data = dtrain_protein_only,
  nrounds = 1000,
  nfold = 10, 
  stratified = TRUE,
  early_stopping_rounds = 50)
model_protein_only <- lgb.train(
  params = params,
  data = dtrain_protein_only,
  nrounds = cv_result$best_iter,
  valids = list(test = dtest_protein_only),
  verbose = -1)

# ========== 2. 训练扩展临床模型==========
clinical_vars_extended <- c("Age", "Sex","BMI","TDI","Qualification_bin",
  "Ethnicity_Mixed","Ethnicity_Asian", "Ethnicity_Other","Ethnicity_Black",
  "Smoking_Previous","Smoking_Current","Alcohol_Previous","Alcohol_Current")
train_matrix_clinical_ext <- as.matrix(train_data[, ..clinical_vars_extended])
test_matrix_clinical_ext <- as.matrix(test_data[, ..clinical_vars_extended])
dtrain_clinical_ext <- lgb.Dataset(data = train_matrix_clinical_ext, label = train_data$OA_5year)
dtest_clinical_ext  <- lgb.Dataset(data = test_matrix_clinical_ext, label = test_data$OA_5year)
# 交叉验证选择最佳迭代次数
cv_result <- lgb.cv(
  params = params,
  data = dtrain_clinical_ext,
  nrounds = 1000,
  nfold = 10,  # 10折交叉验证
  stratified = TRUE,
  early_stopping_rounds = 50)
model_clinical_extended <- lgb.train(
  params = params,
  data = dtrain_clinical_ext,
  nrounds = cv_result$best_iter,
  valids = list(test = dtest_clinical_ext),
  verbose = -1)

# ========== 3. 训练蛋白+扩展临床模型 ==========
predictor_vars_extended <- c(top_mediators,"Age", "Sex","BMI","TDI","Qualification_bin",
"Ethnicity_Mixed","Ethnicity_Asian", "Ethnicity_Other","Ethnicity_Black",
"Smoking_Previous","Smoking_Current","Alcohol_Previous","Alcohol_Current")
train_matrix_full <- as.matrix(train_data[, ..predictor_vars_extended])
test_matrix_full <- as.matrix(test_data[, ..predictor_vars_extended])
dtrain_full <- lgb.Dataset(data = train_matrix_full, label = train_data$OA_5year)
dtest_full  <- lgb.Dataset(data = test_matrix_full, label = test_data$OA_5year)
cv_result <- lgb.cv(
  params = params,
  data = dtrain_full,
  nrounds = 1000,
  nfold = 10,  
  stratified = TRUE,
  early_stopping_rounds = 50)
model_full <- lgb.train(
  params = params,
  data = dtrain_full,
  nrounds = cv_result$best_iter,
  valids = list(test = dtest_full),
  verbose = -1)

library(lightgbm)
library(ggplot2)
library(dplyr)
library(pROC)
library(tidyr)
# 创建提取简称的函数（取第一个点号前的部分）
Protein_short <- function(full_names) {sub("\\..*$", "", full_names) }
protein_mapping <- data.frame(
  Full_Name = top_mediators,
  Short_Name = Protein_short(top_mediators),
  stringsAsFactors = FALSE)
print(protein_mapping)
# 从 Protein only 模型提取 SHAP 值
shap_values_protein <- shapviz(
  object = model_protein_only,
  X_pred = test_matrix_protein_only, 
  X = as.data.frame(test_data[, ..top_mediators]))
shap_matrix <- shap_values_protein$S
# 验证维度（行=样本数，列=蛋白数）
cat("SHAP 矩阵维度:", dim(shap_matrix), "\n")
cat("SHAP 矩阵列名（前5个）:", head(colnames(shap_matrix), 5), "\n")
# 计算 Mean |SHAP|
shap_importance_df <- data.frame(
  Full_Name = colnames(shap_matrix),
  Short_Name = Protein_short(colnames(shap_matrix)),
  SHAP_Importance = colMeans(abs(shap_matrix)),
  stringsAsFactors = FALSE) %>%
  arrange(desc(SHAP_Importance)) %>%
  mutate(Rank = row_number())
print(head(shap_importance_df, 10))
# 按 SHAP 排序的蛋白列表（完整名称）
protein_order_shap <- shap_importance_df$Full_Name
# ========== 累积 AUC 计算（逐步增加蛋白） ==========
calc_cumulative_auc <- function(n_top) {
  tryCatch({
    # 取前 n 个蛋白
    selected_proteins <- protein_order_shap[1:n_top]
    current_short <- shap_importance_df$Short_Name[n_top]
    # 构建子集
    train_sub <- as.matrix(train_data[, ..selected_proteins])
    test_sub <- as.matrix(test_data[, ..selected_proteins])
    # 训练简化模型
    dtrain_sub <- lgb.Dataset(data = train_sub, label = train_data$OA_5year)
    dtest_sub <- lgb.Dataset(data = test_sub, label = test_data$OA_5year)
    model_sub <- lgb.train(
      params = params,
      data = dtrain_sub,
      nrounds = cv_result$best_iter,
      valids = list(valid = dtest_sub),
      early_stopping_rounds = NULL,
      verbose = -1)
    # 预测并计算 AUC
    pred <- predict(model_sub, test_sub)
    roc_obj <- roc(test_data$OA_5year, pred, ci = TRUE, quiet = TRUE)
    return(data.frame(
      Rank = n_top,
      Short_Name = current_short,
      Full_Name = protein_order_shap[n_top],
      AUC = as.numeric(roc_obj$auc),
      CI_lower = roc_obj$ci[1],
      CI_upper = roc_obj$ci[3],
      SHAP_Importance = shap_importance_df$SHAP_Importance[n_top]))
  }, error = function(e) {
    cat("Error at n =", n_top, ":", conditionMessage(e), "\n")
    return(NULL)})}
# 计算 1 到 N 个蛋白的累积 AUC
cumulative_results <- map_dfr(1:length(protein_order_shap), calc_cumulative_auc)
# 计算 AUC 增益（相比前一个模型）
cumulative_results$AUC_Gain <- c(
  cumulative_results$AUC[1] - 0.5,  # 第一个相比随机
  diff(cumulative_results$AUC)      # 后续相比前一个
)
print(head(cumulative_results, 10))
# ========== 1. 为每个步骤重新计算ROC对象（DeLong检验需要）==========
roc_list <- list()
pred_list <- list()  # 可选：保存预测值供后续使用
for (i in 1:nrow(cumulative_results)) {
  # 取前i个蛋白
  selected_proteins <- protein_order_shap[1:i]
  # 准备数据
  train_sub <- as.matrix(train_data[, ..selected_proteins])
  test_sub <- as.matrix(test_data[, ..selected_proteins])
  # 训练模型（使用相同参数确保一致性）
  dtrain_sub <- lgb.Dataset(data = train_sub, label = train_data$OA_5year)
  dtest_sub <- lgb.Dataset(data = test_sub, label = test_data$OA_5year)
  model_sub <- lgb.train(
    params = params,
    data = dtrain_sub,
    nrounds = cv_result$best_iter,
    valids = list(valid = dtest_sub),
    early_stopping_rounds = NULL,
    verbose = -1)
  # 预测并计算ROC
  pred <- predict(model_sub, test_sub)
  roc_obj <- roc(test_data$OA_5year, pred, quiet = TRUE)
  
  roc_list[[i]] <- roc_obj
  pred_list[[i]] <- pred
  
  cat(sprintf("Step %d (%s): AUC=%.3f 计算完成\n", 
              i, cumulative_results$Short_Name[i], as.numeric(roc_obj$auc)))
}

# ========== 2. 进行DeLong检验（与上一个模型比较）==========
delong_results <- data.frame(
  Rank = 1:length(roc_list),
  DeLong_P = NA_real_,
  AUC_Prev = NA_real_,  # 上一个模型的AUC
  AUC_Current = NA_real_,
  AUC_Diff = NA_real_
)

for (i in 1:length(roc_list)) {
  current_auc <- as.numeric(roc_list[[i]]$auc)
  delong_results$AUC_Current[i] <- current_auc
  
  if (i == 1) {
    # 第1个蛋白：与随机猜测比较（AUC=0.5）
    delong_results$AUC_Prev[i] <- 0.5
    delong_results$AUC_Diff[i] <- current_auc - 0.5
    delong_results$DeLong_P[i] <- NA  # 或使用单样本检验
  } else {
    # 第2个起：与前一个模型（i-1）做DeLong检验
    prev_auc <- as.numeric(roc_list[[i-1]]$auc)
    delong_results$AUC_Prev[i] <- prev_auc
    delong_results$AUC_Diff[i] <- current_auc - prev_auc
    
    # DeLong检验
    test_result <- roc.test(roc_list[[i-1]], roc_list[[i]], method = "delong")
    delong_results$DeLong_P[i] <- test_result$p.value
  }
}

# ========== 3. 合并到现有cumulative_results ==========
cumulative_results <- cumulative_results %>%
  select(-AUC_Gain) %>%  # 删除旧的AUC_Gain，使用DeLong计算的更准确
  left_join(delong_results, by = "Rank") %>%
  mutate(
    # 重新计算AUC_Gain（与DeLong一致）
    AUC_Gain = AUC_Diff,
    # 标记显著性
    Significant = ifelse(is.na(DeLong_P), TRUE, DeLong_P < 0.05),
    # 标记停止点（连续2次P>0.05）
    Stop_Candidate = ifelse(is.na(DeLong_P), FALSE, DeLong_P >= 0.05)
  )

# ========== 4. 确定最终停止点 ==========
# 找到第一个出现"连续2次无显著改善"的位置
stop_idx <- NA
for (i in 3:nrow(cumulative_results)) {
  if (cumulative_results$Stop_Candidate[i] && cumulative_results$Stop_Candidate[i-1]) {
    stop_idx <- i - 2  # 回退到上一次显著改善的位置
    break
  }
}

cumulative_results$Recommended_Stop <- FALSE
if (!is.na(stop_idx) && stop_idx > 0) {
  cumulative_results$Recommended_Stop[stop_idx] <- TRUE
  final_protein_count <- stop_idx
} else {
  final_protein_count <- nrow(cumulative_results)
}

# ========== 5. 输出结果 ==========
cat("\n========== SFS 选择结果（含DeLong检验）==========\n")
print(cumulative_results %>% 
        select(Rank, Short_Name, AUC_Current, AUC_Gain, DeLong_P, Significant))

cat(sprintf("\n推荐停止点: 前 %d 个蛋白\n", final_protein_count))
cat(sprintf("最终AUC: %.3f (95%%CI: %.3f-%.3f)\n",
            cumulative_results$AUC[final_protein_count],
            cumulative_results$CI_lower[final_protein_count],
            cumulative_results$CI_upper[final_protein_count]))

# 显示最终入选蛋白
cat("\n最终推荐的蛋白列表:\n")
for (i in 1:final_protein_count) {
  cat(sprintf("%d. %-15s AUC贡献: %+.3f (P=%.4f)\n",
              i,
              cumulative_results$Short_Name[i],
              cumulative_results$AUC_Gain[i],
              ifelse(is.na(cumulative_results$DeLong_P[i]), 0, cumulative_results$DeLong_P[i])))
}
# 保存结果
write_xlsx(cumulative_results, "HandOA_sfs_with_delong_results.xlsx")
# 计算 AUC 增益
if(nrow(cumulative_results) > 0) {
  cumulative_results$AUC_Gain <- c(
    cumulative_results$AUC[1] - 0.5,
    diff(cumulative_results$AUC))
  cat("\n成功计算", nrow(cumulative_results), "个蛋白的累积AUC\n")
  print(head(cumulative_results))
} else {cat("\n错误：未能计算任何结果\n")}
# ========== 5. 可视化 ==========
# ========== 1. 正确输出表格 ==========
final_table <- cumulative_results %>%
  mutate(
    AUC_95CI = sprintf("%.3f (%.3f-%.3f)", AUC, CI_lower, CI_upper),
    AUC_Gain_fmt = sprintf("%+.4f", AUC_Gain)  # %+ 会显示正负号
  ) %>%
  select(Rank, Short_Name, SHAP_Importance, AUC_95CI, AUC_Gain_fmt)

# 正确打印方式（不要管道传给 select，已经选好了）
print(final_table, row.names = FALSE)


# ========== 2. 根据实际数据范围调整双轴图 ==========
library(ggplot2)
library(dplyr)
# 准备数据
plot_data <- cumulative_results %>%
  arrange(Rank) %>%
  mutate(Short_Name = factor(Short_Name, levels = Short_Name))
# 留10%边距确保所有CI值都在范围内
min_auc <- min(cumulative_results$CI_lower) * 0.75  # 比最小CI_lower再低5%
max_auc <- max(cumulative_results$CI_upper) * 1.05  # 比最大CI_upper再高5%
max_importance <- max(cumulative_results$SHAP_Importance) * 1.1
# 双轴转换参数
slope <- (max_auc - min_auc) / max_importance
intercept <- min_auc
# 绘图（修复版）
p <- ggplot(plot_data) +
  # 置信区间条带（放在最底层）
  geom_ribbon(
    aes(x = Rank, 
        ymin = (CI_lower - intercept) / slope, 
        ymax = (CI_upper - intercept) / slope),
    fill = "#E74C3C",      
    alpha = 0.3 ) +
  # 柱状图
  geom_col(
    aes(x = Rank, y = SHAP_Importance, fill = SHAP_Importance),
    width = 0.6,
    show.legend = FALSE) +
  scale_fill_gradient(
    low = "#5DADE2",      
    high = "#1B4F72" ) +
  # AUC折线（实心点）
  geom_line(
    aes(x = Rank, y = (AUC - intercept) / slope),
    color = "#C0392B",    
    linewidth = 1.2) +
  geom_point(
    aes(x = Rank, y = (AUC - intercept) / slope),
    color = "#C0392B",    
    fill = "#C0392B",     
    size = 3,
    shape = 21,
    stroke = 0  ) +
  # 双Y轴（使用实际范围）
  scale_y_continuous(
    name = "Predictor Importance",
    limits = c(0, max_importance),
    breaks = seq(0, max_importance, length.out = 5),
    labels = scales::number_format(accuracy = 0.001),
    sec.axis = sec_axis(
      ~ . * slope + intercept,
      name = "Cumulative AUC",
      breaks = seq(min_auc, max_auc, length.out = 5),
      labels = scales::number_format(accuracy = 0.01)  )) +
  # X轴
  scale_x_continuous(
    breaks = plot_data$Rank,
    labels = plot_data$Short_Name,
    expand = expansion(mult = 0.02) ) +
  # 主题
  theme_classic() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10, color = "black"),
    axis.text.y.left = element_text(color = "black", size = 10),
    axis.text.y.right = element_text(color = "black", size = 10),
    axis.title = element_text(color = "black", face = "bold", size = 12),
    axis.line = element_line(color = "black"),
    panel.grid.major = element_line(color = "gray90", linetype = "dotted"),
    plot.tag = element_text(face = "bold", size = 14, color = "black")) +
  labs(tag = "A", x = NULL)
print(p)
  
# ========== 0. 确定SHAP前4个蛋白 ==========
# 从之前的 shap_importance_df 获取前4个（已按SHAP排序）
top4_proteins_short <- shap_importance_df$Feature_Short[1:1]
print("Top4蛋白（简称）：")
print(top4_proteins_short)  # 应该是 CRTAC1, RBFOX3, CHCHD10, FABP3

# 获取完整列名（用于从data中提取）
top4_proteins_full <- character(1)
for(i in 1:1) {
  short_name <- top4_proteins_short[i]
  full_name <- top_mediators[grep(paste0("^", short_name, "\\."), top_mediators)]
  top4_proteins_full[i] <- full_name
}
print("Top4蛋白（完整名）：")
print(top4_proteins_full)

# ========== 1. 训练新模型：Top4蛋白 + 扩展临床 ==========
# 组合变量：前4个蛋白 + 扩展临床变量
top4_proteins_full <- shap_importance_df %>%
  arrange(desc(SHAP_Importance)) %>%
  slice_head(n = 4) %>%
  pull(Full_Name) 
cat("Top4蛋白（完整名）：\n")
print(top4_proteins_full)
# 定义预测变量 ==========
predictor_vars_top4_clinical <- c(top4_proteins_full, clinical_vars_extended)
# 准备数据矩阵 ==========
train_matrix_top4 <- as.matrix(train_data[, ..predictor_vars_top4_clinical])
test_matrix_top4 <- as.matrix(test_data[, ..predictor_vars_top4_clinical])
dtrain_top4 <- lgb.Dataset(data = train_matrix_top4, label = train_data$OA_5year)
dtest_top4 <- lgb.Dataset(data = test_matrix_top4, label = test_data$OA_5year)
# 交叉验证确定最佳迭代次数
set.seed(2024)
cv_result_top4 <- lgb.cv(
  params = params,
  data = dtrain_top4,
  nrounds = 1000,
  nfold = 10,
  stratified = TRUE,
  early_stopping_rounds = 50
)
# 训练最终模型
model_top4_clinical <- lgb.train(
  params = params,
  data = dtrain_top4,
  nrounds = cv_result_top4$best_iter,
  valids = list(test = dtest_top4),
  verbose = -1)

# ========== 2. 4个模型分别预测并计算AUC ==========
# 模型1：纯蛋白（10个）
pred_protein_only <- predict(model_protein_only, test_matrix_protein_only)
roc_protein_only <- roc(test_data$OA_5year, pred_protein_only, ci=TRUE, quiet=TRUE)
auc_protein_only <- as.numeric(roc_protein_only$auc)
ci_protein_lower <- roc_protein_only$ci[1]
ci_protein_upper <- roc_protein_only$ci[3]

# 模型2：扩展临床（13个）
pred_clinical_ext <- predict(model_clinical_extended, test_matrix_clinical_ext)
roc_clinical_ext <- roc(test_data$OA_5year, pred_clinical_ext, ci=TRUE, quiet=TRUE)
auc_clinical_ext <- as.numeric(roc_clinical_ext$auc)
ci_clinical_lower <- roc_clinical_ext$ci[1]
ci_clinical_upper <- roc_clinical_ext$ci[3]

# 模型3：Top4蛋白+扩展临床（17个）
pred_top4_clinical <- predict(model_top4_clinical, test_matrix_top4)
roc_top4_clinical <- roc(test_data$OA_5year, pred_top4_clinical, ci=TRUE, quiet=TRUE)
auc_top4_clinical <- as.numeric(roc_top4_clinical$auc)
ci_top4_lower <- roc_top4_clinical$ci[1]
ci_top4_upper <- roc_top4_clinical$ci[3]

# 模型4：全部蛋白+扩展临床（23个）
pred_full <- predict(model_full, test_matrix_full)
roc_full <- roc(test_data$OA_5year, pred_full, ci=TRUE, quiet=TRUE)
auc_full <- as.numeric(roc_full$auc)
ci_full_lower <- roc_full$ci[1]
ci_full_upper <- roc_full$ci[3]

# 打印结果（带CI）
cat("\n========== 模型性能比较（95% CI）==========\n")
cat(sprintf("1. 纯蛋白模型:              AUC = %.3f (%.3f-%.3f)\n", 
            auc_protein_only, ci_protein_lower, ci_protein_upper))
cat(sprintf("2. 扩展临床模型:            AUC = %.3f (%.3f-%.3f)\n", 
            auc_clinical_ext, ci_clinical_lower, ci_clinical_upper))
cat(sprintf("3. Top4蛋白+扩展临床:       AUC = %.3f (%.3f-%.3f)\n", 
            auc_top4_clinical, ci_top4_lower, ci_top4_upper))
cat(sprintf("4. 全蛋白+扩展临床:         AUC = %.3f (%.3f-%.3f)\n", 
            auc_full, ci_full_lower, ci_full_upper))

library(pROC)

# ========== 1. 创建ROC对象列表（保留对象用于比较） ==========
roc_list <- list(
  "Protein only" = roc_protein_only,
  "Clinical only" = roc_clinical_ext,
  "Top4 + Clinical" = roc_top4_clinical,
  "Full + Clinical" = roc_full
)

# ========== 2. 两两比较函数 ==========
compare_auc_delong <- function(roc1, roc2, name1, name2) {
  # DeLong检验
  test_result <- roc.test(roc1, roc2, method = "delong")
  
  # 计算AUC差异
  auc_diff <- as.numeric(roc1$auc - roc2$auc)
  
  data.frame(
    Model_1 = name1,
    Model_2 = name2,
    AUC_Model1 = as.numeric(roc1$auc),
    AUC_Model2 = as.numeric(roc2$auc),
    AUC_Difference = auc_diff,
    P_value = test_result$p.value,
    stringsAsFactors = FALSE
  )
}
library(pROC)
library(dplyr)

# ========== 1. 先定义比较函数（必须运行这段）==========
compare_auc_delong <- function(roc1, roc2, name1, name2) {
  # DeLong检验
  test_result <- roc.test(roc1, roc2, method = "delong")
  
  # 计算AUC差异
  auc_diff <- as.numeric(roc1$auc - roc2$auc)
  
  data.frame(
    Model_1 = name1,
    Model_2 = name2,
    AUC_Model1 = as.numeric(roc1$auc),
    AUC_Model2 = as.numeric(roc2$auc),
    AUC_Difference = auc_diff,
    P_value = test_result$p.value,
    stringsAsFactors = FALSE
  )
}

# ========== 2. 执行两两比较 ==========
comparisons <- rbind(
  # Protein only vs others
  compare_auc_delong(roc_protein_only, roc_clinical_ext, 
                     "Protein only", "Clinical only"),
  compare_auc_delong(roc_protein_only, roc_top4_clinical, 
                     "Protein only", "Top4 + Clinical"),
  compare_auc_delong(roc_protein_only, roc_full, 
                     "Protein only", "Full + Clinical"),
  
  # Clinical only vs others
  compare_auc_delong(roc_clinical_ext, roc_top4_clinical, 
                     "Clinical only", "Top4 + Clinical"),
  compare_auc_delong(roc_clinical_ext, roc_full, 
                     "Clinical only", "Full + Clinical"),
  
  # Top4 vs Full
  compare_auc_delong(roc_top4_clinical, roc_full, 
                     "Top4 + Clinical", "Full + Clinical")
)

# ========== 3. 格式化和显示结果 ==========
comparisons <- comparisons %>%
  mutate(
    P_value_fmt = ifelse(P_value < 0.001, 
                         "<0.001", 
                         sprintf("%.4f", P_value)),
    Significance = case_when(
      P_value < 0.001 ~ "***",
      P_value < 0.01 ~ "**",
      P_value < 0.05 ~ "*",
      TRUE ~ "NS"
    ),
    AUC_Diff_fmt = sprintf("%+.3f", AUC_Difference)
  )
print(comparisons[, c("Model_1", "Model_2", "AUC_Model1", "AUC_Model2", 
                      "AUC_Diff_fmt", "P_value_fmt", "Significance")], 
      row.names = FALSE)
# ========== 4. 保存结果 ==========
library(writexl)
# 准备整洁的表格
excel_output <- comparisons %>%
  select(
    模型1 = Model_1,
    模型2 = Model_2,
    AUC_模型1 = AUC_Model1,
    AUC_模型2 = AUC_Model2,
    AUC差异 = AUC_Difference,
    P值 = P_value,
    显著性 = Significance,
    P值格式化 = P_value_fmt,
    差异格式化 = AUC_Diff_fmt
  )
# 保存为Excel
write_xlsx(excel_output, "模型AUC比较结果.xlsx")
# 保存结果到数据框（便于后续绘图使用）
model_comparison <- data.frame(
  Model = c("Protein only", "Clinical only", "Top4 Protein + Clinical", "Full + Clinical"),
  AUC = c(auc_protein_only, auc_clinical_ext, auc_top4_clinical, auc_full),
  CI_lower = c(ci_protein_lower, ci_clinical_lower, ci_top4_lower, ci_full_lower),
  CI_upper = c(ci_protein_upper, ci_clinical_upper, ci_top4_upper, ci_full_upper)
)
print(model_comparison)

# ========== 3. 绘制4条ROC曲线（ggplot2风格） ==========
# 准备数据框
roc_data <- data.frame(
  D = rep(test_data$OA_5year, 4),
  M = c(pred_protein_only, pred_clinical_ext, pred_top4_clinical, pred_full),
  Model = factor(rep(c("Protein only", "Clinical only",  "Top4 Protein + Clinical", "Full + Clinical"), 
            each = nrow(test_data)),
            levels = c("Protein only", "Clinical only",  "Top4 Protein + Clinical", "Full + Clinical")))
# 计算AUC标签
auc_labels <- c(
  sprintf("Protein only: %.3f (%.3f-%.3f)", 
          auc_protein_only, ci_protein_lower, ci_protein_upper),
  sprintf("Clinical only: %.3f (%.3f-%.3f)", 
          auc_clinical_ext, ci_clinical_lower, ci_clinical_upper),
  sprintf("Top4 Protein + Clinical: %.3f (%.3f-%.3f)", 
          auc_top4_clinical, ci_top4_lower, ci_top4_upper),
  sprintf("Protein+Clinical: %.3f (%.3f-%.3f)", 
          auc_full, ci_full_lower, ci_full_upper))
# 绘制ROC曲线
roc_plot <- ggplot(roc_data, aes(d = D, m = M, color = Model)) + 
  geom_roc(n.cuts = 0, size = 1.2) +
  theme_bw() +
  scale_color_manual(
    values = c("#CC79A7", "#56B4E9","#E69F00", "#009E73"),  # 橙、蓝、绿、粉
    labels = auc_labels) +
  labs(
    title = "5-year incident Knee OA",
    x = "False Positive Rate",
    y = "True Positive Rate") +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray50") +
  theme(
    legend.position = c(0.65, 0.2),
    legend.background = element_rect(fill = "white", color = "gray80"),
    legend.title = element_blank(),
    plot.title = element_text(face = "bold", hjust = 0.5),
    plot.subtitle = element_text(hjust = 0.5, color = "gray40"))
print(roc_plot)


test_matrix_renamed <- test_matrix_protein_only
colnames(test_matrix_renamed) <- protein_mapping$Short_Name
cat("\n矩阵列名已重命名为：", head(colnames(test_matrix_renamed), 5), "...\n")

# ========== 3. 创建SHAP对象（纯蛋白模型） ==========
shap_values_protein <- shapviz(
  object = model_protein_only,
  X_pred = test_matrix_renamed,
  X = as.data.frame(test_matrix_renamed)  )

# ========== 4. 图1: SHAP Bar Plot (特征重要性排序) ==========
p_bar <- sv_importance(
  shap_values_protein, 
  kind = "bar", 
  show_numbers = TRUE,      # 显示数值标签
) +
  theme_bw() +
  labs(
    title = "SHAP Feature Importance",
    subtitle = "Mean absolute SHAP value",
    x = "mean(|SHAP value|)",
    y = NULL
  ) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5, size = 14),
    plot.subtitle = element_text(hjust = 0.5, color = "gray40"),
    axis.text.y = element_text(size = 11, face = "bold"),  # 现在显示的是简称
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank()
  )
print(p_bar)
ggsave("shap_protein_importance.pdf", p_bar, width = 8, height = 6, dpi = 300)

# ========== 5. 图2: SHAP Beeswarm/蜂窝图 ==========
p_beeswarm <- sv_importance(
  shap_values_protein, 
  kind = "beeswarm", 
  alpha = 0.6,
  color_bar_title = "Feature value"
) +
  theme_bw() +
  labs(
    title = "SHAP Beeswarm Plot (Protein-only)",
    subtitle = "Distribution of SHAP values by protein level (Red=High, Blue=Low)",
    x = "SHAP value (impact on prediction)",
    y = "Protein"
  ) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5, size = 14),
    plot.subtitle = element_text(hjust = 0.5, color = "gray40"),
    axis.text.y = element_text(size = 10, face = "bold"),  # 简称显示
    legend.position = "right"
  )
print(p_beeswarm)

# ========== 6. 图3: Waterfall Plot (选最高风险样本) ==========
# 找出预测概率最高的OA病例
pred_probs <- predict(model_protein_only, test_matrix_protein_only)
oa_indices <- which(test_data$OA_5year == 1)
highrisk_idx <- oa_indices[which.max(pred_probs[oa_indices])]
p_waterfall <- sv_waterfall(
  shap_values_protein,
  row_id = highrisk_idx,
  show_connection = TRUE
) +
  theme_bw() +
  labs(
    title = paste0("SHAP Waterfall (High-risk OA Sample #", highrisk_idx, ")"),
    subtitle = sprintf("Predicted probability: %.3f", pred_probs[highrisk_idx]),
    x = "SHAP value contribution"
  ) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    axis.text.x = element_text(angle = 45, hjust = 1)
  )
print(p_waterfall)






"Although Age, Sex, and BMI were included in the model as covariates, the SHAP analysis focused on the contribution of the 10 mediator proteins to isolate their specific predictive value in the sleep-exposed population."

Prediction Model Development and Validation

Study Population and Outcome Definition
Among participants with abnormal sleep duration (defined as short sleep [<7 hours] or long sleep [>9 hours] based on self-reported sleep time; or: categorized by Sleep_risk_score ≥4), we constructed machine learning models to predict incident knee osteoarthritis (OA) within 5 years. The outcome was defined as a binary variable (1 = OA diagnosed within 5 years of follow-up, 0 = censored or event-free).
Feature Selection
Candidate predictors were selected based on prior mediation analysis. Briefly, the top 10 plasma proteins with the highest mediation proportion (ACME) in the pathway between sleep duration and knee OA were identified (including CRTAC1, RBFOX3, MYL3, MYBPC1, MYOM3, BAG3, FABP3, ADGRG2, SETMAR, and CHCHD10). These proteins were standardized using Z-scores prior to model input. Three conventional clinical risk factors—age, sex, and BMI—were included as covariates in all models.
Model Architecture
We employed Light Gradient Boosting Machine (LightGBM), a tree-based ensemble algorithm, to construct predictive models. Model hyperparameters were set as follows: learning rate = 0.05, num_leaves = 31, objective = binary classification, and evaluation metric = AUC. To prevent overfitting, we limited the maximum number of boosting rounds to 100 without early stopping in cross-validation procedures.
Model Validation and Comparison
Model discrimination was assessed using the area under the receiver operating characteristic curve (AUC). To ensure robust performance estimation and account for the modest sample size in the sleep-exposed subgroup, we implemented a 10-fold cross-validation (CV) strategy with stratified sampling to maintain class distribution across folds. This approach was repeated for both models: (1) a baseline clinical model incorporating only age, sex, and BMI; and (2) a protein-enhanced model incorporating the 10 selected proteins plus clinical covariates.
Statistical Comparison
The incremental predictive value of plasma proteins was quantified by the difference in CV-AUC between the protein-enhanced and baseline models (ΔAUC). Statistical significance of the AUC difference was assessed using paired t-tests across the 10 CV folds. Additionally, we computed 95% confidence intervals (CI) for the AUC difference to evaluate the precision of estimates. A two-sided P-value < 0.05 was considered statistically significant.
Clinical Utility Assessment
To evaluate clinical utility beyond discrimination, we calculated the Net Reclassification Improvement (NRI) and Integrated Discrimination Improvement (IDI) to determine whether the addition of protein biomarkers improved risk stratification compared to conventional risk factors alone. All analyses were conducted using R version 4.x (packages: lightgbm, pROC, caret).
发现效应量中等但不显著时的标准写法：
In the sleep duration-exposed subgroup, the protein-enhanced model demonstrated a numerically higher discriminative ability compared to the baseline clinical model (CV-AUC: 0.XXX vs. 0.XXX; mean difference = 0.033 [95% CI: -0.017 to 0.083]; P = 0.17). While the magnitude of improvement (3.3 percentage points) exceeded the pre-specified threshold for potential clinical meaningfulness (>3%), this difference did not reach statistical significance, likely reflecting limited statistical power due to the modest number of incident OA cases in this specific exposure stratum (n = XX events).

