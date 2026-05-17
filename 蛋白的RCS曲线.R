library(rms)
library(survival)
library(dplyr)
library(ggplot2)
col_num <- which(names(data_P) == "TNFRSF9.Tumor.necrosis.factor.receptor.superfamily.member.9")
print(col_num)

# 获取第44列蛋白质名称
protein_colname <- colnames(data_P)[2764]
cat("当前分析蛋白:", protein_colname, "\n")
# 删除该蛋白及结局、随访时间存在NA的行（保持其他协变量完整）
# 假设关键列：KneeOA_followup, KneeOA_all, 和第44列蛋白
data_for_rcs <- data_P %>%
  filter(!is.na(KneeOA_followup), 
         !is.na(KneeOA_all),
         !is.na(.data[[protein_colname]]))

cat("原始样本数:", nrow(data_P), "\n")
cat("删除NA后样本数:", nrow(data_for_rcs), "\n")
cat("NA率:", (1 - nrow(data_for_rcs)/nrow(data_P))*100, "%\n")

# 1. 设置数据分布(RCS必需)
dd <- datadist(data_for_rcs)
options(datadist = "dd")
# 2. 拟合RCS Cox模型 (4个节点)
formula_string <- paste0(
  "Surv(KneeOA_followup, KneeOA_all == 1) ~ rcs(",
  protein_colname,", 4) + Age + Sex + Ethnicity + Qualification + BMI + Alcohol + Smoking + TDI + HBP + DM + Depression + CHD")
model_formula <- as.formula(formula_string)
# ========== 3. 拟合RCS模型 ==========
dd <- datadist(data_for_rcs)
options(datadist = "dd")
Knee_cox_rcs <- cph(model_formula,data = data_for_rcs,x = TRUE, y = TRUE)
# ========== 4. 非线性检验 ==========
anova_table <- anova(Knee_cox_rcs)
print(anova_table)

#================================
# 1. 定义新的X轴范围
actual_range <- range(data_for_rcs[[protein_colname]], na.rm = TRUE)
cat("数据实际范围:", actual_range[1], "到", actual_range[2], "\n")


x_min <- -1.5 # 新的起始点
x_max <- 2 #新的终点
# 2. 过滤超范围样本（从 data_for_rcs 中移除）
data_for_rcs <- data_for_rcs %>%
  filter(
    .data[[protein_colname]] >= x_min & 
    .data[[protein_colname]] <= x_max)
# 计算直方图缩放因子（使最高峰≈HR=1.5的位置）
hist_info <- hist(
  data_for_rcs[[protein_colname]],
  breaks = seq(x_min, x_max, length.out = 31),  # 30个等宽箱
  plot = FALSE)
hist_max <- max(hist_info$counts)
scale_factor <- 1.5/hist_max
plotdata <- Predict(Knee_cox_rcs, 
                    name = protein_colname,  # 当前蛋白：CRTAC1.Cartilage.acidic.protein.1
                    fun = exp,               # 转换为HR
                    ref.zero = TRUE)         # 参考点设为0（均值）
plotdata_df <- as.data.frame(plotdata)
p_overlay <- ggplot() +
  # 底层：半透明直方图（作为背景）
  geom_histogram(
    data = data_for_rcs,
    aes(x = .data[[protein_colname]], y = ..count.. * scale_factor),
    fill = "#0073C2",
    alpha = 0.25,  # 降低透明度避免遮挡
    color = NA,    # 去除边框更清爽
    breaks = seq(x_min, x_max, length.out = 31) ,
    boundary = 0 ) +
  scale_x_continuous(limits = c(x_min, x_max)) +  # 核心修改：控制显示范围
  coord_cartesian(ylim = c(0,4)) +
  # 上层：RCS曲线
  geom_line(
    data = plotdata_df,
    aes(x = .data[[protein_colname]], y = yhat),
    color = "#C00000",
    linewidth = 1.2 ) +
  # 置信区间带
  geom_ribbon(
    data = plotdata_df,
    aes(x = .data[[protein_colname]], ymin = lower, ymax = upper),
    alpha = 0.15,
    fill = "#C00000") +
  # 参考线
  geom_hline(yintercept = 1, linetype = "dashed", color = "red") +
  # 自定义图例说明
  annotate("text", 
           x = max(plotdata_df[[protein_colname]]) * 0.95,
           y = max(plotdata_df$yhat) * 0.9,
           label = "",
           hjust = 1, size = 3, color = "gray30") +
  labs(
    x = protein_colname,
    y = "Hazard Ratio (95% CI)",
    title = paste(protein_colname)) +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    legend.position = "none",
# ========== 去除背景线条的关键代码 ==========
panel.grid.major = element_blank(),  # 去除主要网格线
panel.grid.minor = element_blank(),  # 去除次要网格线
panel.border = element_blank(),      # 去除边框（可选）
axis.line = element_line(color = "black", linewidth = 0.5)  # 添加坐标轴线
  )
print(p_overlay)

# ========== 提取关键参数 ==========
# 1. ANOVA表（总体和非线性）
anova_table <- anova(Knee_cox_rcs)
# 总体参数
overall_chisq <- anova_table[1, "Chi-Square"]
overall_df <- anova_table[1, "d.f."]
overall_p <- anova_table[1, "P"]
# 非线性参数
nonlinear_chisq <- anova_table[2, "Chi-Square"]
nonlinear_df <- anova_table[2, "d.f."]
nonlinear_p <- anova_table[2, "P"]
# 2. 线性参数
linear_beta <- Knee_cox_rcs$coefficients[protein_colname]
# 计算线性P值（Wald检验）
vcov_matrix <- vcov(Knee_cox_rcs)
linear_se <- sqrt(vcov_matrix[protein_colname, protein_colname])
linear_z <- linear_beta / linear_se
linear_p <- 2 * pnorm(-abs(linear_z))
# 3. 模型LR卡方
lr_chisq <- round(Knee_cox_rcs$stats["Model L.R."], 2)
# ========== 输出结果 ==========
cat("\n===== RCS模型关键参数 =====\n")
cat("总体 P值:", overall_p, "\n")
cat("总体 χ²:", round(overall_chisq, 2), "\n")
cat("\n")
cat("Linear component β:", round(linear_beta, 3), "\n")
cat("Linear component P值:", format.pval(linear_p, digits = 3), "\n")
cat("\n")
cat("Non-linear χ²:", round(nonlinear_chisq, 2), "\n")
cat("Non-linear P值:", nonlinear_p, "\n")
cat("\n")
cat("Model Likelihood Ratio χ²:", lr_chisq, "\n")