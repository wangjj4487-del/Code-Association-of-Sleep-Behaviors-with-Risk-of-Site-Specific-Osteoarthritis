library(ggplot2)  # 提供 geom_histogram()
library(rms)


col_num <- which(names(data_Mpro) == "Cholesterol to Total Lipids in IDL percentage")
print(col_num)


# 获取第44列蛋白质名称
protein_colname <- colnames(data_Mpro)[66]
cat("当前分析蛋白:", protein_colname, "\n")
data_for_rcs <- data_Mpro %>%
  filter(!is.na(.data[[protein_colname]]))
dd <- datadist(data_for_rcs)
options(datadist = "dd")
formula_string <- paste0(
  "Surv(HandOA_followup, HandOA_all == 1) ~ rcs(`",
  protein_colname,"`, 4) + Age + Sex + Ethnicity + Qualification + BMI + Alcohol + Smoking + TDI + HBP + DM + Depression + CHD")
model_formula <- as.formula(formula_string)
# 拟合模型
Hand_cox_rcs <- cph(model_formula, data = data_Mpro, x = TRUE, y = TRUE)
dd <- datadist(data_for_rcs)
options(datadist = "dd")
Hand_cox_rcs <- cph(model_formula,data = data_for_rcs,x = TRUE, y = TRUE)
# ========== 4. 非线性检验 ==========
anova_table <- anova(Hand_cox_rcs)
print(anova_table)

# 1. 基于实际数据范围设置（使用 1%-99% 分位数剔除极端 outliers）
x_min <- quantile(data_Mpro[[protein_colname]], 0.001, na.rm = TRUE)
x_max <- quantile(data_Mpro[[protein_colname]], 0.999, na.rm = TRUE)
cat("代谢物范围:", round(x_min, 3), "到", round(x_max, 3), "\n")


x_min <- 55 # 新的起始点
x_max <- 75 #新的终点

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
plotdata <- Predict(Hand_cox_rcs, 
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
  coord_cartesian(ylim = c(0,3)) +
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
    y = "Hazard Ratio (95% CI)") +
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
anova_table <- anova(Hand_cox_rcs)
# 总体参数
overall_chisq <- anova_table[1, "Chi-Square"]
overall_df <- anova_table[1, "d.f."]
overall_p <- anova_table[1, "P"]
# 非线性参数
nonlinear_chisq <- anova_table[2, "Chi-Square"]
nonlinear_df <- anova_table[2, "d.f."]
nonlinear_p <- anova_table[2, "P"]
# 2. 线性参数
linear_beta <- Hand_cox_rcs$coefficients[protein_colname]
# 计算线性P值（Wald检验）
vcov_matrix <- vcov(Hand_cox_rcs)
linear_se <- sqrt(vcov_matrix[protein_colname, protein_colname])
linear_z <- linear_beta / linear_se
linear_p <- 2 * pnorm(-abs(linear_z))
# 3. 模型LR卡方
lr_chisq <- round(Hand_cox_rcs$stats["Model L.R."], 2)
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