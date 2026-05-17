# 将BMI转换为因子并合并Underweight
data2$BMI_Three <- factor(data2$BMI, levels = c("Und", "Nor", "Ove", "Obes"))
levels(data2$BMI_Three) <- c("Normal", "Normal", "Overweight", "Obesity")

data2 <- data2 %>%
  mutate(
    # 创建以年为单位的随访时间
    KneeOA_followup_year = KneeOA_followup / 365.25,
    # 重新创建交互项（使用年为单位）
    Snoring_Yes_td = as.numeric(Snoring == "Yes") * KneeOA_followup_year,
    Sleeptime_1_Short_td = as.numeric(Sleeptime_1 == "Short") * KneeOA_followup_year,
    Sleeptime_1_Long_td = as.numeric(Sleeptime_1 == "Long") * KneeOA_followup_year,
    Sleeplessness_Sometimes_td = as.numeric(Sleeplessness == "Sometimes") * KneeOA_followup_year,
    Sleeplessness_Usually_td = as.numeric(Sleeplessness == "Usually") * KneeOA_followup_year)
summary(data2$KneeOA_followup_year)
summary(data2$Snoring_Yes_td)
# 重新拟合模型
# 1. 重新拟合模型（使用不同变量名存储模型对象）
Knee_cox_model_final <- coxph(
  Surv(KneeOA_followup, KneeOA_all == 1) ~ 
    SA + dozing + Nap + 
    # 睡眠变量：主效应 + 时间交互项
    Sleeptime_1 + Sleeptime_1_Short_td + Sleeptime_1_Long_td +
    Sleeplessness + Sleeplessness_Sometimes_td + Sleeplessness_Usually_td +
    Snoring + Snoring_Yes_td +
    Chronotype + GetupMorning + Age + Ethnicity + Qualification + 
    Alcohol + Smoking + TDI + HBP + DM + Depression + 
    strata(BMI_Three, Sex, CHD),
  data = data2,
  x = TRUE, y = TRUE
)
# 2. 提取结果表格（用另一个变量名！）
Knee_cox_table_final <- tidy(Knee_cox_model_final, conf.int = TRUE, exponentiate = TRUE) %>%
  dplyr::select(term, estimate, conf.low, conf.high, p.value) %>%
  rename(
    HR = estimate,
    `95%CI lower` = conf.low,
    `95%CI upper` = conf.high,
    P = p.value )

zph_final <- cox.zph(Knee_cox_model_final)
print(zph_final)

# 关键诊断：看图形，不是看P值
plot(zph_final, var = "Sleeptime_1", lwd = 2, col = "blue")
abline(h = 0, lty = 2, col = "red")

# 添加平滑曲线
lines(lowess(zph_final$x, zph_final$y[, "Sleeptime_1Short"]), 
      col = "darkgreen", lwd = 2)

# 1. 使用分层模型（不加入交互项）
Knee_cox_final <- coxph(
  Surv(KneeOA_followup, KneeOA_all == 1) ~ 
    SA + dozing + Nap + Sleeptime_1 + Sleeplessness + Snoring +
    Chronotype + GetupMorning + Age + Ethnicity + Qualification + 
    Alcohol + Smoking + TDI + HBP + DM + Depression +
    strata(BMI_Three, Sex, CHD),
  data = data2, x = TRUE, y = TRUE)

# 2. PH检验（p值会小，但没关系）
zph_report <- cox.zph(Knee_cox_final)

# 3. 提取结果
Knee_cox_table <- tidy(Knee_cox_final, conf.int = TRUE, exponentiate = TRUE) %>%
  dplyr::select(term, estimate, conf.low, conf.high, p.value) %>%
  rename(HR = estimate, `95%CI lower` = conf.low, `95%CI upper` = conf.high, P = p.value)

# 1. 绘制关键变量的Schoenfeld残差图
pdf("PH_diagnostics.pdf", width = 10, height = 6)
par(mfrow = c(2, 3))

# 方法1：直接索引（推荐）
plot(zph_report, var = "Sleeptime_1", lwd = 2, col = "blue", 
     main = "Sleeptime_1: Schoenfeld Residuals")
abline(h = 0, lty = 2, col = "red")

# 为Short水平添加平滑线（注意双重索引）
lines(lowess(zph_report$x, zph_report$y[, "Sleeptime_1"][, "Short"]), 
      col = "darkgreen", lwd = 2)

# 为Long水平添加平滑线
lines(lowess(zph_report$x, zph_report$y[, "Sleeptime_1"][, "Long"]), 
      col = "orange", lty = 2, lwd = 2)

# 添加图例
legend("topright", 
       legend = c("Short vs Normal", "Long vs Normal"), 
       col = c("darkgreen", "orange"), 
       lty = c(1, 2), lwd = 2)
# 方法2：自动绘制所有水平（推荐用于快速诊断）
pdf("PH_Sleeptime_1.pdf", width = 10, height = 6)
plot(zph_report, var = "Sleeptime_1", lwd = 2, col = "blue", 
     main = "Sleeptime_1: All Levels")
abline(h = 0, lty = 2, col = "red")
dev.off()
# 1. 检查zph_report结构
print("=== zph_report的组成部分 ===")
print(names(zph_report))

print("=== 残差矩阵的维度 ===")
print(dim(zph_report$y))

print("=== 残差矩阵的列名 ===")
print(colnames(zph_report$y))

print("=== 模型系数名称（用于对比） ===")
print(names(coef(Knee_cox_final)))
# 4. 提取并查看睡眠变量结果
sleep_results <- Knee_cox_table_final %>% 
  filter(grepl("Sleeptime|Sleeplessness|Snoring", term))
print(sleep_results, n = 15)

# 5. 检查GLOBAL p值是否>0.05
# 如果global p > 0.05，说明模型整体满足PH假设
# 1. 检查事件发生率
event_rate <- table(data2$KneeOA_all) / nrow(data2)
cat("KneeOA事件发生率:\n")
print(event_rate)

# 2. 检查交互项分布
cat("\n交互项分布:\n")
print(summary(data2[, c("Sleeptime_1_Short_td", "Sleeplessness_Sometimes_td", "Snoring_Yes_td")]))

# 3. 检查原始随访时间单位
cat("\n随访时间分布:\n")
print(summary(data2$KneeOA_followup))

# 4. 验证时间交互项是否正确创建
cat("\n验证交互项:\n")
print(head(data2 %>% dplyr::select(Sleeptime_1, KneeOA_followup_year, Sleeptime_1_Short_td)))



# 1. 创建Landmark数据集（排除2年内发病）
data2_landmark <- data2 %>%
  filter(KneeOA_followup >= 730)  # 只保留随访≥2年的数据

cat("原样本量:", nrow(data2), "\n")
cat("Landmark样本量:", nrow(data2_landmark), "\n")
cat("删除比例:", (1 - nrow(data2_landmark)/nrow(data2))*100, "%\n")

# 验证：检查是否还有2年内事件
check <- data2_landmark %>% filter(KneeOA_followup <= 730)
cat("残留2年内事件:", nrow(check), "(应为0)\n")
# 2. 运行Landmark模型（不再分层，因为PH假设应该满足）
Knee_cox_landmark <- coxph(
  Surv(KneeOA_followup, KneeOA_all == 1) ~ 
    SA + dozing + Nap + Sleeptime_1 + Sleeplessness + Snoring +
    Chronotype + GetupMorning + Age + Ethnicity + Qualification + 
    Alcohol + Smoking + TDI + HBP + DM + Depression,
  data = data2_landmark,
  x = TRUE, y = TRUE)
# 3. PH检验）
zph_landmark <- cox.zph(Knee_cox_landmark)
print(zph_landmark)
# 4. 提取Landmark结果
landmark_table <- tidy(Knee_cox_landmark, conf.int = TRUE, exponentiate = TRUE) %>%
  dplyr::select(term, estimate, conf.low, conf.high, p.value) %>%
  rename(HR = estimate, `95%CI lower` = conf.low, `95%CI upper` = conf.high, P = p.value)
print(landmark_table)


# 为Landmark模型生成PH诊断图
# 加载必要的包
# 加载必要的包
library(survival)
library(survminer)

# 调试：首先检查变量名是否正确
print("可用的变量名：")
print(names(zph_landmark$var))  # 查看cox.zph对象中的变量名

# 确保sleep_vars中的变量都在模型中
sleep_vars <- c("Sleeptime_1", "Sleeplessness", "Snoring", 
                "SA", "dozing", "Nap", "Chronotype", "GetupMorning")

# 检查变量是否存在
actual_vars <- intersect(sleep_vars, names(zph_landmark$var))
if(length(actual_vars) != length(sleep_vars)) {
  missing_vars <- setdiff(sleep_vars, names(zph_landmark$var))
  warning(paste("以下变量不存在:", paste(missing_vars, collapse = ", ")))
}

# 1. Schoenfeld残差图（修正版）
par(mfrow = c(2, 4))  # 2行4列布局
for(var in actual_vars) {
  plot(zph_landmark, 
       var = var,  # 关键修改：使用var参数
       main = paste(var, "的Schoenfeld残差"),
       xlab = "时间",
       ylab = "残差",
       las = 1)
  abline(h = 0, col = 'red', lty = 2, lwd = 2)
}
par(mfrow = c(1, 1))  # 重置布局

# 2. 缩放Schoenfeld残差图（带平滑曲线）
par(mfrow = c(2, 4))
for(var in actual_vars) {
  plot(zph_landmark, 
       var = var,
       main = paste(var, "的缩放残差"),
       xlab = "时间",
       ylab = "缩放残差",
       smooth = TRUE,  # 添加平滑曲线
       lwd = 2,
       las = 1)
  abline(h = 0, col = 'red', lty = 2, lwd = 2)
}
par(mfrow = c(1, 1))

# 3. 使用 survminer 绘制（推荐）
# 这会生成更美观的图形
ggcoxzph(zph_landmark, 
         var = actual_vars,
         caption = "Landmark模型睡眠行为的PH假设检验",
         legend.labs = actual_vars) +
  theme_bw() +
  theme(plot.caption = element_text(hjust = 0.5, face = "bold"))

# 4. 单独绘制问题变量（Sleeptime_1, Sleeplessness）
# 为PH假设存疑的变量创建详细诊断
problem_vars <- c("Sleeptime_1", "Sleeplessness")

pdf("Problematic_Vars_Detailed_Diagnostics.pdf", width = 10, height = 6)
for(var in problem_vars) {
  if(var %in% actual_vars) {
    # 详细Schoenfeld图
    plot(zph_landmark, 
         var = var,
         main = paste(var, " - 详细PH诊断"),
         xlab = "随访时间",
         ylab = "缩放Schoenfeld残差",
         smooth = TRUE,
         lwd = 2,
         col = "steelblue",
         las = 1)
    abline(h = 0, col = 'red', lty = 2, lwd = 2)
    
    # 添加p值注释
    pval <- zph_landmark$table[var, "p"]
    legend("topright", 
           legend = paste("p =", round(pval, 4)),
           bty = "n", 
           text.col = "red",
           cex = 1.2)
  }
}
dev.off()

# 5. 残差vs时间散点图（手动提取）
# 如果plot函数仍有问题的备用方案
pdf("Manual_Schoenfeld_Residuals.pdf", width = 12, height = 10)
par(mfrow = c(2, 4))
for(var in actual_vars) {
  # 手动提取残差和时间
  resids <- residuals(zph_landmark, "scaledschoenfeld")[, var]
  times <- zph_landmark$y[, "time"]
  
  plot(times, resids,
       main = paste(var, "残差散点图"),
       xlab = "时间",
       ylab = "缩放残差",
       pch = 19,
       col = rgb(0.2, 0.4, 0.8, 0.6),
       las = 1)
  
  # 添加loess平滑曲线
  if(length(unique(times)) > 5) {
    lines(lowess(times, resids), col = "red", lwd = 2)
  }
  abline(h = 0, col = 'darkgreen', lty = 2, lwd = 2)
}
par(mfrow = c(1, 1))
dev.off()

# 6. 检查zph对象结构（调试信息）
print("\n=== cox.zph对象结构 ===")
print(str(zph_landmark))
print("\n=== PH检验结果表 ===")
print(zph_landmark$table)




# ===== 第一步：检查基础模型 =====
print("=== 检查Cox模型 ===")
print(class(Knee_cox_landmark))
print(summary(Knee_cox_landmark))
print("模型公式：")
print(Knee_cox_landmark$formula)

# ===== 第二步：检查数据 =====
print("=== 检查数据 ===")
print("数据维度：")
print(dim(data2_landmark))
print("前几行数据：")
print(head(data2_landmark))

print("因变量分布：")
print(table(KneeOA_all = data2_landmark$KneeOA_all))
print(summary(data2_landmark$KneeOA_followup))

# ===== 第三步：重新运行PH检验（带错误捕获）=====
print("\n=== 重新生成PH检验 ===")
tryCatch({
  zph_landmark_new <- cox.zph(Knee_cox_landmark)
  print("cox.zph 成功运行")
  print(class(zph_landmark_new))
  print("PH检验结果：")
  print(zph_landmark_new$table)
}, error = function(e) {
  print(paste("错误信息：", e$message))
})

# ===== 第四步：检查对象结构 =====
print("\n=== 对象结构分析 ===")
print("对象名称：")
print(names(zph_landmark))

print("对象类别：")
print(class(zph_landmark))

print("对象结构：")
print(str(zph_landmark))

# ===== 第五步：检查变量是否存在 =====
sleep_vars <- c("Sleeptime_1", "Sleeplessness", "Snoring", 
                "SA", "dozing", "Nap", "Chronotype", "GetupMorning")

print("\n=== 检查变量是否存在于数据中 ===")
for(var in sleep_vars) {
  if(var %in% names(data2_landmark)) {
    print(paste("✓", var, "存在"))
  } else {
    print(paste("✗", var, "不存在"))
  }
}

print("\n=== 检查变量是否存在于模型中 ===")
model_vars <- names(Knee_cox_landmark$coefficients)
for(var in sleep_vars) {
  if(var %in% model_vars) {
    print(paste("✓", var, "在模型系数中"))
  } else {
    print(paste("✗", var, "不在模型系数中"))
  }
}
# ===== 完整诊断代码（可直接运行）=====

# 1. 重新生成PH检验（确保安全）
print("重新生成PH检验...")
zph_landmark <- cox.zph(Knee_cox_landmark, transform = "km")  # 使用Kaplan-Meier变换

# 2. 检查PH检验对象
print("PH检验汇总：")
print(zph_landmark$table)

# 3. 查看模型中实际的系数名（关键步骤）
print("\n模型中的实际系数名：")
model_coef_names <- names(Knee_cox_landmark$coefficients)
print(model_coef_names)

# 4. 识别睡眠相关变量（包括因子转换后的）
sleep_patterns <- c("SA", "dozing", "Nap", "Sleeptime_1", 
                    "Sleeplessness", "Snoring", "Chronotype", "GetupMorning")

# 找出所有匹配的系数（包括因子转换后的）
sleep_coefs <- model_coef_names[grep(
  paste(sleep_patterns, collapse = "|"), 
  model_coef_names
)]
print("\n识别出的睡眠相关系数：")
print(sleep_coefs)

# 5. 绘制PH诊断图（核心代码）
pdf("Landmark_PH_Diagnostics_Complete.pdf", width = 14, height = 10)

# 5.1 Schoenfeld残差图（带平滑曲线）
par(mfrow = c(3, 3))
for(coef in sleep_coefs) {
  plot(zph_landmark, 
       var = coef,
       main = paste("Schoenfeld残差:", coef),
       xlab = "随访时间",
       ylab = "残差值",
       las = 1,
       lwd = 1.5,
       col = "steelblue")
  abline(h = 0, col = 'red', lty = 2, lwd = 2)
}
mtext("Landmark模型 - Schoenfeld残差诊断", 
      outer = TRUE, line = -2, cex = 1.5, font = 2)

# 5.2 缩放Schoenfeld残差图（更敏感）
par(mfrow = c(3, 3))
for(coef in sleep_coefs) {
  plot(zph_landmark, 
       var = coef,
       main = paste("缩放残差:", coef),
       xlab = "随访时间",
       ylab = "缩放残差",
       smooth = TRUE,  # 关键：显示平滑趋势
       lwd = 1.5,
       col = "darkgreen",
       las = 1)
  abline(h = 0, col = 'red', lty = 2, lwd = 2)
  
  # 添加p值
  pval <- zph_landmark$table[coef, "p"]
  legend("topright", 
         legend = paste("p =", sprintf("%.4f", pval)),
         bty = "n", 
         text.col = ifelse(pval < 0.05, "red", "darkblue"),
         cex = 0.9)
}
mtext("Landmark模型 - 缩放Schoenfeld残差（带平滑曲线）", 
      outer = TRUE, line = -2, cex = 1.5, font = 2)

# 5.3 问题变量详细分析
par(mfrow = c(2, 2))
problem_coefs <- sleep_coefs[sleep_coefs %in% c("Sleeptime_1", "Sleeplessness", "Snoring")]
for(coef in problem_coefs) {
  # 详细诊断图
  plot(zph_landmark, 
       var = coef,
       main = paste(coef, "详细PH诊断"),
       xlab = "随访时间",
       ylab = "缩放残差",
       smooth = TRUE,
       lwd = 2,
       col = "purple",
       las = 1)
  grid()  # 添加网格
  abline(h = 0, col = 'red', lty = 2, lwd = 2)
  
  # 标注危险区域
  pval <- zph_landmark$table[coef, "p"]
  if(pval < 0.05) {
    rect(par("usr")[1], par("usr")[3], 
         par("usr")[2], par("usr")[4], 
         border = "red", lwd = 3)
    mtext("⚠️ 违反PH假设", side = 3, line = 0.5, col = "red", cex = 1.2)
  }
}
dev.off()

# 6. 使用survminer绘制（如果可用）
if(require(survminer)) {
  print("使用survminer生成图形...")
  
  # 为问题变量创建详细图
  for(coef in problem_coefs) {
    # 单独PDF文件
    pdf(paste0("Detailed_", coef, "_PH_Diagnostic.pdf"), width = 8, height = 6)
    ggcoxzph(zph_landmark, 
             var = coef,
             caption = paste("Landmark模型 -", coef, "的PH假设检验"),
             plot = "schoenfeld") +
      theme_bw() +
      theme(plot.caption = element_text(hjust = 0.5, face = "bold", size = 12))
    dev.off()
  }
  
  # 所有睡眠变量的组合图
  pdf("All_Sleep_PH_Diagnostics_GGPlot.pdf", width = 14, height = 10)
  ggcoxzph(zph_landmark, 
           var = sleep_coefs,
           caption = "Landmark模型 - 所有睡眠行为的PH假设检验") +
    theme_bw() +
    theme(strip.text = element_text(size = 10, face = "bold"),
          plot.caption = element_text(hjust = 0.5, face = "bold", size = 14))
  dev.off()
}

# 7. 生成HTML报告（可选）
if(require(ReporteRs)) {
  doc <- docx(title = "Landmark模型PH假设检验报告")
  doc <- addParagraph(doc, "Cox比例风险模型假设检验结果")
  doc <- addParagraph(doc, paste("样本量:", Knee_cox_landmark$n))
  doc <- addFlexTable(doc, zph_landmark$table)
  writeDoc(doc, "PH_Assumption_Report.docx")
}

# 8. 关键解读总结
cat("\n" , paste(rep("=", 60), collapse = ""), "\n")
cat("PH假设检验解读总结\n")
cat(paste(rep("=", 60), collapse = ""), "\n")

for(coef in sleep_coefs) {
  pval <- zph_landmark$table[coef, "p"]
  status <- if(pval < 0.01) "⚠️⚠️ 严重违反" else 
    if(pval < 0.05) "⚠️ 中度违反" else "✅ 通过"
  cat(sprintf("%-20s: p = %8.4f  %s\n", coef, pval, status))
}
cat(paste(rep("=", 60), collapse = ""), "\n")