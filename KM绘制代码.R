library(survival)
library(survminer)
library(ragg) 
library(svglite)
library(MatchIt)
library(dplyr)

# 执行倾向性得分匹配
# 注意：确保所有匹配变量都是因子或数值型，没有缺失值
match_formula <- SA ~ Age + Ethnicity_1 + Qualification + Sex + 
  Alcohol + Smoking + TDI + HBP + DM + Depression + CHD

# 执行1:2最近邻匹配（caliper=0.2表示匹配距离限制，可根据需要调整）
match_result <- matchit(
  formula = match_formula,
  data = data2,
  method = "nearest",      # 最近邻匹配
  ratio = 4,               # 1:2匹配
  caliper = 0.2,           # 卡尺值（标准差单位），建议0.1-0.2
  replace = FALSE,         # 不放回抽样
  estimand = "ATT"         # 平均处理效应（处理组）
)

# 4. 查看匹配结果摘要
summary(match_result)

# 5. 提取匹配后的数据
data3 <- match.data(match_result)

# 6. 检查匹配后数据
cat("原始数据人数:", nrow(data2), "\n")
cat("匹配后数据人数:", nrow(data3), "\n")
cat("SA=1人数:", sum(data3$SA == 1), "\n")
cat("SA=0人数:", sum(data3$SA == 0), "\n")

# 7. 检查匹配平衡性（标准化均值差异）
plot(match_result, type = "jitter", interactive = FALSE)
plot(match_result, type = "qq", interactive = FALSE)

# 8. 查看匹配后各变量的平衡情况
summary(match_result, un = FALSE)$sum.matched


table(data2$SA, useNA = "ifany")
# 1. 创建生存对象（确保使用您的实际数据）
surv_obj <- Surv(data3$KneeOA_followup, data3$KneeOA_all == 1)
# 2. 拟合KM曲线（按SA分层）
fit_km <- survfit(
  surv_obj ~ SA, 
  data = data3)
km_plot <- ggsurvplot(
  fit_km,
  data = data3,
  palette = c("#6BAED6", "#d62728"),
  censor = FALSE,           # 关键：去掉删失标记
  pval = FALSE,             # 去掉自动P值
  conf.int = TRUE,
  conf.int.style = "ribbon",
  conf.int.alpha = 0.15,
  size = 1.8,               # 加粗线条
  break.time.by = 2000,
  xlab = "Follow-up Time (Days)",
  ylab = "Survival Probability",
  ylim = c(0.8, 1),
  xlim = c(0, 6000),
  legend = "right",
  legend.labs = c("Control", "SA"),
  risk.table = TRUE,
  risk.table.col = "black",
  risk.table.height = 0.25,
  risk.table.y.text = FALSE, # 减少对象
  risk.table.fontsize = 3.5,
  ggtheme = theme_classic2(base_size = 12))
print(km_plot)
svglite("KM_KOA_SA.svg", width = 10, height = 7)
print(km_plot)
dev.off()



surv_obj <- Surv(data3$HipOA_followup, data3$HipOA_all == 1)
fit_km <- survfit(
  surv_obj ~ SA, 
  data = data3)

km_plot <- ggsurvplot(
  fit_km,
  data = data3,
  palette = c("#6BAED6", "#d62728"),
  censor = FALSE,           # 关键：去掉删失标记
  pval = FALSE,             # 去掉自动P值
  conf.int = TRUE,
  conf.int.style = "ribbon",
  conf.int.alpha = 0.15,
  size = 1.8,               # 加粗线条
  break.time.by = 2000,
  xlab = "Follow-up Time (Days)",
  ylab = "Survival Probability",
  ylim = c(0.9, 1),
  xlim = c(0, 6000),
  legend = "right",
  legend.labs = c("Control", "SA"),
  risk.table = TRUE,
  risk.table.col = "black",
  risk.table.height = 0.25,
  risk.table.y.text = FALSE, # 减少对象
  risk.table.fontsize = 3.5,
  ggtheme = theme_classic2(base_size = 12))
print(km_plot)
svglite("KM_HipOA_SA.svg", width = 10, height = 7)
print(km_plot)
dev.off()

surv_obj <- Surv(data3$HandOA_followup, data3$HandOA_all == 1)
fit_km <- survfit(
  surv_obj ~ SA, 
  data = data3)

km_plot <- ggsurvplot(
  fit_km,
  data = data3,
  palette = c("#6BAED6", "#d62728"),
  censor = FALSE,           # 关键：去掉删失标记
  pval = FALSE,             # 去掉自动P值
  conf.int = TRUE,
  conf.int.style = "ribbon",
  conf.int.alpha = 0.15,
  size = 1.8,               # 加粗线条
  break.time.by = 2000,
  xlab = "Follow-up Time (Days)",
  ylab = "Survival Probability ",
  ylim = c(0.97, 1),
  xlim = c(0, 6000),
  legend = "right",
  legend.labs = c("Control", "SA"),
  risk.table = TRUE,
  risk.table.col = "black",
  risk.table.height = 0.25,
  risk.table.y.text = FALSE, # 减少对象
  risk.table.fontsize = 3.5,
  ggtheme = theme_classic2(base_size = 12)
)

# 备选：如果需要SVG（AI编辑更流畅）
svglite("KM_HandOA_SA.svg", width = 10, height = 7)
print(km_plot)
dev.off()