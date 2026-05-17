library(dplyr)
library(ggplot2)
library(ggsci)  # 用于配色

data_P <- data_P_1
target_protein <- names(data_P)[1284]
cat("目标蛋白:", target_protein, "\n") 

#---Sleeplessness--------
data_P <- data_P_1
data_P <- data_P %>%
  filter(Sleeplessness != "Do not know" & Sleeplessness != "Prefer not to answer")
data_P <- data_P %>% 
  mutate(
    Hope = case_when(
      Sleeplessness %in% c( "Usually", "Sometimes") ~ "1",
      Sleeplessness == "Never/rarely"~ "0",
      TRUE       ~  NA_character_),
    Hope = factor(Hope,levels = c("0", "1")))

#--SA---------
data_P <- data_P_1
data_P <- data_P %>%
  filter(Sleeplessness != "Do not know" & Sleeplessness != "Prefer not to answer")
data_P <- data_P %>% 
  mutate(
    Hope = case_when(
      SA == "1" ~ "1",
      SA == "0"~ "0",
      TRUE       ~  NA_character_))

#-- Sleep duration----------
data_P <- data_P_1
data_P <- data_P %>%
  filter(Sleeptime != "Do not know" & Sleeptime != "Prefer not to answer" & Sleeptime != "")
data_P <- data_P %>% 
  mutate(
    Sleeptime_num = as.numeric(as.character(Sleeptime)),   # 先真正变成数值
    Hope = case_when(
      is.na(Sleeptime_num)                ~ NA_character_,
      Sleeptime_num >= 7  ~ "0",
      Sleeptime_num <  7  ~"1"),
    Hope = factor(Hope,
                  levels = c("0", "1")) )

#-Getupinthemorning------------------
data_P <- data_P_1
data_P <- data_P %>%
  filter(GetupMorning != "Do not know" & GetupMorning != "Prefer not to answer"& GetupMorning != "")
table(data_P$GetupMorning, useNA = "ifany")
data_P <- data_P %>% 
  mutate(Hope = case_when(
    GetupMorning %in% c( "Not very easy", "Not at all easy") ~ "1",
    GetupMorning %in% c( "Very easy", "Fairly easy") ~ "0",
    TRUE       ~  NA_character_),
    Hope = factor(Hope,levels = c("0", "1")))

#--Chronotype-------------
data_P <- data_P_1
data_P <- data_P %>%
  filter(Chronotype != "Do not know" & Chronotype != "Prefer not to answer" & Chronotype != "")
data_P <- data_P %>%
  mutate(Hope = case_match(Chronotype,
                           "More a 'morning' than 'evening' person"   ~ "0",
                           "More an 'evening' than a 'morning' person" ~ "0",
                           "Definitely a 'morning' person"            ~ "1",
                           "Definitely an 'evening' person"           ~ "0",
                           .default = Chronotype),
         Hope = factor(Hope, levels = c("0","1")))
 table(data_P$Hope, useNA = "ifany")

 data_P <- data_P %>%
   filter(dozing != "Do not know" & dozing != "Prefer not to answer" & dozing != "")
 
 
 
trajectory_data <- data_P %>%
  filter(
    KneeOA_all == 1,  # 仅分析未来会发生OA的病例（回顾性轨迹）
    !is.na(!!sym(target_protein)),  # CRTAC1无缺失
    !is.na(KneeOA_followup)
  ) %>%
  mutate(
    # 转换随访时间为年（如果原单位是天）
    years_before_OA = - (KneeOA_followup / 365.25))
# 步骤2：Z-score标准化（以Never/rarely组为参考）
# 计算对照组的均值和标准差作为参考
ref_stats <- trajectory_data %>%
  filter(Hope == 0) %>%
  summarise(
    ref_mean = mean(!!sym(target_protein), na.rm = TRUE),
    ref_sd   = sd(!!sym(target_protein), na.rm = TRUE) )
trajectory_data <- trajectory_data %>%
  mutate(
    z_score = (!!sym(target_protein) - ref_stats$ref_mean) / ref_stats$ref_sd,
    # 标记异常阈值（参考原文：|Z| > 0.25视为异常）
    abnormal = abs(z_score) > 0.25)

# 步骤3：LOESS局部加权回归（分别拟合两组轨迹）
# 按睡眠分组计算LOESS拟合值用于绘图
loess_data <- trajectory_data %>%
  group_by(Hope) %>%
  group_modify(~ {
    # 确保有足够数据点（至少30个）
    if (nrow(.x) < 30) return(tibble())
    # 按时间排序
    df <- arrange(.x, years_before_OA)
    # LOESS拟合（span控制平滑度，0.75较平滑）
    fit <- loess(z_score ~ years_before_OA, data = df, span = 0.75, degree = 2)
    # 生成预测时间点（从诊断前15年到诊断时）
    time_grid <- seq(max(-15, min(df$years_before_OA)), 0, by = 0.5)
    pred <- predict(fit, newdata = data.frame(years_before_OA = time_grid), se = TRUE)
    tibble(
      years_before_OA = time_grid,
      z_score_fitted = pred$fit,
      z_score_se = pred$se.fit,
      n = nrow(df)) }) %>%ungroup()

# 步骤4：统计检验（比较两组在特定时间点的差异）
# 计算诊断前5年、10年的组间差异
time_points <- c(-5, -10)
comparison_stats <- lapply(time_points, function(t) {
  # 取t±1年窗口内的数据
  window_data <- trajectory_data %>%
    filter(years_before_OA >= (t-1) & years_before_OA <= (t+1))
  
  if (nrow(window_data) < 10) return(NULL)
  
  # Wilcoxon检验或t检验
  test <- wilcox.test(
    z_score ~ Hope,  data = window_data, exact = FALSE )
  tibble(
    time_point = t,
    median_expose = median(window_data$z_score[window_data$Hope==1], na.rm=T),
    median_control = median(window_data$z_score[window_data$Hope==0], na.rm=T),
    p_value = test$p.value
  )}) %>% bind_rows()

print(comparison_stats)

# 步骤5：可视化（类似原文Figure 2风格）
p_trajectory <- ggplot() +
  # 置信区间带
  geom_ribbon(
    data = loess_data,
    aes(x = years_before_OA, ymin = z_score_fitted - 1.96*z_score_se, 
        ymax = z_score_fitted + 1.96*z_score_se, fill = Hope),
    alpha = 0.2
  ) +
  # LOESS拟合线
  geom_line(
    data = loess_data,
    aes(x = years_before_OA, y = z_score_fitted, color = Hope),
    size = 1.2
  ) +
  # 实际散点（半透明）
  geom_point(
    data = trajectory_data,
    aes(x = years_before_OA, y = z_score, color = Hope),
    alpha = 0.15, size = 1
  ) +
  # 参考线
  geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
  geom_hline(yintercept = c(-0.25, 0.25), linetype = "dotted", color = "gray50") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "red") +  # 诊断时点
  
  # 坐标轴（X轴反向：诊断前时间在左侧）
  scale_x_continuous(
    breaks = c(-15, -10, -5, 0),           # 从左到右：诊断前15年 → 诊断时
    labels = c("-15", "-10", "-5", "Diag.")      # 标签显示为数字（或改为 c("15 yr", "10 yr", "5 yr", "Diag.")）
   # ,expand = c(0, 0)                       # 可选：移除坐标轴两端空白，使-15紧贴Y轴
  ) +

  scale_color_nejm(name = "Hope") +  # NEJM配色
  scale_fill_nejm(guide = "none") +
  
  # 标签与主题
  labs(
    title = "Trajectory of CRTAC1 before OA Diagnosis",
    subtitle = paste0("Reference: Never/rarely group (mean=", round(ref_stats$ref_mean, 2), ")"),
    x = "Years before OA diagnosis",
    y = "Z-score (SD units relative to Never/rarely)",
    caption = "Shaded area: 95% CI; Dotted lines: |Z| = 0.25 threshold"
  ) +
  theme_bw() +
  theme(
    legend.position = c(0.2, 0.8),
    legend.background = element_rect(fill = "white", color = "gray80"),
    panel.grid.minor = element_blank()
  ) +
  # 添加统计注释
  annotate("text", x = -10, y = max(trajectory_data$z_score)*0.9, 
           label = paste0("Usually vs Never/rarely\np at 10 yr = ", 
                          format(comparison_stats$p_value[1], digits=2)), 
           size = 3.5, hjust = 0)

print(p_trajectory)
# 步骤6：量化"提前恶化"时间（识别交叉点或达到阈值的时间）
# 找出Usually组首次达到Z > 0.25的时间
first_abnormal <- trajectory_data %>%
  filter(Hope == 1, z_score > 0.25) %>%
  summarise(
    median_time = median(years_before_OA, na.rm = TRUE),
    n_abnormal = n(),
    percent_abnormal = n() / nrow(filter(trajectory_data, Hope == 1)) * 100)

cat(sprintf("\n失眠组(Usually)：\n"), 
    sprintf("中位首次异常时间: %.1f年前\n", abs(first_abnormal$median_time)),
    sprintf("异常比例: %.1f%%\n", first_abnormal$percent_abnormal))

# 比较两组AUC（曲线下面积，反映累积暴露）
# 计算从诊断前15年到诊断时的Z-score曲线下面积
auc_analysis <- trajectory_data %>%
  filter(years_before_OA >= -15) %>%  # 限制15年窗口
  group_by(Sleeplessness, participant_id) %>%
  arrange(years_before_OA) %>%
  summarise(
    auc_zscore = sum(diff(years_before_OA) * zoo::rollmean(z_score, 2), na.rm = TRUE),
    .groups = "drop"
  ) %>%
  group_by(Sleeplessness) %>%
  summarise(
    mean_auc = mean(auc_zscore, na.rm = TRUE),
    se_auc = sd(auc_zscore, na.rm = TRUE)/sqrt(n())
  )

print(auc_analysis)
