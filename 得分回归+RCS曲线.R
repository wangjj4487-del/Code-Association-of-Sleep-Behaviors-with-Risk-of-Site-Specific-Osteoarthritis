data3 <- data2
data3 <- data3 %>%
  mutate(Sleeptime_1 = case_when(
    Sleeptime_1 == "Short" ~ "Short",
    Sleeptime_1 %in% c("Normal", "Long") ~ "Normal"))
table(data3$Sleeptime_1, useNA = "ifany")

data3 <- data3 %>%
  mutate(Sleeplessness = case_when(
    Sleeplessness == "Never/rarely" ~ "No",
    Sleeplessness %in% c("Usually", "Sometimes") ~ "Yes"))
table(data3$Sleeplessness, useNA = "ifany")

data3 <- data3 %>%
  mutate(Chronotype = case_when(
    Chronotype %in% c("Definitely an 'evening' person", "More an 'evening' than a 'morning' person","More a 'morning' than 'evening' person") ~ "No",
    Chronotype == "Definitely a 'morning' person" ~ "Yes"))
table(data3$Chronotype, useNA = "ifany")

data3 <- data3 %>%
  mutate(dozing = case_when(
    dozing == "Never/rarely"  ~ "No",
    dozing %in% c("Often/All", "Sometimes") ~ "Yes"))
table(data3$dozing, useNA = "ifany")

data3 <- data3 %>%
  mutate(GetupMorning = case_when(
    GetupMorning %in% c("Very easy", "Fairly easy") ~ "No",
    GetupMorning %in% c("Not very easy", "Not at all easy") ~ "Yes"))
table(data3$GetupMorning, useNA = "ifany")

table(data3$Snoring, useNA = "ifany")


table(data3$BMI_level, useNA = "ifany")

data3$BMI <- factor(data3$BMI, levels = c("Nor", "Ove", "Obes", "Und"))
contrasts(data3$BMI) <- contr.treatment
Knee_cox <- coxph(
  Surv(KneeOA_followup, KneeOA_all == 1) ~
    SA + Sleeptime_1+Chronotype+dozing +Sleeplessness+Snoring+Nap+GetupMorning+
    Age + Sex + Ethnicity + Qualification + BMI_level + Alcohol + Smoking + 
    TDI +  HBP + DM + Depression + CHD,
  data = data3)
Knee_cox <- tidy(Knee_cox, conf.int = TRUE, exponentiate = TRUE) |>
  dplyr::select(term, estimate, conf.low, conf.high, p.value) |>
  rename(HR = estimate,
         `95%CI lower` = conf.low,
         `95%CI upper` = conf.high,
         P      = p.value)
print(Knee_cox)
write_xlsx(Knee_cox,"/Users/macbookair2025/desktop/数据/非组学/Knee_cox.xlsx")

Hip_cox <- coxph(
  Surv(HipOA_followup, HipOA_all == 1) ~
    SA + dozing +Nap+Sleeptime_1+Sleeplessness+Snoring+Chronotype+GetupMorning+
    Age + Sex + Ethnicity + Qualification + BMI + Alcohol + Smoking + Center+
    TDI +  HBP + DM + Depression + CHD,
  data = data3)
Hip_cox <- tidy(Hip_cox, conf.int = TRUE, exponentiate = TRUE) |>
  dplyr::select(term, estimate, conf.low, conf.high, p.value) |>
  rename(HR = estimate,
         `95%CI lower` = conf.low,
         `95%CI upper` = conf.high,
         P      = p.value)
print(Hip_cox)
write_xlsx(Hip_cox,"/Users/macbookair2025/desktop/数据/非组学/Hip_cox.xlsx")

Hand_cox <- coxph(
  Surv(HandOA_followup, HandOA_all == 1) ~
    SA + dozing +Nap+Sleeptime_1+Sleeplessness+Snoring+Chronotype+GetupMorning+
    Age + Sex + Ethnicity + Qualification + BMI + Alcohol + Smoking + Center+
    TDI +  HBP + DM + Depression + CHD, data = data3)
Hand_cox <- tidy(Hand_cox, conf.int = TRUE, exponentiate = TRUE) |>
  dplyr::select(term, estimate, conf.low, conf.high, p.value) |>
  rename(HR = estimate,
         `95%CI lower` = conf.low,
         `95%CI upper` = conf.high,
         P      = p.value)
print(Hand_cox)
# ── 5. 导出结果 ──
write_xlsx(Hand_cox,"/Users/macbookair2025/desktop/数据/非组学/Hand_cox.xlsx")


#================================
data3 <- data3 %>%
  mutate(
    Sleeptime_score = ifelse(Sleeptime_1 == "Short", 1, 0),
    Sleeplessness_score = ifelse(Sleeplessness == "Yes", 1, 0),
    Chronotype_score = ifelse(Chronotype == "Yes", 1, 0),
    Dozing_score = ifelse(dozing == "Yes", 1, 0),
    GetupMorning_score = ifelse(GetupMorning == "Yes", 1, 0),
    Snoring_score = ifelse(Snoring == "Yes", 1, 0),
    Sleep_risk_score = Sleeptime_score + Sleeplessness_score + Chronotype_score + 
      Dozing_score + GetupMorning_score + Snoring_score )
table(data3$Sleep_risk_score, useNA = "ifany")
library(dplyr)
sum(data3$HandOA_all ==1)
data3 <- data3 %>%
  mutate(
    Sleep_risk_level = case_when(
      Sleep_risk_score %in% c(0, 1) ~ "Level1",
      Sleep_risk_score %in% c(2, 3) ~ "Level2",
      Sleep_risk_score %in% c(4, 5, 6) ~ "Level3" ),
    Sleep_risk_level = factor(Sleep_risk_level, 
                              levels = c("Level1", "Level2", "Level3"),
                              ordered = TRUE))
table(data3$MET_level, useNA = "ifany")
table(data3$Sleep_risk_level, data3$HandOA_all)
sum(data4$KneeOA_all)
sum(data4$HipOA_all)
sum(data4$HandOA_all)

contrasts(data3$Sleep_risk_level) <- contr.treatment

data4 <- data3[!is.na(data3$MET), ]
data4 <- data4 %>% 
  mutate(
    MET = as.numeric(as.character(MET)),
    MET_level = case_when(
      is.na(MET)                        ~ NA_character_,
      MET <  600                        ~ "Lo",
      MET <= 3000                       ~ "Me",
      MET >  3000                       ~ "Hi"
    ),
    MET_level = factor(MET_level,
                       levels = c("Lo", "Me", "Hi")))
table(data4$MET_level, useNA = "ifany")
table(data4$Sleep_risk_level, useNA = "ifany")

table(data4$Sleep_risk_level, data4$KneeOA_all)
table(data4$Sleep_risk_level, data4$HipOA_all)
table(data4$Sleep_risk_level, data4$HandOA_all)



data4 <- data3 %>%
  filter(
    (is.na(KneeOA_followup) | KneeOA_followup > 730),
    (is.na(HipOA_followup) | HipOA_followup > 730),
    (is.na(HandOA_followup) | HandOA_followup > 730) )

Knee_cox <- coxph(
  Surv(KneeOA_followup, KneeOA_all == 1) ~
    Sleep_risk_score+
    Age + Sex + Ethnicity + Qualification + BMI + Alcohol + Smoking +
    TDI +  HBP + DM + Depression + CHD,
  data = data4)
Knee_cox <- tidy(Knee_cox, conf.int = TRUE, exponentiate = TRUE) |>
  dplyr::select(term, estimate, conf.low, conf.high, p.value) |>
  rename(HR = estimate,
         `95%CI lower` = conf.low,
         `95%CI upper` = conf.high,
         P      = p.value)
print(Knee_cox)
write_xlsx(Knee_cox,"/Users/macbookair2025/desktop/数据/非组学/Knee_cox.xlsx")

Hip_cox <- coxph(
  Surv(HipOA_followup, HipOA_all == 1) ~
    Sleep_risk_score+
    Age + Sex + Ethnicity + Qualification + BMI + Alcohol + Smoking +
    TDI +  HBP + DM + Depression + CHD,
  data = data4)
Hip_cox <- tidy(Hip_cox, conf.int = TRUE, exponentiate = TRUE) |>
  dplyr::select(term, estimate, conf.low, conf.high, p.value) |>
  rename(HR = estimate,
         `95%CI lower` = conf.low,
         `95%CI upper` = conf.high,
         P      = p.value)
print(Hip_cox)
write_xlsx(Hip_cox,"/Users/macbookair2025/desktop/数据/非组学/Hip_cox.xlsx")

Hand_cox <- coxph(
  Surv(HandOA_followup, HandOA_all == 1) ~
    Sleep_risk_score+
    Age + Sex + Ethnicity + Qualification + BMI + Alcohol + Smoking +
    TDI +  HBP + DM + Depression + CHD, data = data4)
Hand_cox <- tidy(Hand_cox, conf.int = TRUE, exponentiate = TRUE) |>
  dplyr::select(term, estimate, conf.low, conf.high, p.value) |>
  rename(HR = estimate,
         `95%CI lower` = conf.low,
         `95%CI upper` = conf.high,
         P      = p.value)
print(Hand_cox)
# ── 5. 导出结果 ──
write_xlsx(Hand_cox,"/Users/macbookair2025/desktop/数据/非组学/Hand_cox.xlsx")





# 加载包
library(rms)
library(survival)
library(dplyr)
library(broom)
library(ggplot2)

data3 <- data3 %>% dplyr::select(-c(KneeOA, HipOA, HandOA))
# 1. 设置数据分布(RCS必需)
dd <- datadist(data3)
options(datadist = "dd")
colnames(data3)
# 2. 拟合RCS Cox模型 (4个节点，3个自由度)
Knee_cox_rcs <- cph(
  Surv(KneeOA_followup, KneeOA_all == 1) ~
    rcs(Sleep_risk_score, 4) +  # 4个节点=3个df，适合0-6分范围
    Age + Sex + Ethnicity + Qualification + BMI + Alcohol + Smoking + Center +
    TDI + HBP + DM + Depression + CHD,
  data = data3,
  x = TRUE, y = TRUE  # 必需，用于后续预测
)

# 3. 非线性检验
print(anova(Knee_cox_rcs))  # 查看Sleep_risk_score的Nonlinear P值

# 4. 生成预测值用于作图
# 在Sleep_risk_score全范围内预测HR
predict_data <- data.frame(
  Sleep_risk_score = seq(0, 6, by = 0.1))
# 生成预测值（自动使用datadist中的参考值）
plotdata <- Predict(Knee_cox_rcs, 
                    Sleep_risk_score, 
                    fun = exp,  # 自动取指数得到HR
                    ref.zero = TRUE)  # 以Sleep_risk_score=0为参考
# 转换为data.frame用于ggplot
plotdata_df <- as.data.frame(plotdata)
# 绘制RCS曲线
ggplot(plotdata_df, aes(x = Sleep_risk_score, y = yhat)) +  
  geom_line(color = "#0073C2", linewidth = 1.2) +  # 改为linewidth
  geom_ribbon(aes(ymin = lower, ymax = upper), 
              alpha = 0.2, fill = "#0073C2") +
  geom_hline(yintercept = 1, linetype = "dashed", color = "red") +
  labs(x = "Sleep Risk Score", 
       y = "Hazard Ratio (95% CI)",
       title = "Sleep Risk Score-KneeOA") +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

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
linear_beta <- Hand_cox_rcs$coefficients["Sleep_risk_score"]
# 计算线性P值（Wald检验）
vcov_matrix <- vcov(Hand_cox_rcs)
linear_se <- sqrt(vcov_matrix["Sleep_risk_score", "Sleep_risk_score"])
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