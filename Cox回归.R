# 加载janitor包
install.packages("dplyr")
install.packages("tidyr")
install.packages("writexl")
install.packages("purrr")
install.packages("broom")
install.packages("MatchIt")
install.packages("writexl") 
install.packages("broom") 
install.packages("furrr") 
install.packages("progressr") 
library(furrr)
library(progressr) 
library(broom)
library(writexl)
library(MatchIt)
library(purrr)
library(writexl)
library(rms)
library(janitor)
library(tidyr)
library(dplyr)
library(lubridate)
library(MASS)
library(stringr)
library(broom)
library(survival)
library(DescTools)
library(MatchIt)
library(readr)
library(openxlsx)

data2 <- data
# 修改列名
colnames(data2)
colnames(data_M_copy)[c(11)] <- "Chronotype"
rm(data7_5)
# 更改列名，清洗协变量
#------------------------------------
# Age----------
data2 <- data2[!is.na(data2$Age), ]
data2 <- subset(data2, Age >= 40)
table(data2$Age, useNA = "ifany")
mean_age <- mean(data2$HandOA_years, na.rm = TRUE)
print(mean_age)
sd_age <- sd(data2$Age, na.rm = TRUE)
print(sd_age)
# Sex---------
data2 <- data2[!is.na(data2$Sex), ]
table(data2$Sex, useNA = "ifany")
215021/(174473+215021)
# 将所有随访时间转换为年
data2$HandOA_years <- data2$HandOA_followup / 365.25
data2$HipOA_years <- data2$HipOA_followup / 365.25
data2$HandOA_years <- data2$HandOA_followup / 365.25
# 13.5、13.7、13.9
summary(data2$HandOA_all)
sum(data2$HandOA_all==1, na.rm = TRUE)
sum(data2$HipOA_all==1, na.rm = TRUE)
sum(data2$HandOA_all==1, na.rm = TRUE)
# Ethnicity------
data2 <- data2[!is.na(data2$Ethnicity), ]
data2 <- subset(data2,
  !Ethnicity %in% c("Do not know", "Prefer not to answer") & !is.na(Ethnicity))
table(data2$Ethnicity, useNA = "ifany")
# 生成新的五类White / Asian / Black / Mixed / Others
data2 <- data2 %>% 
  mutate(Ethnicity = factor(
    case_when(
      Ethnicity %in% c("British", "Any other white background",
                       "Irish", "White")                        ~ "White",
      Ethnicity %in% c("Indian", "Pakistani", "Bangladeshi", "Chinese",
                       "Asian or Asian British",
                       "Any other Asian background")            ~ "Asian",
      Ethnicity %in% c("African", "Caribbean",
                       "Black or Black British",
                       "Any other Black background")            ~ "Black",
      Ethnicity %in% c("Mixed", "Any other mixed background",
                       "White and Asian", "White and Black African",
                       "White and Black Caribbean")             ~ "Mixed",
      TRUE                                                     ~ "Others"
    ),
    levels = c("White", "Asian", "Black", "Mixed", "Others")
  ))
table(data2$Ethnicity, useNA = "ifany")

# Qualification--------
data2 <- subset(data2,
   !Qualification %in% c("Do not know", "Prefer not to answer") & !is.na(Qualification))
# 简化
data2 <- data2 %>%
  mutate(
    Qualification = case_when(
      str_detect(Qualification, "College or University degree") ~ "University education",
      TRUE ~ "Less than college"
    )
  )
table(data2$Qualification, useNA = "ifany")

# BMI-----------
data2 <- data2 %>% 
  mutate(
    BMI = case_when(
      BMI < 18.5                      ~ "Und",
      BMI >= 18.5 & BMI < 25          ~ "Nor",
      BMI >= 25   & BMI < 30          ~ "Ove",
      BMI >= 30                       ~ "Obes",
      TRUE                            ~ NA_character_)
    )
data2 <- data2[!is.na(data2$BMI), ]
data2 <- data2 %>% 
  mutate(
    BMI = factor(BMI,
                 levels = c("Nor", "Und", "Ove", "Obes"),
                 ordered = TRUE)
  )
table(data2$BMI, useNA = "ifany")

# Smoking ---------
data2 <- data2 %>%
  filter(Smoking != "" & trimws(Smoking) != "" & Smoking != "Prefer not to answer")
data2 <- within(data2, {
  Smoking <- factor(Smoking,
                    levels = c("Never", "Previous", "Current"))
})
table(data2$Smoking, useNA = "ifany")

# Alcohol---------
data2 <- data2 %>%
  filter(Alcohol != "" & trimws(Alcohol) != "" & Alcohol != "Prefer not to answer")
data2 <- within(data2, {
  Alcohol <- factor(Alcohol,
                    levels = c("Never", "Previous", "Current"))
})
table(data2$Alcohol, useNA = "ifany")

# TDI---------
sum(is.na(data2$TDI))
data2 <- data2 %>%
  filter(TDI != "" & trimws(TDI) != "" & TDI != "Prefer not to answer")
table(data2$TDI, useNA = "ifany")

# Center----------
table(data2$Center, useNA = "ifany")
sum(is.na(data2$Center))
# HBP----------
table(data2$HBP, useNA = "ifany")
# DM----------
table(data2$DM, useNA = "ifany")
# Depression----------
table(data2$Depression, useNA = "ifany")
# CHD----------
table(data2$CHD, useNA = "ifany")
#----------------------------------------------------------

data2a <- data2  #纳入MET
data2a <- subset(data2a, HandOA != 1)
data2a <- subset(data2a, HandOA != 1)
data2a <- subset(data2a, HipOA != 1)
# MET_level------------------------
sum(is.na(data_P_copy$MET))
data_P_Met <- data_P_copy[!is.na(data_P_copy$MET), ]
# 对MET进行分级
data_P_Met <- data_P_Met %>% 
  mutate(
    MET = as.numeric(as.character(MET)),          # 先变成数值
    MET_level = case_when(
      is.na(MET)                        ~ NA_character_,
      MET <  600                        ~ "Lo",
      MET <= 3000                       ~ "Me",
      MET >  3000                       ~ "Hi"
    ),
    MET_level = factor(MET_level,
                       levels = c("Lo", "Me", "Hi"))
  )
#----------------
table(data_P_Met$MET_level, useNA = "ifany")
summary(data2a$MET)

#------------------------------------
#"Snoring"-------------
data2 <- data2 %>%
  filter(Snoring != "Do not know" & Snoring != "Prefer not to answer")
#---------------
table(data2$Snoring, useNA = "ifany")

#SA---------
table(data2$SA, useNA = "ifany")

#"dozing"----------
data2 <- data2 %>%
  filter(dozing != "Do not know" & dozing != "Prefer not to answer")
data2 <- data2 %>% 
  mutate(
    dozing = case_when(
      dozing %in% c("All of the time", "Often") ~ "Often/All",
      TRUE                                      ~ dozing),
    dozing = factor(dozing,
                        levels = c("Never/rarely", "Sometimes", "Often/All"))
  )
#---------------
table(data2$dozing, useNA = "ifany")

#"Sleeplessness"----------
data2a <- data2a %>%
  filter(Sleeplessness != "Do not know" & Sleeplessness != "Prefer not to answer")
#---------------
table(data2$Sleeplessness, useNA = "ifany")

#"Sleeptime_1"-------------
data2a <- data2a %>%
  filter(Sleeptime != "Do not know" & Sleeptime != "Prefer not to answer" & Sleeptime != "")
data2a <- data2a %>% 
  mutate(
    Sleeptime_num = as.numeric(as.character(Sleeptime)),   # 先真正变成数值
    Sleeptime_1 = case_when(
      is.na(Sleeptime_num)                ~ NA_character_,
      Sleeptime_num >= 7 & Sleeptime_num <= 9 ~ "Normal",
      Sleeptime_num >  9                  ~ "Long",
      Sleeptime_num <  7                  ~ "Short"
    ),
    Sleeptime_1 = factor(Sleeptime_1,
                           levels = c("Normal", "Short", "Long"))
  )
#---------------
table(data2$Sleeptime_1, useNA = "ifany")

#"Nap"---------------
data2a <- data2a %>%
  filter(Nap != "Do not know" & Nap != "Prefer not to answer" & Nap != "")
data2 <- data2 %>%
  mutate(
    Nap_1 = case_when(
      Nap %in% c("Never/rarely", "Sometimes") ~ "Never/Sometimes",
      Nap == "Usually"                        ~ "Usually",
      TRUE                                              ~ NA_character_)
  )
#---------------
table(data2$Nap, useNA = "ifany")

#"Chronotype"-------------
data2a <- data2a %>%
  filter(Chronotype != "Do not know" & Chronotype != "Prefer not to answer" & Chronotype != "")
data2a <- data2a %>% 
  mutate(
    Chronotype = factor(Chronotype,
        levels = c("Definitely a 'morning' person",
                  "More a 'morning' than 'evening' person",
                  "More an 'evening' than a 'morning' person",
                  "Definitely an 'evening' person")) )
data2a <- data2a %>%
  mutate(
    Chronotype = case_match(
      Chronotype,
      "More a 'morning' than 'evening' person"   ~ "Mixed",
      "More an 'evening' than a 'morning' person" ~ "Mixed",
      "Definitely a 'morning' person"            ~ "Morning",
      "Definitely an 'evening' person"           ~ "Evening",
      .default = Chronotype
    ),
    ## 把 Mixed 放第一 → 成为参考水平
    Chronotype = factor(Chronotype,
                        levels = c("Mixed","Morning","Evening"))
  )
#---------------
table(data2$Chronotype, useNA = "ifany")
# GetupMorning
data2 <- within(data2, {
  GetupMorning <- factor(GetupMorning,
                    levels = c("Very easy", "Fairly easy", "Not very easy", "Not at all easy"))
})
table(data2$GetupMorning, useNA = "ifany")
table(data_copy$HandOA_all, useNA = "ifany")
data21_copy <- subset(data2_copy, HandOA_all != 0)
table(data21_copy$SA, useNA = "ifany")
table(data21_copy$dozing, useNA = "ifany")
table(data21_copy$Sleeptime_1, useNA = "ifany")
table(data21_copy$Nap, useNA = "ifany")
table(data21_copy$Chronotype, useNA = "ifany")
table(data21_copy$Sleeplessness, useNA = "ifany")
table(data21_copy$GetupMorning, useNA = "ifany")
table(data21_copy$Snoring, useNA = "ifany")

colnames(data2)
data_copy <- data2a
data_copy <- subset(data_copy, HandOA_all != 0)
mean_age <- mean(data_copy$Age, na.rm = TRUE)
print(mean_age)
sd_age <- sd(data_copy$Age, na.rm = TRUE)
print(sd_age)
mean_age <- mean(data_copy$TDI, na.rm = TRUE)
print(mean_age)
sd_age <- sd(data_copy$TDI, na.rm = TRUE)
print(sd_age)
table(data2$Sex, useNA = "ifany")
table(data2$Ethnicity, useNA = "ifany")
table(data2$Qualification, useNA = "ifany")
table(data2$Alcohol, useNA = "ifany")
table(data2$Smoking, useNA = "ifany")
table(data2$BMI, useNA = "ifany")
table(data2$HBP, useNA = "ifany")
table(data2$DM, useNA = "ifany")
table(data2$CHD, useNA = "ifany")
table(data2$Depression, useNA = "ifany")
table(data2$Center, useNA = "ifany")


data2a$Class <- factor(data2a$Class, levels = c(2, 1, 3, 4), ordered = TRUE)
data2a$Class <- factor(data2a$Class, levels = c(2, 1, 3, 4), labels = c("Class2", "Class1", "Class3", "Class4"))
table(data2a$Class, useNA = "ifany")
#-------------------------------
#前瞻性队列研究---------------
#------------
# 睡眠模式Sleeptime_1、dozing、Nap、Sleeplessness、Snoring、SA、Snoring_dozing、Chronotype、GetupMorning
# Hand OA的cox回归-----------------
# 确保 BMI 是因子类型
data2_copy <- data2
# 筛选1年后诊断OA的人保留符合条件的数据
library(dplyr)

# 方法1：使用 filter() 同时处理三种OA
data2_filtered <- data2 %>%
  filter(
    (is.na(HandOA_followup) | HandOA_followup > 730),
    (is.na(HipOA_followup) | HipOA_followup > 730),
    (is.na(HandOA_followup) | HandOA_followup > 730) )



library(dplyr)
library(tidyr)

# 假设 data2_filtered 是剔除2年内OA后的数据框
# 且包含结局变量：HandOA_all, HipOA_all, HandOA_all (0=未发病, 1=发病)
# 以及睡眠变量：SA, Sleeptime_1, Chronotype, dozing, Sleeplessness, Snoring, Nap, GetupMorning

# 创建一个函数来统计每个睡眠变量的分布
# 方法1：确保所有变量转为字符型（推荐）
calc_stats <- function(data, var_name) {
  data %>%
    group_by(!!sym(var_name)) %>%
    summarise(
      Participants = n(),
      HandOA_Cases = sum(HandOA_all == 1, na.rm = TRUE),
      HipOA_Cases = sum(HipOA_all == 1, na.rm = TRUE),
      HandOA_Cases = sum(HandOA_all == 1, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(
      Sleep_Behaviour = var_name,
      Level = as.character(!!sym(var_name))  # 强制转为字符型
    ) %>%
    dplyr::select(Sleep_Behaviour, Level, everything())
}

# 分别计算每个睡眠行为
sa_stats <- calc_stats(data2_filtered, "SA")
sleep_time_stats <- calc_stats(data2_filtered, "Sleeptime_1")
chrono_stats <- calc_stats(data2_filtered, "Chronotype")
dozing_stats <- calc_stats(data2_filtered, "dozing")
sleepless_stats <- calc_stats(data2_filtered, "Sleeplessness")
snore_stats <- calc_stats(data2_filtered, "Snoring")
nap_stats <- calc_stats(data2_filtered, "Nap")
getup_stats <- calc_stats(data2_filtered, "GetupMorning")

# 合并所有结果（现在类型一致，可以合并）
all_stats <- bind_rows(sa_stats, sleep_time_stats, chrono_stats, 
                       dozing_stats, sleepless_stats, snore_stats, 
                       nap_stats, getup_stats)

# 查看结果
print(all_stats, n=50)
write_xlsx(all_stats, "sleep_OA_landmark2yr_stats.xlsx")
# 转换为宽格式（类似您的展示表格）
# 为每个睡眠行为单独显示
for(var in sleep_vars) {
  cat("\n###", var, "\n")
  print(all_stats %>% filter(Sleep_Behaviour == var))
}
data2 <- subset(data2, HandOA != 1)
data2 <- subset(data2, HandOA != 1)
data2 <- subset(data2, HipOA != 1)
data2$BMI <- factor(data2$BMI, levels = c("Nor", "Ove", "Obes", "Und"))
contrasts(data2_filtered$BMI) <- contr.treatment
contrasts(data2a$Class) <- contr.treatment
Hand_cox <- coxph(
  Surv(HandOA_followup, HandOA_all == 1) ~
    SA + dozing +Nap+Sleeptime_1+Sleeplessness+Snoring+Chronotype+GetupMorning+
    Age + Sex + Ethnicity + Qualification + BMI + Alcohol + Smoking + Center+
    TDI +  HBP + DM + Depression + CHD,
  data = data2)
Hand_cox <- tidy(Hand_cox, conf.int = TRUE, exponentiate = TRUE) |>
  dplyr::select(term, estimate, conf.low, conf.high, p.value) |>
  rename(HR = estimate,
         `95%CI lower` = conf.low,
         `95%CI upper` = conf.high,
         P      = p.value)
print(Hand_cox)
write_xlsx(Hand_cox,"/Users/macbookair2025/desktop/数据/非组学/Hand_cox.xlsx")

Hip_cox <- coxph(
  Surv(HipOA_followup, HipOA_all == 1) ~
    SA + dozing +Nap+Sleeptime_1+Sleeplessness+Snoring+Chronotype+GetupMorning+
    Age + Sex + Ethnicity + Qualification + BMI + Alcohol + Smoking + Center+
    TDI +  HBP + DM + Depression + CHD,
  data = data2)
Hip_cox <- tidy(Hip_cox, conf.int = TRUE, exponentiate = TRUE) |>
  dplyr::select(term, estimate, conf.low, conf.high, p.value) |>
  rename(HR = estimate,
         `95%CI lower` = conf.low,
         `95%CI upper` = conf.high,
         P      = p.value)
print(Hip_cox,n=55)
write_xlsx(Hip_cox,"/Users/macbookair2025/desktop/数据/非组学/Hip_cox.xlsx")

Hand_cox <- coxph(
  Surv(HandOA_followup, HandOA_all == 1) ~
    SA + dozing +Nap+Sleeptime_1+Sleeplessness+Snoring+Chronotype+GetupMorning+
    Age + Sex + Ethnicity + Qualification + BMI + Alcohol + Smoking + Center+
    TDI +  HBP + DM + Depression + CHD, data = data2)
Hand_cox <- tidy(Hand_cox, conf.int = TRUE, exponentiate = TRUE) |>
  dplyr::select(term, estimate, conf.low, conf.high, p.value) |>
  rename(HR = estimate,
         `95%CI lower` = conf.low,
         `95%CI upper` = conf.high,
         P      = p.value)
print(Hand_cox,n=55)
# ── 5. 导出结果 ──
write_xlsx(Hand_cox,"/Users/macbookair2025/desktop/数据/非组学/Hand_cox.xlsx")








library(survival)
# 男性亚组模型（保持主分析所有变量！）
model_male <- coxph(Surv(HandOA_followup, HandOA_all==1) ~ 
                SA+ Sleeptime_1+Chronotype+dozing +Sleeplessness+Snoring+Nap+GetupMorning+
                Age + Ethnicity + Qualification + BMI + Alcohol + Smoking + 
                TDI +  HBP + DM + Depression + CHD, data = data2_copy[data2_copy$Sex == "Male", ])
# 女性亚组模型
model_female <- coxph(Surv(HandOA_followup, HandOA_all==1) ~ 
                SA+ Sleeptime_1+Chronotype+dozing +Sleeplessness+Snoring+Nap+GetupMorning+
                Age + Ethnicity + Qualification + BMI + Alcohol + Smoking + 
                TDI +  HBP + DM + Depression + CHD, data = data2_copy[data2_copy$Sex == "Female", ])
# 交互作用检验（关键！）
model_interaction <- coxph(Surv(HandOA_followup, HandOA_all==1) ~ 
                SA*Sex + Sleeptime_1*Sex+Chronotype*Sex+dozing*Sex +Sleeplessness*Sex+Snoring*Sex+Nap*Sex+GetupMorning*Sex+
                Age + Ethnicity + Qualification + BMI + Alcohol + Smoking + 
                TDI +  HBP + DM + Depression + CHD, data = data2_copy)
# 提取男性结果
male_results <- tidy(model_male, exponentiate = TRUE, conf.int = TRUE) %>% 
  dplyr::select(term, estimate, conf.low, conf.high, p.value)
print(male_results)
# 提取女性结果
female_results <- tidy(model_female, exponentiate = TRUE, conf.int = TRUE) %>% 
  dplyr::select(term, estimate, conf.low, conf.high, p.value)
print(female_results)
# 提取交互作用P值
interaction_pvals <- tidy(model_interaction, exponentiate = TRUE) %>% 
  filter(grepl(":", term)) %>%  # 提取交互项
  dplyr::select(term, p.value)
print(interaction_pvals)
write_xlsx( female_results, "/Users/macbookair2025/desktop/数据/R_data/Hand_cox_female.xlsx")
write_xlsx( male_results, "/Users/macbookair2025/desktop/数据/R_data/Hand_cox_male.xlsx")




# 创建二分类BMI（Normal vs Overweight/Obese）
data2_bmi_binary <- data2 %>%
  filter(BMI != "Und") %>%
  mutate(
    BMI_binary = ifelse(BMI == "Nor", "Normal", "Overweight/Obese"),
    BMI_binary = factor(BMI_binary, levels = c("Normal", "Overweight/Obese")))

# 分层模型
model_bmi_normal <- coxph(Surv(HandOA_followup, HandOA_all==1) ~ 
                            SA+ Sleeptime_1+Chronotype+dozing +Sleeplessness+Snoring+Nap+GetupMorning+
                            Age + Ethnicity_1 + Qualification + Sex + Alcohol + Smoking + 
                            TDI + HBP + DM + Depression + CHD, data = data2_bmi_binary[data2_bmi_binary$BMI_binary == "Normal", ])
model_bmi_normal <- tidy(model_bmi_normal, exponentiate = TRUE, conf.int = TRUE) %>% 
  dplyr::select(term, estimate, conf.low, conf.high, p.value)
print(model_bmi_normal)
model_bmi_obese <- coxph(Surv(HandOA_followup, HandOA_all==1) ~ 
                           SA+ Sleeptime_1+Chronotype+dozing +Sleeplessness+Snoring+Nap+GetupMorning+
                           Age + Ethnicity_1 + Qualification + Sex + Alcohol + Smoking + 
                           TDI +HBP + DM + Depression + CHD, data = data2_bmi_binary[data2_bmi_binary$BMI_binary == "Overweight/Obese", ])
model_bmi_obese <- tidy(model_bmi_obese, exponentiate = TRUE, conf.int = TRUE) %>% 
  dplyr::select(term, estimate, conf.low, conf.high, p.value)
print(model_bmi_obese)
# 交互模型（更简洁，检验效力更高）
model_bmi_interact_binary <- coxph(
  Surv(HandOA_followup, HandOA_all == 1) ~ 
    (SA+ Sleeptime_1+Chronotype+dozing +Sleeplessness+Snoring+Nap+GetupMorning) * BMI_binary +  # 核心变量与BMI交互
    Age + Sex + Ethnicity_1 + Qualification + Alcohol + Smoking + 
    TDI  + HBP + DM + Depression + CHD,
  data = data2_bmi_binary)
model_bmi_interact_binary <- tidy(model_bmi_interact_binary, exponentiate = TRUE) %>% 
  filter(grepl(":", term)) %>%  # 提取交互项
  dplyr::select(term, p.value)
print(model_bmi_interact_binary)
write.xlsx( model_bmi_normal, "/Users/macbookair2025/desktop/数据/R_data/Hand_model_bmi_normal.xlsx")
write.xlsx( model_bmi_obese, "/Users/macbookair2025/desktop/数据/R_data/Hand_model_bmi_obese.xlsx")
write.xlsx( model_bmi_interact_binary, "/Users/macbookair2025/desktop/数据/R_data/Hand_model_bmi_interact_binary.xlsx")


# 检查BMI Normal组内，Hand OA病例在各变量中的分布
normal_data <- data2_bmi_binary %>% filter(BMI_binary == "Overweight/Obese")
# 检查Depression（最可能的 culprit）
table(normal_data$GetupMorning, normal_data$HandOA_all, useNA = "ifany")


library(dplyr)
library(broom)
library(writexl)

# 1. 数据预处理：创建 Age 二分类变量
data2_age <- data2 %>%
  mutate(
    Age_binary = ifelse(Age < 60, "<60", "≥60"),
    Age_binary = factor(Age_binary, levels = c("<60", "≥60"))
  )
# <60岁组
model_age_young <- coxph(
  Surv(HandOA_followup, HandOA_all == 1) ~ 
    SA + Sleeptime_1 + Chronotype + dozing + Sleeplessness + 
    Snoring + Nap + GetupMorning +
    Ethnicity_1 + Qualification + Sex + Alcohol + Smoking + 
    TDI +  HBP + DM + Depression + CHD, 
  data = data2_age[data2_age$Age_binary == "<60", ])

# 提取结果
young_results <- tidy(model_age_young, exponentiate = TRUE, conf.int = TRUE) %>% 
  dplyr::select(term, estimate, conf.low, conf.high, p.value)
print(young_results,n=16)

# ≥60岁组
model_age_old <- coxph(
  Surv(HandOA_followup, HandOA_all == 1) ~ 
    SA + Sleeptime_1 + Chronotype + dozing + Sleeplessness + 
    Snoring + Nap + GetupMorning +
    Ethnicity_1 + Qualification + Sex + Alcohol + Smoking + 
    TDI +  HBP + DM + Depression + CHD, 
  data = data2_age[data2_age$Age_binary == "≥60", ]
)

old_results <- tidy(model_age_old, exponentiate = TRUE, conf.int = TRUE) %>% 
  dplyr::select(term, estimate, conf.low, conf.high, p.value)
print(old_results,n=16)

model_age_interact <- coxph(
  Surv(HandOA_followup, HandOA_all == 1) ~ 
    (SA + Sleeptime_1 + Chronotype + dozing + Sleeplessness + 
       Snoring + Nap + GetupMorning) * Age_binary +  # 核心变量与Age交互
    Sex + Ethnicity_1 + Qualification + Alcohol + Smoking + 
    TDI + HBP + DM + Depression + CHD,
  data = data2_age
)

# 提取交互项P值
interaction_results <- tidy(model_age_interact, exponentiate = TRUE) %>% 
  filter(grepl(":Age_binary", term)) %>%  # 提取Age交互项
  dplyr::select(term, p.value)
print(interaction_results)

# 4. 导出结果到Excel
write.xlsx(young_results, "/Users/macbookair2025/desktop/数据/R_data/Hand_model_age_young.xlsx")
write.xlsx(old_results, "/Users/macbookair2025/desktop/数据/R_data/Hand_model_age_old.xlsx")
write.xlsx(interaction_results, "/Users/macbookair2025/desktop/数据/R_data/Hand_model_age_interact.xlsx")

# 5. 合并整理（用于直接生成表格）
combined_age_results <- young_results %>%
  rename(HR_young = estimate, CI_low_young = conf.low, CI_high_young = conf.high, P_young = p.value) %>%
  inner_join(
    old_results %>% rename(HR_old = estimate, CI_low_old = conf.low, CI_high_old = conf.high, P_old = p.value),
    by = "term"
  ) %>%
  inner_join(
    interaction_results %>% rename(P_interact = p.value),
    by = "term"
  ) %>%
  filter(term %in% c("SA", "Sleeptime_1Short", "Sleeptime_1Long", "SleeplessnessSometimes", 
                     "SleeplessnessUsually", "SnoringYes", "dozingSometimes", "dozingOften/All",
                     "ChronotypeDefinitely an 'evening' person", "GetupMorningNot very easy", 
                     "GetupMorningNot at all easy"))

print(combined_age_results)





#----------------------------
data2a_1_1 <- data2a
data2a <- data2a_1_1
install.packages("poLCA")
install.packages("MASS")
install.packages("scatterplot3d")
library(poLCA)
library(dplyr)
library(ggplot2)
library(reshape2)
# 1. 数据清洗：全部转成分类变量并设定水平顺序 ------------------------------
data2a <- data2a %>% mutate(
  Snoring       = factor(Snoring,         c("No","Yes")),
  dozing        = factor(dozing,          c("Never/rarely","Sometimes","Often/All")),
  Sleeplessness = factor(Sleeplessness,   c("Never/rarely","Sometimes","Usually")),
  Sleeptime_1   = factor(Sleeptime_1,     c("Normal","Short","Long")),
  Nap           = factor(Nap,             c("Never/rarely","Sometimes","Usually")),
  Chronotype    = factor(Chronotype,      c("Morning","Mixed","Evening")),
  GetupMorning  = factor(GetupMorning,
                         c("Easy","Not very easy","Not at all easy"))
)

# 2. 潜类别模型：2~5 类循环，挑 BIC 最小 -----------------------------------
bestBIC <- Inf
bestModel <- NULL
nclass.opt <- 2
# 存储每个模型的详细信息
model_results <- data.frame(
  Classes = integer(),
  BIC = numeric(),
  AIC = numeric(),
  aBIC = numeric(),
  Entropy = numeric(),
  stringsAsFactors = FALSE
)
for(k in 2:6){
  fit <- poLCA(cbind(Snoring,dozing,Sleeplessness,Sleeptime_1,
                     Nap,Chronotype,GetupMorning) ~ 1,
               data = data2a, nclass = k, nrep = 30, maxiter = 3000,
               tol = 1e-4, verbose = FALSE)
  # 计算 aBIC
  aBIC <- fit$bic + (log(nrow(data2a)) * (k - 1))
  
  # 计算 Entropy
  entropy <- -sum(fit$P * log(fit$P))
  
  # 记录每个模型的详细信息
  model_results <- rbind(model_results, data.frame(
    Classes = k,
    BIC = fit$bic,
    AIC = fit$aic,
    aBIC = aBIC,
    Entropy = entropy,
    stringsAsFactors = FALSE
  ))
  cat(k, "classes  BIC =", round(fit$bic), "\n")
}

cat("\n最优类别数 =", nclass.opt, "  BIC =", round(bestBIC), "\n")

print(model_results)
# 3. 把类别概率整理成长数据，画雷达图 -----------------
## 重新拟合 5-class（BIC 最小那次）
fit5 <- poLCA(cbind(Snoring, dozing, Sleeplessness, Sleeptime_1,
                    Nap, Chronotype, GetupMorning) ~ 1,
              data = data2a, nclass = 5,
              nrep = 50, maxiter = 5000, tol = 1e-5, verbose = TRUE)

## 轻量版：快速拿完整对象
set.seed(123)
fit5 <- poLCA(cbind(Snoring, dozing, Sleeplessness, Sleeptime_1,
                    Nap, Chronotype, GetupMorning) ~ 1,
              data = data2a, nclass = 5,
              nrep = 30, verbose = FALSE)   # 关键：关掉日志，只返回对象
## 1. 看 fit5 的“真实身份”
class(fit5)          # 应该是 "poLCA"
str(fit5, max.level = 1)  # 一眼看顶层结构
## 2. 列出 fit5 所有顶层名字
names(fit5)
## 3. 版本与环境
packageVersion("poLCA")  # 应 ≥ 1.4
sessionInfo()            # 看是否同时加载了 poLCA 与 poLCAprofile 等冲突包
## 4. 看 fit5 是不是只剩 population shares
length(fit5)      # 应该是 1 且为数值向量？
fit5              # 打印出来是不是只有 5 个数字？



# 数据清洗并重新编码特定的分类变量水平
data2a <- data2a %>% 
  mutate(
    Sleeptime_1 = case_when(
      Sleeptime_1 %in% c("Normal", "Long") ~ "Normal",
      TRUE ~ as.character(Sleeptime_1) ) %>% 
      factor(levels = c("Normal", "Short"))
  )
# 1. 数据清洗：全部转成分类变量并设定水平顺序 ------------------------------
data2a <- data2a %>% mutate(
  Snoring       = factor(Snoring,         c("No","Yes")),
  dozing        = factor(dozing,          c("Never/rarely","Sometimes","Often/All")),
  Sleeplessness = factor(Sleeplessness,   c("Never/rarely","Sometimes","Usually")),
  Sleeptime_1   = factor(Sleeptime_1,     c("Normal","Short")),
  Nap           = factor(Nap,             c("Never/rarely","Sometimes","Usually")),
  Chronotype    = factor(Chronotype,      c("Mixed","Morning","Evening")),
  GetupMorning  = factor(GetupMorning,
                         c("Easy","Not very easy","Not at all easy"))
)

# 检查变量的水平分布
summary(data2a$Sleeptime_1)
summary(data2a$GetupMorning)
summary(data2a$Nap)
summary(data2a$Sleeplessness)
summary(data2a$dozing)
summary(data2a$Snoring)

# 进行LCA分析
fit_lca <- poLCA(cbind(Snoring, dozing, Sleeplessness, Sleeptime_1, Nap, Chronotype, GetupMorning) ~ 1,
                 data = data2a, nclass = 4,
                 nrep = 30, verbose = FALSE)
set.seed(123)
fit_lca <- poLCA(cbind(Snoring, dozing, Sleeplessness, Sleeptime_1,
                    Nap, Chronotype, GetupMorning) ~ 1,
              data = data2a, nclass = 3,
              nrep = 50, maxiter = 5000, tol = 1e-5, verbose = TRUE)
# 查看模型摘要
summary(fit_lca)
print(fit_lca)

# 提取预测类别
predicted_classes <- fit_lca$predclass
# 将预测类别添加到 data2a 数据框中
data2a <- data2a %>%
  mutate(Class = as.factor(predicted_classes))


set.seed(123)
fit_lca_2 <- poLCA(cbind(Snoring, dozing, Sleeplessness, Sleeptime_1,
                       Nap, Chronotype, GetupMorning) ~ 1,
                 data = data2a, nclass = 2,
                 nrep = 50, maxiter = 5000, tol = 1e-5, verbose = TRUE)


set.seed(123)
fit_lca_5 <- poLCA(cbind(Snoring, dozing, Sleeplessness, Sleeptime_1,
                         Nap, Chronotype, GetupMorning) ~ 1,
                   data = data2a, nclass = 5,
                   nrep = 50, maxiter = 5000, tol = 1e-5, verbose = TRUE)
set.seed(123)
fit_lca_6 <- poLCA(cbind(Snoring, dozing, Sleeplessness, Sleeptime_1,
                         Nap, Chronotype, GetupMorning) ~ 1,
                   data = data2a, nclass = 6,
                   nrep = 50, maxiter = 5000, tol = 1e-5, verbose = TRUE)

# 查看模型摘要
summary(fit_lca)
print(fit_lca)


