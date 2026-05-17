library(survival)
library(broom)
library(dplyr)
landmark_years <- c(2, 5, 10)  # 2年、5年、10年

landmark_results <- lapply(landmark_years, function(lm_time) {
  
  # 关键修正 1：正确的 Landmark 队列定义
  # 纳入在 lm_time 时间点：
  # - 未发生 Knee OA 且仍然存活（随访时间 > lm_time）
  # - 或未发生 Knee OA 但在 lm_time 前死亡（如果是竞争风险分析）
  
  days_lm <- lm_time * 365.25
  
  # 筛选在 landmark 时间点仍是非病例的参与者
  data_landmark <- data2 %>% 
    filter(
      # 条件1：随访时间超过 landmark，且在 landmark 时尚未发病
      (KneeOA_followup > days_lm & KneeOA_all == 0) |
        # 条件2：在 landmark 之后发病
        (KneeOA_followup > days_lm & KneeOA_all == 1)
    ) %>%
    mutate(
      # 新的时间变量：从 landmark 到事件或删失的时间
      time_lm = KneeOA_followup - days_lm,
      # 新的事件变量：只有在 landmark 之后发病的才算事件
      event_lm = ifelse(KneeOA_all == 1 & KneeOA_followup > days_lm, 1, 0)
    )
  
  # 关键修正 2：列出所有实际变量，不要用 ...
  fit_lm <- coxph(
    Surv(time_lm, event_lm) ~ 
      Sleeptime_1 + Sleeplessness + 
      SA + dozing + Nap + 
      Snoring + Chronotype + GetupMorning + 
      Age + Ethnicity + Qualification + Alcohol + Smoking + 
      TDI + HBP + DM + Depression,
    data = data_landmark
  )
  
  # 提取 Snoring 的 HR
  result <- tidy(fit_lm, exponentiate = TRUE, conf.int = TRUE) %>% 
    filter(grepl("Sleeptime_1|Sleeplessness", term)) %>%
    mutate(
      landmark_year = lm_time,
      n_at_risk = nrow(data_landmark),
      n_events = sum(data_landmark$event_lm)
    )
  
  return(result)
})

# 查看结果
landmark_df <- do.call(rbind, landmark_results)
print(landmark_df)
