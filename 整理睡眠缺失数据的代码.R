data_P_1 <- data_P_1 %>%
  filter(Sleeptime != "Do not know" & Sleeptime != "Prefer not to answer" & Sleeptime != "")
data_P_1 <- data_P_1 %>%
  filter(Sleeplessness != "Do not know" & Sleeplessness != "Prefer not to answer" & Sleeplessness != "")
data_P_1 <- data_P_1 %>%
  filter(Chronotype != "Do not know" & Chronotype != "Prefer not to answer" & Chronotype != "")
data_P_1 <- data_P_1 %>%
  filter(dozing != "Do not know" & dozing != "Prefer not to answer" & dozing != "")
data_P_1 <- data_P_1 %>%
  filter(GetupMorning != "Do not know" & GetupMorning != "Prefer not to answer" & GetupMorning != "")
data_P_1 <- data_P_1 %>%
  filter(Snoring != "Do not know" & Snoring != "Prefer not to answer" & Snoring != "")
#41224
data_P <- data_P_1
data_P_1 <- data_P_1 %>% 
  mutate(
    Sleeptime_num = as.numeric(as.character(Sleeptime)),   # 先真正变成数值
    Sleeptime_1 = case_when(
      Sleeptime_num >= 7  ~ "No",
      Sleeptime_num <  7  ~"Yes"),
    Sleeptime_1 = factor(Sleeptime_1, levels = c("No", "Yes")) )

data_P_1 <- data_P_1 %>%
  mutate(Sleeplessness = case_when(
    Sleeplessness == "Never/rarely" ~ "No",
    Sleeplessness %in% c("Usually", "Sometimes") ~ "Yes"))
table(data_P_1$Sleeplessness, useNA = "ifany")

data_P_1 <- data_P_1 %>%
  mutate(Chronotype = case_when(
    Chronotype %in% c("Definitely an 'evening' person", "More an 'evening' than a 'morning' person","More a 'morning' than 'evening' person") ~ "No",
    Chronotype == "Definitely a 'morning' person" ~ "Yes"))
table(data_P_1$Chronotype, useNA = "ifany")

data_P_1 <- data_P_1 %>%
  mutate(dozing = case_when(
    dozing == "Never/rarely"  ~ "No",
    dozing %in% c("All of the time", "Sometimes","Often") ~ "Yes"))
table(data_P_1$dozing, useNA = "ifany")

data_P_1 <- data_P_1 %>%
  mutate(GetupMorning = case_when(
    GetupMorning %in% c("Very easy", "Fairly easy") ~ "No",
    GetupMorning %in% c("Not very easy", "Not at all easy") ~ "Yes"))
table(data_P_1$GetupMorning, useNA = "ifany")

table(data_P_1$Snoring, useNA = "ifany")
data_P <- data_P_1

data_P <- data_P %>%
  mutate(
    Sleeptime_score = ifelse(Sleeptime_1 == "Short", 1, 0),
    Sleeplessness_score = ifelse(Sleeplessness == "Yes", 1, 0),
    Chronotype_score = ifelse(Chronotype == "Yes", 1, 0),
    Dozing_score = ifelse(dozing == "Yes", 1, 0),
    GetupMorning_score = ifelse(GetupMorning == "Yes", 1, 0),
    Snoring_score = ifelse(Snoring == "Yes", 1, 0),
    Sleep_risk_score = Sleeptime_score + Sleeplessness_score + Chronotype_score + 
      Dozing_score + GetupMorning_score + Snoring_score )
table(data_P$Sleep_risk_score, useNA = "ifany")
library(dplyr)
sum(data_P$HandOA_all ==1)
data_P <- data_P %>%
  mutate(
    Sleep_risk_level = case_when(
      Sleep_risk_score %in% c(0, 1) ~ "Level1",
      Sleep_risk_score %in% c(2, 3) ~ "Level2",
      Sleep_risk_score %in% c(4, 5, 6) ~ "Level3" ),
    Sleep_risk_level = factor(Sleep_risk_level, 
                              levels = c("Level1", "Level2", "Level3"),
                              ordered = TRUE))
table(data_P$Sleep_risk_level, useNA = "ifany")
table(data_P$Sleep_risk_level, data_P$HandOA_all)

