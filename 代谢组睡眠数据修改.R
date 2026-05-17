data_Mpro <- data_Mpro %>%
  filter(Sleeptime != "Do not know" & Sleeptime != "Prefer not to answer"& Sleeptime != "")
data_Mpro <- data_Mpro %>% 
  mutate(
    Sleeptime_num = as.numeric(as.character(Sleeptime)),   # 先真正变成数值
    Sleeptime_1 = case_when(
      Sleeptime_num >= 7  ~ "No",
      Sleeptime_num <  7  ~"Yes"),
    Sleeptime_1 = factor(Sleeptime_1, levels = c("No", "Yes")) )
table(data_Mpro$Sleeptime_1, useNA = "ifany")

data_Mpro <- data_Mpro %>%
  filter(Sleeplessness != "Do not know" & Sleeplessness != "Prefer not to answer"& Sleeplessness != "")
data_Mpro <- data_Mpro %>%
  mutate(Sleeplessness = case_when(
    Sleeplessness == "Never/rarely" ~ "No",
    Sleeplessness %in% c("Usually", "Sometimes") ~ "Yes"))
table(data_Mpro$Sleeplessness, useNA = "ifany")


data_Mpro <- data_Mpro %>%
  filter(Chronotype != "Do not know" & Chronotype != "Prefer not to answer"& Chronotype != "")
data_Mpro <- data_Mpro %>%
  mutate(Chronotype = case_when(
    Chronotype %in% c("Definitely an 'evening' person", "More an 'evening' than a 'morning' person","More a 'morning' than 'evening' person") ~ "No",
    Chronotype == "Definitely a 'morning' person" ~ "Yes"))
table(data_Mpro$Chronotype, useNA = "ifany")

data_Mpro <- data_Mpro %>%
  filter(dozing != "Do not know" & dozing != "Prefer not to answer"& dozing != "")
data_Mpro <- data_Mpro %>%
  mutate(dozing = case_when(
    dozing == "Never/rarely"  ~ "No",
    dozing %in% c("All of the time", "Sometimes","Often") ~ "Yes"))
table(data_Mpro$dozing, useNA = "ifany")

data_Mpro <- data_Mpro %>%
  filter(GetupMorning != "Do not know" & GetupMorning != "Prefer not to answer"& GetupMorning != "")
data_Mpro <- data_Mpro %>%
  mutate(GetupMorning = case_when(
    GetupMorning %in% c("Very easy", "Fairly easy") ~ "No",
    GetupMorning %in% c("Not very easy", "Not at all easy") ~ "Yes"))
table(data_Mpro$GetupMorning, useNA = "ifany")

data_Mpro <- data_Mpro %>%
  filter(Snoring != "Do not know" & Snoring != "Prefer not to answer"& Snoring != "")
table(data_Mpro$Snoring, useNA = "ifany")
data_P <- data_Mpro

data_Mpro <- data_Mpro %>%
  mutate(
    Sleeptime_score = ifelse(Sleeptime_1 == "Short", 1, 0),
    Sleeplessness_score = ifelse(Sleeplessness == "Yes", 1, 0),
    Chronotype_score = ifelse(Chronotype == "Yes", 1, 0),
    Dozing_score = ifelse(dozing == "Yes", 1, 0),
    GetupMorning_score = ifelse(GetupMorning == "Yes", 1, 0),
    Snoring_score = ifelse(Snoring == "Yes", 1, 0),
    Sleep_risk_score = Sleeptime_score + Sleeplessness_score + Chronotype_score + 
      Dozing_score + GetupMorning_score + Snoring_score )
table(data_Mpro$Sleep_risk_score, useNA = "ifany")