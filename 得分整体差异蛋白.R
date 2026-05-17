data_Pro <- data_P_copy

data_Pro <- data_Pro %>%
  filter(Sleeptime != "Do not know" & Sleeptime != "Prefer not to answer" & Sleeptime != "")
data_Pro <- data_Pro %>% 
  mutate(
    Sleeptime_num = as.numeric(as.character(Sleeptime)),   # 先真正变成数值
    Sleeptime_1 = case_when(
      is.na(Sleeptime_num)                ~ NA_character_,
      Sleeptime_num >= 7  ~ "No",
      Sleeptime_num <  7  ~"Yes"),
    Sleeptime_1 = factor(Sleeptime_1,
                  levels = c("No", "Yes")) )
table(data_Pro$Sleeptime_1, useNA = "ifany")


data_Pro <- data_Pro %>%
  filter(Sleeplessness != "Do not know" & Sleeplessness != "Prefer not to answer" & Sleeplessness != "")
data_Pro <- data_Pro %>%
  mutate(Sleeplessness = case_when(
    Sleeplessness == "Never/rarely" ~ "No",
    Sleeplessness %in% c("Usually", "Sometimes") ~ "Yes"))
table(data_Pro$Sleeplessness, useNA = "ifany")

data_Pro <- data_Pro %>%
  filter(Chronotype != "Do not know" & Chronotype != "Prefer not to answer" & Chronotype != "")
data_Pro <- data_Pro %>%
  mutate(Chronotype = case_when(
    Chronotype %in% c("Definitely an 'evening' person", "More an 'evening' than a 'morning' person","More a 'morning' than 'evening' person") ~ "No",
    Chronotype == "Definitely a 'morning' person" ~ "Yes"))
table(data_Pro$Chronotype, useNA = "ifany")

data_Pro <- data_Pro %>%
  filter(dozing != "Do not know" & dozing != "Prefer not to answer" & dozing != "")
data_Pro <- data_Pro %>%
  mutate(dozing = case_when(
    dozing == "Never/rarely"  ~ "No",
    dozing %in% c("All of the time","Often", "Sometimes") ~ "Yes"))
table(data_Pro$dozing, useNA = "ifany")

data_Pro <- data_Pro %>%
  filter(GetupMorning != "Do not know" & GetupMorning != "Prefer not to answer" & GetupMorning != "")
data_Pro <- data_Pro %>%
  mutate(GetupMorning = case_when(
    GetupMorning %in% c("Very easy", "Fairly easy") ~ "No",
    GetupMorning %in% c("Not very easy", "Not at all easy") ~ "Yes"))
table(data_Pro$GetupMorning, useNA = "ifany")
data_Pro <- data_Pro %>%
  mutate(
    Sleeptime_score = ifelse(Sleeptime_1 == "Short", 1, 0),
    Sleeplessness_score = ifelse(Sleeplessness == "Yes", 1, 0),
    Chronotype_score = ifelse(Chronotype == "Yes", 1, 0),
    Dozing_score = ifelse(dozing == "Yes", 1, 0),
    GetupMorning_score = ifelse(GetupMorning == "Yes", 1, 0),
    Snoring_score = ifelse(Snoring == "Yes", 1, 0),
    Sleep_risk_score = Sleeptime_score + Sleeplessness_score + Chronotype_score + 
      Dozing_score + GetupMorning_score + Snoring_score )
table(data_Pro$Sleep_risk_score, useNA = "ifany")


data_Pro <- data_Pro %>% 
  mutate(
    Hope = case_when(
      Sleep_risk_score %in% c("0","1", "2") ~ "0",
      Sleep_risk_score %in% c("3","4", "5") ~ "1",
      TRUE       ~  NA_character_
    )) 
table(data_Pro$Hope, useNA = "ifany")
class(data_Pro$Hope)
covariates <- c("Hope","Age", "CHD", "DM", "HBP", "TDI","Smoking", "Alcohol", 
                "BMI_level", "Sex", "Qualification", "Ethnicity_2", "Depression")
protein_cols <- names(data_Pro)[2500:2954]
reg_df <- data_Pro %>% dplyr::select(all_of(covariates), all_of(protein_cols))
progressr::handlers(global = TRUE)
P_results <- progressr::with_progress({
  p <- progressr::progressor(steps = length(protein_cols))
  purrr::map_dfr(protein_cols, function(protein) {
    p()  
    safely_process <- purrr::safely(function() {
      tmp <- reg_df %>% drop_na(all_of(c(protein, covariates)))
      if (nrow(tmp) < 2) return(NULL)
      if (var(tmp[[protein]], na.rm = TRUE) == 0) return(NULL)
      fml <- as.formula(paste0("`", protein, "` ~ Hope +", paste(covariates[-1], collapse = " + ")))
      fit <- lm(fml, data = tmp)
      tidy_fit <- broom::tidy(fit) %>% filter(term == "Hope1")
      if (nrow(tidy_fit) == 0) return(NULL) 
      tibble(Protein = protein,
             beta    = tidy_fit$estimate,
             p_raw   = tidy_fit$p.value)})
    result <- safely_process()
    if (is.null(result$result) || inherits(result$error, "error")) {
      tibble(Protein = protein, beta = NA_real_, p_raw = NA_real_)
    } else {
      result$result }})})
P_results <- P_results %>%
  mutate(p_bonf = case_when(is.na(p_raw) ~ NA_real_, TRUE ~ pmin(p_raw * 2911, 1) ),
         p_fdr  = p.adjust(p_raw, method = "fdr"))
print(all_results)
P_results500 <- P_results
P_results1000 <- P_results
P_results1500 <- P_results
P_results2000 <- P_results
P_results2500 <- P_results
P_results2954 <- P_results

# 简单合并
all_results <- rbind(
  P_results500,
  P_results1000,
  P_results1500,
  P_results2000,
  P_results2500,
  P_results2954
)

write_xlsx(all_results,"/Users/macbookair2025/desktop/数据/蛋白组/P_results得分差异.xlsx")




