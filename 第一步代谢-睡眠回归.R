data_Mpro <- data_Mpro %>%
  mutate(Hope = case_when(
      Sleep_risk_score %in% c(0, 1, 2) ~ "0",
      Sleep_risk_score %in% c(4, 3,5) ~ "1"))
table(data_Mpro$Hope, useNA = "ifany")
covariates <- c("SA","Age", "CHD", "DM", "HBP", "Depression", "TDI",
                "Smoking", "Alcohol", "BMI_level", "Sex", "Qualification", "Ethnicity_2")
protein_cols <- names(data_Mpro)[39:279]
reg_df <- data_Mpro %>% dplyr::select(all_of(covariates), all_of(protein_cols))
m <- length(protein_cols)
P_results <- map_dfr(protein_cols, function(protein) {
  tmp <- reg_df %>% drop_na(all_of(c(protein, covariates)))
  if (nrow(tmp) < 2) return(NULL)
  # 用反引号保护变量名
  fml <- as.formula(paste0("`", protein, "` ~ SA +", paste(covariates[-1], collapse = " + ")))
  fit <- lm(fml, data = tmp)
  tidy_fit <- tidy(fit) %>% filter(term == "SA")
  tibble(
    Protein = protein,
    beta    = tidy_fit$estimate,
    p_raw   = tidy_fit$p.value )})
P_results_SA <- P_results %>%
  mutate(
    p_bonf = pmin(p_raw * m, 1),
    p_fdr  = p.adjust(p_raw, method = "fdr") )
print(P_results_SA)
write_xlsx(P_results_SA,"/Users/macbookair2025/desktop/数据/代谢组/M_results_SA.xlsx")

covariates <- c("Hope","Age", "CHD", "DM", "HBP", "Depression", "TDI",
                "Smoking", "Alcohol", "BMI_level", "Sex", "Qualification", "Ethnicity_2")
sum(data_Mpro$KneeOA_all=="1")
data_Mpro <- data_Mpro %>%
  filter(KneeOA != "1" & HipOA != "1" & HandOA != "1")

data_Mpro <- data_M_copy
#"Snoring"-------------
data_Mpro <- data_Mpro %>%
  filter(Snoring != "Do not know" & Snoring != "Prefer not to answer")
table(data_Mpro$Snoring, useNA = "ifany")
data_Mpro <- data_Mpro %>% 
  mutate(
    Hope = case_when(
      Snoring == "Yes"~ "1",
      Snoring == "No"~ "0",
      TRUE       ~  NA_character_
    )) 
table(data_Mpro$Hope, useNA = "ifany")
protein_cols <- names(data_Mpro)[39:40]
reg_df <- data_Mpro %>% dplyr::select(all_of(covariates), all_of(protein_cols))
progressr::handlers(global = TRUE)
P_results <- progressr::with_progress({
  p <- progressr::progressor(steps = length(protein_cols))
  purrr::map_dfr(protein_cols, function(protein) {
    p()   # 更新进度
    safely_process <- purrr::safely(function() {
      tmp <- reg_df %>% drop_na(all_of(c(protein, covariates)))
      if (nrow(tmp) < 2) return(NULL)
      # 方差为 0 直接跳过
      if (var(tmp[[protein]], na.rm = TRUE) == 0) return(NULL)
      fml <- as.formula(paste0("`", protein, "` ~ Hope +", paste(covariates[-1], collapse = " + ")))
      fit <- lm(fml, data = tmp)
      # 关键修复：找 Hope1 而不是 Hope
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
P_results_Snoring <- P_results %>%
  mutate(p_bonf = case_when(is.na(p_raw) ~ NA_real_, TRUE ~ pmin(p_raw * m, 1) ),
         p_fdr  = p.adjust(p_raw, method = "fdr"))
print(P_results_Snoring)
write_xlsx(P_results_Snoring,"/Users/macbookair2025/desktop/数据/代谢组/M_results_Snoring.xlsx")
#---------------
#"Sleeptime_1"-------------
data_Mpro <- data_M_copy
data_Mpro <- data_Mpro %>%
  filter(Sleeptime != "Do not know" & Sleeptime != "Prefer not to answer" & Sleeptime != "")
data_Mpro <- data_Mpro %>% 
  mutate(
    Sleeptime_num = as.numeric(as.character(Sleeptime)),   # 先真正变成数值
    Hope = case_when(
      is.na(Sleeptime_num) ,              
      Sleeptime_num <  7  ~"1",
      Sleeptime_num >= 7  ~ "0"  ) )
protein_cols <- names(data_Mpro)[39:279]
reg_df <- data_Mpro %>% dplyr::select(all_of(covariates), all_of(protein_cols))
progressr::handlers(global = TRUE)
P_results <- progressr::with_progress({
  p <- progressr::progressor(steps = length(protein_cols))
  purrr::map_dfr(protein_cols, function(protein) {
    p()   # 更新进度
    safely_process <- purrr::safely(function() {
      tmp <- reg_df %>% drop_na(all_of(c(protein, covariates)))
      if (nrow(tmp) < 2) return(NULL)
      # 方差为 0 直接跳过
      if (var(tmp[[protein]], na.rm = TRUE) == 0) return(NULL)
      fml <- as.formula(paste0("`", protein, "` ~ Hope +", paste(covariates[-1], collapse = " + ")))
      fit <- lm(fml, data = tmp)
      # 关键修复：找 Hope1 而不是 Hope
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
P_results_Sleeptime <- P_results %>%
  mutate(p_bonf = case_when(is.na(p_raw) ~ NA_real_, TRUE ~ pmin(p_raw * m, 1) ),
         p_fdr  = p.adjust(p_raw, method = "fdr"))
print(P_results_Sleeptime)
write_xlsx(P_results_Sleeptime,"/Users/macbookair2025/desktop/数据/代谢组/M_results_Sleeptime.xlsx")

#---------------
#"Chronotype"-------------
data_Mpro <- data_M_copy
data_Mpro <- data_Mpro %>%
  filter(Chronotype != "Do not know" & Chronotype != "Prefer not to answer" & Chronotype != "")
data_Mpro <- data_Mpro %>%
  mutate(Hope = case_match(Chronotype,
                           "More a 'morning' than 'evening' person"   ~ "0",
                           "More an 'evening' than a 'morning' person" ~ "0",
                           "Definitely a 'morning' person"            ~ "1",
                           "Definitely an 'evening' person"           ~ "0",
                           .default = Chronotype),
         Hope = factor(Hope, levels = c("0","1")))
protein_cols <- names(data_Mpro)[39:279]
reg_df <- data_Mpro %>% dplyr::select(all_of(covariates), all_of(protein_cols))
progressr::handlers(global = TRUE)
P_results <- progressr::with_progress({
  p <- progressr::progressor(steps = length(protein_cols))
  purrr::map_dfr(protein_cols, function(protein) {
    p()   # 更新进度
    safely_process <- purrr::safely(function() {
      tmp <- reg_df %>% drop_na(all_of(c(protein, covariates)))
      if (nrow(tmp) < 2) return(NULL)
      # 方差为 0 直接跳过
      if (var(tmp[[protein]], na.rm = TRUE) == 0) return(NULL)
      fml <- as.formula(paste0("`", protein, "` ~ Hope +", paste(covariates[-1], collapse = " + ")))
      fit <- lm(fml, data = tmp)
      # 关键修复：找 Hope1 而不是 Hope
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
P_results_Chronotype <- P_results %>%
  mutate(p_bonf = case_when(is.na(p_raw) ~ NA_real_, TRUE ~ pmin(p_raw * m, 1) ),
         p_fdr  = p.adjust(p_raw, method = "fdr"))
print(P_results_Chronotype)
write_xlsx(P_results_Chronotype,"/Users/macbookair2025/desktop/数据/代谢组/M_results_Chronotype.xlsx")
#---------------
#"dozing"----------
data_Mpro <- data_M_copy
data_Mpro <- data_Mpro %>%
  filter(dozing != "Do not know" & dozing != "Prefer not to answer")
data_Mpro <- data_Mpro %>% 
  mutate(
    Hope = case_when(
      dozing %in% c("All of the time", "Often", "Sometimes") ~ "1",
      dozing == "Never/rarely"~ "0",
      TRUE       ~  NA_character_),
    Hope = factor(Hope,levels = c("0", "1")))
protein_cols <- names(data_Mpro)[39:279]
reg_df <- data_Mpro %>% dplyr::select(all_of(covariates), all_of(protein_cols))
progressr::handlers(global = TRUE)
P_results <- progressr::with_progress({
  p <- progressr::progressor(steps = length(protein_cols))
  purrr::map_dfr(protein_cols, function(protein) {
    p()   # 更新进度
    safely_process <- purrr::safely(function() {
      tmp <- reg_df %>% drop_na(all_of(c(protein, covariates)))
      if (nrow(tmp) < 2) return(NULL)
      # 方差为 0 直接跳过
      if (var(tmp[[protein]], na.rm = TRUE) == 0) return(NULL)
      fml <- as.formula(paste0("`", protein, "` ~ Hope +", paste(covariates[-1], collapse = " + ")))
      fit <- lm(fml, data = tmp)
      # 关键修复：找 Hope1 而不是 Hope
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
P_results_dozing <- P_results %>%
  mutate(p_bonf = case_when(is.na(p_raw) ~ NA_real_, TRUE ~ pmin(p_raw * m, 1) ),
         p_fdr  = p.adjust(p_raw, method = "fdr"))
print(P_results_dozing)
write_xlsx(P_results_dozing,"/Users/macbookair2025/desktop/数据/代谢组/M_results_dozing.xlsx")

#---------------
#"Sleeplessness"----------
data_Mpro <- data_M_copy
data_Mpro <- data_Mpro %>%
  filter(Sleeplessness != "Do not know" & Sleeplessness != "Prefer not to answer")
data_Mpro <- data_Mpro %>% 
  mutate(
    Hope = case_when(
      Sleeplessness %in% c( "Usually", "Sometimes") ~ "1",
      Sleeplessness == "Never/rarely"~ "0",
      TRUE       ~  NA_character_),
    Hope = factor(Hope,levels = c("0", "1")))
protein_cols <- names(data_Mpro)[39:279]
reg_df <- data_Mpro %>% dplyr::select(all_of(covariates), all_of(protein_cols))
progressr::handlers(global = TRUE)
P_results <- progressr::with_progress({
  p <- progressr::progressor(steps = length(protein_cols))
  purrr::map_dfr(protein_cols, function(protein) {
    p()   # 更新进度
    safely_process <- purrr::safely(function() {
      tmp <- reg_df %>% drop_na(all_of(c(protein, covariates)))
      if (nrow(tmp) < 2) return(NULL)
      # 方差为 0 直接跳过
      if (var(tmp[[protein]], na.rm = TRUE) == 0) return(NULL)
      fml <- as.formula(paste0("`", protein, "` ~ Hope +", paste(covariates[-1], collapse = " + ")))
      fit <- lm(fml, data = tmp)
      # 关键修复：找 Hope1 而不是 Hope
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
P_results_Sleeplessness <- P_results %>%
  mutate(p_bonf = case_when(is.na(p_raw) ~ NA_real_, TRUE ~ pmin(p_raw * m, 1) ),
         p_fdr  = p.adjust(p_raw, method = "fdr"))
print(P_results_Sleeplessness)
write_xlsx(P_results_Sleeplessness,"/Users/macbookair2025/desktop/数据/代谢组/M_results_Sleeplessness.xlsx")

# GetupMorning-------
data_Mpro <- data_M_copy
data_Mpro <- data_Mpro %>%
  filter(GetupMorning != "Do not know" & GetupMorning != "Prefer not to answer"& GetupMorning != "")
table(data_Mpro$GetupMorning, useNA = "ifany")
data_Mpro <- data_Mpro %>% 
  mutate(Hope = case_when(
    GetupMorning %in% c( "Not very easy", "Not at all easy") ~ "1",
    GetupMorning %in% c( "Very easy", "Fairly easy") ~ "0",
    TRUE       ~  NA_character_),
    Hope = factor(Hope,levels = c("0", "1")))
#---------------
table(data_Mpro$Hope, useNA = "ifany")
protein_cols <- names(data_Mpro)[39:279]
reg_df <- data_Mpro %>% dplyr::select(all_of(covariates), all_of(protein_cols))
progressr::handlers(global = TRUE)
P_results <- progressr::with_progress({
  p <- progressr::progressor(steps = length(protein_cols))
  purrr::map_dfr(protein_cols, function(protein) {
    p()   # 更新进度
    safely_process <- purrr::safely(function() {
      tmp <- reg_df %>% drop_na(all_of(c(protein, covariates)))
      if (nrow(tmp) < 2) return(NULL)
      # 方差为 0 直接跳过
      if (var(tmp[[protein]], na.rm = TRUE) == 0) return(NULL)
      fml <- as.formula(paste0("`", protein, "` ~ Hope +", paste(covariates[-1], collapse = " + ")))
      fit <- lm(fml, data = tmp)
      # 关键修复：找 Hope1 而不是 Hope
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
P_results_GetupMorning <- P_results %>%
  mutate(p_bonf = case_when(is.na(p_raw) ~ NA_real_, TRUE ~ pmin(p_raw * m, 1) ),
         p_fdr  = p.adjust(p_raw, method = "fdr"))
print(P_results_GetupMorning)
write_xlsx(P_results_GetupMorning,"/Users/macbookair2025/desktop/数据/代谢组/M_results_GetupMorning.xlsx")


data_P <- data_P %>% filter(KneeOA != "1" & HipOA != "1" & HandOA != "1")
sum(data_Mpro$KneeOA_all=="1")
sum(data_Mpro$Sex=="Female")
sum(data_Mpro$Sex=="Male")



sum(data$SA_all=="1")
sum(data$SA=="1")

sum(data_Mpro$HipOA_all=="1")
sum(data_Mpro$HandOA_all=="1")




