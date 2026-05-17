library(survival)
library(broom)
library(dplyr)
library(furrr)
library(progressr)  # 并行进度条支持
library(broom)
library(dplyr)
library(survival)
library(dplyr)

# 1. 提取蛋白矩阵
prot_cols <- 44:2954
prots <- data_Pro[, prot_cols]
# 2. 构建逆秩正态化函数
inv_rank_norm <- function(x){
  r <- rank(x, ties.method = "average")   # 平均秩处理同名值
  p <- (r - 0.5) / length(r)              # 累积概率
  qnorm(p)                                # 标准正态得分
}
# 3. 对每一列依次：逆秩正态化 → 残差化
for(col_name in names(prots)){
  # 3.1 逆秩正态化
  tmp <- inv_rank_norm(prots[[col_name]])
  # 3.2 残差化（去掉 age + sex）
  res <- residuals(lm(tmp ~ Sex + Age, data = data_Pro))
  # 3.3 写回原数据框
  data_Pro[[paste0(col_name, "_IN")]] <- res
}
# 4. 可选：删除原始蛋白列（如想节省空间）
data_Pro[, names(prots)] <- NULL
# ✳️ 注意：此时data_Pro的第44-2954列已是标准化值
# 2. 验证结果（必须执行）
cat("\n=== 验证结果 ===\n")
cat("数据框维度:", dim(data_Pro), "\n")  # 应与data_P_1相同
# 检查第43列是否完全一致
if(identical(data_Pro[[42]], data_P_1[[42]])) {
  cat("✅ 第1-43列数据保持不变\n")
} else {
  cat("⚠️ 警告：非蛋白列被意外修改\n")
}
# 随机抽取5000行进行检验
set.seed(123)  # 保证结果可重复
sample_rows <- sample(nrow(data_Pro), 5000)
shapiro_p <- shapiro.test(data_Pro[[44]][sample_rows])$p.value
cat("第44列正态性检验P值:", shapiro_p, 
    ifelse(shapiro_p > 0.05, " ✅ 接近正态\n", " ⚠️ 可能非正态\n"))
# 任选一列净化后的蛋白
x <- data_Pro[[1200]]
par(mfrow = c(1,2))
hist(x, prob = TRUE, main = "Histogram", col = "skyblue")
curve(dnorm(x, mean = 0, sd = 1), add = TRUE, col = "red", lwd = 2)
qqnorm(x, main = "Q-Q 图"); qqline(x, col = 2)

#SA人群的差异蛋白经典--------------
protein_cols <- names(data_Pro)[44:2954]
reg_df <- data_Pro %>% dplyr::select(all_of(covariates), all_of(protein_cols))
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
    p_raw   = tidy_fit$p.value )
})
P_results_SA <- P_results %>%
  mutate(
    p_bonf = pmin(p_raw * m, 1),
    p_fdr  = p.adjust(p_raw, method = "fdr") )
print(P_results_SA)
write_xlsx(P_results_SA,"/Users/macbookair2025/desktop/数据/蛋白组/P_results_SA.xlsx")
#--------------------

covariates <- c("Hope","Age", "CHD", "DM", "HBP", "TDI","Smoking", "Alcohol", "Center",
                "BMI_level", "Sex", "Qualification", "Ethnicity_2", "Depression")
print(covariates)
data_Pro <- data_P_copy
#"Snoring"-------------
data_Pro <- data_Pro %>%
  filter(Snoring != "Do not know" & Snoring != "Prefer not to answer")
table(data_Pro$Snoring, useNA = "ifany")
data_Pro <- data_Pro %>% 
  mutate(
    Hope = case_when(
      Snoring == "Yes"~ "1",
      Snoring == "No"~ "0",
      TRUE       ~  NA_character_
    )) 
table(data_Pro$Hope, useNA = "ifany")
protein_cols <- names(data_Pro)[44:2954]
reg_df <- data_Pro %>% dplyr::select(all_of(covariates), all_of(protein_cols))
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
write_xlsx(P_results_Snoring,"/Users/macbookair2025/desktop/数据/蛋白组/P_results_Snoring.xlsx")
#---------------
#"Sleeptime_1"-------------
data_Pro <- data_P_copy
data_Pro <- data_Pro %>%
  filter(Sleeptime != "Do not know" & Sleeptime != "Prefer not to answer" & Sleeptime != "")
data_Pro <- data_Pro %>% 
  mutate(
    Sleeptime_num = as.numeric(as.character(Sleeptime)),   # 先真正变成数值
    Hope = case_when(
      is.na(Sleeptime_num)                ~ NA_character_,
      Sleeptime_num >= 7  ~ "0",
      Sleeptime_num <  7  ~"1"),
    Hope = factor(Hope,
            levels = c("0", "1")) )
protein_cols <- names(data_Pro)[44:2954]
reg_df <- data_Pro %>% dplyr::select(all_of(covariates), all_of(protein_cols))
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
write_xlsx(P_results_Sleeptime,"/Users/macbookair2025/desktop/数据/蛋白组/P_results_Sleeptime.xlsx")

#---------------
#"Chronotype"-------------
data_Pro <- data_P_copy
data_Pro <- data_Pro %>%
  filter(Chronotype != "Do not know" & Chronotype != "Prefer not to answer" & Chronotype != "")
data_Pro <- data_Pro %>%
  mutate(Hope = case_match(Chronotype,
      "More a 'morning' than 'evening' person"   ~ "0",
      "More an 'evening' than a 'morning' person" ~ "0",
      "Definitely a 'morning' person"            ~ "1",
      "Definitely an 'evening' person"           ~ "0",
      .default = Chronotype),
    Hope = factor(Hope, levels = c("0","1")))
protein_cols <- names(data_Pro)[44:2954]
reg_df <- data_Pro %>% dplyr::select(all_of(covariates), all_of(protein_cols))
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
write_xlsx(P_results_Chronotype,"/Users/macbookair2025/desktop/数据/蛋白组/P_results_Chronotype.xlsx")
#---------------
#"dozing"----------
data_Pro <- data_P_copy
data_Pro <- data_Pro %>%
  filter(dozing != "Do not know" & dozing != "Prefer not to answer")
data_Pro <- data_Pro %>% 
  mutate(
    Hope = case_when(
      dozing %in% c("All of the time", "Often", "Sometimes") ~ "1",
      dozing == "Never/rarely"~ "0",
      TRUE       ~  NA_character_),
    Hope = factor(Hope,levels = c("0", "1")))
protein_cols <- names(data_Pro)[44:2954]
reg_df <- data_Pro %>% dplyr::select(all_of(covariates), all_of(protein_cols))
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
write_xlsx(P_results_dozing,"/Users/macbookair2025/desktop/数据/蛋白组/P_results_dozing.xlsx")

#---------------
#"Sleeplessness"----------
data_Pro <- data_P_copy
data_Pro <- data_Pro %>%
  filter(Sleeplessness != "Do not know" & Sleeplessness != "Prefer not to answer")
data_Pro <- data_Pro %>% 
  mutate(
    Hope = case_when(
      Sleeplessness %in% c( "Usually", "Sometimes") ~ "1",
      Sleeplessness == "Never/rarely"~ "0",
      TRUE       ~  NA_character_),
    Hope = factor(Hope,levels = c("0", "1")))
protein_cols <- names(data_Pro)[44:2954]
reg_df <- data_Pro %>% dplyr::select(all_of(covariates), all_of(protein_cols))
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
write_xlsx(P_results_Sleeplessness,"/Users/macbookair2025/desktop/数据/蛋白组/P_results_Sleeplessness.xlsx")

# GetupMorning-------
data_Pro <- data_P_copy
data_Pro <- data_Pro %>%
  filter(GetupMorning != "Do not know" & GetupMorning != "Prefer not to answer"& GetupMorning != "")
table(data_Pro$GetupMorning, useNA = "ifany")
data_Pro <- data_Pro %>% 
  mutate(Hope = case_when(
      GetupMorning %in% c( "Not very easy", "Not at all easy") ~ "1",
      GetupMorning %in% c( "Very easy", "Fairly easy") ~ "0",
      TRUE       ~  NA_character_),
    Hope = factor(Hope,levels = c("0", "1")))
#---------------
table(data_Pro$Hope, useNA = "ifany")
protein_cols <- names(data_Pro)[44:2954]
reg_df <- data_Pro %>% dplyr::select(all_of(covariates), all_of(protein_cols))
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
write_xlsx(P_results_GetupMorning,"/Users/macbookair2025/desktop/数据/蛋白组/P_results_GetupMorning.xlsx")


#----------------------------------
# 取出蛋白列（44:2954）和协变量
protein_cols <- names(data_Pro)[44:2954]
reg_df <- data_Pro %>% dplyr::select(all_of(covariates), all_of(protein_cols))
# 进度条设置
progressr::handlers(global = TRUE)
# 主循环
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
      if (nrow(tidy_fit) == 0) return(NULL)   # Hope1 被 drop 也返回 NULL
      tibble(Protein = protein,
             beta    = tidy_fit$estimate,
             p_raw   = tidy_fit$p.value)})
    result <- safely_process()
    if (is.null(result$result) || inherits(result$error, "error")) {
      tibble(Protein = protein, beta = NA_real_, p_raw = NA_real_)
    } else {
      result$result }})})
# 增加校正列（处理可能的NA值）
P_results_Snoring <- P_results %>%
  mutate(p_bonf = case_when(is.na(p_raw) ~ NA_real_, TRUE ~ pmin(p_raw * m, 1) ),
    p_fdr  = p.adjust(p_raw, method = "fdr"))
print(P_results_Snoring)
write_xlsx(P_results_Snoring,"/Users/macbookair2025/desktop/数据/蛋白组//P_results_Snoring.xlsx")
