# 清除可能的函数冲突
detach(package:dplyr, unload = TRUE)
library(dplyr)

# 增强版函数（含统计检验）
create_multiple_tables <- function(data, outcome_var, var_list) {
  all_tables <- list()
  
  for(var_name in var_list) {
    if(!(var_name %in% colnames(data))) {
      warning(paste("变量", var_name, "不存在"))
      next
    }
    
    # 1. 计算频数和百分比（按行）
    stat_summary <- data %>%
      filter(!is.na(.data[[var_name]])) %>%
      group_by(.data[[outcome_var]], .data[[var_name]]) %>%
      summarise(Count = n(), .groups = "drop") %>%
      group_by(.data[[var_name]]) %>%
      mutate(Percentage = Count / sum(Count) * 100,
             Fmt = sprintf("%d (%.1f)", Count, Percentage)) %>%
      ungroup() %>%
      dplyr::select(var_name, outcome_var, Fmt) %>%
      pivot_wider(names_from = outcome_var, 
                  values_from = Fmt,
                  names_prefix = "OA_")
    
    # 2. 计算卡方检验P值
    # 创建2x2或Rx2列联表
    contingency_table <- table(data[[var_name]], data[[outcome_var]])
    
    # 卡方检验（自动处理期望频数<5的情况）
    chi_result <- tryCatch({
      if(min(table(data[[var_name]])) < 1) {
        # 如果某个类别样本量太小，使用Fisher精确检验
        fisher.test(contingency_table)$p.value
      } else {
        chisq.test(contingency_table)$p.value
      }
    }, error = function(e) {
      warning(paste(var_name, "检验出错:", e$message))
      NA
    })
    
    # 3. 添加P值到表格
    stat_summary$P_value <- sprintf("%.3f", chi_result)
    
    all_tables[[var_name]] <- stat_summary
  }
  return(all_tables)
}

# ============== 使用示例 ==============

var_list <- c("Sex","Ethnicity","Qualification","Alcohol","Smoking", "BMI", "HBP", "DM", "CHD", "Depression", "Center")

# 生成带P值的表格
tables_list <- create_multiple_tables(data2, "HandOA_all", var_list)
# 2. 合并所有表格并添加变量名标识
combined_table <- bind_rows(tables_list, .id = "Variable")

# 查看完整表格（包含P值列）
View(combined_table)
write.csv(combined_table, "demographics_combined_with_pvalues.csv", row.names = FALSE)




#=========================
# ============== 统计连续变量函数 ==============

library(dplyr)

create_continuous_table <- function(data, outcome_var, cont_vars) {
  all_tables <- list()
  
  for(var_name in cont_vars) {
    if(!(var_name %in% colnames(data))) {
      warning(paste("变量", var_name, "不存在"))
      next
    }
    
    # 1. 计算每组的均值和标准差
    stats_by_group <- data %>%
      filter(!is.na(.data[[var_name]])) %>%
      group_by(.data[[outcome_var]]) %>%
      summarise(
        Mean = mean(.data[[var_name]], na.rm = TRUE),
        SD = sd(.data[[var_name]], na.rm = TRUE),
        N = n(),
        .groups = "drop"
      )
    
    # 2. 执行t检验（修正：使用标准R语法）
    # 创建临时数据框，确保没有缺失值
    temp_data <- data %>%
      select(all_of(c(var_name, outcome_var))) %>%
      filter(!is.na(.data[[var_name]]))
    
    t_test_result <- tryCatch({
      # 使用标准R公式语法
      formula_expr <- as.formula(paste(var_name, "~", outcome_var))
      t.test(formula_expr, data = temp_data)
    }, error = function(e) {
      warning(paste(var_name, "t检验失败:", e$message))
      NULL
    })
    
    # 3. 格式化结果
    if(!is.null(t_test_result)) {
      formatted_table <- stats_by_group %>%
        transmute(
          Variable = var_name,
          # 格式化为: 均值 (SD)
          Fmt = sprintf("%.1f (%.1f)", Mean, SD),
          Group = .data[[outcome_var]]
        ) %>%
        pivot_wider(
          names_from = Group,
          values_from = Fmt,
          names_prefix = "OA_"
        ) %>%
        mutate(
          # 添加P值列（保留3位小数）
          P_value = sprintf("%.3f", t_test_result$p.value),
          # 标记显著性
          Significant = ifelse(t_test_result$p.value < 0.05, "*", ""),
          .before = 2
        )
      
      all_tables[[var_name]] <- formatted_table
    }
  }
  return(all_tables)
}

# ============== 快速测试 ==============
cont_vars <- c("Age", "TDI")
# ============== 正式运行 ==============

cont_tables <- create_continuous_table(data2, "HandOA_all", cont_vars)

# 查看结果
print(cont_tables$Age)
print(cont_tables$TDI)

# 合并表格
combined_cont_table <- bind_rows(cont_tables, .id = "Variable_Name")
View(combined_cont_table)