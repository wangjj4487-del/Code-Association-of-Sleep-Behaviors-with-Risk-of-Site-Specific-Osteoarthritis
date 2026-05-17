covariates <- c("Age", "CHD", "DM", "HBP", "TDI","Smoking", "Alcohol",
                "BMI_level", "Sex", "Qualification", "Ethnicity_2", "Depression")

#敏感性分析1增加Center
covariates <- c("Age", "CHD", "DM", "HBP","TDI","Smoking", "Alcohol", 
                "BMI_level", "Sex", "Qualification", "Ethnicity_2","Depression","Center")
#敏感性分析2增加Met

data_Mpro_1 <- data_Mpro
#保存数据框
save(data3,file = "二分类389494data3.RData")
#删除数据框
rm(data_M)
# 删除制定列
data_Mpro_1 <- data_Mpro_1[, -5]
data2 <- data2[, -c(22:280)]
colnames(data_Mpro_1)[c(5)] <- "BMI_level"
# 根据ID列进行左连接（保留data的所有行）
data2 <- merge(data2, new_df, by = "ID", all.x = TRUE)
# 备份
data_copy <- data2
data3 <- data2 #用data3是data2开始清理协变量前的副本，data2洗了年龄、BMI、种族什么的
# 还原
data2 <- data_copy
#查看有多少NA值
sum(is.na(data$Qualification))

new_df2 <- data[ , c(1,6)]
data3 <- merge(data3, new_df2, by = "ID", all.x = TRUE)

# 3. 检查区域与主要结局(OA)的交叉表
table(data_Pro$Region, data_Pro$HandOA_all)


#-第二步------------------
data_P_1 <- data_P_copy
data_P_1 <- subset(data_P_1, KneeOA != 1)
data_P_1 <- subset(data_P_1, HipOA != 1)
data_P_1 <- subset(data_P_1, HandOA != 1)
data_P_1 <- data_P_1[!is.na(data_P_1$MET), ]
# 对MET进行分级
data_2 <- data2 %>% 
  mutate(
    MET = as.numeric(as.character(MET)),
    MET_level = case_when(
      is.na(MET)                        ~ NA_character_,
      MET <  600                        ~ "Low",
      MET <= 3000                       ~ "Medium",
      MET >  3000                       ~ "High"),
    MET_level = factor(MET_level,
                       levels = c("Low", "Medium", "High")))
data_2 <- data_2[!is.na(data_2$MET_level), ]


new_df <- data[ , c(1, 6)]
data3 <- merge(data3, new_df, by = "ID", all.x = TRUE)
data2$CHD[data2$CHD_supply == 1] <- 1
table(data2$CHD, useNA = "ifany")

# 补充CHD
new_df <- data_ICD[ , c(1, 316)]
data2 <- merge(data2, new_df, by = "ID", all.x = TRUE)
data2$CHD[data2$CHD_supply == 1] <- 1
table(data2$CHD, useNA = "ifany")
27155

# 补充HBP
new_df <- data_ICD[ , c(1, 320)]
data2 <- merge(data2, new_df, by = "ID", all.x = TRUE)
data2$HBP[data2$HBP_supply == 1] <- 1
table(data2$HBP, useNA = "ifany")
148292

# 补充DM
new_df <- data_ICD[ , c(1, 321)]
data2 <- merge(data2, new_df, by = "ID", all.x = TRUE)
data_X$DM[data_X$DM_supply == 1] <- 1
table(data_X$DM, useNA = "ifany")
26863













































