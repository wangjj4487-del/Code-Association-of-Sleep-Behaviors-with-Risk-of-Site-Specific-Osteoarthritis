data <- read.table("~/Documents/gsea_inp.txt", header = FALSE)

sum(data_Pro$KneeOA_all==1)
sum(data_Pro$HipOA_all==1)
sum(data_Pro$HandOA_all==1)

table(SleepGSEA_max$Protein, useNA = "ifany")
colnames(SleepGSEA)

library(dplyr)

# SleepGSEA 是你的原始数据框（Protein, SB, beta三列）

library(dplyr)

# 1. 过滤：只保留beta全正或全负的蛋白（有正有负的整组删除）
# 2. 筛选：每个蛋白保留|beta|最大的那一行
SleepGSEA_filtered <- SleepGSEA %>%
  group_by(Protein) %>%
  filter(n_distinct(sign(beta)) == 1) %>%  # 核心：sign(beta)只有1个值（全正或全负）
  slice_max(order_by = abs(beta), n = 1, with_ties = FALSE)

# 3. 检查被删除的蛋白（有正有负的那些）
deleted_proteins <- SleepGSEA %>%
  group_by(Protein) %>%
  filter(n_distinct(sign(beta)) > 1) %>%    # 筛选出有正有负的组
  pull(Protein) %>%
  unique()

cat("被删除的蛋白数量:", length(deleted_proteins), "\n")
cat("被删除的蛋白:", paste(deleted_proteins, collapse = ", "), "\n")

# 2. 自动筛选每个Protein中|beta|最大的行
SleepGSEA_max <- SleepGSEA_filtered %>%
  group_by(Protein) %>%
  slice_max(order_by = abs(beta), n = 1, with_ties = FALSE)

# 3. 验证结果（查看几个蛋白的原始 vs 筛选后）
example_protein <- "CRTAC1"  # 改成你想检查的蛋白名
original_data <- SleepGSEA %>% filter(Protein == example_protein)
selected_data <- SleepGSEA_max %>% filter(Protein == example_protein)

print(original_data)   # 该蛋白所有原始数据
print(selected_data)   # 筛选后保留的行

# 4. 检查总行数变化
cat("原始行数:", nrow(SleepGSEA), "\n")
cat("筛选后行数:", nrow(SleepGSEA_max), "\n")
cat("共保留了", nrow(SleepGSEA_max), "个唯一蛋白\n")

# 5. 保存结果
write.csv(SleepGSEA_max, "SleepGSEA_max_beta.csv", row.names = FALSE)
SleepGSEA_max <- SleepGSEA_max[, -2]
library(stringr)
SleepGSEA_max$Protein <- str_extract(SleepGSEA_max$Protein, "^[^.]+")

SleepGSEA_max %>%
  write.table(
    file = "SleepGSEA_final.txt",  # 文件名
    sep = "\t",                     # 制表符分隔（txt格式）
    row.names = FALSE,              # 不导出行号
    quote = FALSE                   # 不添加引号
  )


# 严格按GSEA要求的.rnk格式输出（Tab分隔，无引号，无多余空格）
write.table(
  SleepGSEA_max,
  "~/Documents/gsea_input.rnk",  # 关键：使用.rnk扩展名
  sep = "\t",          # 明确指定Tab分隔
  row.names = FALSE,   # 不保存行名
  col.names = FALSE,   # 不保存列名
  quote = FALSE        # 禁用引号（关键！）
)
write.table(
  KneeOA_Adj,
  "~/Documents/XJN.rnk",  # 关键：使用.rnk扩展名
  sep = "\t",          # 明确指定Tab分隔
  row.names = FALSE,   # 不保存行名
  col.names = FALSE,   # 不保存列名
  quote = FALSE        # 禁用引号（关键！）
)




colnames(Overlap_knee)
library(dplyr)
library(clusterProfiler)
install.packages("ReactomePA")
BiocManager::install(c("clusterProfiler", "org.Hs.eg.db", "enrichplot"))
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(dplyr)
library(clusterProfiler)   # GSEA分析核心包
library(org.Hs.eg.db)      # 人类基因注释
library(enrichplot)        # 可视化
library(dplyr)             # 数据处理
library(fgsea)
library(org.Hs.eg.db)
library(KEGGREST)
library(ReactomePA)
library(AnnotationDbi)
library(dplyr)

Overlap_knee_clean <- Overlap_knee %>%
  filter(!((beta > 0 & HR_Knee < 1) | (beta < 0 & HR_Knee > 1)))


Overlap_knee_unique <- Overlap_knee_clean %>%
  group_by(Protein) %>%
  slice_max(order_by = abs(beta), n = 1, with_ties = FALSE) %>%
  ungroup()


print(Overlap_knee_unique$Protein)
print(Overlap_knee_unique$beta)
# ========== 1. 准备Rank List ==========
# 从 "ACAN.Aggrecan.core.protein" 提取 "ACAN"
Overlap_knee_unique <- Overlap_knee_unique %>%
  mutate(
    Gene_Symbol = sub("\\..*$", "", Protein),  # 删除第一个点号及之后所有内容
    abs_beta = abs(beta)
  ) %>%
  group_by(Gene_Symbol) %>%
  slice_max(order_by = abs_beta, n = 1, with_ties = FALSE) %>%
  ungroup()

# 构建Ranked List（用于GSEA）
rank_list <- setNames(Overlap_knee_unique$beta, Overlap_knee_unique$Gene_Symbol)
rank_list <- sort(rank_list, decreasing = TRUE)

# 去除NA和空字符串
rank_list <- rank_list[!is.na(names(rank_list)) & names(rank_list) != ""]
rank_list <- rank_list[!duplicated(names(rank_list))]

cat("用于GSEA的蛋白数:", length(rank_list), "\n")
cat("Rank范围:", round(range(rank_list), 4), "\n")

# ========== 2. 加载基因集（示例：Reactome） ==========
# 从MSigDB下载的GMT文件路径
gmt_file <- "/Users/macbookair2025/Downloads/c5.go.bp.v2023.1.Hs.symbols.gmt"
pathways <- fgsea::gmtPathways(gmt_file)

# ========== 3. 准备基因列表 ==========
# 确保 Overlap_knee_unique 包含 Gene_Symbol 和 beta 列
gene_list <- setNames(Overlap_knee_unique$beta, Overlap_knee_unique$Gene_Symbol)
gene_list <- sort(gene_list, decreasing = TRUE)
cat("用于GSEA的蛋白数:", length(gene_list), "\n")
cat("Effect size范围:", round(range(gene_list), 4), "\n")

# ========== 4. 运行GSEA（GO-BP，适合小样本） ==========
# 重新运行，pvalueCutoff=1 查看所有结果（不管是否显著）
gsea_results <- gseGO(
  geneList = gene_list,
  OrgDb = org.Hs.eg.db,
  keyType = "SYMBOL",
  ont = "BP",
  minGSSize = 3,
  maxGSSize = 500,
  pvalueCutoff = 1,        # 改为1，保留所有结果
  pAdjustMethod = "BH",
  verbose = FALSE
)

# 查看结果（按p值排序）
results_df <- as.data.frame(gsea_results) %>%
  arrange(p.adjust) %>%
  select(Description, NES, pvalue, p.adjust, setSize, core_enrichment)

cat("总共富集到通路数:", nrow(results_df), "\n")
head(results_df, 15)  # 查看前15个（即使不显著）
library(ggplot2)

# ========== 5. 可视化 ==========

dotplot(gsea_results, 
        showCategory = 15,      # 显示前15个
        split = ".sign",        # 按正负NES分组
        title = "GSEA: Knee OA-Associated Proteins") +
  facet_grid(. ~ sign) +       # 分开显示正/负富集
  theme_bw(base_size = 12)

# 重新运行，pvalueCutoff=1 保留所有通路
gsea_results_all <- gseGO(
  geneList = gene_list,
  OrgDb = org.Hs.eg.db,
  keyType = "SYMBOL",
  ont = "BP",
  minGSSize = 3,
  pvalueCutoff = 1.0,  # 关键：改为1保留所有
  verbose = FALSE
)

# # A. 条形图（Top显著通路）（移除 facet，因为可能只有单方向富集）
library(ggplot2)
dotplot(gsea_results_all, 
        showCategory = 15,
        title = "GSEA: All GO-BP Pathways (366 Proteins)") +
  theme_bw(base_size = 12)


# B. 富集曲线（Running Score，类似GSEA经典图）
# 选择最显著的通路展示
if(nrow(as.data.frame(gsea_results)) > 0) {
  top_pathway <- gsea_results@result$ID[1]
  gseaplot2(gsea_results, 
            geneSetID = top_pathway, 
            title = gsea_results@result$Description[1])}


# ========== 6. 导出结果 ==========
# 转换为数据框并整理
gsea_df <- as.data.frame(gsea_results) %>%
  select(ID, Description, setSize, enrichmentRatio, 
         NES, pvalue, p.adjust, core_enrichment) %>%
  arrange(p.adjust)

# 保存为Excel
writexl::write_xlsx(gsea_df, "GSEA_Results_GO_BP_KneeOA.xlsx")
cat("结果已保存到: GSEA_Results_GO_BP_KneeOA.xlsx\n")




