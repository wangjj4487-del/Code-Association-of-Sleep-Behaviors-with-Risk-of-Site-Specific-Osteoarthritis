library(ggplot2)
library(dplyr)
library(tidyr)
library(scales) 



Metablites_HandOA <- Metablites_HandOA %>%
  group_by(Metabolite) %>%
  slice_max(Prop_Med, n = 1, with_ties = FALSE) %>%
  ungroup()

Metablites_HandOA_filter <- Metablites_HandOA %>%
  filter(Prop_Med >= 0.01)
Metablites_HandOA_filter$class[7] <- "Others"
# 1. 基础数据预处理
gap_fraction <- 0.08

plot_data <- Metablites_HandOA_filter %>%
  arrange(class, desc(Prop_Med)) %>%
  mutate(Prop_Med_pct = Prop_Med * 100) %>%
  group_by(class) %>%
  mutate(class_n = n(), class_order = row_number()) %>%
  ungroup()

# 提前计算最大值，供后续计算 label 坐标使用
max_prop <- max(plot_data$Prop_Med_pct, na.rm = TRUE)
y_breaks <- seq(0, ceiling(max_prop), by = 1)

# 2. 计算极坐标位置信息
class_info <- plot_data %>%
  distinct(class, class_n) %>%
  mutate(
    total_n = sum(class_n),
    total_angle = 2 * pi * (1 - gap_fraction),
    angle_width = total_angle * class_n / total_n,
    gap_width = 2 * pi * gap_fraction / n(),
    # 计算起始角度，加入间隙
    class_start = (cumsum(angle_width) - angle_width) + (row_number() - 0.5) * gap_width,
    class_end = class_start + angle_width,
    class_mid = (class_start + class_end) / 2
  )

# 3. 合并坐标信息并处理标签旋转
plot_data <- plot_data %>%
  left_join(class_info, by = c("class", "class_n")) %>%
  mutate(
    theta = class_start + angle_width * (class_order - 0.5) / class_n,
    angle_deg = theta * 180 / pi,
    # 标签旋转逻辑：使文字在圆周上始终保持易读方向
    angle_final = 90 - angle_deg,
    angle_final = ifelse(theta > pi, angle_final + 180, angle_final),
    hjust_final = ifelse(theta > pi, 1, 0),
    label_y = Prop_Med_pct + (max_prop * 0.03) 
  )

# 4. 绘制底部的分类弧线数据
arc_data <- class_info %>%
  rowwise() %>%
  mutate(
    r = -max_prop * 0.05, # 稍微向下偏移
    theta = list(seq(class_start, class_end, length.out = 50))
  ) %>%
  unnest(theta)

# 5. 绘制分类标签数据
label_data <- class_info %>%
  mutate(
    label_r = -max_prop * 0.25,
    angle_deg = class_mid * 180 / pi,
    angle_adj = 90 - angle_deg,
    angle_final = ifelse(class_mid > pi, angle_adj + 180, angle_adj),
    hjust_final = ifelse(class_mid > pi, 1, 0)
  )


# 6. 正式绘图
ggplot(plot_data, aes(x = theta, y = Prop_Med_pct, fill = beta)) +
  
  # --- 自定义 Y 轴刻度 (放在 0 度位置) ---
  annotate("segment", x = 0, xend = 0, y = 0, yend = max_prop, 
           color = "grey50", linewidth = 0.6) +
  annotate("segment", 
           x = 2 * pi - 0.03, xend = 0, 
           y = y_breaks, yend = y_breaks,
           color = "grey50", linewidth = 0.1) +
  
  # --- 柱状图主体 ---
  geom_bar(stat = "identity", 
           width = plot_data$angle_width / plot_data$class_n * 0.9,
           color = "white", 
           linewidth = 0.1) +
  
  # --- 代谢物名称标签 ---
  geom_text(aes(x = theta, y = label_y, label = Metabolite, 
                angle = angle_final, hjust = hjust_final),
            size = 2.2, color = "grey20", inherit.aes = FALSE) +
  
  # --- 分类底部的黑线弧 ---
  geom_path(data = arc_data,
            aes(x = theta, y = r, group = class),
            inherit.aes = FALSE,
            color = "black",
            linewidth = 0.4) +
  
  # --- 分类名称标签 ---
  geom_text(data = label_data,
            aes(x = class_mid, y = label_r, label = class, 
                angle = angle_final, hjust = hjust_final),
            inherit.aes = FALSE,
            size = 3.2, 
            fontface = "bold",
            color = "black") +
  
  # --- 颜色与坐标系配置 ---
  scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", 
                       midpoint = 0, name = "Beta",
                       # --- 关键修改：固定范围 ---
                       limits = c(-0.1, 0.1), 
                       oob = scales::squish ) +
  # 这里的下限 -max_prop * 0.5 保证了圆心处有足够的留白放置分类标签
  scale_y_continuous(limits = c(-max_prop * 0.5, max_prop * 1.1), 
                     expand = c(0, 0)) +
  # 限制 x 轴范围，同时确保所有 annotate 的 x 都在此范围内
  scale_x_continuous(limits = c(0, 2 * pi), expand = c(0, 0)) +
  coord_polar(start = 0, clip = "off") + 
  
  annotate("text", x = 2 * pi , y = y_breaks, label = paste0(y_breaks, "%"), 
           hjust = 1, size = 3, color = "black", fontface = "italic") +
  
  # --- 主题美化 ---
  theme_minimal() +
  theme(axis.text = element_blank(),
        axis.title = element_blank(),
        panel.grid = element_blank(),
        legend.position = "right",
        plot.margin = margin(20, 20, 20, 20),
        plot.title = element_text(hjust = 0.5, size = 14, face = "bold")) +
  labs(title = "Hand OA")


# ========== 5. 保存高清图 ==========
# 在运行完 ggplot(...) 代码后直接运行：
ggsave(
  filename = "Hand_OA_Circular_Plot.svg", # 文件名，可以改后缀为 .pdf, .svg, .tiff
  plot = last_plot(),   # 指定保存最后的绘图结果
  width = 20, height = 20,  dpi = 300)



















