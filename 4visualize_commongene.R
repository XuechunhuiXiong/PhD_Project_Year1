library(ggplot2)
library(patchwork)
library(pheatmap)
library(tidyr)
library(tibble)
# ============================================================
# 准备数据
# ============================================================

common_data <- read_excel("common_genes_information.xlsx")
# 准备数据：提取log2FC和方向
plot_data <- common_data %>%
  select(Gene, 
         single_log2FC = `single_log2 (CSD / Sham)`,
         multiple_log2FC = `multiple_log2 (CSD / Sham)`,
         single_dir = single_direction,
         multiple_dir = multiple_direction) %>%
  # 创建方向组合分类
  mutate(
    dir_group = case_when(
      single_dir == "up" & multiple_dir == "up"   ~ "up/up",
      single_dir == "down" & multiple_dir == "up" ~ "down/up",
      single_dir == "up" & multiple_dir == "down" ~ "up/down",
      single_dir == "down" & multiple_dir == "down" ~ "down/down",
      TRUE ~ "other"
    ),
    # 添加一个标识显著性的列（如果Qvalue可用，可加上）
    # 这里简化
  )
# ============================================================
# 散点图
# ============================================================

# 绘制散点图
p1 <- ggplot(plot_data, aes(x = single_log2FC, y = multiple_log2FC, color = dir_group)) +
  geom_point(size = 3, alpha = 0.8) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
  geom_abline(slope = 1, intercept = 0, linetype = "dotted", color = "red") +  # 对角线（完全一致）
  scale_color_manual(
    name = "Direction",
    values = c("up/up" = "#E41A1C",      # 红色
               "down/up" = "#377EB8",    # 蓝色
               "up/down" = "#4DAF4A",    # 绿色
               "down/down" = "#984EA3"), # 紫色
    labels = c("up/up" = "Single↑ Multiple↑",
               "down/up" = "Single↓ Multiple↑",
               "up/down" = "Single↑ Multiple↓",
               "down/down" = "Single↓ Multiple↓")
  ) +
  labs(
    title = "Common genes: log2FC comparison",
    subtitle = paste("Single CSD vs Multiple CSD (n =", nrow(plot_data), "genes)"),
    x = "log2FC (Single CSD / Sham)",
    y = "log2FC (Multiple CSD / Sham)"
  ) +
  theme_minimal() +
  theme(
    legend.position = "right",
    plot.title = element_text(hjust = 0.5, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5)
  )

print(p1)

# ============================================================
# 条形图
# ============================================================
# 统计方向计数
dir_counts <- common_data %>%
  summarise(
    Single_up = sum(single_direction == "up", na.rm = TRUE),
    Single_down = sum(single_direction == "down", na.rm = TRUE),
    Multiple_up = sum(multiple_direction == "up", na.rm = TRUE),
    Multiple_down = sum(multiple_direction == "down", na.rm = TRUE)
  ) %>%
  pivot_longer(everything(), names_to = "group", values_to = "count") %>%
  separate(group, into = c("model", "direction"), sep = "_")

# 绘制条形图
p2 <- ggplot(dir_counts, aes(x = model, y = count, fill = direction)) +
  geom_bar(stat = "identity", position = "dodge", width = 0.7) +
  geom_text(aes(label = count), 
            position = position_dodge(width = 0.7), 
            vjust = -0.5, size = 3) +
  scale_fill_manual(values = c("up" = "#E41A1C", "down" = "#377EB8"),
                    labels = c("up" = "Up-regulated", "down" = "Down-regulated")) +
  labs(
    title = "Direction of common mRNAs",
    x = "Model",
    y = "Number of genes",
    fill = "Regulation"
  ) +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

print(p2)
ggsave("barplot_direction_counts.png", p2, width = 5, height = 5, dpi = 300)

# ============================================================
# 热图
# ============================================================
# 准备热图矩阵
heatmap_data <- common_data %>%
  select(Gene, 
         single_log2FC = `single_log2 (CSD / Sham)`,
         multiple_log2FC = `multiple_log2 (CSD / Sham)`) %>%
  # 去除缺失值
  na.omit() %>%
  # 转换为矩阵（行=基因，列=模型）
  column_to_rownames("Gene") %>%
  as.matrix()

# 设置颜色范围（对称，以0为中心）
library(pheatmap)
max_abs <- max(abs(heatmap_data), na.rm = TRUE)
breaks <- seq(-max_abs, max_abs, length.out = 101)

p3 <- pheatmap(
  heatmap_data,
  main = "log2FC of common genes",
  cluster_rows = TRUE,
  cluster_cols = FALSE,   # 只有两列，不聚类列
  show_rownames = TRUE,   # 如果基因数太多可改为FALSE
  fontsize_row = 8,
  color = colorRampPalette(c("#377EB8", "white", "#E41A1C"))(100),
  breaks = breaks,
  angle_col = 0,
  cellwidth = 80,
  cellheight = 10
)

# 保存热图（pheatmap直接保存）
pheatmap(
  heatmap_data,
  filename = "heatmap_log2FC.png",
  width = 6, height = 10,
  main = "log2FC of common genes",
  cluster_rows = TRUE,
  show_rownames = TRUE,
  fontsize_row = 8,
  color = colorRampPalette(c("#377EB8", "white", "#E41A1C"))(100),
  breaks = breaks
)

# ============================================================
# 气泡图
# ============================================================

# 准备气泡图数据（假设Qvalue列存在）
bubble_data <- common_data %>%
  select(Gene,
         single_log2FC = `single_log2 (CSD / Sham)`,
         single_q = `single_Qvalue (CSD / Sham)`,
         multiple_log2FC = `multiple_log2 (CSD / Sham)`,
         multiple_q = `multiple_Qvalue (CSD / Sham)`) %>%
  # 计算 -log10(Qvalue)，并将0替换为极小值
  mutate(
    single_sig = -log10(single_q + 1e-300),
    multiple_sig = -log10(multiple_q + 1e-300)
  ) %>%
  pivot_longer(cols = c(single_log2FC, multiple_log2FC),
               names_to = "model",
               values_to = "log2FC") %>%
  pivot_longer(cols = c(single_sig, multiple_sig),
               names_to = "model_sig",
               values_to = "neg_log10_q") %>%
  filter(substr(model, 1, 6) == substr(model_sig, 1, 6)) %>%
  mutate(model = ifelse(grepl("single", model), "Single CSD", "Multiple CSD"))

# 绘制气泡图
p4 <- ggplot(bubble_data, aes(x = model, y = Gene, size = neg_log10_q, color = log2FC)) +
  geom_point(alpha = 0.8) +
  scale_color_gradient2(low = "#377EB8", mid = "white", high = "#E41A1C",
                        midpoint = 0, name = "log2FC") +
  scale_size_continuous(name = "-log10(Qvalue)", range = c(2, 10)) +
  labs(
    title = "Common genes: log2FC and significance",
    x = "",
    y = "Gene"
  ) +
  theme_minimal() +
  theme(
    axis.text.y = element_text(size = 8),
    axis.text.x = element_text(angle = 0, hjust = 0.5),
    plot.title = element_text(hjust = 0.5, face = "bold")
  )

print(p4)
ggsave("bubble_plot.png", p4, width = 8, height = 10, dpi = 300)

# ============================================================
# 折线图
# ============================================================

# 准备折线图数据
line_data <- common_data %>%
  select(Gene, 
         single_log2FC = `single_log2 (CSD / Sham)`,
         multiple_log2FC = `multiple_log2 (CSD / Sham)`,
         single_direction, 
         multiple_direction) %>%
  pivot_longer(cols = c(single_log2FC, multiple_log2FC),
               names_to = "model",
               values_to = "log2FC") %>%
  mutate(model = ifelse(model == "single_log2FC", "Single", "Multiple"),
         dir_comb = paste(single_direction, multiple_direction, sep = "/"))

# 将 model 列设为因子，确保 Single 在左，Multiple 在右
line_data$model <- factor(line_data$model, levels = c("Single", "Multiple"))

# 绘制折线图（包含所有四种方向组合）
p5 <- ggplot(line_data, aes(x = model, y = log2FC, group = Gene, color = dir_comb)) +
  geom_line(alpha = 0.7, linewidth = 0.8) +
  geom_point(size = 2) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  scale_color_manual(
    name = "Direction\n(Single/Multiple)",
    values = c(
      "up/up" = "#E41A1C",      # 红
      "down/up" = "gold",    # 
      "up/down" = "#4DAF4A",    # 绿
      "down/down" = "#377EB8"   # 蓝
    )
  ) +
  labs(
    title = "Change of log2FC from Single to Multiple CSD",
    subtitle = "Each line represents a common gene",
    x = "",
    y = "log2FC (CSD / Sham)"
  ) +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5))

print(p5)
ggsave("line_plot_individual_genes.png", p5, width = 6, height = 5, dpi = 300)


# ============================================================
# 合并
# ============================================================

#合并图像
library(patchwork)
combined_horizontal <- p2 + p5 + 
  plot_layout(widths = c(2, 3)) +  # 折线图更宽，条形图更窄
  plot_annotation(
    title = "Common genes: Single CSD vs Multiple CSD",
    theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14))
  )
print(combined_horizontal)
# 保存时增加总宽度（原来是12，现在增加到16-18）
ggsave("combined_wide.png", combined_horizontal, 
       width = 16,   # 从12增加到16
       height = 6,   # 高度保持不变或适当增加
       dpi = 300)








# ============================================================
# ============================================================
#补充！四种方向
# ============================================================
# 统计数量
dir_counts <- plot_data %>%
  group_by(dir_group) %>%
  summarise(count = n()) %>%
  filter(dir_group != "other")  # 移除可能的其他（如果没有则保留）

# 设置顺序（可选：按 up/up, up/down, down/up, down/down 或按逻辑排序）
dir_counts$dir_group <- factor(dir_counts$dir_group,
                               levels = c("up/up", "up/down", "down/up", "down/down"))

# 绘制条形图
p_bar <- ggplot(dir_counts, aes(x = dir_group, y = count, fill = dir_group)) +
  geom_bar(stat = "identity", width = 0.6) +
  geom_text(aes(label = count), vjust = -0.5, size = 5) +
  scale_fill_manual(values = c("up/up" = "#E41A1C",
                               "up/down" = "#4DAF4A",
                               "down/up" = "gold",
                               "down/down" = "#377EB8")) +
  labs(title = "Number of genes by direction combination",
       x = "Direction (Single / Multiple)",
       y = "Count") +
  theme_minimal() +
  theme(legend.position = "none")

print(p_bar)
ggsave("direction_count_barplot.png", p_bar, width = 5, height = 6, dpi = 300)

# 绘制比例条形图
dir_counts_pct <- plot_data %>%
  group_by(dir_group) %>%
  summarise(count = n()) %>%
  filter(dir_group != "other") %>%
  mutate(percent = count / sum(count) * 100)

p_bar_pct <- ggplot(dir_counts_pct, aes(x = "", y = percent, fill = dir_group)) +
  geom_bar(stat = "identity", width = 1) +
  coord_polar(theta = "y") +   # 变成饼图
  geom_text(aes(label = paste0(round(percent, 1), "%")), 
            position = position_stack(vjust = 0.5)) +
  scale_fill_manual(values = c("up/up" = "#E41A1C",
                               "up/down" = "#4DAF4A",
                               "down/up" = "gold",
                               "down/down" = "#377EB8")) +
  labs(title = "Proportion of direction combinations") +
  theme_void()
print(p_bar_pct)
ggsave("direction_count_barplot_pct.png", p_bar_pct, width = 5, height = 5.5, dpi = 300)

# 拼接，假设 p5 是折线图，p_bar 是条形图
combined_plot <- p5 + p_bar + 
  plot_layout(widths = c(3, 2)) +
  plot_annotation(title = "Common gene expression patterns")

ggsave("combined_line_bar.png", combined_plot, width = 14, height = 6, dpi = 300)
