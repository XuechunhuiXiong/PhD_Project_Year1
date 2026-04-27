# ============================================================
# 筛选 |log2FC| ≥ 1 的基因 + 密度图和直方图（0.5间隔，双模型标注）
# ============================================================

# 1.筛选绝对值 log2FC ≥ 1 的基因并保存
library(dplyr)
library(readxl)
library(writexl)
library(ggplot2)

# 假设 single_mRNA 和 multiple_mRNA 已读入（如果未读入，先读入）
single_mRNA <- read_excel("single_mRNA.xlsx")
multiple_mRNA <- read_excel("multiple_mRNA.xlsx")

# 筛选
log2_col <- "log2 (CSD / Sham)"
single_fc1 <- single_mRNA %>% filter(abs(!!sym(log2_col)) >= 1)
multiple_fc1 <- multiple_mRNA %>% filter(abs(!!sym(log2_col)) >= 1)

write_xlsx(single_fc1, "single_mRNA_fc1.xlsx")
write_xlsx(multiple_fc1, "multiple_mRNA_fc1.xlsx")
cat("已保存 single_mRNA_fc1.xlsx (", nrow(single_fc1), "个基因)\n")
cat("已保存 multiple_mRNA_fc1.xlsx (", nrow(multiple_fc1), "个基因)\n")

# 2. 密度分布图（两模型叠加，阈值虚线 ±0.5 和 ±1）
# 提取 log2FC 并添加模型标签
single_log2 <- single_mRNA %>% 
  select(log2FC = all_of(log2_col)) %>% 
  mutate(Model = "Single CSD") %>% 
  filter(!is.na(log2FC))

multiple_log2 <- multiple_mRNA %>% 
  select(log2FC = all_of(log2_col)) %>% 
  mutate(Model = "Multiple CSD") %>% 
  filter(!is.na(log2FC))

combined <- bind_rows(single_log2, multiple_log2)

# 自定义颜色（不要标准红蓝）
colors <- c("Single CSD" = "#F8766D", "Multiple CSD" = "#00BFC4")  # 默认 ggplot 橙红和青绿

p_density <- ggplot(combined, aes(x = log2FC, color = Model, fill = Model)) +
  geom_density(alpha = 0.3, size = 1) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray30", size = 0.6) +
  geom_vline(xintercept = c(-0.5, 0.5), linetype = "dotdash", color = "gray50", size = 0.5) +
  geom_vline(xintercept = c(-1, 1), linetype = "longdash", color = "gray50", size = 0.5) +
  scale_color_manual(values = colors) +
  scale_fill_manual(values = colors) +
  scale_x_continuous(breaks = c(-3, -2, -1, -0.5, 0, 0.5, 1, 2, 3)) +
  labs(title = "log2FC distribution (mRNAs with |log2FC ≥ 0.5|)",
       x = "log2(Fold Change)", y = "Density") +
  theme_minimal() +
  theme(legend.position = "right")

ggsave("density_combined.png", p_density, width = 8, height = 5, dpi = 300)
print(p_density)

# 3. 直方图（0.5 间隔，双模型，标注位置区分）
# 3.1 确定横坐标范围（按0.5的倍数扩展）
range_all <- range(combined$log2FC, na.rm = TRUE)
bin_width <- 0.5
min_break <- floor(range_all[1] / bin_width) * bin_width
max_break <- ceiling(range_all[2] / bin_width) * bin_width
breaks_bins <- seq(min_break, max_break + bin_width, by = bin_width)  # +bin_width 确保包含最大值

# 3.2 计算每个模型的频数
combined_bin <- combined %>%
  mutate(bin = cut(log2FC, breaks = breaks_bins, include.lowest = TRUE, right = FALSE))

hist_stats <- combined_bin %>%
  group_by(Model, bin) %>%
  summarise(count = n(), .groups = "drop") %>%
  mutate(bin_center = sapply(as.character(bin), function(b) {
    nums <- as.numeric(unlist(strsplit(gsub("\\(|\\)|\\[|\\]", "", b), ",")))
    mean(nums)
  }))

# 3.3 为 Single 标签设置 Y 坐标在 X 轴下方
max_count <- max(hist_stats$count)
y_offset_bottom <- -max_count * 0.03   # 负值，位于 X 轴下方

# 3.4 绘制直方图
p_hist <- ggplot(combined, aes(x = log2FC, fill = Model)) +
  geom_histogram(breaks = breaks_bins, alpha = 0.5, position = "identity") +
  # Multiple 标签在柱子上方
  geom_text(data = hist_stats %>% filter(Model == "Multiple CSD"),
            aes(x = bin_center, y = count, label = count),
            vjust = -0.3, size = 3, color = "#00BFC4") +
  # Single 标签在 X 轴下方
  geom_text(data = hist_stats %>% filter(Model == "Single CSD"),
            aes(x = bin_center, y = y_offset_bottom, label = count),
            vjust = 0.5, size = 3, color = "#F8766D") +
  # 阈值线（可选）
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray30") +
  geom_vline(xintercept = c(-0.5, 0.5), linetype = "dotdash", color = "gray50") +
  geom_vline(xintercept = c(-1, 1), linetype = "longdash", color = "gray50") +
  # 坐标轴设置：刻度每0.5一个，但只显示整数标签
  scale_x_continuous(
    breaks = seq(min_break, max_break, by = 0.5),
    labels = function(x) ifelse(x %% 1 == 0, as.character(x), ""),
    limits = c(min_break, max_break)
  ) +
  scale_y_continuous(limits = c(y_offset_bottom * 1.2, max_count * 1.1)) +
  scale_fill_manual(values = colors) +
  labs(title = "Histogram of log2FC (mRNAs with |log2FC ≥ 0.5|)",
       x = "log2(Fold Change)", y = "Frequency") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        plot.margin = margin(b = 10))  # 底部留空给 Single 标签

ggsave("histogram_combined.png", p_hist, width = 10, height = 6, dpi = 300)
print(p_hist)

# 4.组合图形
# 4.1重叠
# 计算缩放因子
total_n <- nrow(combined)          # 总样本数（所有模型的基因数之和）
binwidth <- 0.5
scale_factor <- total_n * binwidth

# 绘制重叠图（密度曲线缩放到频数尺度）
p_overlay_scaled <- ggplot(combined, aes(x = log2FC)) +
  geom_histogram(aes(fill = Model, y = after_stat(count)),
                 breaks = breaks_bins,
                 alpha = 0.5,
                 position = "identity") +
  geom_density(aes(color = Model, y = after_stat(density) * scale_factor),
               size = 1, alpha = 0.6) +   # 密度值乘以缩放因子
  geom_text(data = hist_stats %>% filter(Model == "Multiple CSD"),
            aes(x = bin_center, y = count, label = count),
            vjust = -0.3, size = 3, color = "black") +
  geom_text(data = hist_stats %>% filter(Model == "Single CSD"),
            aes(x = bin_center, y = y_offset_bottom, label = count),
            vjust = 0.5, size = 3, color = "#F8766D") +
  geom_vline(xintercept = c(-1, -0.5, 0, 0.5, 1),
             linetype = c("longdash", "dotdash", "dashed", "dotdash", "longdash"),
             color = "gray30", size = 0.5) +
  scale_fill_manual(values = c("Single CSD" = "#F8766D", "Multiple CSD" = "#00BFC4")) +
  scale_color_manual(values = c("Single CSD" = "#F8766D", "Multiple CSD" = "#00BFC4")) +
  scale_x_continuous(
    breaks = seq(min_break, max_break, by = 0.5),
    labels = function(x) ifelse(x %% 1 == 0, as.character(x), "")
  ) +
  scale_y_continuous(
    name = "Frequency (count)",
    limits = c(y_offset_bottom * 1.2, max_count * 1.8)
  ) +
  labs(title = "log2FC distribution (mRNAs with |log2FC ≥ 0.5|)",
       x = "log2(Fold Change)") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        plot.margin = margin(b = 10))

ggsave("overlay_scaled.png", p_overlay_scaled, width = 8, height = 5, dpi = 300)
print(p_overlay_scaled)

#4.2拼凑
library(patchwork)

# 确保 p_density 和 p_hist 都是 ggplot 对象
# 可以微调主题使它们一致
p_density <- p_density + theme(legend.position = "bottom")
p_hist <- p_hist + theme(legend.position = "bottom")

p_side_by_side <- p_density + p_hist + 
  plot_layout(widths = c(1, 1)) +
  plot_annotation(title = "Comparison of density and histogram")

ggsave("side_by_side.png", p_side_by_side, width = 12, height = 5, dpi = 300)
