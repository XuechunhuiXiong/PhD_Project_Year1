# 加载包
library(readxl)
library(dplyr)
library(ggplot2)
library(writexl)
library(ggrepel)
library(tidyr)

# ==================== 1. 读取数据 ====================

# 读取包含10个common基因的文件（请根据实际文件名修改）
common_genes <- read_excel("multiple_top40_mRNA_common.xlsx")
# 提取基因列表（假设列名为 Gene_Symbol_clean）
gene_list <- unique(common_genes$Gene_Symbol_clean)
cat("待提取基因数:", length(gene_list), "\n")

# 读取两个模型的Top40表格
single_top40 <- read_excel("single_mRNA.xlsx")
multiple_top40 <- read_excel("multiple_top40.xlsx")

# ==================== 2. 提取信息并合并 ====================

# 从single_top40中提取目标基因的log2FC和Q值
single_selected <- single_top40 %>%
  filter(Gene_Symbol_clean %in% gene_list) %>%
  select(Gene_Symbol_clean, 
         log2FC_single = `log2 (CSD / Sham)`, 
         Qvalue_single = `Qvalue (CSD / Sham)`) %>%
  # 如果单个基因出现重复（理论上不应有），取第一个
  distinct(Gene_Symbol_clean, .keep_all = TRUE)

# 从multiple_top40中提取
multiple_selected <- multiple_top40 %>%
  filter(Gene_Symbol_clean %in% gene_list) %>%
  select(Gene_Symbol_clean, 
         log2FC_multiple = `log2 (CSD / Sham)`, 
         Qvalue_multiple = `Qvalue (CSD / Sham)`) %>%
  distinct(Gene_Symbol_clean, .keep_all = TRUE)

# 合并两个模型的信息（按基因名合并）
combined_df <- full_join(single_selected, multiple_selected, by = "Gene_Symbol_clean")

# 如果需要，可以再合并上common_pattern信息（如果原表中有）
# 注意列名包含括号和斜杠，需用反引号
if ("common_pattern(single/multiple)" %in% colnames(common_genes)) {
  pattern_df <- common_genes %>%
    select(Gene_Symbol_clean, common_pattern = `common_pattern(single/multiple)`) %>%
    distinct(Gene_Symbol_clean, .keep_all = TRUE)
  combined_df <- left_join(combined_df, pattern_df, by = "Gene_Symbol_clean")
}

# 查看合并结果
print(combined_df)

# 保存新表格
write_xlsx(combined_df, "common_genes_log2FC_Qvalue.xlsx")
cat("合并表格已保存为 common_genes_log2FC_Qvalue.xlsx\n")

# ==================== 3. 绘制分组条形图 ====================

# 将数据转换为长格式，便于ggplot2绘制分组柱状图
plot_data <- combined_df %>%
  select(Gene_Symbol_clean, log2FC_single, log2FC_multiple) %>%
  pivot_longer(cols = c(log2FC_single, log2FC_multiple),
               names_to = "Model",
               values_to = "log2FC") %>%
  mutate(Model = case_when(
    Model == "log2FC_single" ~ "Single CSD",
    Model == "log2FC_multiple" ~ "Multiple CSD"
  ))

# 为确保基因顺序美观，按绝对值降序排列（可选）
# 计算每个基因在两个模型中的最大|log2FC|，据此排序
gene_order <- plot_data %>%
  group_by(Gene_Symbol_clean) %>%
  summarise(max_abs = max(abs(log2FC), na.rm = TRUE)) %>%
  arrange(desc(max_abs)) %>%
  pull(Gene_Symbol_clean)

plot_data <- plot_data %>%
  mutate(Gene_Symbol_clean = factor(Gene_Symbol_clean, levels = gene_order))

# 绘制分组条形图
p <- ggplot(plot_data, aes(x = Gene_Symbol_clean, y = log2FC, fill = Model)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.6, color = "black", size = 0.3) +
  # 颜色设置：Single CSD用红棕色，Multiple CSD用青蓝色（可根据喜好调整）
  scale_fill_manual(values = c("Single CSD" = "#E41A1C", "Multiple CSD" = "#377EB8")) +
  # 添加0参考线
  geom_hline(yintercept = 0, linetype = "solid", color = "black") +
  labs(title = "Common DEGs: log2FC in Single vs Multiple CSD",
       x = "Gene Symbol",
       y = "log2 Fold Change (CSD / Sham)") +
  theme_minimal(base_size = 12) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"),
        axis.text.x = element_text(face = "italic", angle = 45, hjust = 1),
        legend.position = "top",
        legend.title = element_blank())

# 保存图形（宽度按基因数量适当调整）
ggsave("common_genes_log2FC_comparison.png", p, width = max(8, nrow(combined_df)*0.8), height = 5, dpi = 300)
cat("分组条形图已保存为 common_genes_log2FC_comparison.png\n")