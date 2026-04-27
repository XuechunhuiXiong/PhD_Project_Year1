# 加载包
library(readxl)      # 读取Excel
library(dplyr)       # 数据操作
library(tidyr)       # 数据重塑（热图需要）
library(ggplot2)     # 绘图
library(pheatmap)    # 热图（更专业的聚类热图）
library(stringr)     # 字符串处理

# 读取数据（请根据实际路径修改）
single_top20 <- read_excel("single_top20.xlsx")
multiple_top20 <- read_excel("multiple_top20.xlsx")

# 预览数据结构和列名
glimpse(single_top20)
colnames(single_top20)

# ========== Single模型 Top20 条形图 ==========

# 1. 数据准备：选取所需列，并按log2FC排序
single_bar_data <- single_top20 %>%
  dplyr::select(Gene_Symbol_clean, `log2 (CSD / Sham)`, direction, KEGG_Pathways) %>%
  arrange(desc(`log2 (CSD / Sham)`))  # 降序排列，使上调在前

# 2. 将Gene_Symbol_clean转换为因子，固定排序（防止ggplot自动按字母重排）
single_bar_data <- single_bar_data %>%
  mutate(Gene_Symbol_clean = factor(Gene_Symbol_clean, levels = Gene_Symbol_clean))

# 3. 绘制条形图
p_single_bar <- ggplot(single_bar_data, 
                       aes(x = `log2 (CSD / Sham)`, 
                           y = Gene_Symbol_clean, 
                           fill = direction)) +
  geom_col(width = 0.7) +   # 条形图
  scale_fill_manual(values = c("up" = "#E41A1C", "down" = "#377EB8")) +
  labs(title = "Single CSD Top20 Genes (by |log2FC|)",
       x = "log2 Fold Change (CSD / Sham)",
       y = "Gene Symbol") +
  theme_minimal(base_size = 12) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"),
        axis.text.y = element_text(face = "italic"),  # 基因名常用斜体
        legend.position = "top")

# 保存图片
ggsave("single_top20_barplot.png", width = 8, height = 6, dpi = 300)


multiple_bar_data <- multiple_top20 %>%
  dplyr::select(Gene_Symbol_clean, `log2 (CSD / Sham)`, direction, KEGG_Pathways) %>%
  arrange(desc(`log2 (CSD / Sham)`)) %>%
  mutate(Gene_Symbol_clean = factor(Gene_Symbol_clean, levels = Gene_Symbol_clean))

p_multiple_bar <- ggplot(multiple_bar_data, 
                         aes(x = `log2 (CSD / Sham)`, y = Gene_Symbol_clean, fill = direction)) +
  geom_col(width = 0.7) +
  scale_fill_manual(values = c("up" = "#E41A1C", "down" = "#377EB8")) +
  labs(title = "Multiple CSD Top20 Genes (by |log2FC|)",
       x = "log2 Fold Change (CSD / Sham)", y = "Gene Symbol") +
  theme_minimal(base_size = 12) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"),
        axis.text.y = element_text(face = "italic"),
        legend.position = "top")

ggsave("multiple_top20_barplot.png", width = 8, height = 6, dpi = 300)

# ========== TPM绘图1 ==========
# 加载包
library(readxl)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggpubr)      # 用于添加统计显著性标记（可选）
library(purrr)       # 用于循环绘图

# 读取数据
single_top20 <- read_excel("single_top20.xlsx")
multiple_top20 <- read_excel("multiple_top20.xlsx")

# 提取所有唯一基因（假设Gene_Symbol_clean是基因名）
all_genes <- unique(c(single_top20$Gene_Symbol_clean, multiple_top20$Gene_Symbol_clean))
cat("Total unique genes:", length(all_genes), "\n")  # 应≤40

# 提取log2FC和方向信息（注意列名中的空格）
single_info <- single_top20 %>%
  dplyr::select(Gene_Symbol_clean, 
                log2FC = `log2 (CSD / Sham)`, 
                direction) %>%
  mutate(Model = "Single CSD")   # 注意此处与tpm_all_long中的Model值一致

multiple_info <- multiple_top20 %>%
  dplyr::select(Gene_Symbol_clean, 
                log2FC = `log2 (CSD / Sham)`, 
                direction) %>%
  mutate(Model = "Multiple CSD")

# 合并信息表
gene_info <- bind_rows(single_info, multiple_info)

# 将信息合并到tpm_all_long中（通过Gene_Symbol_clean和Model）
tpm_all_long <- tpm_all_long %>%
  left_join(gene_info, by = c("Gene_Symbol_clean", "Model"))

# 直接从top20表中提取（若top20表已含所有样本TPM列）
# 定义样本列名（根据您的列名列表）
sample_cols <- c(paste0("CSD", 1:6, " TPM"), paste0("Sham", 1:6, " TPM"))

# Single模型TPM长格式转换
single_tpm_long <- single_top20 %>%
  dplyr::select(Gene_Symbol_clean, all_of(sample_cols)) %>%
  pivot_longer(cols = -Gene_Symbol_clean, 
               names_to = "Sample", 
               values_to = "TPM") %>%
  mutate(
    Group = ifelse(grepl("^CSD", Sample), "CSD", "Sham"),
    Model = "Single CSD"
  )

# Multiple模型同理
multiple_tpm_long <- multiple_top20 %>%
  dplyr::select(Gene_Symbol_clean, all_of(sample_cols)) %>%
  pivot_longer(cols = -Gene_Symbol_clean, 
               names_to = "Sample", 
               values_to = "TPM") %>%
  mutate(
    Group = ifelse(grepl("^CSD", Sample), "CSD", "Sham"),
    Model = "Multiple CSD"
  )

# 合并两个模型的长格式数据
tpm_all_long <- bind_rows(single_tpm_long, multiple_tpm_long)

# 添加模型+基因组合标识，方便分面
tpm_all_long <- tpm_all_long %>%
  mutate(Gene_Model = paste(Gene_Symbol_clean, Model, sep = "_"))

# 定义函数
plot_gene_tpm <- function(gene_name, model_name, data_subset) {
  # 提取log2FC和方向（该基因-模型组合下应唯一）
  log2fc_val <- unique(data_subset$log2FC)[1]
  dir_val <- unique(data_subset$direction)[1]
  
  # 处理可能的缺失值
  log2fc_text <- ifelse(!is.na(log2fc_val), 
                        sprintf("%.2f (%s)", log2fc_val, dir_val), 
                        "NA")
  
  # 计算组均值和标准差（用于柱状图误差棒）
  summary_stats <- data_subset %>%
    group_by(Group) %>%
    summarise(
      mean_TPM = mean(TPM, na.rm = TRUE),
      sd_TPM = sd(TPM, na.rm = TRUE),
      n = n()
    )
  
  # 确定Y轴上限
  y_max <- max(data_subset$TPM, na.rm = TRUE) * 1.1
  if (y_max == 0) y_max <- 1
  
  # 计算CV
  cv_csd <- sd(data_subset$TPM[data_subset$Group == "CSD"], na.rm = TRUE) / 
    mean(data_subset$TPM[data_subset$Group == "CSD"], na.rm = TRUE)
  cv_sham <- sd(data_subset$TPM[data_subset$Group == "Sham"], na.rm = TRUE) / 
    mean(data_subset$TPM[data_subset$Group == "Sham"], na.rm = TRUE)
  
  # 绘制
  p <- ggplot() +
    geom_jitter(data = data_subset, 
                aes(x = Group, y = TPM, color = Group),
                width = 0.2, size = 2.5, alpha = 0.8) +
    geom_col(data = summary_stats, 
             aes(x = Group, y = mean_TPM, fill = Group),
             width = 0.5, alpha = 0.5, color = "black") +
    geom_errorbar(data = summary_stats,
                  aes(x = Group, ymin = mean_TPM - sd_TPM, ymax = mean_TPM + sd_TPM),
                  width = 0.2) +
    scale_color_manual(values = c("CSD" = "#E41A1C", "Sham" = "#377EB8")) +
    scale_fill_manual(values = c("CSD" = "#E41A1C", "Sham" = "#377EB8")) +
    labs(title = paste(gene_name, "(", model_name, ")"),
         subtitle = paste0("n = ", summary_stats$n[1], " per group  |  log2FC = ", log2fc_text),
         y = "TPM", x = "") +
    coord_cartesian(ylim = c(0, y_max)) +
    theme_bw(base_size = 12) +
    theme(plot.title = element_text(face = "bold.italic", hjust = 0.5),
          plot.subtitle = element_text(hjust = 0.5),
          legend.position = "none")
  
  # 低表达标注
  if (max(data_subset$TPM, na.rm = TRUE) < 1) {
    p <- p + annotate("text", x = 1.5, y = y_max * 0.9, 
                      label = "Low expression (max < 1 TPM)", 
                      color = "darkred", size = 3)
  }
  
  # CV标注
  p <- p + labs(caption = sprintf("CV: CSD=%.2f, Sham=%.2f", cv_csd, cv_sham))
  
  return(p)
}

# 创建输出目录
dir.create("gene_tpm_plots", showWarnings = FALSE)

# 获取所有基因-模型组合
gene_model_combos <- tpm_all_long %>%
  distinct(Gene_Symbol_clean, Model)

# 打开PDF设备
pdf("gene_tpm_plots/all_top_genes_tpm_plots.pdf", width = 6, height = 5)

# 循环绘图
for (i in 1:nrow(gene_model_combos)) {
  gene <- gene_model_combos$Gene_Symbol_clean[i]
  model <- gene_model_combos$Model[i]
  
  # 提取子集
  sub_data <- tpm_all_long %>%
    filter(Gene_Symbol_clean == gene, Model == model)
  
  # 绘制
  p <- plot_gene_tpm(gene, model, sub_data)
  print(p)
  
  # 每10张图输出进度
  if (i %% 10 == 0) cat("Processed", i, "plots\n")
}

dev.off()
cat("PDF saved to gene_tpm_plots/all_top_genes_tpm_plots.pdf\n")


# ========== TPM绘图2 ==========
# 数据准备（基于已有的tpm_all_long）
# 确保Sample列是因子并按CSD1-6、Sham1-6顺序排列
sample_levels <- c(paste0("CSD", 1:6, " TPM"), paste0("Sham", 1:6, " TPM"))

tpm_all_long <- tpm_all_long %>%
  mutate(Sample = factor(Sample, levels = sample_levels))

# 定义绘图函数（每个基因-模型一张图）
plot_sample_bar_scatter <- function(gene, model, data) {
  # 筛选数据
  sub_data <- data %>% filter(Gene_Symbol_clean == gene, Model == model)
  
  # 提取log2FC和方向
  log2fc_val <- unique(sub_data$log2FC)[1]
  dir_val <- unique(sub_data$direction)[1]
  log2fc_text <- ifelse(!is.na(log2fc_val), 
                        sprintf("%.2f (%s)", log2fc_val, dir_val), 
                        "NA")
  
  # 计算CV（按组）
  cv_csd <- sd(sub_data$TPM[sub_data$Group == "CSD"], na.rm = TRUE) / 
    mean(sub_data$TPM[sub_data$Group == "CSD"], na.rm = TRUE)
  cv_sham <- sd(sub_data$TPM[sub_data$Group == "Sham"], na.rm = TRUE) / 
    mean(sub_data$TPM[sub_data$Group == "Sham"], na.rm = TRUE)
  cv_text <- sprintf("CV: CSD=%.2f, Sham=%.2f", cv_csd, cv_sham)
  
  # 确定Y轴上限
  y_max <- max(sub_data$TPM, na.rm = TRUE) * 1.1
  if (y_max == 0) y_max <- 1
  
  # 绘制
  p <- ggplot(sub_data, aes(x = Sample, y = TPM)) +
    geom_col(aes(fill = Group), width = 0.7, alpha = 0.6, color = "black", size = 0.3) +
    geom_point(aes(color = Group), size = 2.5, alpha = 0.9, 
               position = position_nudge(x = 0)) +
    scale_fill_manual(values = c("CSD" = "#E41A1C", "Sham" = "#377EB8"), guide = "none") +
    scale_color_manual(values = c("CSD" = "#E41A1C", "Sham" = "#377EB8"), guide = "none") +
    scale_x_discrete(labels = function(x) gsub(" TPM", "", x)) +
    labs(title = paste(gene, "-", model),
         subtitle = paste("log2FC =", log2fc_text, " | ", cv_text),
         y = "TPM", x = "Sample") +
    coord_cartesian(ylim = c(0, y_max)) +
    theme_bw(base_size = 11) +
    theme(plot.title = element_text(face = "bold.italic", hjust = 0.5),
          plot.subtitle = element_text(hjust = 0.5, size = 9),
          axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
          panel.grid.major.x = element_blank())
  
  # 低表达标注
  if (max(sub_data$TPM, na.rm = TRUE) < 1) {
    p <- p + annotate("text", x = 6, y = y_max * 0.9, 
                      label = "Low expression (max < 1 TPM)", 
                      color = "darkred", size = 3)
  }
  
  return(p)
}

# ========== 批量生成并保存为PDF ==========
dir.create("gene_sample_bar_plots", showWarnings = FALSE)

# 获取所有基因-模型组合
combos <- tpm_all_long %>% distinct(Gene_Symbol_clean, Model)

pdf("gene_sample_bar_plots/all_genes_sample_bar_plots.pdf", width = 8, height = 5)

for (i in 1:nrow(combos)) {
  gene <- combos$Gene_Symbol_clean[i]
  model <- combos$Model[i]
  sub_data <- tpm_all_long %>% filter(Gene_Symbol_clean == gene, Model == model)
  p <- plot_sample_bar_scatter(gene, model, sub_data)
  print(p)
  
  if (i %% 10 == 0) cat("Processed", i, "plots\n")
}

dev.off()
cat("Sample bar plots saved to gene_sample_bar_plots/all_genes_sample_bar_plots.pdf\n")


# layout
library(patchwork)

dir.create("gene_tpm_plots_combined", showWarnings = FALSE)

combos <- tpm_all_long %>% distinct(Gene_Symbol_clean, Model)

plot_list <- list()
batch_size <- 10
page_num <- 1

# 散点均值柱状图相对较窄，可适当减小宽度
pdf("gene_tpm_plots_combined/all_genes_mean_bar_combined.pdf", 
    width = 12, height = 20)   # 宽度从16改为12，高度不变

for (i in 1:nrow(combos)) {
  gene <- combos$Gene_Symbol_clean[i]
  model <- combos$Model[i]
  sub_data <- tpm_all_long %>% filter(Gene_Symbol_clean == gene, Model == model)
  
  # 替换为 plot_gene_tpm
  p <- plot_gene_tpm(gene, model, sub_data)
  
  plot_list[[length(plot_list) + 1]] <- p
  
  if (length(plot_list) == batch_size || i == nrow(combos)) {
    combined_plot <- wrap_plots(plot_list, ncol = 2) +
      plot_annotation(title = paste("Page", page_num),
                      theme = theme(plot.title = element_text(hjust = 0.5, size = 16, face = "bold")))
    print(combined_plot)
    plot_list <- list()
    page_num <- page_num + 1
    cat("Printed page", page_num - 1, "\n")
  }
}

dev.off()
cat("Combined mean-bar plots PDF saved.\n")

# layout2
library(patchwork)   # 确保已安装

dir.create("gene_sample_bar_plots_combined", showWarnings = FALSE)

combos <- tpm_all_long %>% distinct(Gene_Symbol_clean, Model)

# 初始化图形列表和计数器
plot_list <- list()
batch_size <- 10        # 每页显示10个图
page_num <- 1

pdf("gene_sample_bar_plots_combined/all_genes_combined_10perpage.pdf", 
    width = 16, height = 20)   # 根据排列调整尺寸（2列×5行）

for (i in 1:nrow(combos)) {
  gene <- combos$Gene_Symbol_clean[i]
  model <- combos$Model[i]
  sub_data <- tpm_all_long %>% filter(Gene_Symbol_clean == gene, Model == model)
  
  # 生成单个图
  p <- plot_sample_bar_scatter(gene, model, sub_data)
  
  # 添加到列表
  plot_list[[length(plot_list) + 1]] <- p
  
  # 当累积到 batch_size 个图或已到最后一个图时，拼合并打印
  if (length(plot_list) == batch_size || i == nrow(combos)) {
    # 使用 patchwork 拼合，指定列数为2（或根据需求调整）
    combined_plot <- wrap_plots(plot_list, ncol = 2) +
      plot_annotation(title = paste("Page", page_num),
                      theme = theme(plot.title = element_text(hjust = 0.5, size = 16, face = "bold")))
    
    print(combined_plot)
    
    # 清空列表，页码加1
    plot_list <- list()
    page_num <- page_num + 1
    
    cat("Printed page", page_num - 1, "\n")
  }
}

dev.off()
cat("Combined PDF saved.\n")

