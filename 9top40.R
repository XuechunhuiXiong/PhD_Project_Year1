# ==================== 0. 环境准备 ====================
# 清理环境（可选）
rm(list = ls())

# 加载全部所需包
library(readxl)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggrepel)
library(patchwork)
library(pheatmap)
library(writexl)
library(stringr)
library(tibble)

# 设置全局选项（避免stringsAsFactors问题）
options(stringsAsFactors = FALSE)

# ==================== 1. 筛选 Top40 并计算中位数指标 ====================

# 读取原始mRNA数据（假设列名与之前一致）
single <- read_excel("single_mRNA.xlsx")
multiple <- read_excel("multiple_mRNA.xlsx")

# 定义列名变量
log2fc_col <- "log2 (CSD / Sham)"
gene_col <- "Gene_Symbol_clean"
sample_cols <- c(paste0("CSD", 1:6, " TPM"), paste0("Sham", 1:6, " TPM"))

# 辅助函数：提取Top N基因，并计算中位数相关指标
prepare_top_n <- function(data, model_name, n = 40) {
  # 计算绝对log2FC并排序
  data <- data %>%
    mutate(abs_log2FC = abs(!!sym(log2fc_col))) %>%
    arrange(desc(abs_log2FC)) %>%
    slice_head(n = n) %>%
    select(-abs_log2FC)
  
  # 计算每个基因在CSD和Sham组的中位数TPM
  # 首先将TPM列转换为长格式方便计算
  tpm_long <- data %>%
    select(all_of(c(gene_col, sample_cols))) %>%
    pivot_longer(cols = -all_of(gene_col), names_to = "Sample", values_to = "TPM") %>%
    mutate(Group = ifelse(grepl("^CSD", Sample), "CSD", "Sham"))
  
  # 计算中位数
  median_stats <- tpm_long %>%
    group_by(!!sym(gene_col), Group) %>%
    summarise(Median_TPM = median(TPM, na.rm = TRUE), .groups = "drop") %>%
    pivot_wider(names_from = Group, values_from = Median_TPM, names_prefix = "Median_")
  
  # 计算中位数比值（Median_CSD / Median_Sham）及其log2
  median_stats <- median_stats %>%
    mutate(
      Median_Ratio = Median_CSD / Median_Sham,
      log2MedianRatio = log2(Median_Ratio)
    ) %>%
    # 处理分母为0或无穷大的情况
    mutate(
      log2MedianRatio = ifelse(is.infinite(log2MedianRatio) | is.na(log2MedianRatio), NA, log2MedianRatio)
    )
  
  # 合并回原数据
  data <- data %>%
    left_join(median_stats, by = gene_col) %>%
    mutate(Model = model_name)
  
  # 计算稳健性分数（|log2FC - log2MedianRatio|）
  data <- data %>%
    mutate(
      Robustness_Score = abs(!!sym(log2fc_col) - log2MedianRatio)
    )
  
  return(data)
}

# 生成Top40数据
single_top40 <- prepare_top_n(single, "Single CSD", n = 40)
multiple_top40 <- prepare_top_n(multiple, "Multiple CSD", n = 40)

# 添加方向组合信息（如果环境中有plot_data则使用，否则尝试从common_data重建）
if (exists("plot_data")) {
  dir_map <- plot_data %>% select(Gene, dir_group)
} else if (exists("common_data")) {
  dir_map <- common_data %>%
    mutate(dir_group = case_when(
      single_direction == "up" & multiple_direction == "up"   ~ "up/up",
      single_direction == "down" & multiple_direction == "up" ~ "down/up",
      single_direction == "up" & multiple_direction == "down" ~ "up/down",
      single_direction == "down" & multiple_direction == "down" ~ "down/down"
    )) %>%
    select(Gene = Gene_Symbol_clean, dir_group)
} else {
  warning("未找到plot_data或common_data，common_pattern列将留空")
  dir_map <- data.frame(Gene = character(), dir_group = character())
}

single_top40 <- single_top40 %>%
  left_join(dir_map, by = setNames("Gene", gene_col)) %>%
  rename(common_pattern = dir_group)

multiple_top40 <- multiple_top40 %>%
  left_join(dir_map, by = setNames("Gene", gene_col)) %>%
  rename(common_pattern = dir_group)

# 添加KEGG通路信息（如果文件存在）
kegg_file <- "kegg_enrichment_results.xlsx"
if (file.exists(kegg_file)) {
  sheet_names <- excel_sheets(kegg_file)
  kegg_list <- lapply(sheet_names, function(s) read_excel(kegg_file, sheet = s))
  names(kegg_list) <- sheet_names
  
  build_gene2pathway <- function(sheet_name, kegg_df) {
    if (!"Gene_Symbols" %in% colnames(kegg_df)) return(NULL)
    kegg_df %>%
      separate_rows(Gene_Symbols, sep = ",") %>%
      mutate(Gene_Symbols = trimws(Gene_Symbols)) %>%
      group_by(Gene_Symbols) %>%
      summarise(KEGG_Pathways = paste(unique(Description), collapse = "; "), .groups = "drop") %>%
      rename(Gene = Gene_Symbols)
  }
  
  map_single_up <- if ("Single_up" %in% sheet_names) build_gene2pathway("Single_up", kegg_list[["Single_up"]]) else NULL
  map_single_down <- if ("Single_down" %in% sheet_names) build_gene2pathway("Single_down", kegg_list[["Single_down"]]) else NULL
  map_multiple_up <- if ("Multiple_up" %in% sheet_names) build_gene2pathway("Multiple_up", kegg_list[["Multiple_up"]]) else NULL
  map_multiple_down <- if ("Multiple_down" %in% sheet_names) build_gene2pathway("Multiple_down", kegg_list[["Multiple_down"]]) else NULL
  
  single_top40 <- single_top40 %>%
    mutate(KEGG_Pathways = case_when(
      direction == "up"   & !is.null(map_single_up)   ~ map_single_up$KEGG_Pathways[match(!!sym(gene_col), map_single_up$Gene)],
      direction == "down" & !is.null(map_single_down) ~ map_single_down$KEGG_Pathways[match(!!sym(gene_col), map_single_down$Gene)],
      TRUE ~ NA_character_
    ))
  
  multiple_top40 <- multiple_top40 %>%
    mutate(KEGG_Pathways = case_when(
      direction == "up"   & !is.null(map_multiple_up)   ~ map_multiple_up$KEGG_Pathways[match(!!sym(gene_col), map_multiple_up$Gene)],
      direction == "down" & !is.null(map_multiple_down) ~ map_multiple_down$KEGG_Pathways[match(!!sym(gene_col), map_multiple_down$Gene)],
      TRUE ~ NA_character_
    ))
} else {
  warning("KEGG文件不存在，跳过通路添加")
  single_top40$KEGG_Pathways <- NA
  multiple_top40$KEGG_Pathways <- NA
}

# 保存Top40表格
write_xlsx(single_top40, "single_top40.xlsx")
write_xlsx(multiple_top40, "multiple_top40.xlsx")
cat("Top40表格已保存。\n")

# 绘制top40条形图
# ========== 绘制Top40 log2FC条形图 ==========
plot_top40_bar <- function(data, model_name, filename) {
  bar_data <- data %>%
    select(Gene_Symbol_clean, log2FC = !!sym(log2fc_col), direction) %>%
    arrange(desc(log2FC)) %>%
    mutate(Gene_Symbol_clean = factor(Gene_Symbol_clean, levels = Gene_Symbol_clean))
  
  p <- ggplot(bar_data, aes(x = log2FC, y = Gene_Symbol_clean, fill = direction)) +
    geom_col(width = 0.7) +
    scale_fill_manual(values = c("up" = "#E41A1C", "down" = "#377EB8")) +
    labs(title = paste(model_name, "Top40 Genes (by |log2FC|)"),
         x = "log2 Fold Change (CSD / Sham)", y = "Gene Symbol") +
    theme_minimal(base_size = 11) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"),
          axis.text.y = element_text(face = "italic", size = 8),
          legend.position = "top")
  
  ggsave(filename, p, width = 8, height = 10, dpi = 300)
}

plot_top40_bar(single_top40, "Single CSD", "single_top40_barplot.png")
plot_top40_bar(multiple_top40, "Multiple CSD", "multiple_top40_barplot.png")
cat("Top40条形图已保存。\n")

# ==================== 2. 准备长格式TPM数据（用于绘图） ====================

# 提取log2FC和方向信息（已在top40表中，但需与长格式合并）
single_info <- single_top40 %>%
  select(Gene_Symbol_clean, log2FC = all_of(log2fc_col), direction, 
         Median_CSD, Median_Sham, log2MedianRatio, Robustness_Score, Model)
multiple_info <- multiple_top40 %>%
  select(Gene_Symbol_clean, log2FC = all_of(log2fc_col), direction,
         Median_CSD, Median_Sham, log2MedianRatio, Robustness_Score, Model)

gene_info <- bind_rows(single_info, multiple_info)

# 长格式转换
single_tpm_long <- single_top40 %>%
  select(Gene_Symbol_clean, all_of(sample_cols)) %>%
  pivot_longer(cols = -Gene_Symbol_clean, names_to = "Sample", values_to = "TPM") %>%
  mutate(Group = ifelse(grepl("^CSD", Sample), "CSD", "Sham"),
         Model = "Single CSD")

multiple_tpm_long <- multiple_top40 %>%
  select(Gene_Symbol_clean, all_of(sample_cols)) %>%
  pivot_longer(cols = -Gene_Symbol_clean, names_to = "Sample", values_to = "TPM") %>%
  mutate(Group = ifelse(grepl("^CSD", Sample), "CSD", "Sham"),
         Model = "Multiple CSD")

tpm_all_long <- bind_rows(single_tpm_long, multiple_tpm_long)

# 合并基因信息
tpm_all_long <- tpm_all_long %>%
  left_join(gene_info, by = c("Gene_Symbol_clean", "Model"))

# 设置Sample因子顺序
sample_levels <- c(paste0("CSD", 1:6, " TPM"), paste0("Sham", 1:6, " TPM"))
tpm_all_long <- tpm_all_long %>%
  mutate(Sample = factor(Sample, levels = sample_levels))

# ==================== 3. 绘制 log2FC vs log2MedianRatio 散点图 ====================

# 准备绘图数据（每个基因-模型一行）
scatter_data <- gene_info %>% filter(!is.na(log2MedianRatio))

p_scatter <- ggplot(scatter_data, aes(x = log2FC, y = log2MedianRatio, color = Model)) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "gray50") +
  geom_point(size = 3, alpha = 0.7) +
  geom_text_repel(aes(label = Gene_Symbol_clean), size = 3, max.overlaps = 15, show.legend = FALSE) +
  scale_color_manual(values = c("Single CSD" = "#1b9e77", "Multiple CSD" = "#d95f02")) +
  labs(title = "Comparison of DESeq2 log2FC vs Median-based log2Ratio",
       x = "DESeq2 log2FoldChange",
       y = "log2(Median CSD TPM / Median Sham TPM)") +
  coord_fixed() +
  theme_bw(base_size = 12) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"),
        legend.position = "top")

ggsave("log2FC_vs_log2MedianRatio.png", p_scatter, width = 8, height = 7, dpi = 300)
cat("log2FC vs log2MedianRatio 散点图已保存。\n")

# ==================== 4. 按稳健性排序并绘图 ====================

# 定义绘图函数（与之前相同，但标题中增加log2MedianRatio信息）

plot_gene_tpm <- function(gene_name, model_name, data_subset) {
  log2fc_val <- unique(data_subset$log2FC)[1]
  dir_val <- unique(data_subset$direction)[1]
  log2fc_text <- ifelse(!is.na(log2fc_val), sprintf("%.2f (%s)", log2fc_val, dir_val), "NA")
  
  # 新增：中位数比值信息
  median_ratio_val <- unique(data_subset$log2MedianRatio)[1]
  median_text <- ifelse(!is.na(median_ratio_val), sprintf("log2MedRatio=%.2f", median_ratio_val), "log2MedRatio=NA")
  
  summary_stats <- data_subset %>%
    group_by(Group) %>%
    summarise(mean_TPM = mean(TPM, na.rm = TRUE),
              sd_TPM = sd(TPM, na.rm = TRUE),
              n = n(), .groups = "drop")
  
  y_max <- max(data_subset$TPM, na.rm = TRUE) * 1.1
  if (y_max == 0) y_max <- 1
  
  cv_csd <- sd(data_subset$TPM[data_subset$Group == "CSD"], na.rm = TRUE) / 
    mean(data_subset$TPM[data_subset$Group == "CSD"], na.rm = TRUE)
  cv_sham <- sd(data_subset$TPM[data_subset$Group == "Sham"], na.rm = TRUE) / 
    mean(data_subset$TPM[data_subset$Group == "Sham"], na.rm = TRUE)
  
  p <- ggplot() +
    geom_jitter(data = data_subset, aes(x = Group, y = TPM, color = Group),
                width = 0.2, size = 2.5, alpha = 0.8) +
    geom_col(data = summary_stats, aes(x = Group, y = mean_TPM, fill = Group),
             width = 0.5, alpha = 0.5, color = "black") +
    geom_errorbar(data = summary_stats,
                  aes(x = Group, ymin = mean_TPM - sd_TPM, ymax = mean_TPM + sd_TPM),
                  width = 0.2) +
    scale_color_manual(values = c("CSD" = "#E41A1C", "Sham" = "#377EB8")) +
    scale_fill_manual(values = c("CSD" = "#E41A1C", "Sham" = "#377EB8")) +
    labs(title = paste(gene_name, "(", model_name, ")"),
         subtitle = paste0("n=", summary_stats$n[1], " | log2FC=", log2fc_text, " | ", median_text),
         y = "TPM", x = "") +
    coord_cartesian(ylim = c(0, y_max)) +
    theme_bw(base_size = 12) +
    theme(plot.title = element_text(face = "bold.italic", hjust = 0.5),
          plot.subtitle = element_text(hjust = 0.5, size = 10),
          legend.position = "none") +
    labs(caption = sprintf("CV: CSD=%.2f, Sham=%.2f", cv_csd, cv_sham))
  
  if (max(data_subset$TPM, na.rm = TRUE) < 1) {
    p <- p + annotate("text", x = 1.5, y = y_max * 0.9, 
                      label = "Low expression (max < 1 TPM)", color = "darkred", size = 3)
  }
  return(p)
}

plot_sample_bar_scatter <- function(gene, model, data) {
  sub_data <- data %>% filter(Gene_Symbol_clean == gene, Model == model)
  
  log2fc_val <- unique(sub_data$log2FC)[1]
  dir_val <- unique(sub_data$direction)[1]
  log2fc_text <- ifelse(!is.na(log2fc_val), sprintf("%.2f (%s)", log2fc_val, dir_val), "NA")
  
  median_ratio_val <- unique(sub_data$log2MedianRatio)[1]
  median_text <- ifelse(!is.na(median_ratio_val), sprintf("log2MedRatio=%.2f", median_ratio_val), "log2MedRatio=NA")
  
  cv_csd <- sd(sub_data$TPM[sub_data$Group == "CSD"], na.rm = TRUE) / 
    mean(sub_data$TPM[sub_data$Group == "CSD"], na.rm = TRUE)
  cv_sham <- sd(sub_data$TPM[sub_data$Group == "Sham"], na.rm = TRUE) / 
    mean(sub_data$TPM[sub_data$Group == "Sham"], na.rm = TRUE)
  cv_text <- sprintf("CV: CSD=%.2f, Sham=%.2f", cv_csd, cv_sham)
  
  y_max <- max(sub_data$TPM, na.rm = TRUE) * 1.1
  if (y_max == 0) y_max <- 1
  
  label_offset <- y_max * 0.05
  sub_data <- sub_data %>%
    mutate(label_y = TPM + label_offset,
           label_text = sprintf("%.1f", TPM))
  
  p <- ggplot(sub_data, aes(x = Sample, y = TPM)) +
    geom_col(aes(fill = Group), width = 0.7, alpha = 0.6, color = "black", size = 0.3) +
    geom_text(aes(y = label_y, label = label_text), size = 2.8, vjust = 0.5) +
    geom_point(aes(color = Group), size = 2.5, alpha = 0.9) +
    scale_fill_manual(values = c("CSD" = "#E41A1C", "Sham" = "#377EB8"), guide = "none") +
    scale_color_manual(values = c("CSD" = "#E41A1C", "Sham" = "#377EB8"), guide = "none") +
    scale_x_discrete(labels = function(x) gsub(" TPM", "", x)) +
    labs(title = paste(gene, "-", model),
         subtitle = paste("log2FC=", log2fc_text, " | ", median_text, " | ", cv_text),
         y = "TPM", x = "Sample") +
    coord_cartesian(ylim = c(0, y_max + label_offset * 2)) +
    theme_bw(base_size = 11) +
    theme(plot.title = element_text(face = "bold.italic", hjust = 0.5),
          plot.subtitle = element_text(hjust = 0.5, size = 8),
          axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
          panel.grid.major.x = element_blank())
  
  if (max(sub_data$TPM, na.rm = TRUE) < 1) {
    p <- p + annotate("text", x = 6, y = y_max * 0.9, 
                      label = "Low expression (max < 1 TPM)", color = "darkred", size = 3)
  }
  return(p)
}

# 按稳健性排序：为每个模型内的基因添加排名
single_ranked <- single_top40 %>%
  arrange(Robustness_Score) %>%
  mutate(Rank = row_number()) %>%
  select(Gene_Symbol_clean, Rank)

multiple_ranked <- multiple_top40 %>%
  arrange(Robustness_Score) %>%
  mutate(Rank = row_number()) %>%
  select(Gene_Symbol_clean, Rank)

# 将排名合并到组合表中，用于排序绘图
combos <- tpm_all_long %>%
  distinct(Gene_Symbol_clean, Model) %>%
  left_join(bind_rows(
    single_ranked %>% mutate(Model = "Single CSD"),
    multiple_ranked %>% mutate(Model = "Multiple CSD")
  ), by = c("Gene_Symbol_clean", "Model")) %>%
  arrange(Model, Rank)   # 按模型和排名排序

# 生成均值柱状图PDF（按稳健性排序）
dir.create("gene_tpm_plots_top40_ranked", showWarnings = FALSE)
pdf("gene_tpm_plots_top40_ranked/all_genes_mean_bar_ranked.pdf", width = 6, height = 5)
for (i in 1:nrow(combos)) {
  gene <- combos$Gene_Symbol_clean[i]
  model <- combos$Model[i]
  sub_data <- tpm_all_long %>% filter(Gene_Symbol_clean == gene, Model == model)
  p <- plot_gene_tpm(gene, model, sub_data)
  print(p)
  if (i %% 10 == 0) cat("Processed mean-bar plot", i, "\n")
}
dev.off()

# 生成样本柱状散点图PDF（按稳健性排序）
dir.create("gene_sample_bar_plots_top40_ranked", showWarnings = FALSE)
pdf("gene_sample_bar_plots_top40_ranked/all_genes_sample_bar_ranked.pdf", width = 8, height = 5)
for (i in 1:nrow(combos)) {
  gene <- combos$Gene_Symbol_clean[i]
  model <- combos$Model[i]
  sub_data <- tpm_all_long %>% filter(Gene_Symbol_clean == gene, Model == model)
  p <- plot_sample_bar_scatter(gene, model, sub_data)
  print(p)
  if (i %% 10 == 0) cat("Processed sample-bar plot", i, "\n")
}
dev.off()

# 可选：生成合并排版PDF（每页10图）
# 此处仅提供均值柱状图的合并示例，样本柱状图同理
dir.create("gene_tpm_plots_top40_combined", showWarnings = FALSE)
plot_list <- list()
batch_size <- 10
page_num <- 1
pdf("gene_tpm_plots_top40_combined/mean_bar_combined_ranked.pdf", width = 12, height = 20)
for (i in 1:nrow(combos)) {
  gene <- combos$Gene_Symbol_clean[i]
  model <- combos$Model[i]
  sub_data <- tpm_all_long %>% filter(Gene_Symbol_clean == gene, Model == model)
  p <- plot_gene_tpm(gene, model, sub_data)
  plot_list[[length(plot_list) + 1]] <- p
  if (length(plot_list) == batch_size || i == nrow(combos)) {
    combined_plot <- wrap_plots(plot_list, ncol = 2) +
      plot_annotation(title = paste("Page", page_num),
                      theme = theme(plot.title = element_text(hjust = 0.5, size = 16, face = "bold")))
    print(combined_plot)
    plot_list <- list()
    page_num <- page_num + 1
  }
}
dev.off()
cat("所有图形已生成并保存。\n")

# ==================== 5. 共表达模式分析 ====================

# 函数：对单个模型的Top40基因进行Spearman相关聚类并输出模块
analyze_coexpression <- function(tpm_data, model_name, gene_list, output_prefix) {
  # 提取该模型的TPM矩阵（基因×样本）
  mat <- tpm_data %>%
    filter(Model == model_name, Gene_Symbol_clean %in% gene_list) %>%
    select(Gene_Symbol_clean, Sample, TPM) %>%
    pivot_wider(names_from = Sample, values_from = TPM) %>%
    column_to_rownames("Gene_Symbol_clean") %>%
    as.matrix()
  
  # 确保列顺序一致
  mat <- mat[, sample_levels]
  
  # 计算Spearman相关矩阵
  cor_mat <- cor(t(mat), method = "spearman", use = "pairwise.complete.obs")
  
  # 绘制热图
  pheatmap(cor_mat,
           clustering_method = "average",
           main = paste(model_name, "Top40 Spearman Correlation"),
           show_rownames = TRUE,
           show_colnames = TRUE,
           fontsize_row = 8,
           fontsize_col = 8,
           filename = paste0(output_prefix, "_correlation_heatmap.png"),
           width = 10, height = 9)
  
  # 层次聚类并切割模块（例如相关性>0.7为一类）
  hc <- hclust(as.dist(1 - cor_mat), method = "average")
  clusters <- cutree(hc, h = 0.3)  # h=0.3对应相关性约0.7
  
  # 整理模块信息
  module_df <- data.frame(
    Gene = names(clusters),
    Module = paste0("M", clusters)
  ) %>%
    arrange(Module, Gene)
  
  # 保存模块表格
  write.csv(module_df, paste0(output_prefix, "_coexpression_modules.csv"), row.names = FALSE)
  
  # 在屏幕上输出模块概要
  cat("\n", model_name, "共表达模块:\n")
  print(table(module_df$Module))
  
  return(list(cor_mat = cor_mat, modules = module_df))
}

# 对Single和Multiple分别分析
single_genes <- single_top40$Gene_Symbol_clean
multiple_genes <- multiple_top40$Gene_Symbol_clean

res_single <- analyze_coexpression(tpm_all_long, "Single CSD", single_genes, "single_top40")
res_multiple <- analyze_coexpression(tpm_all_long, "Multiple CSD", multiple_genes, "multiple_top40")

# 假设已获得结果列表
# res_single <- analyze_coexpression(...)
# res_multiple <- analyze_coexpression(...)

# 为Single模型生成汇总表
single_summary <- res_single$modules %>%
  group_by(Module) %>%
  summarise(Genes = paste(Gene, collapse = ", "), .groups = "drop") %>%
  arrange(Module)
write.csv(single_summary, "single_top40_module_summary.csv", row.names = FALSE)

# 为Multiple模型生成汇总表
multiple_summary <- res_multiple$modules %>%
  group_by(Module) %>%
  summarise(Genes = paste(Gene, collapse = ", "), .groups = "drop") %>%
  arrange(Module)
write.csv(multiple_summary, "multiple_top40_module_summary.csv", row.names = FALSE)

cat("模块汇总表格已生成。\n")

cat("共表达分析完成，热图及模块表格已保存。\n")