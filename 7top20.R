# 加载必要的包
library(readxl)
library(dplyr)
library(tidyr)
library(stringr)
library(writexl)

# 1. 读取原始数据 -------------------------------------------------
single <- read_excel("single_mRNA.xlsx")      # 包含所有列
multiple <- read_excel("multiple_mRNA.xlsx")

# 假设 log2FC 列名为 "log2 (CSD / Sham)"，基因名列 "Gene_Symbol_clean"
log2fc_col <- "log2 (CSD / Sham)"
gene_col <- "Gene_Symbol_clean"
common_col <- "common_mRNA"   # Yes/No

# 2. 提取 top 20 基因（基于 |log2FC|）-------------------------------
single_top <- single %>%
  mutate(abs_log2FC = abs(!!sym(log2fc_col))) %>%
  arrange(desc(abs_log2FC)) %>%
  slice_head(n = 20) %>%
  select(-abs_log2FC)   # 删除辅助列

multiple_top <- multiple %>%
  mutate(abs_log2FC = abs(!!sym(log2fc_col))) %>%
  arrange(desc(abs_log2FC)) %>%
  slice_head(n = 20) %>%
  select(-abs_log2FC)

# 3. 获取 common 基因的方向组合（如果 common_mRNA == "Yes"）---------
# 假设之前已生成 plot_data 或 common_data 包含 dir_group 列
# 如果环境中有 plot_data，直接使用；否则从 common_data 重新生成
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
  warning("未找到 plot_data 或 common_data，无法添加方向组合")
  dir_map <- tibble(Gene = character(), dir_group = character())
}

# 为 single_top 添加方向组合列
single_top <- single_top %>%
  left_join(dir_map, by = setNames("Gene", gene_col)) %>%
  rename(common_pattern = dir_group)

multiple_top <- multiple_top %>%
  left_join(dir_map, by = setNames("Gene", gene_col)) %>%
  rename(common_pattern = dir_group)

# 4. 读取 KEGG 结果 Excel（四个 sheet）并构建基因-通路映射-----------
kegg_file <- "kegg_enrichment_results.xlsx"
if (file.exists(kegg_file)) {
  # 读取所有 sheet
  sheet_names <- excel_sheets(kegg_file)
  kegg_list <- lapply(sheet_names, function(s) read_excel(kegg_file, sheet = s))
  names(kegg_list) <- sheet_names
  
  # 构建映射函数：给定模型（single/multiple）和方向（up/down），返回一个数据框（基因 -> 通路）
  # sheet 名称格式为 "Single_up", "Single_down", "Multiple_up", "Multiple_down"
  build_gene2pathway <- function(sheet_name, kegg_df) {
    if (!"Gene_Symbols" %in% colnames(kegg_df)) return(NULL)
    kegg_df %>%
      separate_rows(Gene_Symbols, sep = ",") %>%
      mutate(Gene_Symbols = trimws(Gene_Symbols)) %>%
      group_by(Gene_Symbols) %>%
      summarise(KEGG_Pathways = paste(unique(Description), collapse = "; "),
                .groups = "drop") %>%
      rename(Gene = Gene_Symbols)
  }
  
  # 分别处理四个 sheet
  kegg_single_up <- if ("Single_up" %in% sheet_names) build_gene2pathway("Single_up", kegg_list[["Single_up"]]) else NULL
  kegg_single_down <- if ("Single_down" %in% sheet_names) build_gene2pathway("Single_down", kegg_list[["Single_down"]]) else NULL
  kegg_multiple_up <- if ("Multiple_up" %in% sheet_names) build_gene2pathway("Multiple_up", kegg_list[["Multiple_up"]]) else NULL
  kegg_multiple_down <- if ("Multiple_down" %in% sheet_names) build_gene2pathway("Multiple_down", kegg_list[["Multiple_down"]]) else NULL
  
  # 为 single_top 添加 KEGG 通路（根据 direction 列）
  # single_top 中应有 "direction" 列（值为 "up" 或 "down"）
  single_top <- single_top %>%
    mutate(KEGG_Pathways = case_when(
      direction == "up" & !is.null(kegg_single_up) ~ kegg_single_up$KEGG_Pathways[match(!!sym(gene_col), kegg_single_up$Gene)],
      direction == "down" & !is.null(kegg_single_down) ~ kegg_single_down$KEGG_Pathways[match(!!sym(gene_col), kegg_single_down$Gene)],
      TRUE ~ NA_character_
    ))
  
  multiple_top <- multiple_top %>%
    mutate(KEGG_Pathways = case_when(
      direction == "up" & !is.null(kegg_multiple_up) ~ kegg_multiple_up$KEGG_Pathways[match(!!sym(gene_col), kegg_multiple_up$Gene)],
      direction == "down" & !is.null(kegg_multiple_down) ~ kegg_multiple_down$KEGG_Pathways[match(!!sym(gene_col), kegg_multiple_down$Gene)],
      TRUE ~ NA_character_
    ))
} else {
  warning(paste("KEGG 结果文件", kegg_file, "不存在，跳过通路添加"))
  single_top$KEGG_Pathways <- NA
  multiple_top$KEGG_Pathways <- NA
}

# 5. 输出最终表格 -----------------------------------------------
write_xlsx(single_top, "single_top20.xlsx")
write_xlsx(multiple_top, "multiple_top20.xlsx")

cat("已生成 single_top20.xlsx (", nrow(single_top), "个基因)\n")
cat("已生成 multiple_top20.xlsx (", nrow(multiple_top), "个基因)\n")

