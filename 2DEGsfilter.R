# ============================================================
# 处理 DEGs 表格：清洗基因名 + read count 筛选 + mRNA 提取 + 方向列
# ============================================================

library(readxl)
library(dplyr)
library(stringr)
library(tidyr)
library(writexl)

# 1. 读取数据 -------------------------------------------------
single_deg <- read_excel("single_DEGs.xlsx")   # 请根据实际文件名/路径修改
multiple_deg <- read_excel("multiple_DEGs.xlsx")

# 2. 定义通用处理函数 -------------------------------------------
process_deg <- function(df, file_name) {
  
  # 2.1 清洗基因名列（假设列名为 "Gene Symbol"）
  gene_col <- "Gene Symbol"
  if (!gene_col %in% colnames(df)) {
    stop(paste(file_name, "中找不到列:", gene_col, "。请检查列名。"))
  }
  
  df <- df %>%
    mutate(Gene_Symbol_clean = str_remove_all(.data[[gene_col]], "'"))
  # 2.2 自动识别 read count 列（CSD 和 Sham）
  csd_cols <- grep("CSD.*Read Count", colnames(df), ignore.case = TRUE, value = TRUE)
  sham_cols <- grep("Sham.*Read Count", colnames(df), ignore.case = TRUE, value = TRUE)
  
  if (length(csd_cols) == 0 | length(sham_cols) == 0) {
    warning(paste(file_name, "未找到 CSD 或 Sham read count 列，将跳过筛选。"))
    df_filtered <- df
  } else {
    cat(file_name, "找到 read count 列:\n", paste(c(csd_cols, sham_cols), collapse = ", "), "\n")
    
    # 分别转换两组数据为数值矩阵
    csd_mat <- df %>% select(all_of(csd_cols)) %>% mutate(across(everything(), as.numeric))
    sham_mat <- df %>% select(all_of(sham_cols)) %>% mutate(across(everything(), as.numeric))
    
    # 计算每行在每组中 ≥10 的样本数
    csd_ge10 <- rowSums(csd_mat >= 10, na.rm = TRUE)
    sham_ge10 <- rowSums(sham_mat >= 10, na.rm = TRUE)
    
    # 2.3 筛选条件：每组至少 3 个样本 ≥10
    keep <- csd_ge10 >= 3 & sham_ge10 >= 3
    
    cat(file_name, "原始基因数:", nrow(df), "，筛选后基因数:", sum(keep), 
        "\n（要求 CSD 组 ≥3/6，Sham 组 ≥3/6）\n")
    df_filtered <- df[keep, ]
  }
  
  # 2.4 根据 Type 列筛选 mRNA
  type_col <- "Type"
  if (type_col %in% colnames(df_filtered)) {
    df_mrna <- df_filtered %>% filter(tolower(.data[[type_col]]) == "mrna")
    cat(file_name, "筛选 mRNA 后基因数:", nrow(df_mrna), "\n")
  } else {
    warning(paste(file_name, "中没有 'Type' 列，跳过 mRNA 筛选。"))
    df_mrna <- df_filtered
  }
  
  # 2.5 添加 direction 列（基于 log2FC）
  log2fc_col <- grep("log2.*\\(CSD.*Sham\\)", colnames(df_mrna), ignore.case = TRUE, value = TRUE)
  if (length(log2fc_col) == 0) {
    log2fc_col <- "log2 (CSD / Sham)"   # 常用列名
  }
  if (!log2fc_col %in% colnames(df_mrna)) {
    warning(paste(file_name, "中找不到 log2FC 列，无法添加 direction。"))
    df_mrna$direction <- NA
  } else {
    df_mrna <- df_mrna %>%
      mutate(direction = case_when(
        .data[[log2fc_col]] > 0 ~ "up",
        .data[[log2fc_col]] < 0 ~ "down",
        TRUE ~ "stable"
      ))
  }
  
  return(df_mrna)}


# 3. 处理两个文件 -----------------------------------------------
single_result <- process_deg(single_deg, "single_DEGs")
multiple_result <- process_deg(multiple_deg, "multiple_DEGs")

# 4. 保存结果 -------------------------------------------------
write_xlsx(single_result, "single_DEGs_processed.xlsx")
write_xlsx(multiple_result, "multiple_DEGs_processed.xlsx")

cat("\n处理完成！输出文件：\n")
cat(" - single_DEGs_processed.xlsx\n")
cat(" - multiple_DEGs_processed.xlsx\n")

# 可选：查看前几行
head(single_result)

str(single_result)        # 查看类型和结构
class(single_result)      # 应该返回 "data.frame"
is.data.frame(single_result)  # 应为 TRUE