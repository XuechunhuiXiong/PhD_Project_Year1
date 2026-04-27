# ============================================================
# 数据清洗 + 火山图
# 文件：single.xlsx, multiple.xlsx
# ============================================================

install.packages("ggrepel")

# 1. 加载必要包 ------------------------------------------------
library(readxl)      # 读取 Excel
library(dplyr)       # 数据操作
library(stringr)     # 字符串处理
library(ggplot2)     # 绘图
library(ggrepel)     # 避免标签重叠（可选）
library(writexl)     # 保存清洗后的数据（可选）
library(stats)
library(base)

# 2. 读取原始数据 ----------------------------------------------
single_raw <- read_excel("single.xlsm")
multiple_raw <- read_excel("multiple.xlsm")

# 查看列名，确认 "Gene Symbol" 和 log2FC、Qvalue 列名
cat("single.xlsx 列名：\n")
print(colnames(single_raw))
cat("\nmultiple.xlsx 列名：\n")
print(colnames(multiple_raw))

# 3. 清洗 Gene Symbol 列（去除单引号）-------------------------
# 假设基因名列名为 "Gene Symbol"（注意有空格）
# 如果实际列名不同（例如 "GeneSymbol"），请修改
gene_col <- "Gene Symbol"

single_clean <- single_raw %>%
  mutate(
    Gene_Symbol_clean = str_remove_all(.data[[gene_col]], "'")
  )

multiple_clean <- multiple_raw %>%
  mutate(
    Gene_Symbol_clean = str_remove_all(.data[[gene_col]], "'")
  )

# 可选：保存清洗后的文件
write_xlsx(single_clean, "single_cleaned.xlsx")
write_xlsx(multiple_clean, "multiple_cleaned.xlsx")
cat("清洗后的数据已保存：single_cleaned.xlsx, multiple_cleaned.xlsx\n")

# 4. 提取火山图所需数据（log2FC 和 Qvalue）---------------------
# 请根据实际列名修改以下变量名
log2fc_col <- "log2 (CSD / Sham)"   # 示例，请修改为实际列名
q_col <- "Qvalue (CSD / Sham)"      # 示例，请修改为实际列名

# 检查列是否存在，若不存在则提示并停止
if (!log2fc_col %in% colnames(single_clean)) {
  stop(paste("列", log2fc_col, "不存在于 single 文件中。请检查列名。"))
}
if (!q_col %in% colnames(single_clean)) {
  stop(paste("列", q_col, "不存在于 single 文件中。请检查列名。"))
}

# 提取数据（基因名、log2FC、Qvalue）
single_volc <- single_clean %>%
  select(Gene = Gene_Symbol_clean, 
         log2FC = all_of(log2fc_col), 
         Qvalue = all_of(q_col)) %>%
  # 去除缺失值
  filter(!is.na(log2FC), !is.na(Qvalue))

multiple_volc <- multiple_clean %>%
  select(Gene = Gene_Symbol_clean,
         log2FC = all_of(log2fc_col),
         Qvalue = all_of(q_col)) %>%
  filter(!is.na(log2FC), !is.na(Qvalue))

# 5. 定义显著性标记 --------------------------------------------
# 阈值：|log2FC| >= 0.5 且 Qvalue < 0.05
threshold_log2FC <- 0.5
threshold_q <- 0.05

single_volc <- single_volc %>%
  mutate(
    Significance = case_when(
      abs(log2FC) >= threshold_log2FC & Qvalue < threshold_q ~ "Significant",
      TRUE ~ "Not significant"
    ),
    Regulation = case_when(
      log2FC >= threshold_log2FC & Qvalue < threshold_q ~ "Up",
      log2FC <= -threshold_log2FC & Qvalue < threshold_q ~ "Down",
      TRUE ~ "NS"
    )
  )

multiple_volc <- multiple_volc %>%
  mutate(
    Significance = case_when(
      abs(log2FC) >= threshold_log2FC & Qvalue < threshold_q ~ "Significant",
      TRUE ~ "Not significant"
    ),
    Regulation = case_when(
      log2FC >= threshold_log2FC & Qvalue < threshold_q ~ "Up",
      log2FC <= -threshold_log2FC & Qvalue < threshold_q ~ "Down",
      TRUE ~ "NS"
    )
  )

# 统计显著基因数量
cat("\nSingle 模型：显著上调基因数 =", sum(single_volc$Regulation == "Up"),
    "，显著下调基因数 =", sum(single_volc$Regulation == "Down"), "\n")
cat("Multiple 模型：显著上调基因数 =", sum(multiple_volc$Regulation == "Up"),
    "，显著下调基因数 =", sum(multiple_volc$Regulation == "Down"), "\n")

# 6. 绘制火山图 ------------------------------------------------
# 通用火山图函数
plot_volcano <- function(data, title) {
  data <- data %>%
    mutate(negLog10Q = -log10(Qvalue + 1e-300))
  
  p <- ggplot(data, aes(x = log2FC, y = negLog10Q, color = Regulation)) +
    geom_point(alpha = 0.6, size = 1.5) +
    scale_color_manual(values = c("Up" = "#E41A1C", "Down" = "#377EB8", "NS" = "gray80")) +
    geom_vline(xintercept = c(-threshold_log2FC, threshold_log2FC), 
               linetype = "dashed", color = "gray30") +
    geom_hline(yintercept = -log10(threshold_q), 
               linetype = "dashed", color = "gray30") +
    labs(title = title,
         x = "log2(Fold Change)",
         y = "-log10(Qvalue)") +
    theme_minimal() +
    theme(legend.position = "right")
  
  # 不使用 geom_text_repel，不添加标签
  return(p)
}

# 绘制 Single 火山图
p_single <- plot_volcano(single_volc, "Single CSD vs Sham")
print(p_single)
ggsave("volcano_single.png", p_single, width = 8, height = 6, dpi = 300)

# 绘制 Multiple 火山图
p_multiple <- plot_volcano(multiple_volc, "Multiple CSD vs Sham")
print(p_multiple)
ggsave("volcano_multiple.png", p_multiple, width = 8, height = 6, dpi = 300)


