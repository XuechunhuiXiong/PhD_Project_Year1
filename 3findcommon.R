# ============================================================
# 重新计算共同基因并绘制 Venn 图（基于新筛选的 mRNA 表格）
# ============================================================

library(readxl)
library(dplyr)
library(VennDiagram)
library(writexl)

# 1. 读取数据 -------------------------------------------------
# 请根据实际文件名修改
single_mRNA <- read_excel("single_mRNA.xlsx")      # 您新生成的 single_mRNA 表格
multiple_mRNA <- read_excel("multiple_mRNA.xlsx")  # 您新生成的 multiple_mRNA 表格

# 2. 确认基因名列 ---------------------------------------------
# 假设清洗后的基因名列名为 "Gene_Symbol_clean"
# 如果不是，请修改为实际列名（例如 "Gene Symbol_clean" 或 "Gene_Symbol"）
gene_col <- "Gene_Symbol_clean"

# 检查列是否存在
if (!gene_col %in% colnames(single_mRNA)) {
  stop(paste("single_mRNA 中找不到列:", gene_col, "。可用列名:", 
             paste(colnames(single_mRNA), collapse = ", ")))
}
if (!gene_col %in% colnames(multiple_mRNA)) {
  stop(paste("multiple_mRNA 中找不到列:", gene_col, "。可用列名:", 
             paste(colnames(multiple_mRNA), collapse = ", ")))
}

# 3. 提取基因列表（去重、去除 NA）-------------------------------
single_genes <- single_mRNA %>%
  pull(!!sym(gene_col)) %>%   # 提取该列
  unique() %>%
  na.omit() %>%
  as.character()

multiple_genes <- multiple_mRNA %>%
  pull(!!sym(gene_col)) %>%
  unique() %>%
  na.omit() %>%
  as.character()

cat("single_mRNA 基因数:", length(single_genes), "\n")
cat("multiple_mRNA 基因数:", length(multiple_genes), "\n")

# 4. 计算共同基因（交集）----------------------------------------
common_genes <- intersect(single_genes, multiple_genes)
cat("共同基因数:", length(common_genes), "\n")

# 5. 保存共同基因列表（文本文件）---------------------------------
writeLines(common_genes, "common_genes_list.txt")
cat("共同基因列表已保存至 common_genes_list.txt\n")

# 6. 绘制 Venn 图 ---------------------------------------------
gene_list <- list(
  Single = single_genes,
  Multiple = multiple_genes
)

# 直接显示在 Plots 面板
venn.diagram(
  x = gene_list,
  filename = NULL,
  lwd = 2,
  lty = 1,
  fill = c("lightblue", "lightgreen"),
  col = "black",
  alpha = 0.5,
  label.col = "black",
  cex = 1.3,
  fontfamily = "serif",
  cat.cex = 1.2,
  cat.fontfamily = "serif",
  cat.pos = c(-30, 30),
  cat.dist = c(0.05, 0.05)
)

# 同时保存为 PNG 文件
venn.diagram(
  x = gene_list,
  filename = "venn_diagram_common_genes.png",
  lwd = 2,
  lty = 1,
  fill = c("lightblue", "lightgreen"),
  col = "black",
  alpha = 0.5,
  label.col = "black",
  cex = 1.3,
  fontfamily = "serif",
  cat.cex = 1.2,
  cat.fontfamily = "serif",
  cat.pos = c(-30, 30),
  cat.dist = c(0.05, 0.05),
  width = 1200,
  height = 800,
  units = "px",
  resolution = 300
)

cat("Venn 图已保存为 venn_diagram_common_genes.png\n")

# 7. 可选：将共同基因列表添加到原数据框（如果需要）-----------------
# 如果您希望像之前一样在 single_mRNA 和 multiple_mRNA 中添加 common_mRNA 列，
# 可以运行以下代码（但通常不需要，因为共同基因是全局的）
single_mRNA <- single_mRNA %>%
  mutate(common_mRNA = ifelse(!!sym(gene_col) %in% common_genes, "Yes", "No"))
multiple_mRNA <- multiple_mRNA %>%
  mutate(common_mRNA = ifelse(!!sym(gene_col) %in% common_genes, "Yes", "No"))

# 保存添加标记后的表格（可选）
write_xlsx(single_mRNA, "single_mRNA.xlsx")
write_xlsx(multiple_mRNA, "multiple_mRNA.xlsx")


# ============================================================
# 提取共同基因信息（基于 common_mRNA 列）
# ============================================================

library(readxl)
library(dplyr)
library(writexl)

# 1. 读取数据 -------------------------------------------------
single <- read_excel("single_mRNA.xlsx")
multiple <- read_excel("multiple_mRNA.xlsx")

# 2. 确认列名（可根据实际列名调整）-------------------------------
# 关键列名（注意空格）
gene_col <- "Gene_Symbol_clean"
common_flag_col <- "common_mRNA"   # 值为 "Yes"/"No"
log2_col <- "log2 (CSD / Sham)"
q_col <- "Qvalue (CSD / Sham)"
tpm_csd <- paste0("CSD", 1:6, " TPM")
tpm_sham <- paste0("Sham", 1:6, " TPM")
avg_csd <- "CSD Average TPM"
avg_sham <- "Sham Average TPM"
direction_col <- "direction"

# 所有需要提取的列（single 和 multiple 中相同）
select_cols <- c(gene_col, log2_col, q_col, tpm_csd, tpm_sham, avg_csd, avg_sham, direction_col)

# 3. 筛选共同基因并提取所需列 ------------------------------------
single_common <- single %>%
  filter(.data[[common_flag_col]] == "Yes") %>%
  select(all_of(select_cols))

multiple_common <- multiple %>%
  filter(.data[[common_flag_col]] == "Yes") %>%
  select(all_of(select_cols))

# 4. 添加前缀 -------------------------------------------------
# 将基因列统一重命名为 "Gene"
colnames(single_common)[colnames(single_common) == gene_col] <- "Gene"
colnames(multiple_common)[colnames(multiple_common) == gene_col] <- "Gene"

# 获取其他列名（除 Gene 外）
other_cols_single <- setdiff(colnames(single_common), "Gene")
other_cols_multiple <- setdiff(colnames(multiple_common), "Gene")

# 添加前缀
new_names_single <- c("Gene", paste0("single_", other_cols_single))
new_names_multiple <- c("Gene", paste0("multiple_", other_cols_multiple))

colnames(single_common) <- new_names_single
colnames(multiple_common) <- new_names_multiple

# 5. 合并两个表格（按 Gene）-------------------------------------
common_info <- full_join(single_common, multiple_common, by = "Gene")

# 查看结果
cat("共同基因数量:", nrow(common_info), "\n")
print(head(common_info, 3))

# 6. 保存结果 -------------------------------------------------
write_xlsx(common_info, "common_genes_information.xlsx")
cat("已保存: common_genes_information.xlsx\n")

