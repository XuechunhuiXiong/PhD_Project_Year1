
# KEGG首先基于默认阈值fc0.5
# 加载包
library(tidytext)
library(readxl)
library(dplyr)
library(conflicted)
library(clusterProfiler)
library(enrichplot)
library(ggplot2)
library(writexl)

# 解决冲突：明确指定使用 dplyr 的函数
conflict_prefer("filter", "dplyr")
conflict_prefer("select", "dplyr")
conflict_prefer("mutate", "dplyr")
conflict_prefer("pull", "dplyr")
conflict_prefer("rename", "dplyr")
conflict_prefer("arrange", "dplyr")
conflict_prefer("slice", "dplyr")
conflict_prefer("group_by", "dplyr")
conflict_prefer("ungroup", "dplyr")
conflict_prefer("summarise", "dplyr")
conflict_prefer("left_join", "dplyr")
conflict_prefer("bind_rows", "dplyr")

# 1. 读取数据 -------------------------------------------------
single <- read_excel("single_mRNA.xlsx")
multiple <- read_excel("multiple_mRNA.xlsx")

# 查看列名，确认 Gene ID 列的名称
cat("single 列名：\n")
print(colnames(single))
cat("multiple 列名：\n")
print(colnames(multiple))

# 假设 Gene ID 列名为 "Gene ID"（注意可能有空格）
gene_id_col <- "Gene ID"   # 请根据实际列名修改
direction_col <- "direction"  # 方向列名

# 如果 direction 列不存在，可根据 log2FC 创建
if(!direction_col %in% colnames(single)) {
  log2_col <- "log2 (CSD / Sham)"
  single <- single %>% mutate(!!direction_col := ifelse(!!sym(log2_col) > 0, "up", "down"))
  multiple <- multiple %>% mutate(!!direction_col := ifelse(!!sym(log2_col) > 0, "up", "down"))
}

# 2. 提取四个基因集的 ENTREZ ID --------------------------------
single_up <- single %>% filter(!!sym(direction_col) == "up") %>% pull(!!sym(gene_id_col))
single_down <- single %>% filter(!!sym(direction_col) == "down") %>% pull(!!sym(gene_id_col))
multiple_up <- multiple %>% filter(!!sym(direction_col) == "up") %>% pull(!!sym(gene_id_col))
multiple_down <- multiple %>% filter(!!sym(direction_col) == "down") %>% pull(!!sym(gene_id_col))

# 查看各基因集大小
cat("Single_up:", length(single_up), "\n")
cat("Single_down:", length(single_down), "\n")
cat("Multiple_up:", length(multiple_up), "\n")
cat("Multiple_down:", length(multiple_down), "\n")

# 3. 构建基因列表（去除空集）-----------------------------------
gene_list <- list(
  Single_up = single_up,
  Single_down = single_down,
  Multiple_up = multiple_up,
  Multiple_down = multiple_down
)
gene_list <- gene_list[sapply(gene_list, length) > 0]

if (length(gene_list) == 0) stop("所有基因集为空，请检查数据。")

# ============================================================
# ============================================================
#尝试设置网络代理
Sys.setenv(http_proxy = "http://127.0.0.1:7897")
Sys.setenv(https_proxy = "http://127.0.0.1:7897")

#取消代理！
Sys.unsetenv(http_proxy = "http://127.0.0.1:7897")
Sys.unsetenv(https_proxy = "http://127.0.0.1:7897")
# ============================================================
# ============================================================

# 4. KEGG 富集分析（使用 compareCluster）---------------------
options(timeout = 300)  # 增加网络超时

kegg_results <- tryCatch({
  compareCluster(
    geneCluster = gene_list,
    fun = "enrichKEGG",
    organism = "mmu",      # 小鼠
    pvalueCutoff = 0.1,
    qvalueCutoff = 0.2,
    minGSSize = 3
  )
}, error = function(e) {
  message("compareCluster 失败: ", e$message)
  return(NULL)
})

# 5. 保存结果表格 --------------------------------------------
if (!is.null(kegg_results) && nrow(as.data.frame(kegg_results)) > 0) {
  res_df <- as.data.frame(kegg_results)
  result_list <- split(res_df, res_df$Cluster)
  write_xlsx(result_list, "kegg_enrichment_results.xlsx")
  cat("结果已保存至 kegg_enrichment_results.xlsx\n")
  
  # 6. 绘制气泡图 --------------------------------------------
  p <- dotplot(kegg_results, showCategory = 10,
               title = "KEGG Pathway Enrichment (Up/Down in Single and Multiple CSD)") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  print(p)
  ggsave("kegg_bubble_plot.png", p, width = 12, height = 8, dpi = 300)
} else {
  cat("compareCluster 失败或无显著结果，尝试单独运行 enrichKEGG...\n")
  for (name in names(gene_list)) {
    cat("处理 ", name, " (", length(gene_list[[name]]), " 个基因)...\n")
    ego <- tryCatch({
      enrichKEGG(gene = gene_list[[name]], 
                 organism = "mmu",
                 pvalueCutoff = 0.1,
                 qvalueCutoff = 0.2,
                 minGSSize = 3)
    }, error = function(e) {
      message("  错误: ", e$message)
      return(NULL)
    })
    if (!is.null(ego) && nrow(ego) > 0) {
      write_xlsx(as.data.frame(ego), paste0(name, "_kegg.xlsx"))
      cat("  保存为 ", name, "_kegg.xlsx\n", sep="")
    } else {
      cat("  无显著结果或分析失败\n")
    }
  }
}
  
# 5.1映射找到基因名
  
  
  # 1. 创建全局 ID 到 Gene Symbol 的映射表 -------------------------
  # 从 single_mRNA 和 multiple_mRNA 中提取 Gene ID 和 Gene_Symbol_clean
  # 假设两表中的列名为 "Gene ID" 和 "Gene_Symbol_clean"
  gene_id_col <- "Gene ID"   # 请根据实际列名修改
  symbol_col <- "Gene_Symbol_clean"
  # 统一转换为字符型
  single_tmp <- single %>%
    dplyr::mutate(ENTREZID = as.character(!!sym(gene_id_col))) %>%
    dplyr::select(ENTREZID, SYMBOL = !!sym(symbol_col))
  
  multiple_tmp <- multiple %>%
    dplyr::mutate(ENTREZID = as.character(!!sym(gene_id_col))) %>%
    dplyr::select(ENTREZID, SYMBOL = !!sym(symbol_col))
  
  id2symbol <- dplyr::bind_rows(single_tmp, multiple_tmp) %>%
    dplyr::distinct() %>%
    dplyr::filter(!is.na(ENTREZID), !is.na(SYMBOL)) 
  
  # 2. 将 kegg_results 转为数据框，并添加 Gene_Symbols 列 ----------
  res_df <- as.data.frame(kegg_results)
  
  # 定义函数：将逗号分隔的 ENTREZ ID 转换为逗号分隔的 Gene Symbol
  convert_geneid_to_symbol <- function(geneid_str, map_df) {
    ids <- unlist(strsplit(geneid_str, "/"))
    symbols <- map_df$SYMBOL[match(ids, map_df$ENTREZID)]
    symbols <- symbols[!is.na(symbols)]
    paste(symbols, collapse = ",")
  }
  
  res_df <- res_df %>%
    rowwise() %>%
    mutate(Gene_Symbols = convert_geneid_to_symbol(geneID, id2symbol)) %>%
    ungroup()
  
  # 3. 过滤显著通路（Qvalue < 0.05）--------------------------------
  res_df_sig <- res_df %>% dplyr::filter(qvalue < 0.05)
  
  if (nrow(res_df_sig) == 0) {
    warning("没有 Qvalue < 0.05 的显著通路，将使用全部结果。")
    res_df_sig <- res_df
  }
  # 4. 保存完整结果表格（包含 Gene_Symbols 列）-----------------------
  # 更新 kegg_results 对象（只保留显著通路）-----------------------
  # 按 Cluster 拆分保存
  result_list <- split(res_df, res_df$Cluster)
  write_xlsx(result_list, "kegg_enrichment_results_with_symbols.xlsx")
  cat("结果表格已保存至 kegg_enrichment_results_with_symbols.xlsx\n")
  
  # 由于 compareCluster 结果对象比较复杂，我们直接基于 res_df_sig 重新绘制气泡图
  # 但为了方便，可以创建新的 compareCluster_result 对象（可选，不必须）
  # 我们使用 res_df_sig 手动绘制气泡图（更灵活）
  
# 6. 绘制组合气泡图（四个基因集对比）-------------------------------
  # 计算 GeneRatio（Count / 该基因集的总基因数）
  total_genes_per_cluster <- sapply(gene_list, length)  # gene_list 是之前定义的列表
  res_df_sig <- res_df_sig %>%
    rowwise() %>%
    mutate(GeneRatio = Count / total_genes_per_cluster[Cluster]) %>%
    ungroup()
  
  # 限制每个基因集最多显示几条通路（可调整）
  top_n <- 40
  res_df_top <- res_df_sig %>%
    group_by(Cluster) %>%
    arrange(qvalue, .by_group = TRUE) %>%
    slice_head(n = top_n) %>%
    ungroup()
  
  # 创建排序后的因子列（在每个 Cluster 内部按 qvalue 升序排列，这样图上 qvalue 小的在顶部）
  res_df_top <- res_df_top %>%
    group_by(Cluster) %>%
    arrange(qvalue, .by_group = TRUE) %>%
    mutate(Description_ordered = factor(Description, levels = rev(Description))) %>%
    ungroup()
  
  # 绘制组合气泡图
  # 绘制组合气泡图（分面标题默认显示，不需要 element_blank）
  p_combined <- ggplot(res_df_top, aes(x = GeneRatio, 
                                       y = Description_ordered,
                                       size = Count, 
                                       color = qvalue)) +
    geom_point(alpha = 0.8) +
    scale_color_gradient(low = "red", high = "blue", 
                         name = "Q-value",
                         limits = c(0, 0.05), 
                         oob = scales::squish) +
    scale_size_continuous(name = "Gene count", range = c(2, 8)) +
    facet_wrap(~ Cluster, scales = "free_y", ncol = 2) +   # 这里没有隐藏标题
    labs(x = "Gene Ratio", y = "", 
         title = "KEGG Pathway Enrichment (Q-value < 0.05)") +
    theme_minimal() +
    theme(axis.text.y = element_text(size = 8),
          legend.position = "right")
  print(p_combined)
  ggsave("kegg_bubble_combined.png", p_combined, width = 14, height = 10, dpi = 300)
  
  
# 7. 为每个基因集单独绘制气泡图并保存 ------------------------------
  # 为每个基因集单独绘制气泡图并保存
  for (clust in unique(res_df_sig$Cluster)) {
    df_sub <- res_df_sig %>%
      filter(Cluster == clust) %>%
      arrange(qvalue) %>%                     # 按 qvalue 升序
      mutate(Description_ordered = factor(Description, levels = rev(Description)))
    
    if (nrow(df_sub) == 0) next
    
    p_single <- ggplot(df_sub, aes(x = GeneRatio, 
                                   y = Description_ordered,
                                   size = Count, 
                                   color = qvalue)) +
      geom_point(alpha = 0.8) +
      scale_color_gradient(low = "red", high = "blue", 
                           name = "Q-value",
                           limits = c(0, 0.05),
                           oob = scales::squish) +
      scale_size_continuous(name = "Gene count", range = c(3, 10)) +
      labs(x = "Gene Ratio", y = "", 
           title = paste("KEGG Enrichment -", clust)) +
      theme_minimal() +
      theme(axis.text.y = element_text(size = 9))
    
    # 动态调整图片高度
    height_val <- max(6, nrow(df_sub) * 0.4)
    ggsave(paste0("kegg_bubble_", clust, ".png"), p_single, 
           width = 10, height = height_val, dpi = 300)
  }
  