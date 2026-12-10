
###Load required R packages
library(movAPA)
library(dplyr)
library(tidyr)
library(patchwork)
library(SummarizedExperiment)
library(polyApiper)
library(data.table)
library(Seurat)
library(ggplot2)


##read.polyapipe---------------------------------------------------------------
#anno="G:/scAPA/PAC/mouse_tcell/polyapipe/merge/merge_polyA_peaks.gff"
#count="G:/scAPA/PAC/mouse_tcell/polyapipe/merge/merge_counts.tab.gz"
#scPACds=read.polyapipe(anno,count)

read.polyapipe <- function(anno, count){
  #读入表达矩阵
  the_counts <- read.table(count, sep="\t", header=TRUE, 
                           as.is=TRUE, 
                           colClasses = c("factor","factor", "numeric"),
                           nrows=-1)
  colnames(the_counts) <- c("peak","cell","count")
  count<- Matrix::sparseMatrix(
    i = as.integer(the_counts$peak),
    j = as.integer(the_counts$cell),
    x = as.integer(the_counts$count))
  colnames(count) <- levels(the_counts$cell)
  rownames(count) <- levels(the_counts$peak)   
  
  message("Loaded ", nrow(count), " x ", ncol(count), " matrix of counts")
  
  #读入pA位点位置信息
  anno=polyApiper::read_polyA_peak_file_gtf(anno)
  anno$coord <- 0
  
  anno[anno$strand == "+",]$coord <- anno[anno$strand == "+",]$end
  
  anno[anno$strand == "-",]$coord <- anno[anno$strand == "-",]$start
  
  anno$polyA_ID=paste0(anno$chr,":",anno$coord,":",anno$strand)
  #去除重复的peak数据
  anno <- anno[!duplicated(anno$polyA_ID),]
  anno =anno[,c("chr","start","end","strand","coord","peak","misprime")]
  row.names(anno)=anno$peak
  
  #保留相同的peak
  anno=anno[intersect(anno$peak,row.names(count)),]
  count=count[intersect(anno$peak,row.names(count)),]
  
  scPACds <- createPACdataset(counts=count, anno=anno)
  scPACds@colData$barcode<-row.names(scPACds@colData)
  #删掉group这一列
  scPACds@colData<- subset(scPACds@colData, select= barcode)
  print(paste0(length(row.names(scPACds@anno))," PACs","; ",length(colnames(scPACds@counts))," cells")) 
  
  return(scPACds)
  
}


##calculate_wf:Calculate the weighted frequency score for DEPA or DEAPA genes-----------------------------------------
# Input: deg_lists - a list containing DEPAs/DEAPA genes identified by each method,
# together with their significance ranks and percentile ranks;
# the column containing DEPA/DEAPA gene IDs should be named "feature_id"

# Output: a data frame containing gene IDs and their corresponding WF scores

calculate_wf<- function(deg_lists) {
  
  all_features <- unique(unlist(lapply(deg_lists, function(df) df[, "feature_id"])))
  
  wf_df <- data.frame(
    feature_id = all_features,
    wf = numeric(length(all_features)),
    stringsAsFactors = FALSE
  )
  
  
  for (i in seq_along(all_features)) {
    feature <-all_features[i]
    wf_score <- 0
    
   
    for (tool_name in names(deg_lists)) {
     
      tool_deg <- deg_lists[[tool_name]]
      
      if (feature %in% tool_deg$feature_id) {
        
        pr<- tool_deg[tool_deg$feature_id == feature,]$PR
        contribution <- 1 - (pr / 100)
        wf_score <- wf_score + contribution
      }
    }
    
    wf_df$wf[i] <- wf_score
  }
  
  wf_df <- wf_df[order(-wf_df$wf), ]
  
  return(wf_df)
}


# ============================================================
# calculate_group_stats：Calculate differential expression statistics between two groups-----------
# ============================================================

######---------------------------------------------------------
# Calculate mean expression, log2FC, and coefficient of variation between two groups

# Parameters:
#   count_matrix: expression matrix (rows = genes/peaks, columns = samples)
#   metadata: sample metadata; must contain a "condition" column
#   group1_name: name of the first group (e.g., "control")
#   group2_name: name of the second group (e.g., "treatment")
#   pseudo_count: pseudocount used for log2FC calculation; default = 1

# Returns:
#   A data frame containing all calculated statistics
######--------------------------------------------------------- 
#temp.res<- calculate_group_stats(
#  count_matrix = as.matrix(pac@counts),
#  metadata = pac@colData,
#  group1_name = "F_Act",
#  group2_name = "F-SH/F-SL",
#  pseudo_count = 1
#)


calculate_group_stats <- function(count_matrix, 
                                  metadata, 
                                  group1_name, 
                                  group2_name,
                                  pseudo_count = 1) {
 
  
  # ---------- 1. Data validation and preparation ----------

  
  # Extract sample indices for the two groups
  idx1 <- which(metadata$condition == group1_name)
  idx2 <- which(metadata$condition == group2_name)
  
  # Check whether both groups contain samples
  if (length(idx1) == 0) stop(paste(group1_name, " not found in metadata. Available groups: ", 
                                    paste(unique(meta$condition), collapse=", ")))
  if (length(idx2) == 0) stop(paste(group2_name,  " not found in metadata. Available groups: ", 
                                    paste(unique(meta$condition), collapse=", ")))
  
  # Extract expression matrices for the two groups
  m1 <- count_matrix[, idx1, drop = FALSE]
  m2 <- count_matrix[, idx2, drop = FALSE]
  
  n1 <- ncol(m1)
  n2 <- ncol(m2)
  
  # ---------- 2. Calculate mean expression ----------
  mean <- rowMeans(count_matrix)
  mean_g1 <- rowMeans(m1)
  mean_g2 <- rowMeans(m2)
  
  # ---------- 3. Calculate log2FC ----------
 
  log2FC <- log2(mean_g1 + pseudo_count) - log2(mean_g2 + pseudo_count)
  abs_log2FC <- abs(log2FC)
  
  # ---------- 4. Calculate coefficient of variation (CV) ----------
  # Calculate variance (requires at least 2 samples)
  eps <- 1e-8  # Small value to avoid division by zero
  
  if (n1 >= 2) {
    var_g1 <- matrixStats::rowVars(m1)  
  } else {
    var_g1 <- rep(0, nrow(m1))
    warning(paste(group1_name, "has fewer than 2 samples; variance is set to 0"))
  }
  
  if (n2 >= 2) {
    var_g2 <- matrixStats::rowVars(m2)
  } else {
    var_g2 <- rep(0, nrow(m2))
    warning(paste(group2_name, "has fewer than 2 samples; variance is set to 0"))
  }
  
  # Coefficient of variation = standard deviation / mean
  sd_g1 <- sqrt(pmax(var_g1, 0))  
  sd_g2 <- sqrt(pmax(var_g2, 0))
  
  cv_g1 <- sd_g1 / (abs(mean_g1) + eps)
  cv_g2 <- sd_g2 / (abs(mean_g2) + eps)
  
  cv=rowSds(count_matrix) / mean
  
  # Optional: squared coefficient of variation (CV²)
  cv2_g1 <- cv_g1^2 / (1 + cv_g1^2)
  cv2_g2 <- cv_g2^2 / (1 + cv_g2^2)
  
  # ---------- 5.ssemble results----------
  results <- data.frame(
    peak_id = rownames(count_matrix),
    group = paste0(group1_name," VS ",group2_name),
    n_g1 = n1,
    n_g2 = n2,
    mean_exp= mean,
    mean_g1 = mean_g1,
    mean_g2 = mean_g2,
    log2FC = log2FC,
    abs_log2FC = abs_log2FC,
    var_g1 = var_g1,
    var_g2 = var_g2,
    sd_g1 = sd_g1,
    sd_g2 = sd_g2,
    cv_g1 = cv_g1,
    cv_g2 = cv_g2,
    cv2_g1 = cv2_g1,
    cv2_g2 = cv2_g2,
    cv=cv
  )
  
  return(results)
}




###.extract_target_genes_from_PACds:Extract peaks associated with target genes--------------------
# Core functions:
# Iterate over each sample (e.g., ALL1, ALL2, normal1)
#Filter pA sites belonging to target genes from the annotation file (anno),
# and extract the expression matrices corresponding to these pA sites
# Return summary statistics

extract_target_genes_from_PACds <- function(
    PACds,
    target_genes,
    gene_col = "gene",
    peak_col = "peak",
    keep_empty_sample = TRUE
) {
  
  if (!is.list(PACds)) {
    stop("PACds 必须是 list。")
  }
  
  if (is.null(names(PACds))) {
    stop("PACds 必须有样本名，例如 ALL1、ALL2、normal1。")
  }
  
  target_genes <- as.character(target_genes)
  
  res_list <- list()
  summary_list <- list()
  
  for (sample_name in names(PACds)) {
    
    message("正在处理样本：", sample_name)
    
    one_obj <- PACds[[sample_name]]
    
    if (!is.list(one_obj)) {
      warning("跳过 ", sample_name, "：该元素不是 list。")
      next
    }
    
    if (is.null(one_obj$counts)) {
      warning("跳过 ", sample_name, "：缺少 counts。")
      next
    }
    
    if (is.null(one_obj$anno)) {
      warning("跳过 ", sample_name, "：缺少 anno。")
      next
    }
    
    counts <- one_obj$counts
    anno <- as.data.frame(one_obj$anno, check.names = FALSE)
    
    if (!gene_col %in% colnames(anno)) {
      stop("样本 ", sample_name, " 的 anno 中没有 gene_col：", gene_col)
    }
    
    if (!peak_col %in% colnames(anno)) {
      stop("样本 ", sample_name, " 的 anno 中没有 peak_col：", peak_col)
    }
    
    if (is.null(rownames(counts))) {
      stop("样本 ", sample_name, " 的 counts 没有 rownames，无法按 peak 提取。")
    }
    
    anno[[gene_col]] <- as.character(anno[[gene_col]])
    anno[[peak_col]] <- as.character(anno[[peak_col]])
    
    anno_sub <- anno[anno[[gene_col]] %in% target_genes, , drop = FALSE]
    
    peak_in_counts <- anno_sub[[peak_col]] %in% rownames(counts)
    anno_sub_matched <- anno_sub[peak_in_counts, , drop = FALSE]
    
    if (nrow(anno_sub_matched) > 0) {
      counts_sub <- counts[anno_sub_matched[[peak_col]], , drop = FALSE]
    } else {
      counts_sub <- counts[FALSE, , drop = FALSE]
    }
    
    if (nrow(anno_sub_matched) > 0) {
      rownames(counts_sub) <- anno_sub_matched[[peak_col]]
    }
    
    gene_count_table <- table(
      factor(anno_sub_matched[[gene_col]], levels = target_genes)
    )
    
    summary_df <- data.frame(
      sample = sample_name,
      n_peak_in_anno = nrow(anno_sub),
      n_peak_matched_counts = nrow(anno_sub_matched),
      n_cell = ncol(counts),
      stringsAsFactors = FALSE
    )
    
    gene_summary_df <- data.frame(
      sample = sample_name,
      gene = names(gene_count_table),
      n_peak = as.integer(gene_count_table),
      stringsAsFactors = FALSE
    )
    
    summary_list[[sample_name]] <- list(
      sample_summary = summary_df,
      gene_summary = gene_summary_df
    )
    
    if (keep_empty_sample || nrow(anno_sub_matched) > 0) {
      res_list[[sample_name]] <- list(
        counts = counts_sub,
        anno = anno_sub_matched
      )
    }
  }
  
  sample_summary <- do.call(
    rbind,
    lapply(summary_list, function(x) x$sample_summary)
  )
  
  gene_summary <- do.call(
    rbind,
    lapply(summary_list, function(x) x$gene_summary)
  )
  
  list(
    PACds_target = res_list,
    sample_summary = sample_summary,
    gene_summary = gene_summary
  )
}


###---------------------------------------------------------------------------

##---build_peak_info_proximal_to_distal---------------------
# Core function:
# For each target gene, retrieve all associated pA sites and sort them by genomic coordinates
#The pA site closest to the gene's stop codon is defined as pA1.

build_peak_info_proximal_to_distal <- function(
    anno_all,
    target_genes,
    gene_col = "gene",
    peak_col = "peak",
    coord_col = "coord",
    strand_col = "strand",
    distance_col = "toStop"
) {
  
  anno_all <- as.data.frame(anno_all, check.names = FALSE)
  
  need_cols <- c(gene_col, peak_col, coord_col, strand_col)
  miss_cols <- setdiff(need_cols, colnames(anno_all))
  if (length(miss_cols) > 0) {
    stop("anno_all 缺少以下必要列：", paste(miss_cols, collapse = ", "))
  }
  
  anno_all[[gene_col]] <- as.character(anno_all[[gene_col]])
  anno_all[[peak_col]] <- as.character(anno_all[[peak_col]])
  anno_all[[strand_col]] <- as.character(anno_all[[strand_col]])
  anno_all[[coord_col]] <- suppressWarnings(as.numeric(anno_all[[coord_col]]))
  
  peak_info_list <- lapply(target_genes, function(g) {
    
    x <- anno_all[anno_all[[gene_col]] == g, , drop = FALSE]
    
    if (nrow(x) == 0) {
      warning("该 gene 在 anno_all 中没有 peak：", g)
      return(NULL)
    }
    
    x <- x[!duplicated(x[[peak_col]]), , drop = FALSE]
    
    strand_use <- unique(x[[strand_col]])
    strand_use <- strand_use[!is.na(strand_use)]
    
    if (length(strand_use) == 0) {
      warning("gene ", g, " 没有 strand 信息，默认按正链 coord 升序排序。")
      strand_main <- "+"
    } else {
      strand_main <- strand_use[1]
    }
    
    if (length(strand_use) > 1) {
      warning(
        "gene ", g, " 存在多个 strand：",
        paste(strand_use, collapse = ", "),
        "。将使用第一个 strand 排序：", strand_main
      )
    }
    
    is_minus <- strand_main %in% c("-", "r", "reverse", "Reverse", "REV")
    
    if (all(is.na(x[[coord_col]]))) {
      warning("gene ", g, " 的 coord 全部为 NA，将使用原始顺序。")
      x$.pos_for_order <- seq_len(nrow(x))
      x <- x[order(x$.pos_for_order), , drop = FALSE]
      order_direction <- "original_order"
    } else {
      if (is_minus) {
        # 负链：coord 从大到小
        x <- x[order(x[[coord_col]], decreasing = TRUE, na.last = TRUE), , drop = FALSE]
        order_direction <- "minus_strand_coord_desc"
      } else {
        # 正链：coord 从小到大
        x <- x[order(x[[coord_col]], decreasing = FALSE, na.last = TRUE), , drop = FALSE]
        order_direction <- "plus_strand_coord_asc"
      }
    }
    
    x$gene <- x[[gene_col]]
    x$peak <- x[[peak_col]]
    x$PAS <- paste0("PAS", seq_len(nrow(x)))
    x$order_direction <- order_direction
    x$strand_for_order <- strand_main
    
    x
  })
  
  dplyr::bind_rows(peak_info_list)
}

####------------------------------------------------------------------------
###---compute_sc_peak_usage_from_target_extract----------------------------

compute_sc_peak_usage_from_target_extract <- function(
    target_extract,
    meta,
    target_genes,
    sample_col = "sample",
    group_col = "group",
    barcode_col = "barcode",
    groups=c("Normal","Diagnosis","Relapse"), #Specify the groups to display
    gene_col = "gene",
    peak_col = "peak",
    chr_col="chr",
    coord_col = "coord",
    strand_col = "strand"
    
    
) {
  
  if (is.null(target_extract$PACds_target)) {
    stop("target_extract 中没有 PACds_target。")
  }
  
  ##Input validation and data preparation-------------
  ## pA site positions and expression information of target genes in each sample
  PACds_target <- target_extract$PACds_target
  
  meta <- as.data.frame(meta, check.names = FALSE)
  
  # Verify that metadata contains the three required columns:sample name, group name, and barcode
  need_meta_cols <- c(sample_col, group_col, barcode_col)
  miss_meta_cols <- setdiff(need_meta_cols, colnames(meta))
  if (length(miss_meta_cols) > 0) {
    stop("meta 缺少以下列：", paste(miss_meta_cols, collapse = ", "))
  }
  
  meta[[sample_col]] <- as.character(meta[[sample_col]])
  meta[[group_col]] <- as.character(meta[[group_col]])
  meta[[barcode_col]] <- as.character(meta[[barcode_col]])
  
  #group_levels <- c(reference_group, contrast_group)
  group_levels <- groups
  
  if (is.null(groups) || length(groups) == 0) {
    stop("请在group_col这一列指定需要展示的组别")
  }
  
  missing_groups <- groups[!groups %in% meta[[group_col]]]
  
  if (length(missing_groups) > 0) {
    stop(paste0("指定的组别在分组列不存在，请检查\n不存在的组别: ", 
                paste(missing_groups, collapse = ", ")))
  }
  
  meta <- meta[meta[[group_col]] %in% group_levels, , drop = FALSE]
  
  usage_list <- list()
  anno_list <- list()
  log_list <- list()
  
  for (sample_name in names(PACds_target)) {
    
    message("计算单细胞 usage：", sample_name)
   
    one_obj <- PACds_target[[sample_name]]
    
    counts <- one_obj$counts
    anno <- as.data.frame(one_obj$anno, check.names = FALSE)
    
    if (is.null(counts) || nrow(anno) == 0) {
      warning("跳过 ", sample_name, "：counts 或 anno 为空。")
      next
    }
    
    if (is.null(rownames(counts))) {
      stop("样本 ", sample_name, " 的 counts 没有 rownames。")
    }
    
    if (is.null(colnames(counts))) {
      stop("样本 ", sample_name, " 的 counts 没有 colnames。")
    }
    
    if (!all(rownames(anno) == rownames(counts))) {
      stop("样本 ", sample_name," :anno和count的行名不完全一致（包含顺序），请检查")
    }
    
    
    if (!gene_col %in% colnames(anno)) {
      stop("样本 ", sample_name, " 的 anno 中没有列：", gene_col)
    }
    
    if (!peak_col %in% colnames(anno)) {
      stop("样本 ", sample_name, " 的 anno 中没有列：", peak_col)
    }
    
    anno[[gene_col]] <- as.character(anno[[gene_col]])
    anno[[peak_col]] <- as.character(anno[[peak_col]])
    
    #Calculate the pA site usage for each gene-------------------------------------
    anno <- anno[anno[[gene_col]] %in% target_genes, , drop = FALSE]
    anno <- anno[anno[[peak_col]] %in% rownames(counts), , drop = FALSE]
    counts <- counts[row.names(anno),]
    
    if (nrow(anno) == 0) {
      warning("跳过 ", sample_name, "：没有目标 gene 对应的 peak。")
      next
    }
    
    #meta_s <- meta[meta[[sample_col]] == sample_name, , drop = FALSE]
    cell_map<- meta[meta[[sample_col]] == sample_name, , drop = FALSE]
    cell_map <- cell_map[cell_map[[barcode_col]] %in% colnames(counts), , drop = FALSE]
    
    if (nrow(cell_map) == 0) {
      warning("跳过 ", sample_name, "：meta 中没有该样本。")
      next
    }
    
    if (!all(cell_map[[barcode_col]] == colnames(counts))) {
      stop("样本 ", sample_name," :meta barcode 和 counts colnames 没有匹配，请检查")
    }
    
    cols_to_keep <- c(sample_col, barcode_col, group_col)
    cell_map <- cell_map[, cols_to_keep, drop = FALSE]
    colnames(cell_map)<- c("sample","barcode","condition")
    cell_map$count_col <- cell_map$barcode
    
    # cell_map <- match_cells_one_sample(
    #   meta_s = meta_s,
    #   count_cols = colnames(counts),
    #   sample_name = sample_name,
    #   barcode_col = barcode_col
    # )
    
    # if (nrow(cell_map) == 0) {
    #   warning("跳过 ", sample_name, "：meta barcode 和 counts colnames 没有匹配。")
    #   next
    # }
    
    #cell_map$sample_id <- sample_name
    #cell_map$condition <- meta_s[[group_col]][match(cell_map$barcode, meta_s[[barcode_col]])]
    
    anno_list[[sample_name]] <- anno
    
    ##Calculate the pA site usage for each gene-----------------------------------------
    for (g in target_genes) {
      
      #For each target gene, identify all associated pA peaks in the current sample and remove duplicates
      gene_peaks <- anno[[peak_col]][anno[[gene_col]] == g]
      gene_peaks <- unique(gene_peaks[gene_peaks %in% rownames(counts)])
      
      if (length(gene_peaks) < 1) {
        next
      }
      
      sub_counts <- counts[gene_peaks, cell_map[[barcode_col]], drop = FALSE]
      
      gene_total <- Matrix::colSums(sub_counts)
      
      usage_mat <- as.matrix(sub_counts)
      storage.mode(usage_mat) <- "numeric"
      
      usage_mat <- sweep(usage_mat, 2, gene_total, "/")
      usage_mat[, gene_total == 0] <- NA_real_
      
      usage_df <- as.data.frame(usage_mat, check.names = FALSE)
      usage_df$peak <- rownames(usage_mat)
      
      usage_long <- usage_df |>
        
        tidyr::pivot_longer(
          cols = -peak,
          names_to = "count_col",
          values_to = "usage"
        ) |>
        dplyr::left_join(
          # cell_map[, c("count_col", "barcode", "sample_id", "condition"), drop = FALSE],
          cell_map,
          by = "count_col"
        ) |>
        dplyr::mutate(
          gene = g,
          condition = factor(condition, levels = group_levels)
        )
      
      usage_list[[paste(sample_name, g, sep = "__")]] <- usage_long
    }
    
    log_list[[sample_name]] <- data.frame(
      sample_id = sample_name,
      n_cell_matched = nrow(cell_map),
      #match_mode = unique(cell_map$match_mode)[1],
      n_peak = nrow(anno),
      n_gene=length(unique(anno$gene)),
      stringsAsFactors = FALSE
    )
  }
  
  #Combine the results
  usage_long_all <- dplyr::bind_rows(usage_list)
  
  anno_all <- dplyr::bind_rows(anno_list)
  
  if (nrow(anno_all) == 0) {
    stop("没有得到任何目标 gene 的 anno。")
  }
  
  anno_key <- paste(anno_all[[gene_col]], anno_all[[peak_col]], sep = "_")
  anno_all <- anno_all[!duplicated(anno_key), , drop = FALSE]
  
  log_df <- dplyr::bind_rows(log_list)
  
  if (nrow(usage_long_all) == 0) {
    stop("没有得到任何单细胞 usage 结果。")
  }
  
  ### Order pA sites according to their genomic positions;
  # label the proximal pA site as PAS1 and the distal pA site as PASn--------------
  
  # peak_info <- build_peak_info_proximal_to_distal(
  #   anno_all = anno_all,
  #   target_genes = target_genes,
  #   gene_col = gene_col,
  #   peak_col = peak_col,
  #   coord_col = coord_col,
  #   strand_col = strand_col,
  #   distance_col = distance_col
  # )
  
  cols_to_keep <- c(peak_col,chr_col,strand_col, coord_col,gene_col )
  peak_info <- anno_all[, cols_to_keep, drop = FALSE]
  
  
  peak_info <- anno_all %>%
    group_by(gene) %>%
    mutate(
      PAS = case_when(
        strand == "+" ~ paste0("PAS", rank(coord, ties.method = "first")),
        strand == "-" ~ paste0("PAS", rank(desc(coord), ties.method = "first"))
      ),
      new.peak = paste0(chr, ":", coord, ":", strand)
    ) %>%
    ungroup() %>%
    arrange(gene, readr::parse_number(PAS))
  
  # Summarize by gene, peak, and group, and calculate mean_usage:--------------
  # the mean usage of each peak under the corresponding condition------------
  #sd_usage: standard deviation, reflecting cell-to-cell heterogeneity
  #n_cell: number of valid cells
  
  usage_summary <- usage_long_all |>
    dplyr::group_by(gene, peak, condition) |>
    dplyr::summarise(
      mean_usage = mean(usage, na.rm = TRUE),
      sd_usage = sd(usage, na.rm = TRUE),
      n_cell = sum(!is.na(usage)),
      .groups = "drop"
    ) |>
   
    dplyr::left_join(
      peak_info[, c("gene", "peak", "PAS","new.peak"), drop = FALSE],
      by = c("gene", "peak")
    ) |>
    dplyr::mutate(
      condition = factor(condition, levels = group_levels)
    )
  
  list(
    usage_long = usage_long_all,
    usage_summary = usage_summary,
    peak_info = peak_info,
    log = log_df
  )
}

####--------------------------------------------------------------------------

###----make_gene_usage_objects--------------------------------------------

make_gene_usage_objects <- function(
    sc_usage_res,
    target_genes
) {
  
  usage_obj_list <- lapply(target_genes, function(g) {
    
    usage_summary_g <- sc_usage_res$usage_summary |>
      dplyr::filter(gene == g)
    
    usage_long_g <- sc_usage_res$usage_long |>
      dplyr::filter(gene == g)
    
    peak_info_g <- sc_usage_res$peak_info |>
      dplyr::filter(gene == g)
    
    if (nrow(usage_summary_g) == 0) {
      warning("gene 没有 usage_summary：", g)
      return(NULL)
    }
    
    list(
      target_gene = g,
      usage_long = usage_long_g,
      usage_summary = usage_summary_g,
      peak_info = peak_info_g
    )
  })
  
  names(usage_obj_list) <- target_genes
  
  usage_obj_list <- usage_obj_list[!vapply(usage_obj_list, is.null, logical(1))]
  
  usage_obj_list
}


###-------------------------------------------------------------------------


###---plot_one_gene_peak_usage----------------------------------------------


plot_one_gene_peak_usage <- function(
    usage_obj,
    target_pac_anno = NULL,
    target_pac_show="peak", #x轴DEPA的文本标签需要显示的内容列,默认为peak列对应的标签
    groups=c("Normal","Diagnosis","Relapse"),
    groups_label=c("Normal","Diagnosis","Relapse"),
    line_colors=cols, #自定义组别的颜色
    spike_height = 0.55,
    sigma = 0.045,
    n_grid = 800,
    base_size = 8,
    show_y_title = TRUE,
    show_legend = TRUE,
    target_line_color = "red",
    show_target_stats = FALSE, #如果设置为TRUE，将显示DEPA的logFC和padj
    show_mean_usage = TRUE, #如果设置为TRUE，将显示DEPA的mean usage
    target_label_y = -0.25, #需要显示的标签的y轴位置
    target_label_angle = 30
) {
  
  # =========================
  # 1. data checks-------------
  # =========================
  if (is.null(usage_obj$usage_summary)) {
    stop("usage_obj 中没有 usage_summary。")
  }
  if (is.null(usage_obj$peak_info)) {
    stop("usage_obj 中没有 peak_info。")
  }
  if (is.null(usage_obj$target_gene)) {
    stop("usage_obj 中没有 target_gene。")
  }
  
  df <- usage_obj$usage_summary
  
  need_cols <- c("peak", "PAS", "condition", "mean_usage")
  miss_cols <- setdiff(need_cols, colnames(df))
  if (length(miss_cols) > 0) {
    stop("usage_summary 缺少以下列：", paste(miss_cols, collapse = ", "))
  }
  
  # =========================
  # 2. Define the pA site order (from distal to proximal)-------------
  # =========================
  #pas_df：pas_df: Record the genomic coordinates and relative order of pA sites within each gene
  pas_df <- usage_obj$peak_info %>%
    dplyr::select(peak, PAS) %>%
    dplyr::distinct() %>%
    dplyr::mutate(
      PAS_num = suppressWarnings(as.numeric(sub("^PAS", "", PAS)))
    ) %>%
    dplyr::arrange(PAS_num)
  
  pas_levels <- pas_df$PAS
  
  # Create a mapping between groups and the specified group labels
  group_label_map <- setNames(groups_label, groups)
  
  df_plot <- df %>%
    dplyr::filter(condition %in% groups) %>%  
    dplyr::mutate(
      condition = factor(condition, levels = groups),
      condition_label = group_label_map[as.character(condition)],
    
      PAS = factor(PAS, levels = pas_levels),
      x = as.numeric(PAS),
      base_y = as.numeric(condition)-1
    )
  
  # Find the maximum mean usage across all peaks for normalizing spike heights.
  # If the maximum value is invalid or 0, set it to 1 to avoid division by zero.
  max_usage <- suppressWarnings(max(df_plot$mean_usage, na.rm = TRUE))
  if (!is.finite(max_usage) || max_usage == 0) {
    max_usage <- 1
  }
  
  # Calculate the spike height (scaled_height) for each peak
  
  df_plot <- df_plot %>%
    dplyr::mutate(
      scaled_height = mean_usage / max_usage * spike_height
    )
  
  # =========================
  # 3. Construct smoothed curves----------
  # =========================
  
  make_smooth_curve <- function(dat, group_name, base_value) {
    
    dat <- dat %>%
      dplyr::filter(
        !is.na(x),
        !is.na(base_y),
        !is.na(scaled_height)
      ) %>%
      dplyr::arrange(x)
    
    n_pas_local <- suppressWarnings(max(df_plot$x, na.rm = TRUE))
    if (!is.finite(n_pas_local)) {
      n_pas_local <- 1
    }
    
    x_grid <- seq(
      0.5,
      n_pas_local + 0.5,
      length.out = n_grid
    )
    
    y_curve <- rep(base_value, length(x_grid))
    
    if (nrow(dat) > 0) {
      for (i in seq_len(nrow(dat))) {
        mu <- dat$x[i]
        amp <- dat$scaled_height[i]
        y_curve <- y_curve + amp * exp(- (x_grid - mu)^2 / (2 * sigma^2))
      }
    }
    
    data.frame(
      x = x_grid,
      y = y_curve,
      condition_plot = group_name,
      stringsAsFactors = FALSE
    )
  }
  
  ##--Create smoothed curves of pA usage under different conditions------------------------------------ 
  curve_list <- lapply(seq_along(groups), function(i) {
    group <- groups[i]
    label <- groups_label[i]
    
    base_val <- df_plot %>%
      dplyr::filter(as.character(condition) == group) %>%
      dplyr::pull(base_y) %>%
      unique() %>%
      na.omit()
    
    if (length(base_val) == 0) {
      stop(paste0("组 '", group, "' 在 df_plot 中没有有效的 base_y 值"))
    }
    
    make_smooth_curve(
      dat = df_plot %>%
        dplyr::filter(as.character(condition) == group),
      group_name = label,
      base_value = base_val[1]  # 取第一个值
    )
  })
  
  curve_all <- do.call(rbind, curve_list) 
  
  n_pas <- suppressWarnings(max(df_plot$x, na.rm = TRUE))
  if (!is.finite(n_pas)) {
    n_pas <- 1
  }
  
  # =========================
  # 4. Annotate the target pA site (i.e., DEPA)-----------------------------
  # =========================
  
  # Standardize peak_id by converting chr_coord_f / chr_coord_r to the format chr:coord:strand-----------------
  format_peak_for_label <- function(x) {
    x <- as.character(x)
    

    #peak_body <- sub("^[^:]+:", "", x)
    peak_body <- x
    
    ## If already in the chr:coord:+ format, return it directly
    if (grepl("^chr[^:]+:[0-9]+:[+-]$", peak_body)) {
      return(peak_body)
    }
    
    # Otherwise, handle legacy formats such as chr12_54285251_f / chr4_102796590_r
    strand <- ifelse(
      grepl("_[fF]$", peak_body), "+",
      ifelse(grepl("_[rR]$", peak_body), "-", NA_character_)
    )
    
    peak_body2 <- sub("_[fFrR]$", "", peak_body)
    parts <- strsplit(peak_body2, "_", fixed = TRUE)[[1]]
    
    chr <- parts[1]
    coord <- parts[length(parts)]
    
    paste0(chr, ":", coord, ":",strand )
  }
  
  ##Process the DEPA to be displayed----------------------------------------------
  if (!is.null(target_pac_anno)) {
    
    target_df <- target_pac_anno %>%
      dplyr::filter(
        gene == usage_obj$target_gene
        # matched
      ) %>%
      dplyr::select(
        dplyr::any_of(c(
          "gene",
          # "peak_input",
          "peak",
          "LFC",
          "padj",
          # "matched",
          # "matched_by"
          "gene_name",
          target_pac_show  
        ))
      ) %>%
      dplyr::left_join(
        pas_df %>%
          dplyr::select(peak, PAS),
        by = "peak"
      ) %>%
      dplyr::mutate(
        PAS = factor(PAS, levels = pas_levels),
        x = as.numeric(PAS),
        label_y = target_label_y,
        
        #peak_show = vapply(peak, format_peak_for_label, character(1)),
        # ---- Modify here: determine the label based on target_pac_show or peak ----
        peak_show = if (target_pac_show %in% colnames(.)) {
          .[[target_pac_show]]    
        } else {
          .$peak            
        },
        
        #If show_target_stats is set to TRUE, display the logFC and padj of the DEPA
        label = if (show_target_stats) {
          paste0(
            peak_show,
            "\nLFC=", ifelse(is.na(LFC), "NA", sprintf("%+.3f", LFC)),
            "\npadj=", ifelse(is.na(padj), "NA", format(padj, scientific = TRUE, digits = 2))
          )
        } else {
          peak_show
        }
      ) %>%
      dplyr::filter(!is.na(x)) %>%
      dplyr::arrange(x)
    
  } else {
    
    target_df <- data.frame(
      x = numeric(0),
      label_y = numeric(0),
      label = character(0),
      stringsAsFactors = FALSE
    )
  }
  
  
  # =========================
  # 4.5 Extract the mean_usage corresponding to the DEPA for annotation above the curve==========
  # =========================
  if (nrow(target_df) > 0 && show_mean_usage) {
    
    mean_usage_label_df <- df_plot %>%
      dplyr::filter(peak %in% target_df$peak) %>%
      dplyr::select(peak, condition_label, base_y, mean_usage, x, PAS,scaled_height) %>%
      dplyr::distinct() %>%
      dplyr::mutate(
        label_y_curve = base_y + scaled_height * 1.2,  
        label_text = paste0(round(mean_usage, 3))
      ) %>%
      dplyr::arrange(condition_label)
    
    
  } else {
    mean_usage_label_df <- data.frame()
  }
  
  # =========================
  # 5. plot-------------------------------
  # =========================
  
  target_df <- target_df %>%
    dplyr::mutate(
      group_index = max(seq_along(groups)),
      y_min = 0.02,  
      y_max = group_index -0.05
    )
  
  
  p <- ggplot2::ggplot() +
    #(a) Draw the horizontal baseline-----------------------
  ggplot2::geom_hline(
    data = data.frame(
      yintercept = seq_along(groups)-1,  # 1, 2, 3, ...
      group = groups_label
    ),
    ggplot2::aes(
      yintercept = yintercept,
      color = group
    ),
    linewidth = 0.35
  ) +
    
    #(b)Draw the smoothed curve---------------------
  ggplot2::geom_line(
    data = curve_all,
    ggplot2::aes(
      x = x,
      y = y,
      color = condition_plot
    ),
    linewidth = 0.75,
    lineend = "round"
  ) +
    #(c) Draw a red dashed line to indicate the significant DEPA-----------------
  ggplot2::geom_segment(
    data = target_df,
    ggplot2::aes(
      x = x,
      xend = x,
      y = y_min,
      yend = y_max
    ),
    linetype = "dashed",
    linewidth = 0.45,
    color = target_line_color
  ) +
    
    ##(d)Annotate the target peak (i.e., DEPA)-----------------------
  ggplot2::geom_text(
    data = target_df,
    ggplot2::aes(
      x = x,
      y = label_y,
      label = label
    ),
    color = target_line_color,
    size = 2.4,
    fontface = "bold",
    angle = target_label_angle,
    hjust = 0.5,
    vjust = 1,
    lineheight = 0.9
  ) +
    # ===== display the mean_usage value above the curve=====
  ggplot2::geom_text(
    data = mean_usage_label_df,
    ggplot2::aes(
      x = x,
      y = label_y_curve,
      label = label_text
    ),
    color = "black",
    size = 2.2,
    # fontface = "bold",
    hjust = 0.5,
    vjust = 0
  ) +
    
    ##（e)Color mapping-------------------------------------------
  ggplot2::scale_color_manual(
    values = line_colors,
    name = NULL,
    breaks = groups_label  
  ) +
    ##(f)Coordinate-axis labels----------------------------------------- 
  ggplot2::labs(
    #title = paste0("Gene: ", usage_obj$target_gene),
    title = unique(target_df$gene),
    x = NULL,
    y = if (show_y_title) "Mean usage of pAs" else NULL
  ) +
    
    # ========== set the y-axis scale and display the corresponding groups ==========
  #ggplot2::scale_y_continuous(
  #  breaks = seq_along(groups) - 1,
  #  labels = groups_label,
  #  expand = c(0.02, 0.02)
  # ) +
  # ==========================================
  
  ##(g)theme settings-------------------------------------------
  ggplot2::theme_classic(base_size = base_size) +
    
    ggplot2::theme(
      legend.position = if (show_legend) "bottom" else "none",
      legend.direction = "horizontal",
      legend.text = ggplot2::element_text(size = 8),
      legend.key.width = grid::unit(0.8, "cm"),
      legend.margin = ggplot2::margin(t = 0, r = 0, b = 0, l = 0),
      
      axis.text.x = ggplot2::element_blank(),
      axis.ticks.x = ggplot2::element_blank(),
      axis.line.x = ggplot2::element_blank(),
      axis.text.y = ggplot2::element_blank(),
      # ========== Modify y-axis text display ==========
      #axis.text.y = ggplot2::element_text(
      #  size = 7,
      #  color = "black",
      #  hjust = 0.5,
      #  vjust = 0.5
      #),
      axis.ticks.y = ggplot2::element_blank(),
      # ==========================================
      
      
      plot.title = ggplot2::element_text(
        hjust = 0.5,
        size = 8.8,
        face = "plain",
        margin = ggplot2::margin(b = 3)
      ),
      
      axis.title.y = if (show_y_title) {
        ggplot2::element_text(size = 8)
      } else {
        ggplot2::element_blank()
      },
      
      plot.margin = ggplot2::margin(
        t = 8, r = 8, b = 70, l = 8
      )
    ) +
    ##(h) Set the x- and y-axis limits-----------------------------
  ggplot2::coord_cartesian(
    xlim = c(0.55, n_pas + 0.35),
    ylim = c(-0.45, length(groups)),
    clip = "off"
  )
  
  return(p)
}

