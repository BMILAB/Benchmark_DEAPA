
###****Load required R packages--------------------------------------------------------------------

rm(list=ls())
options(stringsAsFactors = FALSE)
#library(liftOver)
library(rtracklayer)
library(Biostrings)
library(plyr)
library(ggplot2)
library(ggsci)
library(eoffice)
#library(extrafont)
library(export)
library(rtracklayer)
library(GenomicFeatures)
library(movAPA)
library(wesanderson)
library(purrr)
library(patchwork)
library(ggpubr)
library(cowplot) 
library(aplot)
library(RColorBrewer)
library(pROC)
library(fmsb)
library(dplyr)
library(tidyr)
library(tibble)
library(Matrix)
library(matrixStats)
library(purrr)
library(data.table)


###plotting settings-----------------------------------------------------------------
p_theme<- theme_bw()+theme(
  text=element_text(family="Arial" ),
  axis.title.x =element_text(color="black",size=10,family="Arial" ) ,
  axis.title.y =element_text(color="black",size=10,family="Arial" ) ,
  axis.text.x =element_text(color="black",size=8,family="Arial" ) ,
  axis.text.y =element_text(color="black",size=9,family="Arial" ) ,
  legend.text =element_text(color="black",size=8,family="Arial"),
  legend.title=element_text(color="black",size=8,family= "Arial" ),
  legend.background = element_blank(),
  panel.border = element_blank(),panel.grid.major = element_blank(),
  panel.grid.minor =element_blank(),
  axis.line=element_line(colour = "black",size=0.4))



sample.col=c("Mouse_Sperm"="#775360","Mouse_T_Cell"="#e8b9c5","Mouse_TIP"="#a85559","Mouse_Stem_Cell"="#976E30","Mouse_GFP"="#ecdfa6",
             "Human_Pbmc1"="#133f7f","Human_Pbmc2"="#133f7f","Human_Pbmc3"="#133f7f","Human_Pbmc4"="#133f7f",
             "Human_Covid_Pbmc1"="#CF6862","Human_Covid_Pbmc2"="#CF6862",
             "Arabidopsis1"="#577149","Arabidopsis2"="#577149")

species.col=c("Mouse" ="#D99267","Human"='#163859',"Arabidopsis"="#064D4B")
species.col2=c("Mouse" ="#e97040","Human"='#1E2B66',"Arabidopsis"="#326c5f")


tool.col=c(
  "satuRn_sc"="#96f2d7","edgeR_sc"="#fad6c6","DTUrtle_sc"="#ABC8E5","limma_sc"="#c7c1dd","swish_sc"="#f5badf",
  "satuRn_bulk"="#108b96","edgeR_bulk"="#f0896a","DTUrtle_bulk"="#004f9b","limma_bulk"="#6666CC","swish_bulk"="#c41b7e",
  "DEXSeq_bulk"="#b5182b","DoubleExpSeq_bulk"="#775360","rats_bulk"="#7fb80e","NBSplice_bulk"="#ffd43b",
  "SCAPE_sc"="#5a6b8c","PASTA_sc"="#C2D5B0","LABRAT_bulk"="#d3b989",
  "LinearTD_sc"="#C7C7C7FF","RUD_sc"="#064D4B","sRUD_sc"="#DBDB8DFF","RUP_sc"="#ffa500","PSI_sc"="#a565ef","wPSI_sc"="#800080",
  "fisher.test_DEPA_bulk"="#1E2B66","fisher.test_DEAPA_bulk"="#0000FF")

tool.col2=c(
  "satuRn_sc"="#c0eb75","edgeR_sc"="#fad6c6","DTUrtle_sc"="#ABC8E5","limma_sc"="#c7c1dd","swish_sc"="#f5badf",
  "satuRn_bulk"="#5c940d","edgeR_bulk"="#f0896a","DTUrtle_bulk"="#004f9b","limma_bulk"="#6666CC","swish_bulk"="#c41b7e",
  "DEXSeq_bulk"="#b5182b","DoubleExpSeq_bulk"="#775360","rats_bulk"="#108b96","NBSplice_bulk"="#ffd43b",
  "SCAPE_sc"="#5a6b8c","PASTA_sc"="#8ce99a","LABRAT_bulk"="#d3b989",
  "LinearTD_sc"="#C7C7C7FF","RUD_sc"="#375830","sRUD_sc"="#DBDB8DFF","RUP_sc"="#ffa500","PSI_sc"="#a565ef","wPSI_sc"="#800080",
  "fisher.test_DEPA_bulk"="#1E2B66","fisher.test_DEAPA_bulk"="#0000FF")



heatmap.col=c("#313772","#2c4ca0","#326db6","#478ecc","#75b5dc",
              "#fee3ce","#eabaa1","#dc917b","#d16d5b","#c44438","#b7282e")


###Color palette for method groups-------------------------------------------------------

text.cols2 <- c(
 
  "satuRn_sc" = "#28aace",
  "edgeR_sc" = "#28aace",
  "DTUrtle_sc" = "#28aace",
  "limma_sc" = "#28aace",
  "swish_sc" = "#28aace",
  "satuRn_bulk" = "#08306B",
  "edgeR_bulk" = "#08306B",
  "DTUrtle_bulk" = "#08306B",
  "limma_bulk" = "#08306B",
  "swish_bulk" = "#08306B",
  "DEXSeq_bulk" = "#08306B",
  "DoubleExpSeq_bulk" = "#08306B",
  "rats_bulk" = "#08306B",
  "NBSplice_bulk" = "#08306B",
  "fisher.test_DEPA_bulk" = "#08306B",
  "SCAPE_sc" = "#28aace",
  "PASTA_sc" = "#28aace",
  
  "RUD_sc" = "#f9a4a4",
  "sRUD_sc" ="#f9a4a4",
  "RUP_sc" = "#f9a4a4",
  "PSI_sc" = "#f9a4a4",
  "wPSI_sc" = "#f9a4a4",
  "LinearTD_sc" = "#f9a4a4",
  "LABRAT_bulk" = "#b51e10",
  "fisher.test_DEAPA_bulk" = "#b51e10"
)

###output----------------------------------------------------------------
output <- "D:/DEAPA/summary/Figure/fig4"
if(!dir.exists(output)){
  dir.create(output)
}

setwd(output)


###1.比较每种方法识别的不同DEPA中(TP/FP/TN/FN)的平均表达，变异系数(CV)以及log2FC----------------------

#(1)加载数据-----------------------------------------------------------------


#处理原始PAC数据------------------------------------------------------------
pac.data=readRDS("D:/DEAPA/data/pac_data/all_Raw_data_pacds_filtered.rds")
#将Human_Covid_Pbmc1与Human_Covid_Pbmc2的表达矩阵对调，使其与DEPA的结果来源一致
new.pac.data=pac.data
new.pac.data[["Human_Covid_Pbmc1"]]=pac.data[["Human_Covid_Pbmc2"]]
new.pac.data[["Human_Covid_Pbmc2"]]=pac.data[["Human_Covid_Pbmc1"]]

#拟南芥样本Arabidopsis2中原始进行差异分析的PA为1194，与表达矩阵中的PA数不符，现保留一致的PA
temp.data=readRDS("D:/DEAPA/data/DEPA_res/all_data.rds")
new.pac.data[["Arabidopsis2"]]@anno=subset(new.pac.data[["Arabidopsis2"]]@anno,
                                           new.pac.data[["Arabidopsis2"]]@anno$peak %in% temp.data[["Arabidopsis2"]][[1]]$peak)

new.pac.data[["Arabidopsis2"]]@counts=new.pac.data[["Arabidopsis2"]]@counts[new.pac.data[["Arabidopsis2"]]@anno$peak,]

saveRDS(new.pac.data,file="D:/DEAPA/data/pac_data/new_all_Raw_data_pacds_filtered.rds")
##--------------------------------------------------------------------------------------------

#PAC表达矩阵
pac.data=readRDS("D:/DEAPA/data/pac_data/new_all_Raw_data_pacds_filtered.rds")

#DEPA结果列表
temp.data=readRDS("D:/DEAPA/data/DEPA_res/all_data.rds")
depa.data=readRDS("D:/DEAPA/summary/temp/fig1/sig.depa.rds")

#共识DEPA集
#使用共识水平位L6的共识基因集
level="L6"  
com.depa.data=readRDS("D:/DEAPA/summary/temp/fig2/simple/com.depa.lists.rds")


samples=c("Mouse_Sperm","Mouse_T_Cell","Mouse_TIP","Mouse_Stem_Cell","Mouse_GFP",
          "Human_Pbmc1","Human_Pbmc2","Human_Pbmc3","Human_Pbmc4","Human_Covid_Pbmc1","Human_Covid_Pbmc2",
          "Arabidopsis1","Arabidopsis2")
tool.lists=c("satuRn","edgeR","DTUrtle","limma","swish",
             "satuRn_bulk","edgeR_bulk","DTUrtle_bulk","limma_bulk","swish_bulk",
             "DEXSeq_bulk","DoubleExpSeq_bulk","rats_bulk","NBSplice_bulk","fisher.test_DEPA_bulk",
             "SCAPE","PASTA")

#用于比较的细胞组
groups <- list(
  Arabidopsis1      = c("Atrichoblast", "Trichoblast"),
  Arabidopsis2      = c("Atrichoblast", "Trichoblast"),
  Mouse_Sperm       = c("ES", "SC"),
  Mouse_T_Cell      = c("activated_Tcell", "naive_Tcell"),
  Mouse_TIP         = c("Sham_Fibroblasts", "Sham_EC"),
  Mouse_Stem_Cell   = c("ESC", "MEF"),
  Mouse_GFP         = c("F_Act", "F-SH/F-SL"),
  Human_Pbmc1       = c("monocyte", "B_cells"),
  Human_Pbmc2       = c("monocyte", "B_cells"),
  Human_Pbmc3       = c("monocyte", "B_cells"),
  Human_Pbmc4       = c("monocyte", "B_cells"),
  Human_Covid_Pbmc2 = c("monocyte", "B_cells"),    #实际对应样本（GSM4712885)
  Human_Covid_Pbmc1 = c("monocyte", "T_cells")     #实际对应样本（GSM4712907)
)


data.lists=list()
res.lists=list()

for( i in 1:length(samples)){
    
   sample=samples[i]
   
   # ----------1.处理APA表达数据------------------------------------------------
   pac=pac.data[[sample]]
   row.names(pac@anno)=paste0(pac@anno$chr,":",pac@anno$coord,":",pac@anno$strand)
    
   if (sample == "Mouse_GFP") {
     pac@colData$condition[pac@colData$condition %in% c("F_SHSL")] <- "F-SH/F-SL"
     
   }
    
   #保留用于比较的细胞
   barcode=subset(pac@colData$sample_id, pac@colData$condition %in% groups[[sample]])
   count=as.matrix(pac@counts[,barcode])
   
   # 提取两组样本的索引
   idx1 <- which(pac@colData$condition == groups[[sample]][1])
   idx2 <- which(pac@colData$condition == groups[[sample]][2])
   
   # 检查两组是否有样本
   if (length(idx1) == 0) stop(paste(groups[[sample]][1]," 不存在于分组信息中，可用组: ", 
                                     paste(unique(pac@colData$condition), collapse=", ")))
   if (length(idx2) == 0) stop(paste(groups[[sample]][2], " 不存在于分组信息中，可用组: ", 
                                     paste(unique(pac@colData$condition), collapse=", ")))
   
   # 提取两组表达矩阵
   m1 <- count[, idx1, drop = FALSE]
   m2 <- count[, idx2, drop = FALSE]
   
   #记录两样本组中分别对应的细胞数
   n1 <- ncol(m1)
   n2 <- ncol(m2)
   
   
   # ---------- 2. 计算平均表达量 --------------------------------------
   mean=rowMeans(count)
   mean_g1 <- rowMeans(m1)
   mean_g2 <- rowMeans(m2)
   
   # ---------- 3.计算转录本使用比例--------------------------------------
   if (!is.null(pac@anno$gene)) {
     
     #  确保表达矩阵行名与anno顺序一致
     if (!identical(rownames(count), row.names(pac@anno))) {
       warning("表达矩阵行名与anno顺序不一致，正在进行匹配...")
       
       #使用match确保顺序
       idx <- match(rownames(count), row.names(pac@anno))
       if (any(is.na(idx))) {
         stop("表达矩阵中存在anno中没有的转录本ID")
       }
       anno <- pac@anno[idx, ]
     } else {
       anno <- pac@anno
     }
   
     
     dt <- data.table(
       peak=row.names(count),
       gene_id = anno$gene,
       total_g1 = rowSums(m1),
       total_g2 = rowSums(m2)
     )
     
     # 计算两组中基因的总表达量
     dt[, `:=`(
       gene_total_g1 = sum(total_g1),
       gene_total_g2 = sum(total_g2)
     ), by = gene_id]
   
     
     # 计算转录本ratio
     dt[, `:=`(
       ratio_g1 = total_g1 / gene_total_g1,
       ratio_g2 = total_g2 / gene_total_g2
     )]
     
     # 处理NA和无穷值(最常见的情况之一：基因的总表达为0)
     dt[is.na(ratio_g1) | is.nan(ratio_g1), ratio_g1 := NA_real_]
     dt[is.na(ratio_g2) | is.nan(ratio_g2), ratio_g2 := NA_real_]
     
     # 提取结果
     ratio_g1 <- dt$ratio_g1
     ratio_g2 <- dt$ratio_g2
     ratio_diff <- ratio_g1 - ratio_g2
     #abs_psi_diff <- abs(psi_diff)
     log2_ratio <- log2(ratio_g1 + 0.01) - log2(ratio_g2 + 0.01)
     
   } else {
     error("pac@anno 中未找到 gene 列，跳过转录本使用比例计算")
    # psi_g1 <- psi_g2 <- psi_diff <- abs_psi_diff <- log2_psi_ratio <- rep(NA, nrow(count))
    # total_g1 <- total_g2 <- rep(NA, nrow(count))
   }
   
     
   
   # ---------- 4. 计算检测率--------------------------------------
   # 检测率：表达量 > 0 的细胞比例
   det_g1 <- Matrix::rowSums(m1 > 0) / n1
   det_g2 <- Matrix::rowSums(m2 > 0) / n2
   
   # 计算检测率差值（绝对值）
   det_diff <- abs(det_g1 - det_g2)
   
   # 计算最大检测率和最小检测率
   det_max <- pmax(det_g1, det_g2)
   det_min <- pmin(det_g1, det_g2)
   
   # 计算平均检测率
   det_mean <- (det_g1 + det_g2) / 2
   
   # ---------- 5. 计算log2FC -------------------------------------------
   # 添加伪计数避免 log2(0)
   pseudo_count=1
   log2FC <- log2(mean_g1 + pseudo_count) - log2(mean_g2 + pseudo_count)
   abs_log2FC <- abs(log2FC)
   
   # ---------- 6. 计算变异系数 (CV) ---------------------------------------
   # 计算方差 (需要至少2个样本)
   eps <- 1e-8  # 极小值，避免除零
   
   if (n1 >= 2) {
     var_g1 <- matrixStats::rowVars(m1)  # 或使用 base::apply(m1, 1, var)
   } else {
     var_g1 <- rep(0, nrow(m1))
     warning(paste(groups[[sample]][1], " :样本数<2，方差设为0"))
   }
   
   if (n2 >= 2) {
     var_g2 <- matrixStats::rowVars(m2)
   } else {
     var_g2 <- rep(0, nrow(m2))
     warning(paste(groups[[sample]][2], " :样本数<2，方差设为0"))
   }
   
   # 变异系数 = 标准差 / 均值
   cv= rowSds(count) / mean
   
   cv_g1 <- sqrt(pmax(var_g1, 0)) / (abs(mean_g1) + eps)
   cv_g2 <- sqrt(pmax(var_g2, 0)) / (abs(mean_g2) + eps)
   mean_cv <- (cv_g1 + cv_g2) / 2
   
   # 可选：平方变异系数 (CV²)
   cv2=cv^2 / (1 + cv^2)
   
   cv2_g1 <- cv_g1^2 / (1 + cv_g1^2)
   cv2_g2 <- cv_g2^2 / (1 + cv_g2^2)
   
   # ---------- 7. 组装结果 ----------
   res <- data.frame(
     sample=sample,
     peak = rownames(count),
     group = paste0(groups[[sample]][1]," VS ",groups[[sample]][2]),
     n_g1 = n1,
     n_g2 = n2,
     # 平均表达
     mean_g1 = mean_g1,
     mean_g2 = mean_g2,
     
     # 转录本使用比例
     ratio_g1 = ratio_g1,
     ratio_g2 = ratio_g2,
     ratio_diff = ratio_diff,
     log2_ratio = log2_ratio,
     
     #检测率
     det_diff = det_diff,
     det_max =  det_max,
     det_min =  det_min,
     det_mean =  det_mean,
     
     #差异倍数
     log2FC = log2FC,
     abs_log2FC = abs_log2FC,
     
     #变异系数cv
     var_g1 = var_g1,        #方差
     var_g2 = var_g2,
     sd_g1 = sqrt(pmax(var_g1, 0)),  #标准差
     sd_g2 = sqrt(pmax(var_g2, 0)),
     cv_g1 = cv_g1,
     cv_g2 = cv_g2,
     
     #平方变异系数cv2
     cv2_g1 = cv2_g1,
     cv2_g2 = cv2_g2,
     mean_exp = mean,              #总平均      
     mean_g1_g2=(mean_g1 + mean_g2) / 2, #两组均值的平均值
     cv=cv,                          #两组细胞的变异系数
     mean_cv= (cv_g1 + cv_g2) / 2,    #两组CV的平均值
     cv2=cv2,
     mean_cv2= mean_cv^2 / (1 + mean_cv^2)
   )
   
   #添加gene_id
   loc=match(res$peak,pac@anno$peak)
   if (any(is.na(loc))) {
     stop(paste0(sample," :PACdataset数据中存在count的行名与anno中的peak不一致"))
   }
   
   res$gene=pac@anno$gene[loc]
   
   data.lists[[sample]]=res
   
   
   for(j in 1:length(tool.lists)){
     tool=tool.lists[[j]]
     
     if(sample=="Arabidopsis2" & tool=="PASTA"){
       #在该样本中，PASTA实际输入的PA是由943
       temp.res=temp.res[temp.res$peak %in% temp.data[[sample]][["PASTA"]]$peak, ] 
       
     }
     
     temp.res=res[,c("sample","group","n_g1","n_g2","peak","gene",
                     "mean_exp","mean_g1_g2","log2FC","cv","mean_cv","cv2","mean_cv2","det_diff","det_max","det_min","det_mean",
                     "ratio_g1","ratio_g2","ratio_diff","log2_ratio")]
     
     com.depa=com.depa.data[[level]][[sample]]
     depa=depa.data[["padj_0.05"]][[sample]][[tool]]
     
   # ---------8.计算显著性（padj)排名----------------------------- 
     temp.res <- temp.res %>%
       # 添加 padj 列：从 depa 中匹配相同 peak 的 padj 值
       left_join(depa %>% select(peak, padj), by = "peak") %>%
       # 计算 padj 的百分位数排名（数值越小排名越高）
       mutate(
         # 方法A：使用 percent_rank() - 返回 0-1 之间的百分位数
         padj.rank = percent_rank(padj),
         
         # 方法B：使用更直观的百分数（0-100）
         # padj.rank = percent_rank(padj) * 100,
         
         # 方法C：使用 rank() 函数自定义排名
         # padj.rank = rank(padj, na.last = "keep") / sum(!is.na(padj)) * 100
       )
     
     
  # -----------9.DEPA分类----------------------------------------  
   
     temp.res <- temp.res %>%
       mutate(
         truth = peak %in% com.depa$feature_id,           # 是否真实差异
         pred = peak %in% depa$peak,                          # 是否预测显著的DEPA
         type = case_when(
           truth &  pred ~ "TP",
           truth & !pred ~ "FN",
           !truth &  pred ~ "FP",
           !truth & !pred ~ "TN"
         )
       )
     
    #table(temp.res$type) 
     temp.res$method=tool
   
   res.lists[[tool]][[sample]]=temp.res
     
   print(paste0(sample,": (",tool,") ",j,"/",length(tool.lists)))
    
  }
}


saveRDS(data.lists,file="D:/DEAPA/summary/temp/fig4/pa.count.stat.rds")
saveRDS(res.lists,file="D:/DEAPA/summary/temp/fig4/depa.feature.stat.rds")


###plot:绘图展示不同方法识别的不同DEPA特征--------------------------------------

###p1:箱线图展示不同DEPA的平均表达----------------------------------------------

# 整合所有方法的 Mouse Sperm 数据---------------------------------------------
res <- bind_rows(
  lapply(names(res.lists), function(method_name) {
    df <- res.lists[[method_name]][["Mouse_Sperm"]]
    
    # 如果数据框存在，添加 method 列
    #if (!is.null(df)) df %>% mutate(method = method_name, .before = 1)
  })

)

res$method <- ifelse(
  !grepl("_bulk$", res$method),  # 检查是否不以 _ 结尾
  paste0(res$method, "_sc"), # 如果不以 _ 结尾，添加 _sc
  res$method                 # 否则保持原样
)

# 查看结果
head(res)
dim(res) #67099 15

res$type = factor(res$type,
                    level=c("TP","FP","TN","FN"))
res$method = factor(res$method,
                    levels =c("satuRn_sc","edgeR_sc","DTUrtle_sc","limma_sc","swish_sc","SCAPE_sc","PASTA_sc",
                              "satuRn_bulk","edgeR_bulk","DTUrtle_bulk","limma_bulk","swish_bulk",
                              "DEXSeq_bulk","DoubleExpSeq_bulk","rats_bulk","NBSplice_bulk","fisher.test_DEPA_bulk"
                              ) )
#重新排列text.cols以匹配因子水平
text.cols2 <- text.cols2[levels(res$method)]

cols <- c("TP" = "#f3af44", "FP" = "#de8786", "TN" = "#76b3ad", "FN" = "#4683b4")

index="Average expression"
fig.name="mean_exp"

p=ggplot(res, aes(x=method,y=round(abs(log2FC),2),
                  group=method,color=method)
                  ) +
  geom_boxplot(width=0.7,outlier.shape = 23,outlier.size = 1,outliers=F)+
  #scale_color_manual(values=cols2)+
  scale_color_manual(values=tool.col)+
  stat_boxplot(geom='errorbar',width=0.15)+
  labs(x="",y=index, #% of pAs
       title = "")+
  p_theme+
  #scale_x_continuous(
  #  breaks = seq(1, 10, 1),
  #  labels = seq(1, 10, 1))+ # 设置刻度间隔
  guides(fill="none",color="none")+
  theme(#legend.position = "top",
    axis.text.x = element_text(angle = 45,hjust=1,size=7,color = text.cols2),
    #strip =FALSE, 
    #对于分面标题和文字大小的设置
    strip.text.x = element_text(size=9),
    element_rect(fill = "grey"))+
  facet_grid(vars(type),
             #scales="free_x",
             drop=TRUE
             )


#两组平均值（mean.exp/cv)
topptx(p, filename =paste0(fig.name,"/",fig.name,"2.pptx"), width = 7, height = 7)
##保存为png
print(p)
graph2png(file=paste0(fig.name,"/",fig.name,"2.png"),width=7,height=7)

##使用两组均值的平均值(mean)

topptx(p, filename =paste0(fig.name,"/",fig.name,"_mean2.pptx"), width = 7, height = 7)
##保存为png
print(p)
graph2png(file=paste0(fig.name,"/",fig.name,"_mean2.png"),width=7,height=7)


# 整合和所有方法的所有数据及结果-----------------------------------------------


# 整合所有方法的所有数据集
res <- bind_rows(
  lapply(names(res.lists), function(method_name) {
    method_data <- res.lists[[method_name]]
    
    # 遍历该方法下的所有数据集
    lapply(names(method_data), function(dataset_name) {
      df <- method_data[[dataset_name]]
      
     # if (!is.null(df) && is.data.frame(df)) {
     #   df %>%
     #     mutate(
     #       method = method_name,
     #       dataset = dataset_name,
     #       .before = 1
     #     )
     # } 
    }) %>% bind_rows()
  })
)


res$method <- ifelse(
  !grepl("_bulk$", res$method),  # 检查是否不以 _ 结尾
  paste0(res$method, "_sc"), # 如果不以 _ 结尾，添加 _sc
  res$method                 # 否则保持原样
)

# 查看结果
glimpse(res)
dim(res)  #500276     27


#统计方法识别的TP,FP,TN和FN相关特征值的平均数和中位数
summary_res <- res %>%
  # 1. 按照 method 和 type 分组
  group_by(method, type) %>%
  
  # 2. 计算均值和中位数
  summarise(
    # 需要计算均值的列
    across(
      c(mean_exp, mean_g1_g2, log2FC, cv, mean_cv),
      list(mean = ~mean(.x, na.rm = TRUE),
           median = ~median(.x, na.rm = TRUE)),
      .names = "{.col}_{.fn}" # 命名规则：列名_统计量 (例如: mean_exp_mean)
    ),
    
    # 针对 ratio_diff 列，计算绝对值的均值和绝对值的中位数
    ratio_diff_abs_mean = mean(abs(ratio_diff), na.rm = TRUE),
    ratio_diff_abs_median = median(abs(ratio_diff), na.rm = TRUE),
    
    # 可选：统计每组的样本量 n
    n = n(),
    
    .groups = 'drop' # 计算完成后取消分组
  )


print(summary_res)

#对于大多数方法（method）而言，哪种 type 的 mean_cv 和 median_cv 普遍偏高
type_summary <- summary_res %>%
  # 按 type 分组，此时每个 type 下有多个 method 的 cv 值
  group_by(type) %>%
  summarise(
    # --- 针对 mean_cv 的跨方法统计 ---
    mean_cv_across_methods = mean(cv_mean, na.rm = TRUE),      # 所有方法的 mean_cv 的平均
    median_cv_across_methods = median(cv_mean, na.rm = TRUE),  # 所有方法的 mean_cv 的中位数
    sd_cv_across_methods = sd(cv_mean, na.rm = TRUE),          # 波动情况
    
    # --- 针对 median_cv 的跨方法统计 ---
    mean_mediancv_across_methods = mean(cv_median, na.rm = TRUE),
    median_mediancv_across_methods = median(cv_median, na.rm = TRUE),
    
    # 统计一下有多少个方法参与了这个 type 的评估
    n_methods = n(),
    
    .groups = 'drop'
  ) %>%
  # 按照 mean_cv 的平均值降序排列，排在最前面的就是“大多数方法间普遍较高”的 type
  arrange(desc(mean_cv_across_methods))

print(type_summary)





res$type = factor(res$type,
                  level=c("TP","FP","TN","FN"))
res$method = factor(res$method,
                    levels =c("satuRn_sc","edgeR_sc","DTUrtle_sc","limma_sc","swish_sc","SCAPE_sc","PASTA_sc",
                              "satuRn_bulk","edgeR_bulk","DTUrtle_bulk","limma_bulk","swish_bulk",
                              "DEXSeq_bulk","DoubleExpSeq_bulk","rats_bulk","NBSplice_bulk","fisher.test_DEPA_bulk"
                    ) )
#重新排列text.cols以匹配因子水平
text.cols2 <- text.cols2[levels(res$method)]

cols <- c("TP" = "#f3af44", "FP" = "#de8786", "TN" = "#76b3ad", "FN" = "#4683b4")

index="Difference in pA usage" #Mean proportion of expressing cells
fig.name="ratio_diff"

p=ggplot(res, aes(x=method,y=round(abs(det_min),2),
                  group=method,color=type)
) +
  geom_boxplot(width=0.7,outlier.shape = 23,outlier.size = 1,outliers=F)+
  scale_color_manual(values=cols)+
  #scale_color_manual(values=tool.col)+
  stat_boxplot(geom='errorbar',width=0.15)+
  labs(x="",y=index, #% of pAs
       title = "")+
  p_theme+
  #scale_x_continuous(
  #  breaks = seq(1, 10, 1),
  #  labels = seq(1, 10, 1))+ # 设置刻度间隔
  guides(fill="none",color="none")+
  theme(#legend.position = "top",
    axis.text.x = element_text(angle = 45,hjust=1,size=7,color = text.cols2),
    #strip =FALSE, 
    #对于分面标题和文字大小的设置
    strip.text.x = element_text(size=9),
    element_rect(fill = "grey"))+
  facet_grid(vars(type),
             #scales="free_y",
             drop=TRUE
  )


#两组平均值（mean.exp/cv)
topptx(p, filename =paste0(fig.name,"/use_all.data/",fig.name,".pptx"), width = 7, height = 7)
##保存为png
print(p)
graph2png(file=paste0(fig.name,"/use_all.data/",fig.name,".png"),width=7,height=7)

##使用两组均值的平均值(mean)

topptx(p, filename =paste0(fig.name,"/use_all.data/mean.group_mean/",fig.name,"2.pptx"), width = 7, height = 7)
##保存为png
print(p)
graph2png(file=paste0(fig.name,"/use_all.data/mean.group_mean/",fig.name,"2.png"),width=7,height=7)



###p2:箱线图展示TP/FP的显著性排名-----------------------------------------------
data=subset(res,res$type %in% c("TP","FP"))

data$type = factor(data$type,
                  level=c("TP","FP","TN","FN"))
data$method = factor(data$method,
                    levels =c("satuRn_sc","edgeR_sc","DTUrtle_sc","limma_sc","swish_sc","SCAPE_sc","PASTA_sc",
                              "satuRn_bulk","edgeR_bulk","DTUrtle_bulk","limma_bulk","swish_bulk",
                              "DEXSeq_bulk","DoubleExpSeq_bulk","rats_bulk","NBSplice_bulk","fisher.test_DEPA_bulk"
                    ) )
#重新排列text.cols以匹配因子水平
text.cols2 <- text.cols2[levels(data$method)]

index="Percentile rank of adjusted P-value"

p=ggplot(data, aes(x=method,y=round(padj.rank,2),
                group=method,color=type)
) +
  # 小提琴图（透明度设置，便于观察）
  #geom_violin(width = 0.7, alpha = 0.4, scale = "width") +
  
  geom_boxplot(width=0.7,outlier.shape = 23,
               #shape=0.8,
               #color="white",
               outlier.size = 1,outliers=F)+
  scale_color_manual(values=cols)+
  #scale_color_manual(values=tool.col)+
  stat_boxplot(geom='errorbar',width=0.15)+
  labs(x="",y=index, #% of pAs
       title = "")+
  p_theme+
  #scale_x_continuous(
  #  breaks = seq(1, 10, 1),
  #  labels = seq(1, 10, 1))+ # 设置刻度间隔
  guides(fill="none",color="none")+
  theme(#legend.position = "top",
    axis.text.x = element_text(angle = 45,hjust=1,size=7,color = text.cols2),
    #strip =FALSE, 
    #对于分面标题和文字大小的设置
    strip.text.x = element_text(size=9),
    element_rect(fill = "grey"))+
  facet_grid(vars(type),
             #scales="free_x",
             drop=TRUE
  )

topptx(p, filename =paste0("FP_padj.rank.pptx"), width =7 , height =5.5 )
##保存为png
print(p)
graph2png(file=paste0("FP_padj.rank.png"),width=7,height=5.5)

##山脊图展示--------------------------------------------------------------
library(ggridges)

data$method = factor(data$method,
                     levels =rev(c("satuRn_sc","edgeR_sc","DTUrtle_sc","limma_sc","swish_sc","SCAPE_sc","PASTA_sc",
                               "satuRn_bulk","edgeR_bulk","DTUrtle_bulk","limma_bulk","swish_bulk",
                               "DEXSeq_bulk","DoubleExpSeq_bulk","rats_bulk","NBSplice_bulk","fisher.test_DEPA_bulk"
                     ) ))
#重新排列text.cols以匹配因子水平
text.cols2 <- text.cols2[levels(data$method)]

p=ggplot(data, aes(x = padj.rank, y = method, fill = type)) +
  geom_density_ridges(alpha = 0.9, scale = 1.2) +
  scale_fill_manual(values = c("TP" = "#f3af44", "FP" = "#de8786")) +
  labs(x = "Padj Rank", y = "") +
  theme_ridges()+
  p_theme+
  guides(fill=guide_legend(title = "Type")
         #color="none"
         )+
  theme(#legend.position = "top",
    axis.text.y = element_text(#angle = 45,hjust=1,
                               size=7,color = text.cols2)
                                        )

topptx(p, filename =paste0("FP_padj.rank_ridges.plot.pptx"), width =6 , height =8)
##保存为png
print(p)
graph2png(file=paste0("FP_padj.rank_ridges.plot.png"),width=6,height=8)



###p3:堆叠抓状图展示FP的平均表达细胞比例----------------------------------------
res <- bind_rows(
  lapply(names(res.lists), function(method_name) {
    method_data <- res.lists[[method_name]]
    
    # 遍历该方法下的所有数据集
    lapply(names(method_data), function(dataset_name) {
      df <- method_data[[dataset_name]]
      
      # if (!is.null(df) && is.data.frame(df)) {
      #   df %>%
      #     mutate(
      #       method = method_name,
      #       dataset = dataset_name,
      #       .before = 1
      #     )
      # } 
    }) %>% bind_rows()
  })
)


res$method <- ifelse(
  !grepl("_bulk$", res$method),  # 检查是否不以 _ 结尾
  paste0(res$method, "_sc"), # 如果不以 _ 结尾，添加 _sc
  res$method                 # 否则保持原样
)

# 查看结果
glimpse(res)
dim(res)  #500276     27



data<- res[res$mean_cv<=2,] %>%
  # 创建区间
  mutate(det_interval = cut(det_min, 
                            breaks = seq(0, 1, by = 0.1), 
                            labels = paste0(seq(0, 0.9, by = 0.1), "-", seq(0.1, 1, by = 0.1)),
                            include.lowest = TRUE)) %>%
  # 按type, method, interval分组计数
  group_by(type, method, det_interval) %>%
  summarise(count = n(), .groups = 'drop') %>%
  # 计算每组的总数
  group_by(type, method) %>%
  mutate(total = sum(count),
         proportion = count / total * 100) %>%
  # 选择需要的列
  select(type, method, det_interval, proportion) 


# 验证每个组的proportion总和是否为100
test <- data %>%
  group_by(type, method) %>%
  summarise(sum_proportion = sum(proportion), .groups = 'drop')

print(test)

#基于type=="FN"且det_interval=="0-0.1"或"0-0.2"的数据，并按proportion降序排列
#order<- data %>%
#  filter(type == "FN", det_interval == "0-0.1") %>%
#  arrange(desc(proportion))

order<- data %>%
  filter(type == "FN", det_interval %in% c("0-0.1", "0.1-0.2")) %>%
  group_by(method) %>%
  summarise(total_proportion = sum(proportion), .groups = 'drop') %>%
  arrange(desc(total_proportion))


data$method=factor(data$method,levels = c(order$method,setdiff(data$method,order$method)))
data$det_interval=factor(data$det_interval,
                         levels = rev(c("0-0.1","0.1-0.2","0.2-0.3","0.3-0.4","0.4-0.5",
                                    "0.5-0.6","0.6-0.7","0.7-0.8","0.8-0.9","0.9-1")))

cols=c("#0f86a9","#3799bf","#a7d3e3","#c4e4eb","#edf3f3",
      "#fdf3f2","#faebea","#f4d5d3","#f1b6b7","#ec9594")
cols=c("#ec9594", "#f1b6b7", "#f4d5d3", "#faebea", "#fdf3f2",
"#edf3f3", "#c4e4eb", "#a7d3e3", "#3799bf", "#0f86a9")

#重新排列text.cols以匹配因子水平
text.cols2 <- text.cols2[levels(data$method)]

p=ggplot(data=data[data$type=="FN",],
       aes(x=method, y=proportion, fill=det_interval)) +
  geom_bar(stat="identity")+p_theme+
  labs(x=NULL,y="Proportion of DEPA (%)")+
  guides(fill=guide_legend(title=NULL))+
  scale_fill_manual(values= cols)+
  #scale_fill_manual(values=rev(c("#F2AD00","#ECCBAE","#D6D6D6")))+
  #geom_text(aes(y=label_ypos, label=paste0(round(proportion,2)*100,"%")), 
  #          position = position_stack(vjust = 0.5),  # 在堆叠中间位置
  #          vjust=1, 
   #         color="white", size=3)+
  #coord_flip()+
  theme(legend.position = "right",
        axis.text.x = element_text(angle = 45,hjust=1,size = 7,colour = text.cols2),
        #strip =FALSE, 
        #对于分面标题和文字大小的设置
        strip.text.x = element_text(size=9),
        element_rect(fill = "grey"))+
  guides(fill = guide_legend(reverse=TRUE,title="Proportion of expressing cells",size=6))
  #scale_y_continuous(labels = scales::percent_format())

topptx(p, filename =paste0("low.cv_det.mean.pptx"), width =7.5, height =6)
##保存为png
print(p)
graph2png(file=paste0("low.cv_det.mean.png"),width=7.5,height=6)
