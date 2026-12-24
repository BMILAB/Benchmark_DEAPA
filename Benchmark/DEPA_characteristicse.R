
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


###1.Compare the mean expression, coefficient of variation (CV), and log2FC of DEPAs classified as TP, FP, TN, and FN for each method-----------------

#(1)Load data-----------------------------------------------------------------

#Process the original APA expression data------------------------------------------------------------
pac.data=readRDS("D:/DEAPA/data/pac_data/all_Raw_data_pacds_filtered.rds")

new.pac.data=pac.data
new.pac.data[["Human_Covid_Pbmc1"]]=pac.data[["Human_Covid_Pbmc2"]]
new.pac.data[["Human_Covid_Pbmc2"]]=pac.data[["Human_Covid_Pbmc1"]]


temp.data=readRDS("D:/DEAPA/data/DEPA_res/all_data.rds")
new.pac.data[["Arabidopsis2"]]@anno=subset(new.pac.data[["Arabidopsis2"]]@anno,
                                           new.pac.data[["Arabidopsis2"]]@anno$peak %in% temp.data[["Arabidopsis2"]][[1]]$peak)

new.pac.data[["Arabidopsis2"]]@counts=new.pac.data[["Arabidopsis2"]]@counts[new.pac.data[["Arabidopsis2"]]@anno$peak,]

saveRDS(new.pac.data,file="D:/DEAPA/data/pac_data/new_all_Raw_data_pacds_filtered.rds")
##--------------------------------------------------------------------------------------------

#APA expression matrix
pac.data=readRDS("D:/DEAPA/data/pac_data/new_all_Raw_data_pacds_filtered.rds")

#DEPA result list
temp.data=readRDS("D:/DEAPA/data/DEPA_res/all_data.rds")
depa.data=readRDS("D:/DEAPA/summary/temp/fig1/sig.depa.rds")

#onsensus DEPA set
level="L6"  
com.depa.data=readRDS("D:/DEAPA/summary/temp/fig2/simple/com.depa.lists.rds")


samples=c("Mouse_Sperm","Mouse_T_Cell","Mouse_TIP","Mouse_Stem_Cell","Mouse_GFP",
          "Human_Pbmc1","Human_Pbmc2","Human_Pbmc3","Human_Pbmc4","Human_Covid_Pbmc1","Human_Covid_Pbmc2",
          "Arabidopsis1","Arabidopsis2")
tool.lists=c("satuRn","edgeR","DTUrtle","limma","swish",
             "satuRn_bulk","edgeR_bulk","DTUrtle_bulk","limma_bulk","swish_bulk",
             "DEXSeq_bulk","DoubleExpSeq_bulk","rats_bulk","NBSplice_bulk","fisher.test_DEPA_bulk",
             "SCAPE","PASTA")

#Cell groups used for comparison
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
  Human_Covid_Pbmc2 = c("monocyte", "B_cells"),    
  Human_Covid_Pbmc1 = c("monocyte", "T_cells")     
)


data.lists=list()
res.lists=list()

for( i in 1:length(samples)){
    
   sample=samples[i]
   
   # ----------1.Process APA expression data------------------------------------------------
   pac=pac.data[[sample]]
   row.names(pac@anno)=paste0(pac@anno$chr,":",pac@anno$coord,":",pac@anno$strand)
    
   if (sample == "Mouse_GFP") {
     pac@colData$condition[pac@colData$condition %in% c("F_SHSL")] <- "F-SH/F-SL"
     
   }
    
   #Retain cells used for comparison
   barcode=subset(pac@colData$sample_id, pac@colData$condition %in% groups[[sample]])
   count=as.matrix(pac@counts[,barcode])
   
   idx1 <- which(pac@colData$condition == groups[[sample]][1])
   idx2 <- which(pac@colData$condition == groups[[sample]][2])
   
   if (length(idx1) == 0) stop(paste(groups[[sample]][1]," 不存在于分组信息中，可用组: ", 
                                     paste(unique(pac@colData$condition), collapse=", ")))
   if (length(idx2) == 0) stop(paste(groups[[sample]][2], " 不存在于分组信息中，可用组: ", 
                                     paste(unique(pac@colData$condition), collapse=", ")))
   
   m1 <- count[, idx1, drop = FALSE]
   m2 <- count[, idx2, drop = FALSE]
   
   #Record the number of cells in each of the two groups
   n1 <- ncol(m1)
   n2 <- ncol(m2)
   
   
   # ---------- 2.Calculate mean expression --------------------------------------
   mean=rowMeans(count)
   mean_g1 <- rowMeans(m1)
   mean_g2 <- rowMeans(m2)
   
   # ---------- 3.Calculate pA usage proportions--------------------------------------
   if (!is.null(pac@anno$gene)) {
     
     if (!identical(rownames(count), row.names(pac@anno))) {
       warning("表达矩阵行名与anno顺序不一致，正在进行匹配...")
       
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
     
     # Calculate the total gene expression in the two groups
     dt[, `:=`(
       gene_total_g1 = sum(total_g1),
       gene_total_g2 = sum(total_g2)
     ), by = gene_id]
   
     
     # Calculate pA usage ratios
     dt[, `:=`(
       ratio_g1 = total_g1 / gene_total_g1,
       ratio_g2 = total_g2 / gene_total_g2
     )]
     
     # Handle NA and infinite values (most commonly caused by zero total gene expression)
     dt[is.na(ratio_g1) | is.nan(ratio_g1), ratio_g1 := NA_real_]
     dt[is.na(ratio_g2) | is.nan(ratio_g2), ratio_g2 := NA_real_]
     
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
   
     
   
   # ---------- 4. Calculate detection rates--------------------------------------
   # Detection rate: proportion of cells with expression > 0
   det_g1 <- Matrix::rowSums(m1 > 0) / n1
   det_g2 <- Matrix::rowSums(m2 > 0) / n2
   
   det_diff <- abs(det_g1 - det_g2)
   
   det_max <- pmax(det_g1, det_g2)
   det_min <- pmin(det_g1, det_g2)
   
   det_mean <- (det_g1 + det_g2) / 2
   
   # ---------- 5. Calculate log2FC -------------------------------------------
   # Add a pseudocount to avoid log2(0)
   pseudo_count=1
   log2FC <- log2(mean_g1 + pseudo_count) - log2(mean_g2 + pseudo_count)
   abs_log2FC <- abs(log2FC)
   
   # ---------- 6. Calculate coefficient of variation (CV) ---------------------------
   # Calculate variance (requires at least 2 samples)
   eps <- 1e-8  
   
   if (n1 >= 2) {
     var_g1 <- matrixStats::rowVars(m1)  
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
   
   # Coefficient of variation = standard deviation / mean
   cv= rowSds(count) / mean
   
   cv_g1 <- sqrt(pmax(var_g1, 0)) / (abs(mean_g1) + eps)
   cv_g2 <- sqrt(pmax(var_g2, 0)) / (abs(mean_g2) + eps)
   mean_cv <- (cv_g1 + cv_g2) / 2
   
   # Optional: squared coefficient of variation (CV2)
   cv2=cv^2 / (1 + cv^2)
   
   cv2_g1 <- cv_g1^2 / (1 + cv_g1^2)
   cv2_g2 <- cv_g2^2 / (1 + cv_g2^2)
   
   # ---------- 7. Combine results ----------
   res <- data.frame(
     sample=sample,
     peak = rownames(count),
     group = paste0(groups[[sample]][1]," VS ",groups[[sample]][2]),
     n_g1 = n1,
     n_g2 = n2,
     # Mean expression
     mean_g1 = mean_g1,
     mean_g2 = mean_g2,
     
     # pA usage proportion
     ratio_g1 = ratio_g1,
     ratio_g2 = ratio_g2,
     ratio_diff = ratio_diff,
     log2_ratio = log2_ratio,
     
     #Detection rate
     det_diff = det_diff,
     det_max =  det_max,
     det_min =  det_min,
     det_mean =  det_mean,
     
     #Fold change
     log2FC = log2FC,
     abs_log2FC = abs_log2FC,
     
     #Coefficient of variation (CV)
     var_g1 = var_g1,       
     var_g2 = var_g2,
     sd_g1 = sqrt(pmax(var_g1, 0)), 
     sd_g2 = sqrt(pmax(var_g2, 0)),
     cv_g1 = cv_g1,
     cv_g2 = cv_g2,
     
     #CV2
     cv2_g1 = cv2_g1,
     cv2_g2 = cv2_g2,
     mean_exp = mean,                 
     mean_g1_g2=(mean_g1 + mean_g2) / 2, #Mean of the two group means
     cv=cv,                          #Coefficient of variation for the two groups
     mean_cv= (cv_g1 + cv_g2) / 2,    #mean CV of the two groups
     cv2=cv2,
     mean_cv2= mean_cv^2 / (1 + mean_cv^2)
   )
   
   #Add gene_id
   loc=match(res$peak,pac@anno$peak)
   if (any(is.na(loc))) {
     stop(paste0(sample," :PACdataset数据中存在count的行名与anno中的peak不一致"))
   }
   
   res$gene=pac@anno$gene[loc]
   
   data.lists[[sample]]=res
   
   
   for(j in 1:length(tool.lists)){
     tool=tool.lists[[j]]
     
     if(sample=="Arabidopsis2" & tool=="PASTA"){
      
       temp.res=temp.res[temp.res$peak %in% temp.data[[sample]][["PASTA"]]$peak, ] 
       
     }
     
     temp.res=res[,c("sample","group","n_g1","n_g2","peak","gene",
                     "mean_exp","mean_g1_g2","log2FC","cv","mean_cv","cv2","mean_cv2","det_diff","det_max","det_min","det_mean",
                     "ratio_g1","ratio_g2","ratio_diff","log2_ratio")]
     
     com.depa=com.depa.data[[level]][[sample]]
     depa=depa.data[["padj_0.05"]][[sample]][[tool]]
     
   # ---------8.Calculate significance ranking based on padj----------------------------- 
     temp.res <- temp.res %>%
       left_join(depa %>% select(peak, padj), by = "peak") %>%
       
       mutate(
         padj.rank = percent_rank(padj),
         
       )
     
     
  # -----------9.Classify DEPAs----------------------------------------  
   
     temp.res <- temp.res %>%
       mutate(
         truth = peak %in% com.depa$feature_id,   # Whether the DEPA is a true differential event
         pred = peak %in% depa$peak,              # Whether the DEPA is predicted to be significant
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


###plot:Show characteristics of DEPAs identified by different methods----------------------

###p1:Boxplot showing the mean expression of different DEPA categories----------------------

#Integrate results-----------------------------------------------

res <- bind_rows(
  lapply(names(res.lists), function(method_name) {
    method_data <- res.lists[[method_name]]
    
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
  !grepl("_bulk$", res$method),  
  paste0(res$method, "_sc"), 
  res$method                 
)


glimpse(res)
dim(res)  

#Calculate the mean and median values of TP-, FP-, TN-, and FN-related characteristics for each method
summary_res <- res %>%
  group_by(method, type) %>%
  summarise(
    across(
      c(mean_exp, mean_g1_g2, log2FC, cv, mean_cv),
      list(mean = ~mean(.x, na.rm = TRUE),
           median = ~median(.x, na.rm = TRUE)),
      .names = "{.col}_{.fn}" 
    ),
    
    ratio_diff_abs_mean = mean(abs(ratio_diff), na.rm = TRUE),
    ratio_diff_abs_median = median(abs(ratio_diff), na.rm = TRUE),
    n = n(),
    
    .groups = 'drop' 
  )


print(summary_res)


res$type = factor(res$type,
                  level=c("TP","FP","TN","FN"))
res$method = factor(res$method,
                    levels =c("satuRn_sc","edgeR_sc","DTUrtle_sc","limma_sc","swish_sc","SCAPE_sc","PASTA_sc",
                              "satuRn_bulk","edgeR_bulk","DTUrtle_bulk","limma_bulk","swish_bulk",
                              "DEXSeq_bulk","DoubleExpSeq_bulk","rats_bulk","NBSplice_bulk","fisher.test_DEPA_bulk"
                    ) )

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
  #  labels = seq(1, 10, 1))+ 
  guides(fill="none",color="none")+
  theme(#legend.position = "top",
    axis.text.x = element_text(angle = 45,hjust=1,size=7,color = text.cols2),
    #strip =FALSE,
    strip.text.x = element_text(size=9),
    element_rect(fill = "grey"))+
  facet_grid(vars(type),
             #scales="free_y",
             drop=TRUE
  )



topptx(p, filename =paste0(fig.name,"/use_all.data/",fig.name,".pptx"), width = 7, height = 7)

print(p)
graph2png(file=paste0(fig.name,"/use_all.data/",fig.name,".png"),width=7,height=7)


###p2:Boxplots showing the significance rankings of TP and FP DEPAs-----------------------------------------------
data=subset(res,res$type %in% c("TP","FP"))

data$type = factor(data$type,
                  level=c("TP","FP","TN","FN"))
data$method = factor(data$method,
                    levels =c("satuRn_sc","edgeR_sc","DTUrtle_sc","limma_sc","swish_sc","SCAPE_sc","PASTA_sc",
                              "satuRn_bulk","edgeR_bulk","DTUrtle_bulk","limma_bulk","swish_bulk",
                              "DEXSeq_bulk","DoubleExpSeq_bulk","rats_bulk","NBSplice_bulk","fisher.test_DEPA_bulk"
                    ) )

text.cols2 <- text.cols2[levels(data$method)]

index="Percentile rank of adjusted P-value"

p=ggplot(data, aes(x=method,y=round(padj.rank,2),
                group=method,color=type)
) +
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
  #  labels = seq(1, 10, 1))+ 
  guides(fill="none",color="none")+
  theme(#legend.position = "top",
    axis.text.x = element_text(angle = 45,hjust=1,size=7,color = text.cols2),
    #strip =FALSE, 
    strip.text.x = element_text(size=9),
    element_rect(fill = "grey"))+
  facet_grid(vars(type),
             #scales="free_x",
             drop=TRUE
  )

topptx(p, filename =paste0("FP_padj.rank.pptx"), width =7 , height =5.5 )

print(p)
graph2png(file=paste0("FP_padj.rank.png"),width=7,height=5.5)


###p3:Stacked bar plot showing the mean proportion of cells expressing FP DEPAs-------------------------------
res <- bind_rows(
  lapply(names(res.lists), function(method_name) {
    method_data <- res.lists[[method_name]]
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
  !grepl("_bulk$", res$method), 
  paste0(res$method, "_sc"), 
  res$method                 
)

glimpse(res)
dim(res) 



data<- res[res$mean_cv<=2,] %>%
  mutate(det_interval = cut(det_min, 
                            breaks = seq(0, 1, by = 0.1), 
                            labels = paste0(seq(0, 0.9, by = 0.1), "-", seq(0.1, 1, by = 0.1)),
                            include.lowest = TRUE)) %>%
  group_by(type, method, det_interval) %>%
  summarise(count = n(), .groups = 'drop') %>%
  group_by(type, method) %>%
  mutate(total = sum(count),
         proportion = count / total * 100) %>%
  select(type, method, det_interval, proportion) 


test <- data %>%
  group_by(type, method) %>%
  summarise(sum_proportion = sum(proportion), .groups = 'drop')

print(test)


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

text.cols2 <- text.cols2[levels(data$method)]

p=ggplot(data=data[data$type=="FN",],
       aes(x=method, y=proportion, fill=det_interval)) +
  geom_bar(stat="identity")+p_theme+
  labs(x=NULL,y="Proportion of DEPA (%)")+
  guides(fill=guide_legend(title=NULL))+
  scale_fill_manual(values= cols)+
  #geom_text(aes(y=label_ypos, label=paste0(round(proportion,2)*100,"%")), 
  #          position = position_stack(vjust = 0.5), 
  #          vjust=1, 
   #         color="white", size=3)+
  #coord_flip()+
  theme(legend.position = "right",
        axis.text.x = element_text(angle = 45,hjust=1,size = 7,colour = text.cols2),
        #strip =FALSE, 
        strip.text.x = element_text(size=9),
        element_rect(fill = "grey"))+
  guides(fill = guide_legend(reverse=TRUE,title="Proportion of expressing cells",size=6))
 

topptx(p, filename =paste0("low.cv_det.mean.pptx"), width =7.5, height =6)

print(p)
graph2png(file=paste0("low.cv_det.mean.png"),width=7.5,height=6)
