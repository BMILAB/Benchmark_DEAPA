###********Aim:两种DEAPA基因识别(基于DEPA vs DEAPA基因）策略的比较分析************########

###---1.DEPA方法（site-centric / 位点中心法）
#直接检测差异poly(A)位点（Differentially Expressed PolyA sites, DEPA）的方法，
#核心逻辑是：先识别每个poly(A)位点在不同条件下的表达差异，再将差异位点映射到其所属基因上

###---2.Gene-centric方法（基因中心法）
#直接检测DEAPA基因的方法，
#核心逻辑是：直接在基因水平上计算一个综合的APA状态指标，判断该基因是否发生了差异poly(A)位点使用

#参考：https://chat.deepseek.com/share/ic0d37ijiodyxukdzp

###*--------------------------------------------------------------------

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
library(dplyr)
library(tidyr)
library(patchwork)
library(ggpubr)
library(cowplot) 
library(aplot)
library(RColorBrewer)
library(pROC)
library(fmsb)
library(data.table)



###plot 参数-----------------------------------------------------------------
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


c("#c7c1dd","#064D4B","#6666CC" , "#716ab2" ,"#c8bedf",,"#663d74", "#5f3dc4","#862e9c")
c("#dadaeb","#6a52a3") c("#c41b7e","#f5badf","#fce1ef") c("#5c940d","#c0eb75") c("#2b8a3e","#8ce99a")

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


###工具分组配色-------------------------------------------------------

text.cols <- c(
  # 第一组（识别DEPA)
  "satuRn_sc" = "#f9a4a4",
  "edgeR_sc" = "#f9a4a4",
  "DTUrtle_sc" = "#f9a4a4",
  "limma_sc" = "#f9a4a4",
  "swish_sc" = "#f9a4a4",
  "satuRn_bulk" = "#b51e10",
  "edgeR_bulk" = "#b51e10",
  "DTUrtle_bulk" = "#b51e10",
  "limma_bulk" = "#b51e10",
  "swish_bulk" = "#b51e10",
  "DEXSeq_bulk" = "#b51e10",
  "DoubleExpSeq_bulk" = "#b51e10",
  "rats_bulk" = "#b51e10",
  "NBSplice_bulk" = "#b51e10",
  "fisher.test_DEPA_bulk" = "#b51e10",
  "SCAPE_sc" = "#f9a4a4",
  "PASTA_sc" = "#f9a4a4",
  
  # 第二组（检测DEAPA基因）
  "RUD_sc" = "#28aace",
  "sRUD_sc" ="#28aace",
  "RUP_sc" = "#28aace",
  "PSI_sc" = "#28aace",
  "wPSI_sc" = "#28aace",
  "LinearTD_sc" = "#28aace",
  "LABRAT_bulk" = "#08306B",
  "fisher.test_DEAPA_bulk" = "#08306B"
)

text.cols2 <- c(
  #第一组（识别DEPA)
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
  
  # 第二组（检测DEAPA基因）
  "RUD_sc" = "#f9a4a4",
  "sRUD_sc" ="#f9a4a4",
  "RUP_sc" = "#f9a4a4",
  "PSI_sc" = "#f9a4a4",
  "wPSI_sc" = "#f9a4a4",
  "LinearTD_sc" = "#f9a4a4",
  "LABRAT_bulk" = "#b51e10",
  "fisher.test_DEAPA_bulk" = "#b51e10"
)




###fig.path----------------------------------------------------------------
fig.path <- "D:/DEAPA/summary/Figure/fig3_depa_vs_deapa"
if(!dir.exists(fig.path)){
  dir.create(fig.path)
}

setwd(fig.path)

###output--------------------------------------------------------------
output <- "D:/DEAPA/summary/temp/fig3_depa_vs_deapa"
if(!dir.exists(output)){
  dir.create(output)
}

#setwd(output)


###******1.通过APA指标计算出的DEAPA与其他DEPA方法的一致性分析********-----------------------------
#DEAPA基因集合的一致性分析
#目的：量化两种方法识别出的DEAPA基因的重叠程度。

###(1)识别的DEAPA的相似性---------------------------------------------------

res.jaccard=read.csv("D:/DEAPA/summary/temp/fig3/res.jaccard.csv")
res=read.csv("D:/DEAPA/summary/temp/fig3/tool.cor_padj.csv")


index="padj"  #jaccard/padj

if(index=="jaccard"){
  
  ###计算平均jaccard指标
  data= res.jaccard %>%
    group_by(method, compare.method) %>%
    summarise(
      mean_jaccard = mean(jaccard.index,na.rm = TRUE),
      num_samples = n(),
      .groups = 'drop'
    )
  
  ##按jaccard相关性高低给工具排序
  # 层次聚类排序（按相关性高低）
  cor=data[,c(1,2,3)]
  cor=tidyr::pivot_wider(cor, 
                         names_from = compare.method, 
                         values_from = mean_jaccard)
  
  #将相关性为NA（即padj>=0.05,未统计）替换为0，即不相关
  #cor[is.na(cor)]=0
  
  cor=as.data.frame(cor)
  row.names(cor)=cor$method
  cor=cor[,-1]
  
  hc <- hclust(as.dist(1 - cor) )  # 使用欧氏距离
  order <- hc$labels[hc$order]
  
  # plot(hc,hang = -1, main = "Cluster Dendrogram")  # hang=-1让所有标签对齐
  
  
  data$method=factor(data$method,
                     levels = order)
  data$compare.method=factor(data$compare.method,
                             levels = order)
  ##热图配色
  col=rev(c("#1c3a4b","#2b5060","#3a6775","#4a7f89","#5c979c","#6eada8",
            "#88c2b2","#a4d3d3","#c8e2d6","#e8f1eb"))
  
  label= "Average Jaccard Index"
  
  data$mean_score=data$mean_jaccard
  
} else if(index=="padj"){
  
  data<- res %>% 
    filter(deapa.num >= 10, p.adj < 0.05)
  table(data$group)
  
  
  data= data %>%
    group_by(method, compare.method) %>%
    summarise(
      mean_cor = mean(cor),
      num_samples = n(),
      .groups = 'drop'
    )  
  
  ##按padj相关性高低给工具排序
  # 层次聚类排序（按相关性高低）
  cor=data[,c(1,2,3)]
  cor=tidyr::pivot_wider(cor, 
                         names_from = compare.method, 
                         values_from = mean_cor)
  #将相关性为NA（即padj>=0.05,未统计）替换为0，即不相关
  cor[is.na(cor)]=0
  
  
  cor=as.data.frame(cor)
  row.names(cor)=cor$method
  cor=cor[,-1]
  
  hc <- hclust(as.dist(1 - cor) )  # 使用欧氏距离
  order <- hc$labels[hc$order]
  
  # plot(hc,hang = -1, main = "Cluster Dendrogram")  # hang=-1让所有标签对齐
  
  
  data$method=factor(data$method,
                     levels = order)
  data$compare.method=factor(data$compare.method,
                             levels = order)
  ##热图配色
  col <- colorRampPalette(c("#2b5060","#FCF8E8","#ECB390"), alpha = TRUE)(10)
  label="Average Correlation Coefficient"
  
  data$mean_score=data$mean_cor
}



con1=c("sRUD_sc","RUD_sc","RUP_sc","PSI_sc","wPSI_sc","LABRAT_bulk","LinearTD_sc","fisher.test_DEAPA_bulk")
con2=setdiff(order,con1)

data=subset(data,data$method %in% con1 & data$compare.method %in% con2 )

#移除未使用的因子水平
data$method <- droplevels(as.factor(data$method))
data$compare.method <- droplevels(as.factor(data$compare.method))

# 此时 levels(data$method) 和 levels(data$compare.method) 已更新
# 再提取颜色
x.text.cols <- text.cols2[levels(data$method)]
y.text.cols <- text.cols2[levels(data$compare.method)]

###plot-----------------------------------------



heatmap_plot=ggplot(data, aes(x = method, y =compare.method, fill =mean_score)) + #fill =-1*log10(p.adj)
  geom_tile(color="white",
            lwd = 0.8, # 设置小格子的边框宽度
            linetype = 1) + 
  #geom_point(
  #  aes(size = num_samples,         # 方块大小与~成正比
  #      fill =mean_cor,          # 颜色仍表示相关性值
  #      shape = is_significant ), # 形状映射# 22 是实心方块的形状编码
  #  color = "#909fac",     # 边框颜色
  #  stroke = 0.8          # 边框宽度
  #) +
  ###点的大小相关设置
  #scale_size_continuous(
  #  range = c(5, 10) ,    # 最小和最大点的尺寸
  #  guide = guide_legend(         
#    override.aes = list(shape = 22))
#,guide = "none"         # 隐藏尺寸图例（若需保留则删除此行）
#) + 
# 形状映射设置（显著=实心圆，不显著=星号）
#scale_shape_manual(
#  values = c("Not significant" = 8, "Significant" = 22),
#  guide = guide_legend(title = "")
#) +
scale_fill_gradientn(
  colors =col)+  #col2(10)
  geom_text(aes(label = round(mean_score, 2)), 
            size = 2, # 设置标签文本大小
            color = "black") + # 设置标签文本颜色
  theme_minimal()+
  theme_bw()+
  labs(x=element_blank(),y=element_blank(),
       title = "",
       fill=label,
       size="Sample Number") + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1,size = 7,colour =x.text.cols),
        axis.text.y = element_text(angle = 45, hjust = 1,size = 7,colour =y.text.cols),
        panel.background = element_rect(fill =  "gray100", color = 'white'),
        panel.grid.major = element_line(color = 'white', linetype = 'dotted'),
        panel.grid.minor = element_line(color = 'green', size = 2),
        legend.title = element_text(size = 7),
        legend.position = "top",  # 图例放在顶部
        panel.grid = element_blank(),         # 去除网格线
        axis.title.y = element_blank(),        # 移除 y 轴标题
        #axis.text.y = element_blank(),         # 移除 y 轴刻度标签
        axis.ticks.y = element_blank()         # 移除 y 轴刻度线
        
  ) 

topptx(heatmap_plot, filename = paste0("sub.tool.",index,".cor3.pptx"), width =4.5, height = 6.5)

#保存为png
print(heatmap_plot)
graph2png(file=paste0("sub.tool.",index,".cor3.png") ,width=4.5,height=6.5) 


###---*******2.重叠与互补性分析*************----------------------------------------------------------
#目的：理解两种方法各自捕获了哪些“独特”的DEAPA基因，以及它们的生物学特征是否存在差异。

##(1)对基于DEPA方法的参考共识DEPA集注释其所属基因，以及在基因组上的相对位置-------------------------
samples=c("Mouse_Sperm","Mouse_T_Cell","Mouse_TIP","Mouse_Stem_Cell","Mouse_GFP",
          "Human_Pbmc1","Human_Pbmc2","Human_Pbmc3","Human_Pbmc4","Human_Covid_Pbmc1","Human_Covid_Pbmc2",
          "Arabidopsis1","Arabidopsis2")


#com.deapa.lists=readRDS(paste0("D:/DEAPA/summary/temp/fig3/simple/com.deapa.lists.rds"))
com.depa.lists=readRDS(paste0("D:/DEAPA/summary/temp/fig2/simple/com.depa.lists.rds"))
data=readRDS("D:/DEAPA/data/DEPA_res/all_data.rds")

anno.com.depa.lists=list()
for(i in 1: length(samples)){
  sample=samples[i]
  com.depa=com.depa.lists[["L6"]][[sample]]
  
  
  ref.data=data[[sample]][["satuRn"]]
  ref.data<- ref.data %>%
    #(a)统计每个基因含有的pA数
    group_by(gene_id) %>%
    mutate(
      pa.num = n(), # 统计每个基因的行数（即peak数）
      
    ) %>%
    ungroup()%>%
    #arrange(desc(pa.num))%>%
    #(b)对同一基因下的pA位点进行编号
    separate(peak, into = c("chr", "coord", "strand"), sep = ":", remove = FALSE) %>%
    mutate(
      #strand = case_when(
      #  strand == "r" ~ "-",
      #  strand == "f" ~ "+",
      #  TRUE ~ strand  # 保留其他值（如果有）
      #),
      coord = as.numeric(coord)
    )%>%
    group_by(gene_id) %>%
    mutate(
      
      pa.rank = ifelse(
        strand == "+",  # 如果是正链
        rank(coord, ties.method = "first"),  # 坐标越小编号越小
        rank(-coord, ties.method = "first")  # 负链则坐标越大编号越小
      ),
      label = paste0(gene_id, "_", pa.rank)  # 可选：创建唯一标识符
      
    ) %>%
    ungroup() %>%
    arrange(gene_id, pa.rank)
  
  
  
  #为共识DEPA添加基因以及在基因组上上位置的相对信息
  loc=match(com.depa$feature_id,ref.data$peak)
  if (any(is.na(loc))) {
    stop("存在与gene_id匹配的DEPA")
  }else if(length(loc)==0){
    warning(paste0(sample,": DEPA的数量为"))
  }
 
  com.depa$gene_id=ref.data$gene_id[loc]
  com.depa$pa.num=ref.data$pa.num[loc]
  com.depa$pa.rank=ref.data$pa.rank[loc]
  com.depa$label=ref.data$label[loc]
  
  ###判断DEAPA类型,即判断DEPA在基因组上的相对位置
  #将DEAPA分为七种类型，但忽略了基因上同时含有Proximal, Middle and Distal DEPA
  #com.depa= com.depa %>%
  #  group_by(gene_id) %>%
  #  mutate(
  #    n_ranks = n_distinct(pa.rank),
  #    DEAPA_type = case_when(
  #      # 情况1：只有1个pa.rank(n_ranks:基因上识别的DEPA数；pa.rank：pA在基因上的相对位置；pa.num:基因上所含有的pA数)
  #      n_ranks == 1 & pa.rank == pa.num ~ "Distal DEPA",
  #      n_ranks == 1 & pa.rank == 1 ~ "Proximal DEPA",
  #      n_ranks == 1 & pa.rank != 1 & pa.rank != pa.num ~ "Middle DEPA",
        # 情况2：多个pa.rank
  #      n_ranks > 1 & all(1 %in% pa.rank) & all(pa.num %in% pa.rank) ~ "Proximal and Distal DEPA",
  #      n_ranks > 1 & all(1 %in% pa.rank) & !all(pa.num %in% pa.rank) ~ "Proximal and Middle DEPA",
  #      n_ranks > 1 & !all(1 %in% pa.rank) & all(pa.num %in% pa.rank) ~ "Middle and Distal DEPA",
  #      n_ranks > 1 & !all(1 %in% pa.rank) & !all(pa.num %in% pa.rank) ~ "Middle DEPA (multiple)",
  #      TRUE ~ "Other"
  #    )
  #  ) %>%
  #  select(-n_ranks) %>%
  #  ungroup()
  
  com.depa = com.depa %>%
    group_by(gene_id) %>%
    mutate(
      n_ranks = n_distinct(pa.rank),
      # 判断是否存在各类型
      has_proximal = any(pa.rank == 1),
      has_distal = any(pa.rank == pa.num),
      has_middle = any(pa.rank != 1 & pa.rank != pa.num),
      
      DEAPA_type = case_when(
        # 情况1：只有1个pa.rank((n_ranks:基因上识别的DEPA数；pa.rank：pA在基因上的相对位置；pa.num:基因上所含有的pA数))
        n_ranks == 1 & pa.rank == pa.num ~ "Distal DEPA",
        n_ranks == 1 & pa.rank == 1 ~ "Proximal DEPA",
        n_ranks == 1 & pa.rank != 1 & pa.rank != pa.num ~ "Middle DEPA",
        
        # 情况2：多个pa.rank
        # 优先判断是否三种类型同时存在
        n_ranks > 1 & has_proximal & has_middle & has_distal ~ "Proximal, Middle and Distal DEPA",
        
        # 两种类型组合
        n_ranks > 1 & has_proximal & has_distal & !has_middle ~ "Proximal and Distal DEPA",
        n_ranks > 1 & has_proximal & has_middle & !has_distal ~ "Proximal and Middle DEPA",
        n_ranks > 1 & has_middle & has_distal & !has_proximal ~ "Middle and Distal DEPA",
        
        # 只有Middle类型（多个）
        n_ranks > 1 & has_middle & !has_proximal & !has_distal ~ "Middle DEPA (multiple)",
        
        TRUE ~ "Other"
      )
    ) %>%
    select(-n_ranks, -has_proximal, -has_distal, -has_middle) %>%
    ungroup()
  
  
  anno.com.depa.lists[[sample]]=com.depa
  message(paste0(sample,": ",i,"/",length(samples)))
}

saveRDS(anno.com.depa.lists,file=paste0(output,"/anno.com.depa.lists.rds"))


###----(2)统计每个样本+方法中，每个样本+方法的重叠/非重叠共识DEAPA及类型分布---------------------------
#统计每个样本+方法中，DEAPA基因与检测基因的重叠和非重叠情况，并分别统计重叠和非重叠部分中DEAPA类型的数目与比例
samples=names(anno.com.depa.lists)
sub.tools=c("sRUD","RUD","RUP","PSI","wPSI","LABRAT_bulk","LinearTD","fisher.test_DEAPA_bulk")

#提取目标方法的DEAPA结果
data=readRDS("D:/DEAPA/summary/temp/fig3/deapa_res.rds")
data <- data[["padj_0.05"]]

data<- purrr::map(samples, function(sample) {
  data[[sample]][sub.tools]
})
names(data) <- samples


# 参考共识DEAPA基因中定义的八种目标类型
target_types <- c(
  "Distal DEPA",
  "Middle and Distal DEPA",
  "Middle DEPA",
  "Middle DEPA (multiple)",
  "Proximal and Distal DEPA",
  "Proximal and Middle DEPA",
  "Proximal DEPA"
 ,"Proximal, Middle and Distal DEPA"
)




res <- purrr::map_df(samples, function(sample) {
  
  # 该样本的共识DEAPA基因（带类型）
  consensus_genes <- anno.com.depa.lists[[sample]]
  
  # 去重并添加总数
  #consensus_genes$total.genes_count=length(unique(consensus_genes$gene_id))
  #consensus_genes=unique(consensus_genes[,c("gene_id","DEAPA_type","total.genes_count")])
  
  consensus_genes <- consensus_genes %>%
    distinct(gene_id, DEAPA_type) %>%
    mutate(total.genes_count = n())
  
  
  if (is.null(consensus_genes) || length(consensus_genes) == 0) {
    return(NULL)
  }
  
  # 获取该样本共识中实际存在的DEAPA类型
  actual_types <- unique(consensus_genes$DEAPA_type)
  
  # 遍历该样本下的所有方法
  purrr::map_df(names(data[[sample]]), function(tool) {
    
    method_genes <- data[[sample]][[tool]]  # 该方法检测到的基因
    
    # ---- 1.1 计算重叠和非重叠 ----
    overlap_genes <- intersect(method_genes$gene_id, unique(consensus_genes$gene_id))
    non_overlap_genes <- setdiff(unique(consensus_genes$gene_id), method_genes$gene_id)
    
    # ---- 1.2 获取重叠基因的类型 ----
    overlap_type_df <- consensus_genes %>%
      filter(gene_id %in% overlap_genes) %>%
      group_by(DEAPA_type) %>%
      summarise(count = n(), .groups = "drop") %>%
      # 补齐缺失的类型（在目标类型中但未出现则记为0）
      #complete(DEAPA_type = target_types, fill = list(count = 0)) %>%
      tidyr::complete(DEAPA_type = actual_types, fill = list(count = 0)) %>%
      mutate(
        category = "overlap",
        tool = tool,
        sample = sample,
        genes_count = length(overlap_genes),
        total.genes_count = unique(consensus_genes$total.genes_count)
      )
   
  
    
    # ---- 1.3 获取非重叠基因的类型 ----
    
    non_overlap_type_df <- consensus_genes %>%
      filter(gene_id %in% non_overlap_genes) %>%
      group_by(DEAPA_type) %>%
      summarise(count = n(), .groups = "drop") %>%
      # 补齐缺失的类型（在目标类型中但未出现则记为0）
      #complete(DEAPA_type = target_types, fill = list(count = 0)) %>%
      tidyr::complete(DEAPA_type = actual_types, fill = list(count = 0)) %>%
      mutate(
        category = "non_overlap",
        tool = tool,
        sample = sample,
        genes_count = length(non_overlap_genes),
        total.genes_count = unique(consensus_genes$total.genes_count)  
      ) %>%
      ungroup()
    
    # ---- 1.4 合并重叠和非重叠结果 ----
    bind_rows(overlap_type_df, non_overlap_type_df) %>%
      mutate(
        proportion = ifelse(genes_count > 0, count / genes_count * 100, 0),
        total.genes_proportion = ifelse(total.genes_count > 0, count / total.genes_count * 100, 0)
      ) %>%
      select(sample, tool, category, DEAPA_type, count, genes_count, total.genes_count,proportion,total.genes_proportion)
  })
})

##修改方法名称，以区分其为单细胞还是bulk工具
res$tool <- ifelse(
  !grepl("_bulk$", res$tool),  # 检查是否不以 _ 结尾
  paste0(res$tool, "_sc"), # 如果不以 _ 结尾，添加 _sc
  res$tool                 # 否则保持原样
)




# ============================================================
#-- （3）. 汇总统计表（按样本分组，计算不同样本中不同方法在不同DEAPA类型中的召回率）-------------------------------------
# ============================================================
###(a)计算不同样本中不同方法识别的不同类型的重叠共识DEAPA基因比例
#count列：在共识DEAPA基因中，识别或未识别的不同DEAPA类型的数量/type_count:该样本中，共识DEAPA基因集中不同DEAPA类型数量/
#type_pro:该样本中，某方法识别的共识DEAPA基因中不同DEAPA类型的比例
res <- res %>%
  group_by(sample, tool, DEAPA_type) %>%
  mutate(
    type_count = sum(count, na.rm = TRUE),
    type_proportion = count / type_count * 100
  ) %>%
  ungroup()%>%
  arrange(sample, tool,category,desc(type_proportion))

write.csv(res,file=paste0(output,"/deapa.gene_type_res.csv"),row.names = FALSE)

#(b) 按样本+方法+类别（重叠/非重叠）汇总总数
summary_total <- res %>%
  group_by(sample, tool, category) %>%
  summarise(
    total_genes = first(genes_count),
    .groups = "drop"
  ) %>%
  distinct()

print("=== 各样本+方法的重叠/非重叠基因总数 ===")
print(summary_total)

#(c) 按样本+方法+类别+类型详细统计
print("=== 各样本+方法的重叠/非重叠基因DEAPA类型分布 ===")
print(res)


# 遍历所有样本，统计不同DEAPA_type的数量
temp <- purrr::map_df(names(anno.com.depa.lists), function(sample) {
  anno.com.depa.lists[[sample]] %>%
    # 先按 gene_id 和 DEAPA_type 去重
    distinct(gene_id, DEAPA_type) %>%
    # 再按 DEAPA_type 分组统计
    group_by(DEAPA_type) %>%
    summarise(
      count = n(),
      .groups = "drop"
    ) %>%
    mutate(sample = sample, .before = 1)
})


# 定义七种类型
target_types <- c(
  "Distal DEPA",
  "Middle and Distal DEPA",
  "Middle DEPA",
  "Middle DEPA (multiple)",
  "Proximal and Distal DEPA",
  "Proximal and Middle DEPA",
  "Proximal DEPA"
  ,"Proximal, Middle and Distal DEPA"
)

# 筛选与目标类型完全一致的样本
# 筛选完全包含所有七种类型的样本
samples_with_all_types <- res %>%
  filter(DEAPA_type %in% target_types) %>%
  group_by(sample) %>%
  summarise(n_types = n_distinct(DEAPA_type), .groups = "drop") %>%
  filter(n_types == length(target_types)) %>%
  pull(sample)

# 查看筛选出的样本
print(samples_with_all_types)

# 如果只想保留这些样本的数据
sub.res <- res %>%
  filter(sample %in% samples_with_all_types)

sub.res=subset(sub.res,sub.res$category=="overlap")

###--plot1：分组柱状图，展示平均值和误差线-----------------------------------------------------------
##展示每种方法识别的与共识DEAPA基因一致的基因中DEAPA的类型

data=subset(res,res$category=="overlap")

#计算每种DEAPA_type被多少种方法识别
temp<- data %>%
  # 只保留重叠部分（或同时保留重叠和非重叠）
  filter(category == "overlap") %>%
  group_by(DEAPA_type) %>%
  summarise(
    # 被识别的方法数（type_proportion > 0）
    method_count = sum(type_proportion > 0, na.rm = TRUE),
    # 总方法数
    total_methods = n_distinct(tool),
    # 识别频率
    recognition_rate = method_count / total_methods * 100,
    # 平均比例
    avg_proportion = mean(type_proportion[type_proportion >= 0], na.rm = TRUE),
    # 中位数比例
    median_proportion = median(type_proportion[type_proportion >= 0], na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(desc(avg_proportion))

data$DEAPA_type=factor(data$DEAPA_type,
                       levels = temp$DEAPA_type)

##统计每种方法对不同类型的DEAPA的识别情况
# 按 tool 和 DEAPA_type 分组统计
stats_summary <- data %>%
  group_by(tool, DEAPA_type) %>%
  summarise(
    # 样本量
    n = n(),
    # 平均值
    mean = mean(type_proportion, na.rm = TRUE),
    # 中位数
    median = median(type_proportion, na.rm = TRUE),
    # 标准差
    sd = sd(type_proportion, na.rm = TRUE),
    # 方差
    var = var(type_proportion, na.rm = TRUE),
    # 标准误 (SEM)
    se = sd / sqrt(n),
    # 95% 置信区间
   # ci_lower = mean - 1.96 * se,
   # ci_upper = mean + 1.96 * se,
    # 最小值
    min = min(type_proportion, na.rm = TRUE),
    # 最大值
    max = max(type_proportion, na.rm = TRUE),
    # 四分位数
    #q25 = quantile(type_proportion, 0.25, na.rm = TRUE),
    #q75 = quantile(type_proportion, 0.75, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  # 按工具和平均值排序
  arrange(tool, desc(mean))


##根据平均比例对工具进行排序
tool.order<- data %>%
  group_by(tool) %>%
  summarise(
    # 样本量
    n = n(),
    # 平均值
    mean = mean(type_proportion, na.rm = TRUE),
    # 中位数
    median = median(type_proportion, na.rm = TRUE),
    # 标准差
    sd = sd(type_proportion, na.rm = TRUE),
    # 方差
    var = var(type_proportion, na.rm = TRUE),
    # 标准误 (SEM)
    se = sd / sqrt(n),
    # 95% 置信区间
    # ci_lower = mean - 1.96 * se,
    # ci_upper = mean + 1.96 * se,
    # 最小值
    min = min(type_proportion, na.rm = TRUE),
    # 最大值
    max = max(type_proportion, na.rm = TRUE),
    # 四分位数
    #q25 = quantile(type_proportion, 0.25, na.rm = TRUE),
    #q75 = quantile(type_proportion, 0.75, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  # 按工具和平均值排序
  arrange(desc(mean))

data$tool=factor(data$tool,
                 level=tool.order$tool)


#重新排列text.cols以匹配因子水平
text.cols2 <- text.cols2[levels(data$tool)]
cols=c("#255dba","#7da1de","#2f9de3","#a8d8fb","#00666d","#1793b1","#90d7bc","#f0f9e8")  #e4ec81/#fcf9de
cols2=c("#176997","#1b75cb","#2f9de3","#58bcea","#7ed5db","#a6d9f7","#daebdf")

y.lab="Recall"

p=ggplot(data, aes(x = tool, y = type_proportion/100, fill = DEAPA_type)) +
  geom_bar(
    stat = "summary", 
    fun = "mean",      # 计算每组均值
    position = position_dodge(width = 0.8),  # 分组并列显示
    width = 0.7,       # 柱状图宽度
    color = "grey",        # 边框颜色
    linewidth = 0.3,         # 边框线条粗细（geom_bar用linewidth）
    alpha = 0.9        # 透明度（可选）
  ) +
  # 添加误差条（标准差）
  stat_summary(
    geom = "errorbar",
    fun.data = mean_se,  # 计算均值±标准误
    position = position_dodge(width = 0.8),
    width = 0.2,         # 误差条宽度
    color = "black"
  ) +
  # 颜色和标签设置
  scale_fill_manual(values = cols) +  # 自定义填充颜色
  labs(
    x = "", 
    y = y.lab, 
    title = "" ,
    fill = "DEAPA gene type"  # 直接修改fill图例的标题
  ) +
  p_theme +  # 使用自定义主题
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1,colour = text.cols2),  # X轴标签倾斜
    legend.position = "top" , # 图例位置（可选）
    legend.text = element_text(size = 6),
    legend.title = element_text(size = 7)
  )+
  # 调整图例的排列方式（每行显示数量）
  guides(
    fill = guide_legend(
      nrow = 2,               # 一行显示
      byrow = TRUE,           # 从左到右填充
      reverse = FALSE         # 不反转顺序
    )
  )

topptx(p, filename = paste0("overlap.rate_deapa.type/8_DEAPA.types/group.by_sample/overlap.rate_deapa.type2.pptx"), 
       width = 7.5, height = 7)

#保存为png
print(p)
graph2png(file=paste0("overlap.rate_deapa.type/8_DEAPA.types/group.by_sample/overlap.rate_deapa.type2.png") ,
          width=7.5,height=7) 



##plot2：热图展示-------------------------------------------------------
col=c("#f0f9e8","#daf1d6","#c5e8c5","#addfbe","#94d6c1","#7bccc4",
      "#64bbc7","#4eacc9","#3796c4","#1f7fb8","#0868ac")

col2=c("#f0f9e8","#daf1d6","#c5e8c5","#addfbe","#94d6c1","#7bccc4",
      "#64bbc7","#4eacc9","#3796c4","#1f7fb8","#0868ac","#255dba")

col3=c("#3799bf","#0f86a9","#a7d3e3","#c4e4eb","#edf3f3",
      "#fdf3f2","#faebea","#f4d5d3","#f1b6b7","#ec9594")
stats_summary$tool=factor(stats_summary$tool,
                 level=tool.order$tool)

#重新排列text.cols以匹配因子水平
text.cols2 <- text.cols2[levels(stats_summary$tool)]


heatmap_plot=ggplot(stats_summary, aes(x = tool, y =DEAPA_type, fill =round(mean/100,2))) + #fill =-1*log10(p.adj)
  geom_tile(color="white",
            lwd = 0.8, # 设置小格子的边框宽度
            linetype = 1) + 
  #geom_point(
  #  aes(size = num_samples,         # 方块大小与~成正比
  #      fill =mean_cor,          # 颜色仍表示相关性值
  #      shape = is_significant ), # 形状映射# 22 是实心方块的形状编码
  #  color = "#909fac",     # 边框颜色
  #  stroke = 0.8          # 边框宽度
  #) +
  ###点的大小相关设置
  #scale_size_continuous(
  #  range = c(5, 10) ,    # 最小和最大点的尺寸
  #  guide = guide_legend(         
#    override.aes = list(shape = 22))
#,guide = "none"         # 隐藏尺寸图例（若需保留则删除此行）
#) + 
# 形状映射设置（显著=实心圆，不显著=星号）
#scale_shape_manual(
#  values = c("Not significant" = 8, "Significant" = 22),
#  guide = guide_legend(title = "")
#) +
scale_fill_gradientn(
  colors =col)+  #col2(10)
  geom_text(aes(label = round(mean/100,2)), 
            size = 2.5, # 设置标签文本大小
            color = "black") + # 设置标签文本颜色
  theme_minimal()+
  theme_bw()+
  labs(x=element_blank(),y=element_blank(),
       title = "",
       fill=y.lab,
       size="") + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1,size = 7,colour =text.cols2),
        axis.text.y = element_text(angle = 45, hjust = 1,size = 7),
        panel.background = element_rect(fill =  "gray100", color = 'white'),
        panel.grid.major = element_line(color = 'white', linetype = 'dotted'),
        panel.grid.minor = element_line(color = 'green', size = 2),
        legend.position = "right" , # 图例位置（可选）
        legend.title = element_text(size = 7),  
        panel.grid = element_blank(),         # 去除网格线
        axis.title.y = element_blank(),        # 移除 y 轴标题
        #axis.text.y = element_blank(),         # 移除 y 轴刻度标签
        axis.ticks.y = element_blank()         # 移除 y 轴刻度线
        
  ) 

topptx(heatmap_plot, filename = paste0("overlap.rate_deapa.type/8_DEAPA.types/group.by_sample/overlap.rate_deapa.type(heatmap).pptx"),
       width =6.5 , height = 5.5)

#保存为png
print(heatmap_plot)
graph2png(file=paste0("overlap.rate_deapa.type/8_DEAPA.types/group.by_sample/overlap.rate_deapa.type(heatmap).png") ,
          width=6.5,height=5.5) 

# ============================================================
#-- （4）. 汇总统计表（将所有样本汇总，计算不同方法在不同DEAPA类型中的召回率）-------------------------------------
# ============================================================

#count列：在共识DEAPA基因中，识别或未识别的不同DEAPA类型的数量/type_count:该样本中，共识DEAPA基因集中不同DEAPA类型数量/
#type_pro:该样本中，某方法识别的共识DEAPA基因中不同DEAPA类型的比例
res=read.csv(paste0(output,"/deapa.gene_type_res.csv"))
head(res)

all.res<- res %>%
  group_by( tool, DEAPA_type) %>%
  mutate(
    all_type_count = sum(count, na.rm = TRUE) #所有样本中，不同DEAPA类型的数量
    #type_proportion = count / type_count * 100
  
  ) %>%
  ungroup()%>%
  group_by( tool, DEAPA_type,category) %>%
  mutate(
    category_type_count = sum(count, na.rm = TRUE) ,#所有样本中，不同方法识别和未识别的DEAPA类型的数量
    all_type_proportion = category_type_count / all_type_count * 100 #所有样本中，不同方法识别和未识别的DEAPA类型的比例
    
  ) %>%
  ungroup()%>%
  arrange(tool,category,desc(all_type_proportion))

all.res=unique(all.res[,c("tool","DEAPA_type","category","category_type_count","all_type_count","all_type_proportion")])

###plot1:分组柱状图展示-----------------------------------------------------------
data=subset(all.res,all.res$category=="overlap")

#根据被多数方法识别的比例对DEAPA类型进行排序
temp<- data %>%
  # 只保留重叠部分（或同时保留重叠和非重叠）
  filter(category == "overlap") %>%
  group_by(DEAPA_type) %>%
  summarise(
    # 被识别的方法数（type_proportion > 0）
    method_count = sum(all_type_proportion > 0, na.rm = TRUE),
    # 总方法数
    total_methods = n_distinct(tool),
    # 识别频率
    recognition_rate = method_count / total_methods * 100,
    # 平均比例
    avg_proportion = mean(all_type_proportion[all_type_proportion >= 0], na.rm = TRUE),
    # 中位数比例
    median_proportion = median(all_type_proportion[all_type_proportion >= 0], na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(desc(avg_proportion))

data$DEAPA_type=factor(data$DEAPA_type,
                       levels = temp$DEAPA_type)


##根据平均比例对工具进行排序
tool.order<- data %>%
  group_by(tool) %>%
  summarise(
    # 样本量
    n = n(),
    # 平均值
    mean = mean(all_type_proportion, na.rm = TRUE),
    # 中位数
    median = median(all_type_proportion, na.rm = TRUE),
   
    # 最小值
    min = min(all_type_proportion, na.rm = TRUE),
    # 最大值
    max = max(all_type_proportion, na.rm = TRUE),
    # 四分位数
    #q25 = quantile(type_proportion, 0.25, na.rm = TRUE),
    #q75 = quantile(type_proportion, 0.75, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  # 按工具和平均值排序
  arrange(desc(mean))

data$tool=factor(data$tool,
                 level=tool.order$tool)


#重新排列text.cols以匹配因子水平
text.cols2 <- text.cols2[levels(data$tool)]
cols=c("#255dba","#7da1de","#2f9de3","#a8d8fb","#00666d","#1793b1","#90d7bc","#f0f9e8")  #e4ec81/#fcf9de
cols2=c("#176997","#1b75cb","#2f9de3","#58bcea","#7ed5db","#a6d9f7","#daebdf")

y.lab="Recall"

p=ggplot(data, aes(x = tool, y = all_type_proportion/100, fill = DEAPA_type)) +
  geom_bar(
    stat = "summary", 
    fun = "mean",      # 计算每组均值
    position = position_dodge(width = 0.8),  # 分组并列显示
    width = 0.7,       # 柱状图宽度
    color = "grey",        # 边框颜色
    linewidth = 0.3,         # 边框线条粗细（geom_bar用linewidth）
    alpha = 0.9        # 透明度（可选）
  ) +
  # 添加误差条（标准差）
 # stat_summary(
 #   geom = "errorbar",
 #   fun.data = mean_se,  # 计算均值±标准误
 #   position = position_dodge(width = 0.8),
 #   width = 0.2,         # 误差条宽度
 #   color = "black"
 # ) +
  # 颜色和标签设置
  scale_fill_manual(values = cols) +  # 自定义填充颜色
  labs(
    x = "", 
    y = y.lab, 
    title = "" ,
    fill = "DEAPA gene type"  # 直接修改fill图例的标题
  ) +
  p_theme +  # 使用自定义主题
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1,colour = text.cols2),  # X轴标签倾斜
    legend.position = "top" , # 图例位置（可选）
    legend.text = element_text(size = 6),
    legend.title = element_text(size = 7)
  )+
  # 调整图例的排列方式（每行显示数量）
  guides(
    fill = guide_legend(
      nrow = 2,               # 一行显示
      byrow = TRUE,           # 从左到右填充
      reverse = FALSE         # 不反转顺序
    )
  )

topptx(p, filename = paste0("overlap.rate_deapa.type/8_DEAPA.types/overlap.rate_deapa.type.pptx"), width = 7.5, height = 7)

#保存为png
print(p)
graph2png(file=paste0("overlap.rate_deapa.type/8_DEAPA.types/overlap.rate_deapa.type.png") ,width=7.5,height=7) 


##plot2：热图展示-------------------------------------------------------
col=c("#f0f9e8","#daf1d6","#c5e8c5","#addfbe","#94d6c1","#7bccc4",
      "#64bbc7","#4eacc9","#3796c4","#1f7fb8","#0868ac")

col2=c("#f0f9e8","#daf1d6","#c5e8c5","#addfbe","#94d6c1","#7bccc4",
       "#64bbc7","#4eacc9","#3796c4","#1f7fb8","#0868ac","#255dba")

col3=c("#3799bf","#0f86a9","#a7d3e3","#c4e4eb","#edf3f3",
       "#fdf3f2","#faebea","#f4d5d3","#f1b6b7","#ec9594")




heatmap_plot=ggplot(data, aes(x = tool, y =DEAPA_type, fill =round(all_type_proportion/100,2))) + #fill =-1*log10(p.adj)
  geom_tile(color="white",
            lwd = 0.8, # 设置小格子的边框宽度
            linetype = 1) + 
  #geom_point(
  #  aes(size = num_samples,         # 方块大小与~成正比
  #      fill =mean_cor,          # 颜色仍表示相关性值
  #      shape = is_significant ), # 形状映射# 22 是实心方块的形状编码
  #  color = "#909fac",     # 边框颜色
  #  stroke = 0.8          # 边框宽度
  #) +
  ###点的大小相关设置
  #scale_size_continuous(
  #  range = c(5, 10) ,    # 最小和最大点的尺寸
  #  guide = guide_legend(         
#    override.aes = list(shape = 22))
#,guide = "none"         # 隐藏尺寸图例（若需保留则删除此行）
#) + 
# 形状映射设置（显著=实心圆，不显著=星号）
#scale_shape_manual(
#  values = c("Not significant" = 8, "Significant" = 22),
#  guide = guide_legend(title = "")
#) +
scale_fill_gradientn(
  colors =col)+  #col2(10)
  geom_text(aes(label = round(all_type_proportion/100,2)), 
            size = 2.5, # 设置标签文本大小
            color = "black") + # 设置标签文本颜色
  theme_minimal()+
  theme_bw()+
  labs(x=element_blank(),y=element_blank(),
       title = "",
       fill=y.lab,
       size="") + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1,size = 7,colour =text.cols2),
        axis.text.y = element_text(angle = 45, hjust = 1,size = 7),
        panel.background = element_rect(fill =  "gray100", color = 'white'),
        panel.grid.major = element_line(color = 'white', linetype = 'dotted'),
        panel.grid.minor = element_line(color = 'green', size = 2),
        legend.position = "right" , # 图例位置（可选）
        legend.title = element_text(size = 7),  
        panel.grid = element_blank(),         # 去除网格线
        axis.title.y = element_blank(),        # 移除 y 轴标题
        #axis.text.y = element_blank(),         # 移除 y 轴刻度标签
        axis.ticks.y = element_blank()         # 移除 y 轴刻度线
        
  ) 

topptx(heatmap_plot, filename = paste0("overlap.rate_deapa.type/8_DEAPA.types/overlap.rate_deapa.type(heatmap).pptx"),
       width =6.5 , height = 5.5)

#保存为png
print(heatmap_plot)
graph2png(file=paste0("overlap.rate_deapa.type/8_DEAPA.types/overlap.rate_deapa.type(heatmap).png") ,
          width=6.5,height=5.5)


####---********* 3.分析DEAPA方法识别的基于与DEPA识别的基因特征**********--------------------------------

#分析“单一DEPA位点的信号强度”（解释为什么Gene-centric漏掉）
#针对仅被DEPA识别、但被Gene-centric漏掉的基因（如“仅Middle DEPA”），计算其远端/近端使用率的变化值。
#你会发现这些基因的总远端使用率（PDUI）变化微乎其微，因为中间位点的变化被“平均化”了。
#可视化策略：画一个散点图，X轴为“最大单一位点使用率变化”，Y轴为“全局PDUI变化”，按分组着色。

#参考：https://chat.deepseek.com/share/llqeqaeydjwxx8994v

###--（1）统计基于DEAPA方法识别的基因与基于DEPA识别的基因的特征（如两组条件下RUD/RUP的变化，以及使用率变化最大的位点）等----

##加载数据----
samples=c("Mouse_Sperm","Mouse_T_Cell","Mouse_TIP","Mouse_Stem_Cell","Mouse_GFP",
          "Human_Pbmc1","Human_Pbmc2","Human_Pbmc3","Human_Pbmc4","Human_Covid_Pbmc1","Human_Covid_Pbmc2",
          "Arabidopsis1","Arabidopsis2")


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

#(a)PAC表达矩阵
pac.data=readRDS("D:/DEAPA/data/pac_data/new_all_Raw_data_pacds_filtered.rds")


#(b)参考共识DEPA集
#使用共识水平位L6的共识基因集
level="L6"  
anno.com.depa.lists=readRDS("D:/DEAPA/summary/temp/fig3_depa_vs_deapa/anno.com.depa.lists.rds")

#(c)提取目标方法的DEAPA结果
samples=names(anno.com.depa.lists)
sub.tools=c("sRUD","RUD","RUP","PSI","wPSI","LABRAT_bulk","LinearTD","fisher.test_DEAPA_bulk")

data=readRDS("D:/DEAPA/summary/temp/fig3/deapa_res.rds")
data <- data[["padj_0.05"]]

data<- purrr::map(samples, function(sample) {
  data[[sample]][sub.tools]
})
names(data) <- samples

##(d)APA指标矩阵

apa.index=readRDS("D:/DEAPA/data/pac_data/apa.index.lists.rds")

res.lists=list()

for( i in 1:length(samples)){
  
  sample=samples[i]
  
  # ----------(1.处理APA表达数据------------------------------------------------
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
  
  # ---------- (2. 计算平均表达量 --------------------------------------
  mean=rowMeans(count)
  mean_g1 <- rowMeans(m1)
  mean_g2 <- rowMeans(m2)
  
  # ---------- (3.计算转录本使用比例--------------------------------------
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
      sample=sample,
      feature_id=row.names(count),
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
    #ratio_g1 <- dt$ratio_g1
    #ratio_g2 <- dt$ratio_g2
    dt$ratio_diff <- dt$ratio_g1 - dt$ratio_g2
    
    dt$log2_ratio <- log2(dt$ratio_g1 + 0.01) - log2(dt$ratio_g2 + 0.01)
    
  } else {
    stop("pac@anno 中未找到 gene 列，跳过转录本使用比例计算")
    # psi_g1 <- psi_g2 <- psi_diff <- abs_psi_diff <- log2_psi_ratio <- rep(NA, nrow(count))
    # total_g1 <- total_g2 <- rep(NA, nrow(count))
  }
  
  # ---------- (4. 计算log2FC -------------------------------------------
  # 添加伪计数避免 log2(0)
  pseudo_count=1
  dt$log2FC <- log2(mean_g1 + pseudo_count) - log2(mean_g2 + pseudo_count)
  #abs_log2FC <- abs(log2FC)
  
  
  #------------(5.计算RUD/RUP/WPSI/PSI的均值差值和合并标准差-------------------------------
  # 5.1 获取当前样本的APA指标列表
  apa_metrics <- apa.index[[sample]]
  
  # 5.2 检查是否有APA指标数据
  if (!is.null(apa_metrics) && length(apa_metrics) > 0) {
    
    # 5.3 获取两组条件的细胞barcode
    barcode_g1 <- pac@colData$sample_id[pac@colData$condition == groups[[sample]][1]]
    barcode_g2 <- pac@colData$sample_id[pac@colData$condition == groups[[sample]][2]]
    
    # 5.4 遍历每个APA指标（RUD, RUP, PSI, wPSI, sRUD等）
    for (metric_name in names(apa_metrics)) {
      
      # 提取该指标的矩阵
      mat <- apa_metrics[[metric_name]]
      
      # 检查矩阵是否为空
      if (is.null(mat) || nrow(mat) == 0) {
        warning(paste("样本", sample, "的指标", metric_name, "为空，跳过"))
        next
      }
      
      # 检查barcode_g1是否都在矩阵列名中
      missing_g1 <- setdiff(barcode_g1, colnames(mat))
      if (length(missing_g1) > 0) {
        stop(paste("样本", sample, "的指标", metric_name, 
                      "中缺少以下组1的barcode:", 
                      paste(head(missing_g1, 5), collapse = ", "),
                      ifelse(length(missing_g1) > 5, paste("... 共", length(missing_g1), "个"), "")))
      }
      
      # 检查barcode_g2是否都在矩阵列名中
      missing_g2 <- setdiff(barcode_g2, colnames(mat))
      if (length(missing_g2) > 0) {
        stop(paste("样本", sample, "的指标", metric_name, 
                      "中缺少以下组2的barcode:", 
                      paste(head(missing_g2, 5), collapse = ", "),
                      ifelse(length(missing_g2) > 5, paste("... 共", length(missing_g2), "个"), "")))
      }
      
     
      #（5.1 ========== 计算均值（均值差值） ==========
      # 计算两组均值（按行，即每个位点）
      #如果矩阵是dgCMatrix等稀疏矩阵，需要先转换为矩阵
      mat_g1 <- as.matrix(mat[, barcode_g1, drop = FALSE])
      mat_g2 <- as.matrix(mat[, barcode_g2, drop = FALSE])
      
      mean_g1 <- rowMeans(mat_g1, na.rm = TRUE)
      mean_g2 <- rowMeans(mat_g2, na.rm = TRUE)
      
      # 计算均值差值 = 组1 - 组2
      delta <- mean_g1 - mean_g2
      
      # ========== (5.2计算中位数差值（新增） ==========
      # 使用 matrixStats::rowMedians 快速计算每行的中位数
      # 注意：rowMedians 要求输入为矩阵，且没有 na.rm 参数，需要先处理 NA
      # 如果矩阵中有 NA，可以用 rowQuantiles 替代
      
      # 方法1：使用 rowMedians（最快，推荐）
      if (anyNA(mat_g1) || anyNA(mat_g2)) {
        # 如果存在 NA，使用 rowQuantiles 并设置 na.rm = TRUE
        median_g1 <- matrixStats::rowQuantiles(mat_g1, probs = 0.5, na.rm = TRUE, drop = FALSE)
        median_g2 <- matrixStats::rowQuantiles(mat_g2, probs = 0.5, na.rm = TRUE, drop = FALSE)
        # rowQuantiles 返回矩阵，提取为向量
        median_g1 <- as.numeric(median_g1)
        median_g2 <- as.numeric(median_g2)
      } else {
        # 无 NA 时直接用 rowMedians
        median_g1 <- rowMedians(mat_g1)
        median_g2 <- rowMedians(mat_g2)
      }
      
      delta_median <- median_g1 - median_g2
      
      
      # ========== (5.3计算合并标准差（Pooled Standard Deviation） ==========
      n1 <- ncol(mat_g1)
      n2 <- ncol(mat_g2)
      
      # 计算每组的方差（按行）
      var_g1 <- apply(mat_g1, 1, var, na.rm = TRUE)
      var_g2 <- apply(mat_g2, 1, var, na.rm = TRUE)
      
      # 合并标准差公式：sqrt(((n1-1)*var1 + (n2-1)*var2) / (n1 + n2 - 2))
      pooled_sd <- sqrt(((n1 - 1) * var_g1 + (n2 - 1) * var_g2) / (n1 + n2 - 2))
      
      # 同时计算两组的单独标准差（备用）
      sd_g1 <- sqrt(var_g1)
      sd_g2 <- sqrt(var_g2)
      
      
      # 将结果存入data.frame，方便后续匹配
      metric_df <- data.frame(
        gene_id = rownames(mat),
        delta_apa = delta,
        delta_median_apa = delta_median,
        pooled_sd_apa = pooled_sd,
        sd_g1_apa = sd_g1,
        sd_g2_apa = sd_g2,
       # bc_g1 = n1,
       # bc_g2 = n2,
        stringsAsFactors = FALSE
      )
      
      # 重命名delta列，使其包含指标名称
      colnames(metric_df)[2] <- paste0("delta_", metric_name)
      colnames(metric_df)[3] <- paste0("delta_median_", metric_name)
      colnames(metric_df)[4] <- paste0("pooled_sd_", metric_name)
      colnames(metric_df)[5] <- paste0("sd_", metric_name, "_g1")
      colnames(metric_df)[6] <- paste0("sd_", metric_name, "_g2")
      
      # 合并到dt中（按feature_id匹配）
      dt<- dplyr::left_join(dt, metric_df, by = "gene_id")
      
    }
    
  } else {
    warning(paste("样本", sample, "没有APA指标数据"))
  }
  
  
  #------------(6.统计不同方法识别的DEAPA基因中与参考DEPA即重叠与非重叠部分的特征--------
  
  # 该样本的共识DEAPA基因（带类型）,保留参考DEAPA基因中DEPA的特征
  consensus_genes <- anno.com.depa.lists[[sample]]
  temp.dt=subset(dt,dt$feature_id %in% consensus_genes$feature_id)
  
  #colnames(temp.dt)[1]="feature_id"
  temp.dt <- dplyr::left_join(consensus_genes, temp.dt %>% dplyr::select(-gene_id), 
                              by = "feature_id")
  ##查看参考DEAPA基因集中是否有基因的sRUD为差值以及多少基因的sRUD为缺失值
  missing_count <- sum(is.na(temp.dt$delta_sRUD))
  total_count <- nrow(temp.dt)
  missing_percentage <- missing_count / total_count * 100
  
  cat(crayon::cyan(sample), "-总基因数:", crayon::green(total_count), "\n")
  cat(crayon::cyan(sample), "-基因sRUD值缺失数量:", crayon::red(missing_count), "\n")
  cat(crayon::cyan(sample), "-缺失值比例:", crayon::red(round(missing_percentage, 2)), "%\n")
  
  if (!is.null(consensus_genes) && nrow(consensus_genes) > 0) {
    
    #consensus_genes <- consensus_genes %>%
    #  distinct(gene_id, DEAPA_type) %>%
    #  mutate(total.genes_count = n())
    
    for (tool in names(data[[sample]])) {
      
      method_genes <- data[[sample]][[tool]]  # 该方法检测到的基因
      
      ##-(5.1) 标记重叠和非重叠DEAPA基因 
      #overlap_genes <- intersect(method_genes$gene_id, unique(consensus_genes$gene_id))
      #non_overlap_genes <- setdiff(unique(consensus_genes$gene_id), method_genes$gene_id)
  
      # ---- 在 temp.dt 中添加标记列 ----
      # 创建列名，例如 "sRUD_status"
      res=temp.dt
      res$tool=tool
      
      
      res[["status"]] <- ifelse(
        temp.dt$gene_id %in% method_genes$gene_id , 
        "overlap", 
        "non_overlap"
      )
      
      res.lists[[sample]][[tool]]=res
      
    }
    
  }else{
    stop(paste0("该样本中未找到参考DEPA基因基！！！"))
    
  }
  
  message(paste0(sample,": ",i,"/",length(samples))) 
}

##调整列的顺序    
res.lists <- res.lists %>%
  map_depth(2, ~ .x %>% relocate(sample, tool,status, .before = 1))

saveRDS(res.lists,file = paste0(output,"/ref.deapa.gene.feture.rds"))
        
###(2) 统计参考DEAPA基因基中不同DEAPA类型RUD/RUP/WPSI/PSI等变化幅度--------------
##目的：直观证明DEPA位点较多的基因，可能APA指标变化幅度较大”。

##----特殊基因----------------------------------------------------------------------------------
##在某样本（如Mouse_Stem_Cell）中，基因的APA指标均值差出现NAN，或合并标准差出现NA
#注：1.APA指标在两细胞组间的均值差值为NAN的情况(ENSMUSG00000041359.14/ENSMUSG00000050917.5):该基因在某个细胞组中表达两位0
#2.均值差存在，但合并标准差出现NA值（即可能某个细胞组中APA指标的方差为NA)ENSMUSG00000026398.14:该基因在某个细胞组总表达量为1，导致APA指标只有一个观测值
##-------------------------------------------------------------------------------------------------------------------------------

res<- res.lists %>%
  imap_dfr(function(sample_data, sample_name) {
    imap_dfr(sample_data, function(tool_data, tool_name) {
      tool_data
    })
  })


res <- res %>%
  group_by(sample, tool, gene_id) %>%
  mutate(depa.num = n()) %>%
  ungroup()


##修改方法名称，以区分其为单细胞还是bulk工具
res$tool <- ifelse(
  !grepl("_bulk$", res$tool),  # 检查是否不以 _ 结尾
  paste0(res$tool, "_sc"), # 如果不以 _ 结尾，添加 _sc
  res$tool                 # 否则保持原样
)
 
saveRDS(res,file = paste0(output,"/ref.deapa.gene.feture_df.rds"))

##plot1:分组箱线图展示不同DEAPA类型的APA指标变化幅度/APA指标的分布情况--------------------------
#c("sample","gene_id","DEAPA_type","depa.num","delta_RUD", "delta_sRUD","delta_RUP","delta_PSI","delta_wPSI")
plot.data<- res %>%
  select(sample, gene_id, DEAPA_type, depa.num, delta_RUD, delta_sRUD, delta_RUP, delta_PSI, delta_wPSI,
         delta_median_RUD,delta_median_sRUD,delta_median_RUP,delta_median_PSI,delta_median_wPSI,
         pooled_sd_RUD,pooled_sd_sRUD,pooled_sd_RUP,pooled_sd_PSI,pooled_sd_wPSI) %>%
  distinct()

#统计不同DEAPA类型的数量
test<- plot.data%>%
  group_by(DEAPA_type) %>%
  summarise(n = n(), .groups = "drop")
print(test)

cols=c("#255dba","#7da1de","#2f9de3","#a8d8fb","#1793b1","#90d7bc","#e4ec81")  #e4ec81/#fcf9de

plot.data$DEAPA_type=factor(plot.data$DEAPA_type,
                      levels =c(
                        "Proximal and Distal DEPA",
                        "Proximal and Middle DEPA",
                        "Middle and Distal DEPA",
                        "Middle DEPA (multiple)",
                        "Proximal DEPA",
                        "Distal DEPA",
                        "Middle DEPA"
                       
                      ) )

types=c("RUP","RUD","PSI","WPSI","sRUD")

plot.list=list()
for(type in types){
  
if(type=="RUP"){
  
  #展示来两个细胞组间APA指标的均值的差值
  #y.lab <- expression("|" * Delta * "RUD" * "|")
  #y.lab <- expression("| " * "Delta RUP" * " |") # RUD/RUP/WPSI/PSI/sRUD
  #fig.name <- "delta_mean/Delta RUP"
  #plot.data$index=plot.data$delta_RUP
  
  #展示来两个细胞组间APA指标加权标准差（即合并标准差）
  y.lab <- "Pooled standard deviation of RUP"
  fig.name <- "pooled_sd/sd_rup"
  plot.data$index=plot.data$pooled_sd_RUP
  
  #展示来两个细胞组间APA指标的中位数的差值
  #y.lab <- "Delta median RUP"
  #fig.name <- "delta_median/delta_median_rup"
  #plot.data$index=plot.data$delta_median_RUP
  
  
  ##计算标准化均值差-Cohen's d（效应量/噪声，也称信噪比SNR）
  #y.lab <- "SNR (mean difference / pooled SD) of RUP"
  #fig.name <- "snr/snr_rup"
  #plot.data$snr=abs(plot.data$delta_RUP)/plot.data$pooled_sd_RUP
  
  
}else if(type=="RUD"){
  #y.lab <- expression("|" * Delta * "RUD" * "|")
  #y.lab <- expression("| " * "Delta RUD" * " |") # RUD/RUP/WPSI/PSI/sRUD
  #fig.name <- "delta_mean/Delta RUD"
  #plot.data$index=plot.data$delta_RUD
  
  y.lab <- "Pooled standard deviation of RUD"
  fig.name <- "pooled_sd/sd_rud"
  plot.data$index=plot.data$pooled_sd_RUD
  
  #y.lab <- "Delta median RUD"
  #fig.name <- "delta_median/delta_median_rud"
  #plot.data$index=plot.data$delta_median_RUD
  
  ##计算标准化均值差-Cohen's d（效应量/噪声，也称信噪比SNR）
  #y.lab <- "SNR (mean difference / pooled SD) of RUD"
  #fig.name <- "snr/snr_rud"
  #plot.data$snr=abs(plot.data$delta_RUD)/plot.data$pooled_sd_RUD
  
  
}else if(type=="PSI"){
  #y.lab <- expression("|" * Delta * "RUD" * "|")
  #y.lab <- expression("| " * "Delta PSI" * " |") # RUD/RUP/WPSI/PSI/sRUD
  #fig.name <- "delta_mean/Delta PSI"
  #plot.data$index=plot.data$delta_PSI
  
  y.lab <- "Pooled standard deviation of PSI"
  fig.name <- "pooled_sd/sd_psi"
  plot.data$index=plot.data$pooled_sd_PSI
  
  #y.lab <- "Delta median PSI"
  #fig.name <- "delta_median/delta_median_psi"
  #plot.data$index=plot.data$delta_median_PSI
  
  ##计算标准化均值差-Cohen's d（效应量/噪声，也称信噪比SNR）
  #y.lab <- "SNR (mean difference / pooled SD) of PSI"
  #fig.name <- "snr/snr_psi"
  #plot.data$snr=abs(plot.data$delta_PSI)/plot.data$pooled_sd_PSI
  
  
}else if(type=="WPSI"){
  #y.lab <- expression("|" * Delta * "RUD" * "|")
  #y.lab <- expression("| " * "Delta wPSI" * " |") # RUD/RUP/WPSI/PSI/sRUD
  #fig.name <- "delta_mean/Delta WPSI"
  #plot.data$index=plot.data$delta_wPSI
  
  y.lab <- "Pooled standard deviation of WPSI"
  fig.name <- "pooled_sd/sd_wpsi"
  plot.data$index=plot.data$pooled_sd_wPSI
  
  #y.lab <- "Delta median WPSI"
  #fig.name <- "delta_median/delta_median_wpsi"
  #plot.data$index=plot.data$delta_median_wPSI
  
  ##计算标准化均值差-Cohen's d（效应量/噪声，也称信噪比SNR）
  #y.lab <- "SNR (mean difference / pooled SD) of WPSI"
  #fig.name <- "snr/snr_wpsi"
  #plot.data$snr=abs(plot.data$delta_wPSI)/plot.data$pooled_sd_wPSI
  
}else if(type=="sRUD"){
  #y.lab <- expression("|" * Delta * "RUD" * "|")
  #y.lab <- expression("| " * "Delta sRUD" * " |") # RUD/RUP/WPSI/PSI/sRUD
  #fig.name <- "delta_mean/Delta sRUD"
  #plot.data$index=plot.data$delta_sRUD
  
  y.lab <- "Pooled standard deviation of sRUD"
  fig.name <- "pooled_sd/sd_srud"
  plot.data$index=plot.data$pooled_sd_sRUD
  
  #y.lab <- "Delta median sRUD"
  #fig.name <- "delta_median/delta_median_srud"
  #plot.data$index=plot.data$delta_median_sRUD
  
  ##计算标准化均值差-Cohen's d（效应量/噪声，也称信噪比SNR）
  #y.lab <- "SNR (mean difference / pooled SD) of sRUD"
  #fig.name <- "snr/snr_srud"
  #plot.data$snr=abs(plot.data$delta_sRUD)/plot.data$pooled_sd_sRUD
  
}


p=ggplot(plot.data, aes(x=DEAPA_type,y=abs(index),   #y=snr,
                 color=DEAPA_type
                 #fill=DEAPA_type
))+
  
  # ---- 小提琴图 ----
geom_violin(
  width = 0.8,                # 小提琴宽度
  alpha = 0.9,                # 透明度
 # color = "#15191e",          # 边框颜色
  linewidth = 0.6,            # 边框线宽
  trim = FALSE,               # 保留尾部（不截断）
  scale = "width",            # 按宽度缩放（或 "area"）
  position = position_dodge(width = 0.9)
) +
  
  # -----内部箱线图
  geom_boxplot(
    width = 0.3,                # 箱线图宽度(比小提琴图窄)
    alpha = 0.9,                # 填充透明度
    outlier.shape = 21,         # 异常点形状（可选）
    outlier.size = 1,           # 异常点大小（可选）
    outliers=F,
    #color="#15191e",
    linewidth = 0.45,
    #coef = 0,                # 禁用须线（默认 coef=1.5 用于异常值检测）
    position = position_dodge(width = 0.8)  # 分组并列显示
  ) +
  # 颜色设置
  scale_color_manual(values =cols) +  # 边框颜色
  #scale_fill_manual(values =cols) +  # 填充颜色
  stat_boxplot(geom='errorbar',width=0.15,
               #color="#15191e",
               position = position_dodge(width = 0.8))+
  labs(
    x = "", 
    y = y.lab, 
    title = "" ,
    fill = ""  # 直接修改fill图例的标题
  )+
  p_theme+
  guides(fill="none",color="none")+ #不要图例
  theme(legend.position = "top",
        axis.text.x = element_text(angle = 45,hjust=1,size=7),
        #strip =FALSE, 
        #对于分面标题和文字大小的设置
        strip.text.x = element_text(size=9),
        element_rect(fill = "grey"))
 # facet_wrap(~ species,scales="free_x",nrow=1,drop=TRUE)

topptx(p, filename = paste0("diff_apa.index_deapa.type/",fig.name,"_deapa.type.pptx"),
       width =6 , height = 6)

#保存为png
print(p)
graph2png(file=paste0("diff_apa.index_deapa.type/",fig.name,"_deapa.type.png") ,
          width=6,height=6)

plot.list[[type]]=p
}

##把所有图拼在一起
for(i in 1:3){
  plot.list[[i]]=plot.list[[i]]+theme(
    axis.text.x = element_blank(),   # 移除 X 轴刻度标签
    axis.ticks.x = element_blank()   # 移除 X 轴刻度线
  ) 
  
}



combined_plot <- wrap_plots(plot.list, ncol = 2, byrow = TRUE)
  #plot_layout(
  #  axes = "collect_x",      # 只共享 X轴
  #  axis_titles = "collect_x"
    
 # )
# 显示
print(combined_plot)

#topptx(combined_plot, filename = paste0("diff_apa.index_deapa.type/delta_mean/diff_apa.index_deapa.type.pptx"),
#       width =9 , height = 10.5)


#graph2png(file=paste0("diff_apa.index_deapa.type/delta_mean/diff_apa.index__deapa.type.png") ,
#          width=9,height=10.5)

topptx(combined_plot, filename = paste0("diff_apa.index_deapa.type/pooled_sd/pooled_sd_deapa.type.pptx"),
       width =10 , height = 11.5)


graph2png(file=paste0("diff_apa.index_deapa.type/pooled_sd/pooled_sd__deapa.type.png") ,
          width=10,height=11.5)

#topptx(combined_plot, filename = paste0("diff_apa.index_deapa.type/snr/snr_deapa.type.pptx"),
#       width =10 , height = 11.5)


#graph2png(file=paste0("diff_apa.index_deapa.type/snr/snr__deapa.type.png") ,
#          width=10,height=11.5)

###plot2:分组箱线图+显著性检验，比较不同方法识别与未识别的DEAPA基因的特征------
##---关于均值标准差，也称信噪比的解释：-----------------------
#https://chat.deepseek.com/share/60fk5e32chg1e4oqr8

##---(a)对每个方法，都计算并展示RUD、RUP、PSI的信噪比,比较指标间的敏感性差异----

cols=c("#638c70","#f3e6ca")
cols=c("#638c70","#6378af")

plot.data<- res %>%
  select(sample, tool,status,gene_id, DEAPA_type, depa.num, delta_RUD, delta_sRUD, delta_RUP, delta_PSI, delta_wPSI,
         delta_median_RUD,delta_median_sRUD,delta_median_RUP,delta_median_PSI,delta_median_wPSI,
         pooled_sd_RUD,pooled_sd_sRUD,pooled_sd_RUP,pooled_sd_PSI,pooled_sd_wPSI) %>%
  distinct()



plot.data$status=factor(plot.data$status,levels = c("overlap","non_overlap"),
                        labels = c("Overlap DEAPA genes","Non_overlap DEAPA genes"))
plot.data$tool = factor(plot.data$tool,
                  levels = c("RUP_sc","RUD_sc","sRUD_sc","PSI_sc","wPSI_sc","LABRAT_bulk","LinearTD_sc","fisher.test_DEAPA_bulk"))

#重新排列text.cols以匹配因子水平
text.cols2 <- text.cols2[levels(plot.data$tool)]

##绘制不同指标的APA变化幅度图
types=c("RUP","RUD","PSI","WPSI","sRUD")

plot.list=list()
for(type in types){
  
  
  if(type=="RUP"){
    #y.lab <- expression("|" * Delta * "RUD" * "|")
    #y.lab <- expression("| " * "Delta RUP" * " |") # RUD/RUP/WPSI/PSI/sRUD
    #fig.name <- "delta_mean/Delta RUP"
    #plot.data$index=plot.data$delta_RUP
    
    #展示来两个细胞组间APA指标加权标准差（即合并标准差）
    y.lab <- "Pooled standard deviation of RUP"
    fig.name <- "pooled_sd/sd_rup"
    plot.data$index=plot.data$pooled_sd_RUP
    
    ##计算标准化均值差-Cohen's d（效应量-APA指标均值差/噪声，也称信噪比SNR）
    #y.lab <- "SNR (mean difference / pooled SD) of RUP"
    #fig.name <- "snr/snr_rup"
    #plot.data$snr=abs(plot.data$delta_RUP)/plot.data$pooled_sd_RUP
    
  }else if(type=="RUD"){
    #y.lab <- expression("| " * "Delta RUD" * " |") # RUD/RUP/WPSI/PSI/sRUD
    #fig.name <- "delta_mean/Delta RUD"
    #plot.data$index=plot.data$delta_RUD
    
    y.lab <- "Pooled standard deviation of RUD"
    fig.name <- "pooled_sd/sd_rud"
    plot.data$index=plot.data$pooled_sd_RUD
    
    ##计算标准化均值差-Cohen's d（效应量/噪声，也称信噪比SNR）
    #y.lab <- "SNR (mean difference / pooled SD) of RUD"
    #fig.name <- "snr/snr_rud"
    #plot.data$snr=abs(plot.data$delta_RUD)/plot.data$pooled_sd_RUD
    
  }else if(type=="PSI"){
    #y.lab <- expression("| " * "Delta PSI" * " |") # RUD/RUP/WPSI/PSI/sRUD
    #fig.name <- "delta_mean/Delta PSI"
    #plot.data$index=plot.data$delta_PSI
    
    y.lab <- "Pooled standard deviation of PSI"
    fig.name <- "pooled_sd/sd_psi"
    plot.data$index=plot.data$pooled_sd_PSI
    
    ##计算标准化均值差-Cohen's d（效应量/噪声，也称信噪比SNR）
    #y.lab <- "SNR (mean difference / pooled SD) of PSI"
    #fig.name <- "snr/snr_psi"
    #plot.data$snr=abs(plot.data$delta_PSI)/plot.data$pooled_sd_PSI
    
  }else if(type=="WPSI"){
    
    #y.lab <- expression("| " * "Delta wPSI" * " |") # RUD/RUP/WPSI/PSI/sRUD
    #fig.name <- "delta_mean/Delta WPSI"
    #plot.data$index=plot.data$delta_wPSI
    
    y.lab <- "Pooled standard deviation of WPSI"
    fig.name <- "pooled_sd/sd_wpsi"
    plot.data$index=plot.data$pooled_sd_wPSI
    
    ##计算标准化均值差-Cohen's d（效应量/噪声，也称信噪比SNR）
    #y.lab <- "SNR (mean difference / pooled SD) of WPSI"
    #fig.name <- "snr/snr_wpsi"
    #plot.data$snr=abs(plot.data$delta_wPSI)/plot.data$pooled_sd_wPSI
    
  }else if(type=="sRUD"){
    
    #y.lab <- expression("| " * "Delta sRUD" * " |") # RUD/RUP/WPSI/PSI/sRUD
    #fig.name <- "delta_mean/Delta sRUD"
    #plot.data$index=plot.data$delta_sRUD
    
    y.lab <- "Pooled standard deviation of sRUD"
    fig.name <- "pooled_sd/sd_srud"
    plot.data$index=plot.data$pooled_sd_sRUD
    
    ##计算标准化均值差-Cohen's d（效应量/噪声，也称信噪比SNR）
    #y.lab <- "SNR (mean difference / pooled SD) of sRUD"
    #fig.name <- "snr/snr_srud"
    #plot.data$snr=abs(plot.data$delta_sRUD)/plot.data$pooled_sd_sRUD
    
  }
  

  #只比较基于APA指标的方法
  #sub.plot.data=subset(plot.data,
  #plot.data$tool %in% c("RUP_sc","RUD_sc","sRUD_sc","PSI_sc","wPSI_sc","LABRAT_bulk"))

p=ggplot(plot.data, aes(x=tool ,y=abs(index),  # y=snr,
                color=status
                #fill=DEAPA_type
))+
  
  # ---- 小提琴图 ----
geom_violin(
  width = 0.8,                # 小提琴宽度
  alpha = 0.9,                # 透明度
  # color = "#15191e",          # 边框颜色
  linewidth = 0.6,            # 边框线宽
  trim = FALSE,               # 保留尾部（不截断）
  scale = "width",            # 按宽度缩放（或 "area"）
  position = position_dodge(width = 0.9)
) +
  
  # -----内部箱线图
  geom_boxplot(
    width = 0.3,                # 箱线图宽度(比小提琴图窄)
    alpha = 0.8,                # 填充透明度
    outlier.shape = 21,         # 异常点形状（可选）
    outlier.size = 1,           # 异常点大小（可选）
    outliers=F,
    #color="#15191e",
    linewidth = 0.5,
    #coef = 0,                # 禁用须线（默认 coef=1.5 用于异常值检测）
    position = position_dodge(width = 0.9)  # 分组并列显示
  ) +
  # 颜色设置
  scale_color_manual(values =cols) +  # 边框颜色
  #scale_fill_manual(values =cols) +  # 填充颜色
  stat_boxplot(geom='errorbar',width=0.15,
               #color="#15191e",
               position = position_dodge(width = 0.9))+
  #显著性检验
  stat_compare_means(#ref.group = "non-overlap",  # 参照组
                     aes(group = status),     # 指定按 status 分组比较
                     method = "wilcox.test", 
                     label = "p.signif",
                     #label = "p.format",        # 显示具体 p 值
                     #label.x = 1.5,        # 调整标签位置
                     show.legend = FALSE,   # 关键：不显示该层的图例
                     hide.ns = TRUE) +
  labs(
    x = "", 
    y = y.lab, 
    title = "" ,
    color="",
    fill = ""  # 直接修改fill图例的标题
  )+
  p_theme+
  #guides(fill="none",
  #       color="none")+ #不要图例
  theme(legend.position = "top",
        axis.text.x = element_text(angle = 45,hjust=1,size=7,color = text.cols2),
        legend.title = element_text(size = 7),  
        #strip =FALSE, 
        #对于分面标题和文字大小的设置
        strip.text.x = element_text(size=9),
        element_rect(fill = "grey"))
# facet_wrap(~ species,scales="free_x",nrow=1,drop=TRUE)


topptx(p, filename = paste0("diff_apa.index_overlap.gene/",fig.name,"_overlap.gene.pptx"),
       width =7 , height = 6)

#保存为png
print(p)
graph2png(file=paste0("diff_apa.index_overlap.gene/",fig.name,"_overlap.gene.png") ,
          width=7,height=6)

plot.list[[type]]=p
}

##把所有图拼在一起
for(i in 1:5){
  if(i == 1){
    plot.list[[i]]=plot.list[[i]]+theme(
      axis.text.x = element_blank(),   # 移除 X 轴刻度标签
      axis.ticks.x = element_blank()   # 移除 X 轴刻度线
    ) 
     
    
  }else if(i %in% c(2:3)){
    plot.list[[i]]=plot.list[[i]]+theme(
      axis.text.x = element_blank(),   # 移除 X 轴刻度标签
      axis.ticks.x = element_blank()   # 移除 X 轴刻度线
    ) +
      guides(#fill="none",
        color="none")
    
  }else if(i %in% c(4:5)){
    plot.list[[i]]=plot.list[[i]]+
      guides(#fill="none",
        color="none")  
   
  }
 
  
}



combined_plot <- wrap_plots(plot.list, ncol = 2, byrow = TRUE)
#plot_layout(
#  axes = "collect_x",      # 只共享 X轴
#  axis_titles = "collect_x"

# )
# 显示
print(combined_plot)

#topptx(combined_plot, filename = paste0("diff_apa.index_overlap.gene/delta_mean/delta_mean_overlap.gene.pptx"),
#       width =10 , height = 11.5)

#graph2png(file=paste0("diff_apa.index_overlap.gene/delta_mean/delta_mean_overlap.gene.png") ,
#          width=10,height=11.5)

topptx(combined_plot, filename = paste0("diff_apa.index_overlap.gene/pooled_sd/pooled_sd_overlap.gene.pptx"),
       width =10 , height = 11.5)

graph2png(file=paste0("diff_apa.index_overlap.gene/pooled_sd/pooled_sd_overlap.gene.png") ,
          width=10,height=11.5)

#topptx(combined_plot, filename = paste0("diff_apa.index_overlap.gene/snr/snr_overlap.gene.pptx"),
#       width =10 , height = 12)

#graph2png(file=paste0("diff_apa.index_overlap.gene/snr/snr_overlap.gene.png") ,
#          width=10,height=12)


###(b)各方法展示其自身的APA指标信噪比--------------------------------------------

plot.data<- res %>%
  select(sample, tool,status,gene_id, DEAPA_type, depa.num, delta_RUD, delta_sRUD, delta_RUP, delta_PSI, delta_wPSI,
         delta_median_RUD,delta_median_sRUD,delta_median_RUP,delta_median_PSI,delta_median_wPSI,
         pooled_sd_RUD,pooled_sd_sRUD,pooled_sd_RUP,pooled_sd_PSI,pooled_sd_wPSI) %>%
  distinct()



plot.data$status=factor(plot.data$status,levels = c("overlap","non_overlap"),
                        labels = c("Overlap DEAPA genes","Non_overlap DEAPA genes"))
plot.data$tool = factor(plot.data$tool,
                        levels = c("RUP_sc","RUD_sc","sRUD_sc","PSI_sc","wPSI_sc","LABRAT_bulk","LinearTD_sc","fisher.test_DEAPA_bulk"))


plot.data$snr_RUP=abs(plot.data$delta_RUP)/plot.data$pooled_sd_RUP
plot.data$snr_RUD=abs(plot.data$delta_RUD)/plot.data$pooled_sd_RUD
plot.data$snr_PSI=abs(plot.data$delta_PSI)/plot.data$pooled_sd_PSI
plot.data$snr_wPSI=abs(plot.data$delta_wPSI)/plot.data$pooled_sd_wPSI
plot.data$snr_sRUD=abs(plot.data$delta_sRUD)/plot.data$pooled_sd_sRUD

##筛选基于APA指标的方法
sub.plot.data=subset(plot.data,plot.data$tool %in% c("RUP_sc","RUD_sc","sRUD_sc","PSI_sc","wPSI_sc","LABRAT_bulk"))



groups=c("delta_mean","pooled_sd","snr")

for(group in groups){
  if(group=="snr"){
    
    temp.data=sub.plot.data %>%
      select(sample, tool,status,gene_id, DEAPA_type, depa.num,  snr_RUD, snr_sRUD, snr_RUP, snr_PSI, snr_wPSI) 
    
    temp.data <- temp.data %>%
      pivot_longer(
        cols = c(snr_RUD, snr_sRUD, snr_RUP, snr_PSI, snr_wPSI),
        names_to = "type",
        values_to = "value"
      )
    
    #保留不同方法对应的 pooled_sd 指标
    temp.data<- temp.data %>%
      filter(
        (tool == "sRUD_sc" & type == "snr_sRUD") |
          (tool == "RUD_sc" & type == "snr_RUD") |
          (tool == "RUP_sc" & type == "snr_RUP") |
          (tool == "PSI_sc" & type == "snr_PSI") |
          (tool == "wPSI_sc" & type == "snr_wPSI")|
          (tool == "LABRAT_bulk" & type == "snr_PSI")
      )
    
    y.lab <- "SNR of APA index"
    fig.name <- "snr/snr_apa.index"
    
  }else if(group=="delta_mean"){
    
    temp.data=sub.plot.data %>%
      select(sample, tool,status,gene_id, DEAPA_type, depa.num,  delta_RUD, delta_sRUD, delta_RUP, delta_PSI, delta_wPSI) 
    
    temp.data <- temp.data %>%
      pivot_longer(
        cols = c(delta_RUD, delta_sRUD, delta_RUP, delta_PSI, delta_wPSI),
        names_to = "type",
        values_to = "value"
      )
    
    #保留不同方法对应的 APA指标的均值差
    temp.data<- temp.data %>%
      filter(
        (tool == "sRUD_sc" & type == "delta_sRUD") |
          (tool == "RUD_sc" & type == "delta_RUD") |
          (tool == "RUP_sc" & type == "delta_RUP") |
          (tool == "PSI_sc" & type == "delta_PSI") |
          (tool == "wPSI_sc" & type == "delta_wPSI")|
          (tool == "LABRAT_bulk" & type == "delta_PSI")
      )
    temp.data$value=abs(temp.data$value)
    
    y.lab <- "Delta mean of APA index"
    fig.name <- "delta_mean/delta_mean_apa.index" 
    
  }else if(group=="pooled_sd"){
    
    temp.data=sub.plot.data %>%
      select(sample, tool,status,gene_id, DEAPA_type, depa.num,  
             pooled_sd_RUD,pooled_sd_sRUD,pooled_sd_RUP,pooled_sd_PSI,pooled_sd_wPSI) 
    
    temp.data <- temp.data %>%
      pivot_longer(
        cols = c(pooled_sd_RUD,pooled_sd_sRUD,pooled_sd_RUP,pooled_sd_PSI,pooled_sd_wPSI),
        names_to = "type",
        values_to = "value"
      )
    
    #保留不同方法对应的 APA指标的合并标准差
    temp.data<- temp.data %>%
      filter(
        (tool == "sRUD_sc" & type == "pooled_sd_sRUD") |
          (tool == "RUD_sc" & type == "pooled_sd_RUD") |
          (tool == "RUP_sc" & type == "pooled_sd_RUP") |
          (tool == "PSI_sc" & type == "pooled_sd_PSI") |
          (tool == "wPSI_sc" & type == "pooled_sd_wPSI")|
          (tool == "LABRAT_bulk" & type == "pooled_sd_PSI")
      )
    
    y.lab <- "Pooled SD of APA index"
    fig.name <- "pooled_sd/pooled_sd_apa.index" 
    
  }
  
  
  ##统计不同指标极端的合并标准差有多少含有NA
  ##（由于计算sRUD时，会过滤掉部分APA基因，故参考基因集中未重叠部分基因的sRUD的合并标准差会存在较多NA)
  test=temp.data %>%
    group_by(tool,status) %>%
    summarise(
      total = n(),
      na_count = sum(is.na(value)),
      na_percentage = na_count / total * 100
    )
  
  
  cols=c("#638c70","#6378af")
  #重新排列text.cols以匹配因子水平
  text.cols2 <- text.cols2[levels(temp.data$tool)]
  
  
  
  p=ggplot(temp.data, aes(x=tool , y=value, # y=abs(index),
                          color=status
                          #fill=DEAPA_type
  ))+
    
    # ---- 小提琴图 ----
  geom_violin(
    width = 0.8,                # 小提琴宽度
    alpha = 0.9,                # 透明度
    # color = "#15191e",          # 边框颜色
    linewidth = 0.6,            # 边框线宽
    trim = FALSE,               # 保留尾部（不截断）
    scale = "width",            # 按宽度缩放（或 "area"）
    position = position_dodge(width = 0.9)
  ) +
    
    # -----内部箱线图
    geom_boxplot(
      width = 0.3,                # 箱线图宽度(比小提琴图窄)
      alpha = 0.8,                # 填充透明度
      outlier.shape = 21,         # 异常点形状（可选）
      outlier.size = 1,           # 异常点大小（可选）
      outliers=F,
      #color="#15191e",
      linewidth = 0.5,
      #coef = 0,                # 禁用须线（默认 coef=1.5 用于异常值检测）
      position = position_dodge(width = 0.9)  # 分组并列显示
    ) +
    # 颜色设置
    scale_color_manual(values =cols) +  # 边框颜色
    #scale_fill_manual(values =cols) +  # 填充颜色
    stat_boxplot(geom='errorbar',width=0.15,
                 #color="#15191e",
                 position = position_dodge(width = 0.9))+
    #显著性检验
    stat_compare_means(#ref.group = "non-overlap",  # 参照组
      aes(group = status),     # 指定按 status 分组比较
      method = "wilcox.test", 
      label = "p.signif",
      #label = "p.format",        # 显示具体 p 值
      #label.x = 1.5,        # 调整标签位置
      show.legend = FALSE,   # 关键：不显示该层的图例
      hide.ns = TRUE) +
    labs(
      x = "", 
      y = y.lab, 
      title = "" ,
      color="",
      fill = ""  # 直接修改fill图例的标题
    )+
    p_theme+
    #guides(fill="none",
    #       color="none")+ #不要图例
    theme(legend.position = "top",
          axis.text.x = element_text(angle = 45,hjust=1,size=7,color = text.cols2),
          legend.title = element_text(size = 7),  
          #strip =FALSE, 
          #对于分面标题和文字大小的设置
          strip.text.x = element_text(size=9),
          element_rect(fill = "grey"))
  # facet_wrap(~ species,scales="free_x",nrow=1,drop=TRUE)
  
  
  topptx(p, filename = paste0("diff_apa.index_overlap.gene/",fig.name,"_overlap.gene.pptx"),
         width = 6, height = 6)
  
  #保存为png
  print(p)
  graph2png(file=paste0("diff_apa.index_overlap.gene/",fig.name,"_overlap.gene.png") ,
            width=6,height=6)
  
  
  
  }




###plot3:散点图，比较不同方法识别与未识别的DEAPA基因的特征------

##---(a)对每个方法，都计算并展示RUD、RUP、PSI的信噪比,比较指标间的敏感性差异----

cols=c("#638c70","#f3e6ca")
cols=c("#638c70","#6378af")

plot.data<- res %>%
  select(sample, tool,status,gene_id, DEAPA_type, depa.num, delta_RUD, delta_sRUD, delta_RUP, delta_PSI, delta_wPSI,
         delta_median_RUD,delta_median_sRUD,delta_median_RUP,delta_median_PSI,delta_median_wPSI,
         pooled_sd_RUD,pooled_sd_sRUD,pooled_sd_RUP,pooled_sd_PSI,pooled_sd_wPSI) %>%
  distinct()



plot.data$status=factor(plot.data$status,levels = c("overlap","non_overlap"),
                        labels = c("Overlap DEAPA genes","Non_overlap DEAPA genes"))
plot.data$tool = factor(plot.data$tool,
                        levels = c("RUP_sc","RUD_sc","sRUD_sc","PSI_sc","wPSI_sc","LABRAT_bulk","LinearTD_sc","fisher.test_DEAPA_bulk"))

#重新排列text.cols以匹配因子水平
text.cols2 <- text.cols2[levels(plot.data$tool)]

##绘制不同指标的APA变化幅度图
types=c("RUP","RUD","PSI","WPSI","sRUD")

plot.list=list()
for(type in types){
  
  
  if(type=="RUP"){
    #y.lab <- expression("|" * Delta * "RUD" * "|")
    y.lab <- expression("| " * "Delta RUP" * " |") # RUD/RUP/WPSI/PSI/sRUD
    x.lab <- "Pooled standard deviation of RUP"
  
    fig.name <- "delta_mean+pooled_sd/delta.mean+sd_rup"
    plot.data$delta_mean=plot.data$delta_RUP
    plot.data$pooled_sd=plot.data$pooled_sd_RUP
    
    
    #plot.data$snr=abs(plot.data$delta_RUP)/plot.data$pooled_sd_RUP
    
  }else if(type=="RUD"){
    #y.lab <- expression("| " * "Delta RUD" * " |") # RUD/RUP/WPSI/PSI/sRUD
    y.lab <- expression("| " * "Delta RUD" * " |") # RUD/RUP/WPSI/PSI/sRUD
    x.lab <- "Pooled standard deviation of RUD"
    fig.name <- "delta_mean+pooled_sd/delta.mean+sd_rud"
    plot.data$delta_mean=plot.data$delta_RUD
    plot.data$pooled_sd=plot.data$pooled_sd_RUD
    
    #plot.data$snr=abs(plot.data$delta_RUD)/plot.data$pooled_sd_RUD
    
  }else if(type=="PSI"){
    #y.lab <- expression("| " * "Delta PSI" * " |") # RUD/RUP/WPSI/PSI/sRUD
    y.lab <- expression("| " * "Delta PSI" * " |") # RUD/RUP/WPSI/PSI/sRUD
    x.lab <- "Pooled standard deviation of PSI"
    fig.name <- "delta_mean+pooled_sd/delta.mean+sd_psi"
    plot.data$delta_mean=plot.data$delta_PSI
    plot.data$pooled_sd=plot.data$pooled_sd_PSI
    
    #plot.data$snr=abs(plot.data$delta_PSI)/plot.data$pooled_sd_PSI
    
  }else if(type=="WPSI"){
    
    #y.lab <- expression("| " * "Delta wPSI" * " |") # RUD/RUP/WPSI/PSI/sRUD
    y.lab <- expression("| " * "Delta WPSI" * " |") # RUD/RUP/WPSI/PSI/sRUD
    x.lab <- "Pooled standard deviation of WPSI"
    fig.name <- "delta_mean+pooled_sd/delta.mean+sd_wpsi"
    plot.data$delta_mean=plot.data$delta_WPSI
    plot.data$pooled_sd=plot.data$pooled_sd_WPSI
    
    #plot.data$snr=abs(plot.data$delta_wPSI)/plot.data$pooled_sd_wPSI
    
  }else if(type=="sRUD"){
    
    #y.lab <- expression("| " * "Delta sRUD" * " |") # RUD/RUP/WPSI/PSI/sRUD
    y.lab <- expression("| " * "Delta sRUD" * " |") # RUD/RUP/WPSI/PSI/sRUD
    x.lab <- "Pooled standard deviation of sRUD"
    fig.name <- "delta_mean+pooled_sd/delta.mean+sd_srud"
    plot.data$delta_mean=plot.data$delta_sRUD
    plot.data$pooled_sd=plot.data$pooled_sd_sRUD
    
    #plot.data$snr=abs(plot.data$delta_sRUD)/plot.data$pooled_sd_sRUD
    
  }

  
 ggplot(plot.data, 
           aes(x=pooled_sd, y=abs(delta_mean), 
               color=status)) + #根据变化情况着色
    #设置点的大小和透明度
    geom_point(alpha=0.5, size=1.5) +
    theme_classic()+ #无网格线
    #坐标轴标题
    labs(
      x=x.lab,
      y=y.lab
    )+
    #标题文本
    #ggtitle( title ) +
    #分区颜色                  
    scale_colour_manual(values = cols)+ 
    #添加水平和垂直虚线
    #geom_vline(xintercept = c(-logFC_off,logFC_off),lty=4,col="grey",lwd=0.8) +
    #geom_hline(yintercept = -log10(padj_off),lty=4,col="grey",lwd=0.8) +
    #图例标题间距等设置
    theme(legend.position = "top",
          axis.text.x = element_text(angle = 45,hjust=1,size=7),
          legend.title = element_text(size = 7),  
          #strip =FALSE, 
          #对于分面标题和文字大小的设置
          strip.text.x = element_text(size=9),
          element_rect(fill = "grey"))+
    facet_wrap(~tool, scales = "free", ncol = 4) 
  
}


###---********4.比较基于DEPA可识别而基于DEAPA不能识别的基因（主要展示未被DEAPA识别的参考基因）*******-------
res=readRDS(paste0(output,"/ref.deapa.gene.feture_df.rds"))

head(res)

sub.res<- res %>%
  select(sample, tool,status,gene_id, DEAPA_type, pa.num,depa.num, delta_RUD, delta_sRUD, delta_RUP, delta_PSI, delta_wPSI,
         delta_median_RUD,delta_median_sRUD,delta_median_RUP,delta_median_PSI,delta_median_wPSI,
         pooled_sd_RUD,pooled_sd_sRUD,pooled_sd_RUP,pooled_sd_PSI,pooled_sd_wPSI) %>%
  distinct()

#（1）筛选出基于5种APA指标都没能识别的参考DEAPA基因，即假阴性基因，观察这些基因的特征-------

apa_methods <- c("RUP_sc","RUD_sc",  "sRUD_sc" ,"PSI_sc", "wPSI_sc")

#(a)按样本分组，筛选5种方法均未识别的基因--------------
temp <- sub.res %>%
  # 只保留这5种方法的数据
  filter(tool %in% apa_methods) %>%
  # 按样本和基因分组
  group_by(sample, gene_id) %>%
  # 检查该基因在该样本的所有5种方法中是否都是 non_overlap
  summarise(
    all_non_overlap = all(status == "non_overlap", na.rm = TRUE),
    n_methods = n_distinct(tool, na.rm = TRUE),
    # 保留DEAPA类型信息（取第一个非NA值）
    DEAPA_type = unique(DEAPA_type),
    .groups = "drop"
  ) %>%
  # 筛选出5种方法全部为 non_overlap 的基因
  filter(all_non_overlap == TRUE, n_methods >= 5) 
#%>%select(sample, gene_id, DEAPA_type)

##按样本和DEAPA类型统计5种APA指标的方法均为识别的DEAPA基因
type_by_sample <- temp %>%
  group_by(sample, DEAPA_type) %>%
  summarise(
    n_genes = n(),
    .groups = "drop"
  ) %>%
  arrange(sample, desc(n_genes))

print("按样本和DEAPA类型分布：")
print(type_by_sample,n=nrow(type_by_sample))

###(b)查看这些基因的APA指标的相关信息-------------------------------------------
temp.res <- sub.res[sub.res$tool %in% apa_methods,] %>%
  semi_join(temp, by = c("sample", "gene_id")) %>% #只保留左表中与右表匹配的行
  # 保留所有需要的列（不过滤任何列）
  select(sample, gene_id,  status, DEAPA_type,
         pa.num, depa.num, 
         starts_with("delta_"), 
         starts_with("pooled_sd_"),
         starts_with("delta_median_"))%>%
  distinct()

#Mouse_Sperm;ENSMUSG00000021203.15;Proximal and Distal DEPA
#Mouse_Sperm;ENSMUSG00000057069.7;Proximal and Middle DEPA
#Mouse_Sperm;ENSMUSG00000058717.8;Proximal DEPA
#Mouse_Sperm;ENSMUSG00000022619.5; Distal DEPA

#Mouse_Stem_Cell;ENSMUSG00000037331.15;Middle and Distal DEPA
#Mouse_Stem_Cell;ENSMUSG00000028207.18;Middle DEPA (multiple)
#Mouse_Stem_Cell：ENSMUSG00000043411.15；Middle DEPA

#（2）筛选出基于5种APA指标都能识别的参考DEAPA基因，即真阳性基因，观察这些基因的特征-------
temp2 <- sub.res %>%
  # 只保留这5种方法的数据
  filter(tool %in% apa_methods) %>%
  # 按样本和基因分组
  group_by(sample, gene_id) %>%
  # 检查该基因在该样本的所有5种方法中是否都是 non_overlap
  summarise(
    all_non_overlap = all(status == "overlap", na.rm = TRUE),
    n_methods = n_distinct(tool, na.rm = TRUE),
    # 保留DEAPA类型信息（取第一个非NA值）
    DEAPA_type = unique(DEAPA_type),
    .groups = "drop"
  ) %>%
  # 筛选出5种方法全部为 non_overlap 的基因
  filter(all_non_overlap == TRUE, n_methods >= 5) 
#%>%select(sample, gene_id, DEAPA_type)


##按样本和DEAPA类型统计5种APA指标的方法均为识别的DEAPA基因
type_by_sample2 <- temp2 %>%
  group_by(sample, DEAPA_type) %>%
  summarise(
    n_genes = n(),
    .groups = "drop"
  ) %>%
  arrange(sample, desc(n_genes))

print("按样本和DEAPA类型分布：")
print(type_by_sample2,n=nrow(type_by_sample2))

###(a)查看这些基因的APA指标的相关信息-------------------------------------------
temp.res2 <- sub.res[sub.res$tool %in% apa_methods,] %>%
  semi_join(temp2, by = c("sample", "gene_id")) %>% #只保留左表中与右表匹配的行
  # 保留所有需要的列（不过滤任何列）
  select(sample, gene_id,  status, DEAPA_type,
         pa.num, depa.num, 
         starts_with("delta_"), 
         starts_with("pooled_sd_"),
         starts_with("delta_median_"))%>%
  distinct()

#Mouse_Sperm;ENSMUSG00000009291.13;Proximal and Distal DEPA
#Mouse_Sperm;ENSMUSG00000063447.7;Proximal and Middle DEPA
#Mouse_Sperm;ENSMUSG00000018583.5;Proximal DEPA
#Mouse_Sperm;ENSMUSG00000022151.16; Distal DEPA
#Mouse_Sperm;ENSMUSG00000032594.11;Middle and Distal DEPA

#Mouse_Stem_Cell;ENSMUSG00000033991.9;Middle DEPA (multiple)
#Mouse_Stem_Cell：ENSMUSG00000061455.13；Middle DEPA

##--(3)plot:展示基因在两组条件下的平均使用率-------------------------------
##5种APA指标未能识别到的参考DEAPA基因--------------------------------------------
#Mouse_Sperm;ENSMUSG00000021203.15;Proximal and Distal DEPA
#Mouse_Sperm;ENSMUSG00000057069.7;Proximal and Middle DEPA
#Mouse_Sperm;ENSMUSG00000058717.8;Proximal DEPA
#Mouse_Sperm;ENSMUSG00000022619.5; Distal DEPA

#Mouse_Stem_Cell;ENSMUSG00000037331.15;Middle and Distal DEPA
#Mouse_Stem_Cell;ENSMUSG00000028207.18;Middle DEPA (multiple)
#Mouse_Stem_Cell：ENSMUSG00000043411.15；Middle DEPA


#genes=c("ENSMUSG00000021203.15","ENSMUSG00000057069.7","ENSMUSG00000058717.8","ENSMUSG00000022619.5",
#        "ENSMUSG00000037331.15","ENSMUSG00000028207.18","ENSMUSG00000043411.15")

##基于5种APA指标和DEPA检测方法均识别到的DEAPA基因--------------------------
#Mouse_Sperm;ENSMUSG00000009291.13;Proximal and Distal DEPA
#Mouse_Sperm;ENSMUSG00000063447.7;Proximal and Middle DEPA
#Mouse_Sperm;ENSMUSG00000018583.5;Proximal DEPA
#Mouse_Sperm;ENSMUSG00000022151.16; Distal DEPA
#Mouse_Sperm;ENSMUSG00000032594.11;Middle and Distal DEPA

#Mouse_Stem_Cell;ENSMUSG00000033991.9;Middle DEPA (multiple)
#Mouse_Stem_Cell：ENSMUSG00000061455.13；Middle DEPA

genes=c("ENSMUSG00000009291.13","ENSMUSG00000063447.7","ENSMUSG00000018583.5","ENSMUSG00000022151.16","ENSMUSG00000032594.11",
        "ENSMUSG00000033991.9","ENSMUSG00000061455.13")


#PAC数据
pac.data=readRDS("D:/DEAPA/data/pac_data/new_all_Raw_data_pacds_filtered.rds")

#参考DEAPA基因上的DEPA特征
anno.data=readRDS(paste0(output,"/ref.deapa.gene.feture_df.rds"))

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


for (i in 1:length(genes)){
  gene=genes[i]
  
if(gene %in% genes[1:5]){
  sample="Mouse_Sperm"
  pac=pac.data[["Mouse_Sperm"]]
  row.names(pac@anno)=paste0(pac@anno$chr,":",pac@anno$coord,":",pac@anno$strand)
  
  anno.depa=subset(anno.data,anno.data$sample=="Mouse_Sperm")
  
  anno.depa<- anno.depa %>%
    select(sample,feature_id ,gene_id, DEAPA_type,pa.num, pa.rank,depa.num) %>%
    distinct() %>%
    arrange(gene_id)
  
 # cols=c("#17a1cf","#e2837d")
  cols=c("#5A827E","#ECB390")

  
}else if (gene %in% genes[6:7]){
  sample="Mouse_Stem_Cell"
  pac=pac.data[["Mouse_Stem_Cell"]]
  row.names(pac@anno)=paste0(pac@anno$chr,":",pac@anno$coord,":",pac@anno$strand)
  
  anno.depa=subset(anno.data,anno.data$sample=="Mouse_Stem_Cell")
  
  anno.depa<- anno.depa %>%
    select(sample,feature_id ,gene_id, DEAPA_type,pa.num, pa.rank,depa.num) %>%
    distinct() %>%
    arrange(gene_id)
  #cols=c("#a6a4d4","#7fbbb2")
  #cols=c("#53589a","#d7cad3")
  cols=c("#b7c5d6","#bba9c9")
  
}


if (sample == "Mouse_GFP") {
  pac@colData$condition[pac@colData$condition %in% c("F_SHSL")] <- "F-SH/F-SL"
  
}

###提取每个样本中目标基因的PAC数据--------------------------------------


anno=pac@anno[pac@anno$gene %in% gene,, drop = FALSE]
counts=pac@counts[row.names(anno),,drop = FALSE]

##该函数适用于从多个样本列表中提取目标基因的PAC数据,每个样本含注释信息anno和表达矩阵count
#target_extract <- extract_target_genes_from_PACds(
#  PACds =pac,
#  target_genes = gene,
#  gene_col = "gene",
#  peak_col = "peak",
#  keep_empty_sample = TRUE
#)

##若只有一个样本，可自行构建样本列表
pacds=list()
pacds[["PACds_target"]][[sample]]=list(
    counts = counts,
    anno = anno
  )


#样本分组信息
meta=pac@colData
meta$sample=sample
colnames(meta)=c("barcode","group","sample")

###---.计算目标基因的所有APA位点在不同条件组下的平均使用率--------------------------
##注：meta中需包含样本列，分组列以及barcode信息，即参数sample_col,group_col,barcode_col这三列
##pA的位置注释信息中需包含以下几列：peak_col,chr_col,coord_col,strand_col,gene_col
res<- compute_sc_peak_usage_from_target_extract(
  target_extract = pacds,
  meta = meta,
  target_genes = gene,
  sample_col = "sample",
  group_col = "group",
  barcode_col = "barcode",
  groups=groups[[sample]], #指定展示的组别
  gene_col = "gene",
  peak_col = "peak",
  chr_col="chr",
  coord_col = "coord",
  strand_col = "strand"
)

##-查看指定的基因中发生差异APA使用的pA(至少被6种DEPA检测方法所识别),用以在图上突出展示----
head(anno.depa)

#判断每个基因上DEPA的相对位置

anno.depa <- anno.depa %>%
  group_by(gene_id) %>%
  mutate(
    type = case_when(
       pa.rank == 1 ~ "Proximal pA",
      pa.rank == pa.num ~ "Distal pA",
      pa.rank < pa.num & pa.rank > 1 ~ "Middle pA",
      TRUE ~ NA_character_
    )
  ) %>%
  ungroup()

#将pA和基因列的列名修改为“peak"和”gene"
colnames(anno.depa)[2:3]=c("peak","gene")


###--绘图展示-------------------------------------------------------------
##(a)提取单个基因的不同pA在不同条件组下的平均使用率结果，并返回列表形式-----
gene_usage_objs <- make_gene_usage_objects(
  sc_usage_res = res,
  target_genes = gene
)

##(b)plot--------------------------------------------------------------
p=plot_one_gene_peak_usage (
  usage_obj=gene_usage_objs[[gene]],
  target_pac_anno = anno.depa,
  target_pac_show="type",
  groups=groups[[sample]],
  groups_label=groups[[sample]],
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
  target_label_y = -0.2, #需要显示的标签的y轴位置
  target_label_angle = 30
) 

topptx(p, filename = paste0("genes_coverage.plot/TP_genes/",gene,".pptx"),
       width = 6, height = 6)

#保存为png
print(p)
graph2png(file=paste0("genes_coverage.plot/TP_genes/",gene,".png") ,
          width=6,height=6)
#紫色信息提示crayon::magenta
message(crayon::green(paste0(sample, "_", gene, ": coverage plot finished!")))

}
