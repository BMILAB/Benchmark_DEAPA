
###Load required R packages--------------------------------------------------------------------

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


###***1.Consistency analysis between DEAPA genes identified by APA index-based methods and pA-level DEPA detection methods********------------------

###(1)Similarity of identified DEAPA genes---------------------------------------------------

res.jaccard=read.csv("D:/DEAPA/summary/temp/fig3/res.jaccard.csv")
res=read.csv("D:/DEAPA/summary/temp/fig3/tool.cor_padj.csv")


index="padj"  #jaccard/padj

if(index=="jaccard"){
  
  ###Calculate the mean Jaccard index
  data= res.jaccard %>%
    group_by(method, compare.method) %>%
    summarise(
      mean_jaccard = mean(jaccard.index,na.rm = TRUE),
      num_samples = n(),
      .groups = 'drop'
    )
  
  #Order methods based on Jaccard similarity
  cor=data[,c(1,2,3)]
  cor=tidyr::pivot_wider(cor, 
                         names_from = compare.method, 
                         values_from = mean_jaccard)
  
  cor=as.data.frame(cor)
  row.names(cor)=cor$method
  cor=cor[,-1]
  
  hc <- hclust(as.dist(1 - cor) )  
  order <- hc$labels[hc$order]

  
  data$method=factor(data$method,
                     levels = order)
  data$compare.method=factor(data$compare.method,
                             levels = order)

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
  
  ##Order methods based on correlation strength
  cor=data[,c(1,2,3)]
  cor=tidyr::pivot_wider(cor, 
                         names_from = compare.method, 
                         values_from = mean_cor)
 
  cor[is.na(cor)]=0
  
  
  cor=as.data.frame(cor)
  row.names(cor)=cor$method
  cor=cor[,-1]
  
  hc <- hclust(as.dist(1 - cor) )  
  order <- hc$labels[hc$order]
  
  data$method=factor(data$method,
                     levels = order)
  data$compare.method=factor(data$compare.method,
                             levels = order)
 
  col <- colorRampPalette(c("#2b5060","#FCF8E8","#ECB390"), alpha = TRUE)(10)
  label="Average Correlation Coefficient"
  
  data$mean_score=data$mean_cor
}



con1=c("sRUD_sc","RUD_sc","RUP_sc","PSI_sc","wPSI_sc","LABRAT_bulk","LinearTD_sc","fisher.test_DEAPA_bulk")
con2=setdiff(order,con1)

data=subset(data,data$method %in% con1 & data$compare.method %in% con2 )

data$method <- droplevels(as.factor(data$method))
data$compare.method <- droplevels(as.factor(data$compare.method))


x.text.cols <- text.cols2[levels(data$method)]
y.text.cols <- text.cols2[levels(data$compare.method)]

###plot-----------------------------------------

heatmap_plot=ggplot(data, aes(x = method, y =compare.method, fill =mean_score)) + #fill =-1*log10(p.adj)
  geom_tile(color="white",
            lwd = 0.8, 
            linetype = 1) + 
  #geom_point(
  #  aes(size = num_samples,        
  #      fill =mean_cor,          
  #      shape = is_significant ), 
  #  color = "#909fac",     
  #  stroke = 0.8          
  #) +
  #scale_size_continuous(
  #  range = c(5, 10) ,    
  #  guide = guide_legend(         
#    override.aes = list(shape = 22))
#,guide = "none"         
#) + 
#scale_shape_manual(
#  values = c("Not significant" = 8, "Significant" = 22),
#  guide = guide_legend(title = "")
#) +
scale_fill_gradientn(
  colors =col)+  
  geom_text(aes(label = round(mean_score, 2)), 
            size = 2, 
            color = "black") + 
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
        legend.position = "top",  
        panel.grid = element_blank(),         
        axis.title.y = element_blank(),        
        #axis.text.y = element_blank(),       
        axis.ticks.y = element_blank()        
        
  ) 

topptx(heatmap_plot, filename = paste0("sub.tool.",index,".cor3.pptx"), width =4.5, height = 6.5)

print(heatmap_plot)
graph2png(file=paste0("sub.tool.",index,".cor3.png") ,width=4.5,height=6.5) 


###---*******2.Overlap and complementarity analysis*************----------------------------------------------------------

##(1)Annotate the genes corresponding to the reference consensus DEPA set derived from DEPA-based methods-------------------------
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
    #(a)Count the number of pAs in each gene
    group_by(gene_id) %>%
    mutate(
      pa.num = n(), 
      
    ) %>%
    ungroup()%>%
    #arrange(desc(pa.num))%>%
    #(b)Assign IDs to pAs within the same gene
    separate(peak, into = c("chr", "coord", "strand"), sep = ":", remove = FALSE) %>%
    mutate(
      #strand = case_when(
      #  strand == "r" ~ "-",
      #  strand == "f" ~ "+",
      #  TRUE ~ strand  
      #),
      coord = as.numeric(coord)
    )%>%
    group_by(gene_id) %>%
    mutate(
      
      pa.rank = ifelse(
        strand == "+",  
        rank(coord, ties.method = "first"),  
        rank(-coord, ties.method = "first")  
      ),
      label = paste0(gene_id, "_", pa.rank)  
      
    ) %>%
    ungroup() %>%
    arrange(gene_id, pa.rank)
  
  
  
  #Add gene annotations and relative genomic position information for consensus DEPAs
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
  
  ###Classify DEAPA genes based on the relative positions of DEPAs within the gene
  
  com.depa = com.depa %>%
    group_by(gene_id) %>%
    mutate(
      n_ranks = n_distinct(pa.rank),
      # Determine whether each DEPA type is present
      has_proximal = any(pa.rank == 1),
      has_distal = any(pa.rank == pa.num),
      has_middle = any(pa.rank != 1 & pa.rank != pa.num),
      
      DEAPA_type = case_when(
        # Case 1: Only one DEPA
        n_ranks == 1 & pa.rank == pa.num ~ "Distal DEPA",
        n_ranks == 1 & pa.rank == 1 ~ "Proximal DEPA",
        n_ranks == 1 & pa.rank != 1 & pa.rank != pa.num ~ "Middle DEPA",
        
        # Case 2: Multiple DEPAs
        # First check whether all three DEPA types are present
        n_ranks > 1 & has_proximal & has_middle & has_distal ~ "Proximal, Middle and Distal DEPA",
        
        # Combinations of two DEPA types
        n_ranks > 1 & has_proximal & has_distal & !has_middle ~ "Proximal and Distal DEPA",
        n_ranks > 1 & has_proximal & has_middle & !has_distal ~ "Proximal and Middle DEPA",
        n_ranks > 1 & has_middle & has_distal & !has_proximal ~ "Middle and Distal DEPA",
        
        # Multiple Middle DEPAs only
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


###----(2)Summarize overlapping/non-overlapping consensus DEAPA genes and their type distributions for each sample-method combination----------------
#For each sample-method combination, determine the overlapping and non-overlapping DEAPA genes relative to the reference consensus DEAPA set
# and calculate the number and proportion of each DEAPA type in the overlapping and non-overlapping subsets
samples=names(anno.com.depa.lists)
sub.tools=c("sRUD","RUD","RUP","PSI","wPSI","LABRAT_bulk","LinearTD","fisher.test_DEAPA_bulk")

# Extract DEAPA results for the target methods
data=readRDS("D:/DEAPA/summary/temp/fig3/deapa_res.rds")
data <- data[["padj_0.05"]]

data<- purrr::map(samples, function(sample) {
  data[[sample]][sub.tools]
})
names(data) <- samples


# # Eight target DEAPA types defined in the reference consensus DEAPA gene set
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
  
 
  consensus_genes <- anno.com.depa.lists[[sample]]
  
  #consensus_genes$total.genes_count=length(unique(consensus_genes$gene_id))
  #consensus_genes=unique(consensus_genes[,c("gene_id","DEAPA_type","total.genes_count")])
  
  consensus_genes <- consensus_genes %>%
    distinct(gene_id, DEAPA_type) %>%
    mutate(total.genes_count = n())
  
  
  if (is.null(consensus_genes) || length(consensus_genes) == 0) {
    return(NULL)
  }
  
  # Get the DEAPA types actually present in the consensus set for this sample
  actual_types <- unique(consensus_genes$DEAPA_type)
  
  purrr::map_df(names(data[[sample]]), function(tool) {
    
    method_genes <- data[[sample]][[tool]]  
    
    # ---- 1.1 Calculate overlapping and non-overlapping genes ----
    overlap_genes <- intersect(method_genes$gene_id, unique(consensus_genes$gene_id))
    non_overlap_genes <- setdiff(unique(consensus_genes$gene_id), method_genes$gene_id)
    
    # ---- 1.2 Get the DEAPA types of overlapping genes ----------------------
    overlap_type_df <- consensus_genes %>%
      filter(gene_id %in% overlap_genes) %>%
      group_by(DEAPA_type) %>%
      summarise(count = n(), .groups = "drop") %>%
      #complete(DEAPA_type = target_types, fill = list(count = 0)) %>%
      tidyr::complete(DEAPA_type = actual_types, fill = list(count = 0)) %>%
      mutate(
        category = "overlap",
        tool = tool,
        sample = sample,
        genes_count = length(overlap_genes),
        total.genes_count = unique(consensus_genes$total.genes_count)
      )
   
  
    
    # ---- 1.3 Get the DEAPA types of non-overlapping genes ------------------
    
    non_overlap_type_df <- consensus_genes %>%
      filter(gene_id %in% non_overlap_genes) %>%
      group_by(DEAPA_type) %>%
      summarise(count = n(), .groups = "drop") %>%
  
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
    
    # ---- 1.4 Combine the overlapping and non-overlapping results ----
    bind_rows(overlap_type_df, non_overlap_type_df) %>%
      mutate(
        proportion = ifelse(genes_count > 0, count / genes_count * 100, 0),
        total.genes_proportion = ifelse(total.genes_count > 0, count / total.genes_count * 100, 0)
      ) %>%
      select(sample, tool, category, DEAPA_type, count, genes_count, total.genes_count,proportion,total.genes_proportion)
  })
})

##rename methods
res$tool <- ifelse(
  !grepl("_bulk$", res$tool), 
  paste0(res$tool, "_sc"), 
  res$tool                 
)


# ============================================================
#-- （3）.Summary statistics-------------------------------------
# ============================================================
###(a)Calculate the proportions of different types of overlapping consensus DEAPA genes 
##identified by different methods in each sample

res <- res %>%
  group_by(sample, tool, DEAPA_type) %>%
  mutate(
    type_count = sum(count, na.rm = TRUE),
    type_proportion = count / type_count * 100
  ) %>%
  ungroup()%>%
  arrange(sample, tool,category,desc(type_proportion))

write.csv(res,file=paste0(output,"/deapa.gene_type_res.csv"),row.names = FALSE)

#(b) - Summarize the total number of genes by sample, method, and category (overlapping/non-overlapping)
summary_total <- res %>%
  group_by(sample, tool, category) %>%
  summarise(
    total_genes = first(genes_count),
    .groups = "drop"
  ) %>%
  distinct()

print(summary_total)




# Count DEAPA types across all samples
temp <- purrr::map_df(names(anno.com.depa.lists), function(sample) {
  anno.com.depa.lists[[sample]] %>%
    distinct(gene_id, DEAPA_type) %>%
    group_by(DEAPA_type) %>%
    summarise(
      count = n(),
      .groups = "drop"
    ) %>%
    mutate(sample = sample, .before = 1)
})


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


#Filter samples containing all eight DEAPA types
samples_with_all_types <- res %>%
  filter(DEAPA_type %in% target_types) %>%
  group_by(sample) %>%
  summarise(n_types = n_distinct(DEAPA_type), .groups = "drop") %>%
  filter(n_types == length(target_types)) %>%
  pull(sample)


print(samples_with_all_types)

sub.res <- res %>%
  filter(sample %in% samples_with_all_types)

sub.res=subset(sub.res,sub.res$category=="overlap")

###--plot：heatmap plot-----------------------------------------------------------

data=subset(res,res$category=="overlap")

#Calculate how many methods identify each DEAPA type
temp<- data %>%
  filter(category == "overlap") %>%
  group_by(DEAPA_type) %>%
  summarise(
    method_count = sum(type_proportion > 0, na.rm = TRUE),
    total_methods = n_distinct(tool),
    recognition_rate = method_count / total_methods * 100,
    avg_proportion = mean(type_proportion[type_proportion >= 0], na.rm = TRUE),
    median_proportion = median(type_proportion[type_proportion >= 0], na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(desc(avg_proportion))

data$DEAPA_type=factor(data$DEAPA_type,
                       levels = temp$DEAPA_type)

##Summarize the identification of different DEAPA types by each method
stats_summary <- data %>%
  group_by(tool, DEAPA_type) %>%
  summarise(
    n = n(),
    mean = mean(type_proportion, na.rm = TRUE),
    median = median(type_proportion, na.rm = TRUE),
    sd = sd(type_proportion, na.rm = TRUE),
    var = var(type_proportion, na.rm = TRUE),
    se = sd / sqrt(n),
   # ci_lower = mean - 1.96 * se,
   # ci_upper = mean + 1.96 * se,
  
    min = min(type_proportion, na.rm = TRUE),
    max = max(type_proportion, na.rm = TRUE),
    
    #q25 = quantile(type_proportion, 0.25, na.rm = TRUE),
    #q75 = quantile(type_proportion, 0.75, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(tool, desc(mean))


##tool order
tool.order<- data %>%
  group_by(tool) %>%
  summarise(
    n = n(),
    mean = mean(type_proportion, na.rm = TRUE),
    median = median(type_proportion, na.rm = TRUE),
    sd = sd(type_proportion, na.rm = TRUE),
    var = var(type_proportion, na.rm = TRUE),
    se = sd / sqrt(n),
    # ci_lower = mean - 1.96 * se,
    # ci_upper = mean + 1.96 * se,
    min = min(type_proportion, na.rm = TRUE),
    max = max(type_proportion, na.rm = TRUE),
    #q25 = quantile(type_proportion, 0.25, na.rm = TRUE),
    #q75 = quantile(type_proportion, 0.75, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(desc(mean))

data$tool=factor(data$tool,
                 level=tool.order$tool)


text.cols2 <- text.cols2[levels(data$tool)]

col=c("#f0f9e8","#daf1d6","#c5e8c5","#addfbe","#94d6c1","#7bccc4",
      "#64bbc7","#4eacc9","#3796c4","#1f7fb8","#0868ac")


stats_summary$tool=factor(stats_summary$tool,
                 level=tool.order$tool)


heatmap_plot=ggplot(stats_summary, aes(x = tool, y =DEAPA_type, fill =round(mean/100,2))) + #fill =-1*log10(p.adj)
  geom_tile(color="white",
            lwd = 0.8, 
            linetype = 1) + 
  #geom_point(
  #  aes(size = num_samples,         
  #      fill =mean_cor,          
  #      shape = is_significant ), 
  #  color = "#909fac",     
  #  stroke = 0.8          
  #) +
  #scale_size_continuous(
  #  range = c(5, 10) ,    
  #  guide = guide_legend(         
#    override.aes = list(shape = 22))
#,guide = "none"         
#) + 
#scale_shape_manual(
#  values = c("Not significant" = 8, "Significant" = 22),
#  guide = guide_legend(title = "")
#) +
scale_fill_gradientn(
  colors =col)+  
  geom_text(aes(label = round(mean/100,2)), 
            size = 2.5,
            color = "black") + 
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
        legend.position = "right" , 
        legend.title = element_text(size = 7),  
        panel.grid = element_blank(),         
        axis.title.y = element_blank(),      
        #axis.text.y = element_blank(),       
        axis.ticks.y = element_blank()        
        
  ) 

topptx(heatmap_plot, filename = paste0("overlap.rate_deapa.type/8_DEAPA.types/group.by_sample/overlap.rate_deapa.type(heatmap).pptx"),
       width =6.5 , height = 5.5)

print(heatmap_plot)
graph2png(file=paste0("overlap.rate_deapa.type/8_DEAPA.types/group.by_sample/overlap.rate_deapa.type(heatmap).png") ,
          width=6.5,height=5.5) 

# ============================================================
#-- （4）.Summary statistics (pool all samples and calculate the recall of different methods for each DEAPA type)---------------
# ============================================================
res=read.csv(paste0(output,"/deapa.gene_type_res.csv"))
head(res)

all.res<- res %>%
  group_by( tool, DEAPA_type) %>%
  mutate(
    all_type_count = sum(count, na.rm = TRUE) 
    #type_proportion = count / type_count * 100
  
  ) %>%
  ungroup()%>%
  group_by( tool, DEAPA_type,category) %>%
  mutate(
    category_type_count = sum(count, na.rm = TRUE) ,
    all_type_proportion = category_type_count / all_type_count * 100 
    
  ) %>%
  ungroup()%>%
  arrange(tool,category,desc(all_type_proportion))

all.res=unique(all.res[,c("tool","DEAPA_type","category","category_type_count","all_type_count","all_type_proportion")])

###plot: heatmap plot-----------------------------------------------------------
data=subset(all.res,all.res$category=="overlap")

#Rank DEAPA types according to the proportion identified by most methods
temp<- data %>%
  filter(category == "overlap") %>%
  group_by(DEAPA_type) %>%
  summarise(
    method_count = sum(all_type_proportion > 0, na.rm = TRUE),
    total_methods = n_distinct(tool),
    recognition_rate = method_count / total_methods * 100,
    avg_proportion = mean(all_type_proportion[all_type_proportion >= 0], na.rm = TRUE),
    median_proportion = median(all_type_proportion[all_type_proportion >= 0], na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(desc(avg_proportion))

data$DEAPA_type=factor(data$DEAPA_type,
                       levels = temp$DEAPA_type)


##tool order
tool.order<- data %>%
  group_by(tool) %>%
  summarise(
    n = n(),
    mean = mean(all_type_proportion, na.rm = TRUE),
    median = median(all_type_proportion, na.rm = TRUE),
    min = min(all_type_proportion, na.rm = TRUE),
    max = max(all_type_proportion, na.rm = TRUE),

    #q25 = quantile(type_proportion, 0.25, na.rm = TRUE),
    #q75 = quantile(type_proportion, 0.75, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(desc(mean))

data$tool=factor(data$tool,
                 level=tool.order$tool)


text.cols2 <- text.cols2[levels(data$tool)]

col=c("#f0f9e8","#daf1d6","#c5e8c5","#addfbe","#94d6c1","#7bccc4",
      "#64bbc7","#4eacc9","#3796c4","#1f7fb8","#0868ac")


heatmap_plot=ggplot(data, aes(x = tool, y =DEAPA_type, fill =round(all_type_proportion/100,2))) + #fill =-1*log10(p.adj)
  geom_tile(color="white",
            lwd = 0.8, 
            linetype = 1) + 
  #geom_point(
  #  aes(size = num_samples,         
  #      fill =mean_cor,          
  #      shape = is_significant ), 
  #  color = "#909fac",     
  #  stroke = 0.8         
  #) +
  #scale_size_continuous(
  #  range = c(5, 10) ,    
  #  guide = guide_legend(         
#    override.aes = list(shape = 22))
#,guide = "none"         
#) + 
#scale_shape_manual(
#  values = c("Not significant" = 8, "Significant" = 22),
#  guide = guide_legend(title = "")
#) +
scale_fill_gradientn(
  colors =col)+  #col2(10)
  geom_text(aes(label = round(all_type_proportion/100,2)), 
            size = 2.5, 
            color = "black") + 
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
        legend.position = "right" , 
        legend.title = element_text(size = 7),  
        panel.grid = element_blank(),        
        axis.title.y = element_blank(),        
        #axis.text.y = element_blank(),         
        axis.ticks.y = element_blank()        
        
  ) 

topptx(heatmap_plot, filename = paste0("overlap.rate_deapa.type/8_DEAPA.types/overlap.rate_deapa.type(heatmap).pptx"),
       width =6.5 , height = 5.5)

print(heatmap_plot)
graph2png(file=paste0("overlap.rate_deapa.type/8_DEAPA.types/overlap.rate_deapa.type(heatmap).png") ,
          width=6.5,height=5.5)


####---********* 3.Analyze the characteristics of DEAPA genes identified by APA index-based methods and pA-level methods**********------------

###--（1）Characterize DEAPA genes identified by APA index-based methods and pA-level methods-------------

##Load data----
samples=c("Mouse_Sperm","Mouse_T_Cell","Mouse_TIP","Mouse_Stem_Cell","Mouse_GFP",
          "Human_Pbmc1","Human_Pbmc2","Human_Pbmc3","Human_Pbmc4","Human_Covid_Pbmc1","Human_Covid_Pbmc2",
          "Arabidopsis1","Arabidopsis2")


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

#(a)PAC expression matrix
pac.data=readRDS("D:/DEAPA/data/pac_data/new_all_Raw_data_pacds_filtered.rds")


#(b)Reference consensus DEPA set
level="L6"  
anno.com.depa.lists=readRDS("D:/DEAPA/summary/temp/fig3_depa_vs_deapa/anno.com.depa.lists.rds")

#(c)Extract DEAPA results from the target methods
samples=names(anno.com.depa.lists)
sub.tools=c("sRUD","RUD","RUP","PSI","wPSI","LABRAT_bulk","LinearTD","fisher.test_DEAPA_bulk")

data=readRDS("D:/DEAPA/summary/temp/fig3/deapa_res.rds")
data <- data[["padj_0.05"]]

data<- purrr::map(samples, function(sample) {
  data[[sample]][sub.tools]
})
names(data) <- samples

##(d)APA index matrix

apa.index=readRDS("D:/DEAPA/data/pac_data/apa.index.lists.rds")

res.lists=list()

for( i in 1:length(samples)){
  
  sample=samples[i]
  
  # ----------(1.Process APA data------------------------------------------------
  pac=pac.data[[sample]]
  row.names(pac@anno)=paste0(pac@anno$chr,":",pac@anno$coord,":",pac@anno$strand)
  
  if (sample == "Mouse_GFP") {
    pac@colData$condition[pac@colData$condition %in% c("F_SHSL")] <- "F-SH/F-SL"
    
  }
  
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
  
  n1 <- ncol(m1)
  n2 <- ncol(m2)
  
  # ---------- (2. Calculate mean expression levels --------------------------------------
  mean=rowMeans(count)
  mean_g1 <- rowMeans(m1)
  mean_g2 <- rowMeans(m2)
  
  # ---------- (3.Calculate pA usage proportions--------------------------------------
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
      sample=sample,
      feature_id=row.names(count),
      gene_id = anno$gene,
      total_g1 = rowSums(m1),
      total_g2 = rowSums(m2)
    )
    
    #Calculate total gene expression in each of the two groups
    dt[, `:=`(
      gene_total_g1 = sum(total_g1),
      gene_total_g2 = sum(total_g2)
    ), by = gene_id]
    
    
    #alculate transcript usage ratios
    dt[, `:=`(
      ratio_g1 = total_g1 / gene_total_g1,
      ratio_g2 = total_g2 / gene_total_g2
    )]
    
   
    dt[is.na(ratio_g1) | is.nan(ratio_g1), ratio_g1 := NA_real_]
    dt[is.na(ratio_g2) | is.nan(ratio_g2), ratio_g2 := NA_real_]
    
   
    #ratio_g1 <- dt$ratio_g1
    #ratio_g2 <- dt$ratio_g2
    dt$ratio_diff <- dt$ratio_g1 - dt$ratio_g2
    
    dt$log2_ratio <- log2(dt$ratio_g1 + 0.01) - log2(dt$ratio_g2 + 0.01)
    
  } else {
    stop("pac@anno 中未找到 gene 列，跳过转录本使用比例计算")
    # psi_g1 <- psi_g2 <- psi_diff <- abs_psi_diff <- log2_psi_ratio <- rep(NA, nrow(count))
    # total_g1 <- total_g2 <- rep(NA, nrow(count))
  }
  
  # ---------- (4. Calculate log2FC -------------------------------------------
 
  pseudo_count=1
  dt$log2FC <- log2(mean_g1 + pseudo_count) - log2(mean_g2 + pseudo_count)
  #abs_log2FC <- abs(log2FC)
  
  
  #------------(5.Calculate mean differences and pooled standard deviations for RUD/RUP/wPSI/PSI-------------------
 
  apa_metrics <- apa.index[[sample]]
  
  if (!is.null(apa_metrics) && length(apa_metrics) > 0) {
    
    barcode_g1 <- pac@colData$sample_id[pac@colData$condition == groups[[sample]][1]]
    barcode_g2 <- pac@colData$sample_id[pac@colData$condition == groups[[sample]][2]]
    
    for (metric_name in names(apa_metrics)) {
      
      mat <- apa_metrics[[metric_name]]
      
    
      if (is.null(mat) || nrow(mat) == 0) {
        warning(paste("样本", sample, "的指标", metric_name, "为空，跳过"))
        next
      }
      
      missing_g1 <- setdiff(barcode_g1, colnames(mat))
      if (length(missing_g1) > 0) {
        stop(paste("样本", sample, "的指标", metric_name, 
                      "中缺少以下组1的barcode:", 
                      paste(head(missing_g1, 5), collapse = ", "),
                      ifelse(length(missing_g1) > 5, paste("... 共", length(missing_g1), "个"), "")))
      }
      
      missing_g2 <- setdiff(barcode_g2, colnames(mat))
      if (length(missing_g2) > 0) {
        stop(paste("样本", sample, "的指标", metric_name, 
                      "中缺少以下组2的barcode:", 
                      paste(head(missing_g2, 5), collapse = ", "),
                      ifelse(length(missing_g2) > 5, paste("... 共", length(missing_g2), "个"), "")))
      }
      
     
      # ==========（5.1Calculate group mean differences==========
      
      mat_g1 <- as.matrix(mat[, barcode_g1, drop = FALSE])
      mat_g2 <- as.matrix(mat[, barcode_g2, drop = FALSE])
      
      mean_g1 <- rowMeans(mat_g1, na.rm = TRUE)
      mean_g2 <- rowMeans(mat_g2, na.rm = TRUE)
      
      delta <- mean_g1 - mean_g2
      
      # ========== (5.2Calculate median differences==========
      
      if (anyNA(mat_g1) || anyNA(mat_g2)) {
        median_g1 <- matrixStats::rowQuantiles(mat_g1, probs = 0.5, na.rm = TRUE, drop = FALSE)
        median_g2 <- matrixStats::rowQuantiles(mat_g2, probs = 0.5, na.rm = TRUE, drop = FALSE)
        median_g1 <- as.numeric(median_g1)
        median_g2 <- as.numeric(median_g2)
      } else {
        median_g1 <- rowMedians(mat_g1)
        median_g2 <- rowMedians(mat_g2)
      }
      
      delta_median <- median_g1 - median_g2
      
      
      # ========== (5.3 Calculate pooled standard deviation (Pooled SD)==========
      n1 <- ncol(mat_g1)
      n2 <- ncol(mat_g2)
      
      var_g1 <- apply(mat_g1, 1, var, na.rm = TRUE)
      var_g2 <- apply(mat_g2, 1, var, na.rm = TRUE)
      
      pooled_sd <- sqrt(((n1 - 1) * var_g1 + (n2 - 1) * var_g2) / (n1 + n2 - 2))
      
      #Also calculate the standard deviation for each group separately
      sd_g1 <- sqrt(var_g1)
      sd_g2 <- sqrt(var_g2)
      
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
      
      
      colnames(metric_df)[2] <- paste0("delta_", metric_name)
      colnames(metric_df)[3] <- paste0("delta_median_", metric_name)
      colnames(metric_df)[4] <- paste0("pooled_sd_", metric_name)
      colnames(metric_df)[5] <- paste0("sd_", metric_name, "_g1")
      colnames(metric_df)[6] <- paste0("sd_", metric_name, "_g2")
      
      dt<- dplyr::left_join(dt, metric_df, by = "gene_id")
      
    }
    
  } else {
    warning(paste("样本", sample, "没有APA指标数据"))
  }
  
  
  #------------(6.Characterize DEAPA genes overlapping and non-overlapping with the reference DEAPA set--------

  consensus_genes <- anno.com.depa.lists[[sample]]
  temp.dt=subset(dt,dt$feature_id %in% consensus_genes$feature_id)
  
  #colnames(temp.dt)[1]="feature_id"
  temp.dt <- dplyr::left_join(consensus_genes, temp.dt %>% dplyr::select(-gene_id), 
                              by = "feature_id")
  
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
      
      method_genes <- data[[sample]][[tool]]  
      
      
      #overlap_genes <- intersect(method_genes$gene_id, unique(consensus_genes$gene_id))
      #non_overlap_genes <- setdiff(unique(consensus_genes$gene_id), method_genes$gene_id)
  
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

    
res.lists <- res.lists %>%
  map_depth(2, ~ .x %>% relocate(sample, tool,status, .before = 1))

saveRDS(res.lists,file = paste0(output,"/ref.deapa.gene.feture.rds"))
        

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


##rename methods
res$tool <- ifelse(
  !grepl("_bulk$", res$tool),  
  paste0(res$tool, "_sc"), 
  res$tool                 
)
 
saveRDS(res,file = paste0(output,"/ref.deapa.gene.feture_df.rds"))


###Plot: Grouped boxplots with significance tests comparing overlapping and non-overlapping DEAPA genes across methods------

###show the statistical characteristics of each method's corresponding APA index---------------------------------------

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

##Select APA index-based methods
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
    
    #Retain the mean differences of the corresponding APA index for each method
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
    
    #Retain the pooled sd of the corresponding APA index for each method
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
  
  
  ##Some APA genes are filtered out during sRUD calculation, 
  ##resulting in many NA values for the pooled SD of sRUD among non-overlapping reference DEAPA genes
  test=temp.data %>%
    group_by(tool,status) %>%
    summarise(
      total = n(),
      na_count = sum(is.na(value)),
      na_percentage = na_count / total * 100
    )
  
  
  cols=c("#638c70","#6378af")
  
  text.cols2 <- text.cols2[levels(temp.data$tool)]
  
  
  
  p=ggplot(temp.data, aes(x=tool , y=value, # y=abs(index),
                          color=status
                          #fill=DEAPA_type
  ))+
    
    # ---- Violin plot----
  geom_violin(
    width = 0.8,                
    alpha = 0.9,               
    # color = "#15191e",         
    linewidth = 0.6,           
    trim = FALSE,               
    scale = "width",           
    position = position_dodge(width = 0.9)
  ) +
    
    # -----Inner boxplot
    geom_boxplot(
      width = 0.3,               
      alpha = 0.8,                
      outlier.shape = 21,        
      outlier.size = 1,           
      outliers=F,
      #color="#15191e",
      linewidth = 0.5,
      #coef = 0,                
      position = position_dodge(width = 0.9)  
    ) +
    scale_color_manual(values =cols) + 
    #scale_fill_manual(values =cols) +  
    stat_boxplot(geom='errorbar',width=0.15,
                 #color="#15191e",
                 position = position_dodge(width = 0.9))+
    stat_compare_means(#ref.group = "non-overlap",  
      aes(group = status),     
      method = "wilcox.test", 
      label = "p.signif",
      #label = "p.format",        
      #label.x = 1.5,        
      show.legend = FALSE,  
      hide.ns = TRUE) +
    labs(
      x = "", 
      y = y.lab, 
      title = "" ,
      color="",
      fill = ""  
    )+
    p_theme+
    #guides(fill="none",
    #       color="none")+ 
    theme(legend.position = "top",
          axis.text.x = element_text(angle = 45,hjust=1,size=7,color = text.cols2),
          legend.title = element_text(size = 7),  
          #strip =FALSE, 
          strip.text.x = element_text(size=9),
          element_rect(fill = "grey"))
  
  
  topptx(p, filename = paste0("diff_apa.index_overlap.gene/",fig.name,"_overlap.gene.pptx"),
         width = 6, height = 6)
  
  print(p)
  graph2png(file=paste0("diff_apa.index_overlap.gene/",fig.name,"_overlap.gene.png") ,
            width=6,height=6)
  
  }


###---********4.Compare DEAPA genes identified by both pA-level and APA index-based methods with those identified only by pA-level methods*******-------
res=readRDS(paste0(output,"/ref.deapa.gene.feture_df.rds"))

head(res)

sub.res<- res %>%
  select(sample, tool,status,gene_id, DEAPA_type, pa.num,depa.num, delta_RUD, delta_sRUD, delta_RUP, delta_PSI, delta_wPSI,
         delta_median_RUD,delta_median_sRUD,delta_median_RUP,delta_median_PSI,delta_median_wPSI,
         pooled_sd_RUD,pooled_sd_sRUD,pooled_sd_RUP,pooled_sd_PSI,pooled_sd_wPSI) %>%
  distinct()

#（1）Characterize reference DEAPA genes missed by all five APA index-based methods-------

apa_methods <- c("RUP_sc","RUD_sc",  "sRUD_sc" ,"PSI_sc", "wPSI_sc")

#(a)Select genes missed by all five methods in each sample--------------
temp <- sub.res %>%
  filter(tool %in% apa_methods) %>%
  group_by(sample, gene_id) %>%
  summarise(
    all_non_overlap = all(status == "non_overlap", na.rm = TRUE),
    n_methods = n_distinct(tool, na.rm = TRUE),
    DEAPA_type = unique(DEAPA_type),
    .groups = "drop"
  ) %>%
  filter(all_non_overlap == TRUE, n_methods >= 5) 
#%>%select(sample, gene_id, DEAPA_type)

##Count DEAPA genes missed by all five APA index-based methods for each DEAPA type in each sample
type_by_sample <- temp %>%
  group_by(sample, DEAPA_type) %>%
  summarise(
    n_genes = n(),
    .groups = "drop"
  ) %>%
  arrange(sample, desc(n_genes))

print("按样本和DEAPA类型分组：")
print(type_by_sample,n=nrow(type_by_sample))

###Extract APA index statistics for these genes
temp.res <- sub.res[sub.res$tool %in% apa_methods,] %>%
  semi_join(temp, by = c("sample", "gene_id")) %>% 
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

#（b）Select reference DEAPA genes identified by all five APA index-based methods-------
temp2 <- sub.res %>%
  filter(tool %in% apa_methods) %>%
  group_by(sample, gene_id) %>%
  summarise(
    all_overlap = all(status == "overlap", na.rm = TRUE),
    n_methods = n_distinct(tool, na.rm = TRUE),
    DEAPA_type = unique(DEAPA_type),
    .groups = "drop"
  ) %>%
  filter(all_overlap == TRUE, n_methods >= 5) 
#%>%select(sample, gene_id, DEAPA_type)


##Count DEAPA genes identified by all five APA index-based methods for each DEAPA type in each sample
type_by_sample2 <- temp2 %>%
  group_by(sample, DEAPA_type) %>%
  summarise(
    n_genes = n(),
    .groups = "drop"
  ) %>%
  arrange(sample, desc(n_genes))

print("按样本和DEAPA类型分布：")
print(type_by_sample2,n=nrow(type_by_sample2))

###Extract APA index statistics for these genes
temp.res2 <- sub.res[sub.res$tool %in% apa_methods,] %>%
  semi_join(temp2, by = c("sample", "gene_id")) %>% 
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

##--(3)Plot mean pA usage under the two conditions-------------------------------
##Reference DEAPA genes missed by all five APA index-based methods--------------------------------------------
#Mouse_Sperm;ENSMUSG00000021203.15;Proximal and Distal DEPA
#Mouse_Sperm;ENSMUSG00000057069.7;Proximal and Middle DEPA
#Mouse_Sperm;ENSMUSG00000058717.8;Proximal DEPA
#Mouse_Sperm;ENSMUSG00000022619.5; Distal DEPA

#Mouse_Stem_Cell;ENSMUSG00000037331.15;Middle and Distal DEPA
#Mouse_Stem_Cell;ENSMUSG00000028207.18;Middle DEPA (multiple)
#Mouse_Stem_Cell：ENSMUSG00000043411.15；Middle DEPA


#genes=c("ENSMUSG00000021203.15","ENSMUSG00000057069.7","ENSMUSG00000058717.8","ENSMUSG00000022619.5",
#        "ENSMUSG00000037331.15","ENSMUSG00000028207.18","ENSMUSG00000043411.15")

##DEAPA genes identified by both pA-level methods and all five APA index-based methods--------------------------
#Mouse_Sperm;ENSMUSG00000009291.13;Proximal and Distal DEPA
#Mouse_Sperm;ENSMUSG00000063447.7;Proximal and Middle DEPA
#Mouse_Sperm;ENSMUSG00000018583.5;Proximal DEPA
#Mouse_Sperm;ENSMUSG00000022151.16; Distal DEPA
#Mouse_Sperm;ENSMUSG00000032594.11;Middle and Distal DEPA

#Mouse_Stem_Cell;ENSMUSG00000033991.9;Middle DEPA (multiple)
#Mouse_Stem_Cell：ENSMUSG00000061455.13；Middle DEPA

genes=c("ENSMUSG00000009291.13","ENSMUSG00000063447.7","ENSMUSG00000018583.5","ENSMUSG00000022151.16","ENSMUSG00000032594.11",
        "ENSMUSG00000033991.9","ENSMUSG00000061455.13")


#PAC data
pac.data=readRDS("D:/DEAPA/data/pac_data/new_all_Raw_data_pacds_filtered.rds")

anno.data=readRDS(paste0(output,"/ref.deapa.gene.feture_df.rds"))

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
 
  cols=c("#b7c5d6","#bba9c9")
  
}


if (sample == "Mouse_GFP") {
  pac@colData$condition[pac@colData$condition %in% c("F_SHSL")] <- "F-SH/F-SL"
  
}

###Extract PAC data for target genes in each sample--------------------------------------

anno=pac@anno[pac@anno$gene %in% gene,, drop = FALSE]
counts=pac@counts[row.names(anno),,drop = FALSE]

#target_extract <- extract_target_genes_from_PACds(
#  PACds =pac,
#  target_genes = gene,
#  gene_col = "gene",
#  peak_col = "peak",
#  keep_empty_sample = TRUE
#)

pacds=list()
pacds[["PACds_target"]][[sample]]=list(
    counts = counts,
    anno = anno
  )


#Sample grouping information
meta=pac@colData
meta$sample=sample
colnames(meta)=c("barcode","group","sample")

###---.Calculate mean usage of all pAs within each target gene under each condition--------------------------
##Note: Metadata must contain sample, group, and barcode columns (sample_col, group_col, barcode_col)
##pA annotations must contain peak_col, chr_col, coord_col, strand_col, and gene_col
res<- compute_sc_peak_usage_from_target_extract(
  target_extract = pacds,
  meta = meta,
  target_genes = gene,
  sample_col = "sample",
  group_col = "group",
  barcode_col = "barcode",
  groups=groups[[sample]], #Specify groups to display
  gene_col = "gene",
  peak_col = "peak",
  chr_col="chr",
  coord_col = "coord",
  strand_col = "strand"
)

##-Identify DEPAs detected by at least six methods in target genes for highlighting in plots----
head(anno.depa)

#Determine the relative position of each DEPA within its gene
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

colnames(anno.depa)[2:3]=c("peak","gene")


###--PLOT-------------------------------------------------------------

gene_usage_objs <- make_gene_usage_objects(
  sc_usage_res = res,
  target_genes = gene
)

p=plot_one_gene_peak_usage (
  usage_obj=gene_usage_objs[[gene]],
  target_pac_anno = anno.depa,
  target_pac_show="type",
  groups=groups[[sample]],
  groups_label=groups[[sample]],
  line_colors=cols, 
  spike_height = 0.55,
  sigma = 0.045,
  n_grid = 800,
  base_size = 8,
  show_y_title = TRUE,
  show_legend = TRUE,
  target_line_color = "red",
  show_target_stats = FALSE, 
  show_mean_usage = TRUE, 
  target_label_y = -0.2, 
  target_label_angle = 30
) 

topptx(p, filename = paste0("genes_coverage.plot/TP_genes/",gene,".pptx"),
       width = 6, height = 6)

print(p)
graph2png(file=paste0("genes_coverage.plot/TP_genes/",gene,".png") ,
          width=6,height=6)

message(crayon::green(paste0(sample, "_", gene, ": coverage plot finished!")))

}
