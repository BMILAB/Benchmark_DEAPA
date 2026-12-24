
###*****Load R package*****--------------------------------------------------
library(ggplot2)
library(eoffice)
#library(extrafont)
#library(pROC)
#library(UpSetR)
#library(GenomicFeatures)
#library(movAPA)
library(export)
library(rtracklayer)
library(wesanderson)
library(dplyr)
library(tidyr)
library(patchwork)
library(aplot)
library(RColorBrewer)
library(psych)
library(ggpubr)
library(cowplot) 
library(SummarizedExperiment)
library(Seurat)
library(cluster)

###output path----------------------------------------------------------------

output <- "D:/DEAPA/summary/Figure/summary"
if(!dir.exists(output)){
  dir.create(output)
}

setwd(output)

###*****1. run time and memory usage*********---------------------------------
res=read.csv("D:/DEAPA/summary/temp/summary_bench/run_time/task_metrics.csv")
head(res)

res<- res %>%
  mutate(
    method = case_when(
      method == "LABRAT" ~ "LABRAT_bulk",
      method == "Fisher_DEPA" ~ "fisher.test_DEPA_bulk",
      method == "Fisher_DEAPA" ~ "fisher.test_DEAPA_bulk",
      TRUE ~ method  
    )
  ) %>%
  mutate(
    method = str_remove(method, "_single$")
  ) %>%
  filter(
    method != "DE" & method != "DEX"
  )


res$method <- ifelse(
  !grepl("_bulk$", res$method), 
  paste0(res$method, "_sc"), 
  res$method                 
)

colnames(res)

res$mehtod=factor(res$method,levels=c("satuRn_sc","edgeR_sc","DTUrtle_sc","limma_sc","swish_sc",
  "satuRn_bulk_sc","edgeR_bulk","DTUrtle_bulk","limma_bulk","swish_bulk",
  "DEXSeq_bulk","DoubleExpSeq_bulk","rats_bulk","NBSplice_bulk","fisher.test_DEPA_bulk",
  "SCAPE_sc","PASTA_sc",
  "RUD_sc","sRUD_sc","RUP_sc","PSI_sc","wPSI_sc","LinearTD_sc","LABRAT_bulk","fisher.test_DEAPA_bulk"))

res$cells_per_group=res$cells /2

custom_breaks=unique(res$cells_per_group)

###(1.1)run time----------------------------------------------------------------
# Assign a point shape to each method
res$type <- ifelse(
  res$method %in% c("RUD_sc", "sRUD_sc", "RUP_sc", "PSI_sc", "wPSI_sc", 
                    "LinearTD_sc", "LABRAT_bulk", "fisher.test_DEAPA_bulk"), 
  "DEAPA gene", 
  "DEPA"
)

method_order <- unique(res$method)  
shape_for_method <- sapply(method_order, function(m) {
  if (!m %in% c("RUD_sc","sRUD_sc","RUP_sc","PSI_sc","wPSI_sc","LinearTD_sc","LABRAT_bulk","fisher.test_DEAPA_bulk")) {
    return(16)  
  } else {
    return(8)   
  }
})


shape_for_method <- shape_for_method[order(names(shape_for_method))]

test <- res[, c("dataset","method","peaks","genes","cells","elapsed_minutes","peak_rss_GB")]

###Calculate the runtime of each method at the maximum cell count for method ranking
method_order <- test %>%
  group_by(method) %>%
  filter(cells == max(cells)) %>%    
  summarise(max_time = max(elapsed_minutes), .groups = 'drop') %>%
  arrange(desc(max_time)) %>%        
  pull(method)                       


test <- test %>%
  mutate(method = factor(method, levels = method_order)) %>%
  arrange(method, desc(cells))



library(ggrepel)

label_data <- res %>%
  filter(cells_per_group == max(cells_per_group)) %>%
  mutate(run_time = elapsed_minutes / 60) %>%
  arrange(desc(elapsed_minutes)) %>%
  # Keep labels only for the top five methods
  slice_head(n = 5) 

p=ggplot(res, aes(x = cells_per_group, y = elapsed_minutes , color = method, shape = type)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 3
            # , shape = 16
             ) +
  scale_shape_manual(values = c("DEPA" = 16, 
                                "DEAPA gene" = 8))+
  geom_text_repel(
    data = label_data,
    aes(x = cells_per_group, y = elapsed_minutes, label = method), 
    #inherit.aes = FALSE,   
    size = 3,
    direction = "y",
    nudge_x = 200, 
    fontface = "bold",
    segment.size = 0.2,
    show.legend = FALSE
  ) +
  scale_color_manual(values = tool.col) +
  scale_x_continuous(
    breaks = custom_breaks, 
    limits = c(0, max(custom_breaks) * 1.1) 
  ) +
  guides(#color = "none",
         color = guide_legend(
           title = NULL,
           nrow = 3,          
          byrow = TRUE ,  
          override.aes = list(shape = shape_for_method)  
         ),
          shape = "none"  
         ) +
  labs(x = "Number of cells per group", y = "Run Time (min)")+
p_theme+
  theme(
    legend.position = "right",
    axis.text.x = element_text(angle = 0, hjust = 0.5,size=7),
    #axis.text.x = element_blank(),
    #axis.ticks.x = element_blank(),
    axis.text.x.top = element_blank(),     
    axis.ticks.x.top = element_blank(),   
    axis.line.x.top = element_blank(),
    plot.title = element_text(hjust = 0.5, size = 10, face = "bold"),
    legend.text = element_text(size = 6)
    
  )


topptx(p, filename = paste0("D:/DEAPA/summary/Figure/summary/run_time.pptx"), width = 9.5, height = 6)


print(p)
graph2png(file=paste0("D:/DEAPA/summary/Figure/summary/run_time.png") ,width=9.5,height=6)

##Extract the legend separately
legend_only <- get_legend(p)
sup=ggdraw(legend_only)
topptx(sup, filename = paste0("D:/DEAPA/summary/Figure/summary/run_time(legend).pptx"), width = 12, height = 4)


###(1.2)memory usage-------------------------------------------------------------

label_data <- res %>%
  filter(cells_per_group == max(cells_per_group)) %>%
  arrange(desc(peak_rss_GB)) %>%
  # Keep labels only for the top five methods
  slice_head(n = 5) 

test <- res[, c("dataset","method","peaks","genes","cells","elapsed_minutes","peak_rss_GB")]

###Calculate peak memory usage for each method at the maximum cell count for method ranking
method_order <- test %>%
  group_by(method) %>%
  filter(cells == max(cells)) %>%    
  summarise(max_mem = max(peak_rss_GB), .groups = 'drop') %>%
  arrange(desc(max_mem)) %>%         
  pull(method)                      


test <- test %>%
  mutate(method = factor(method, levels = method_order)) %>%
  arrange(method, desc(cells))

p=ggplot(res, aes(x = cells_per_group, y = peak_rss_GB , color = method, shape = type)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 3
             # , shape = 16
  ) +
  scale_shape_manual(values = c("DEPA" = 16, 
                                "DEAPA gene" = 8))+
  geom_text_repel(
    data = label_data,
    aes(label = method), 
    #inherit.aes = FALSE,   
    size = 3,
    direction = "y",
    nudge_x = 500, 
    fontface = "bold",
    segment.size = 0.2,
    show.legend = FALSE
  ) +
  scale_color_manual(values = tool.col) +
  scale_x_continuous(
    breaks = custom_breaks, 
    limits = c(0, max(custom_breaks) * 1.1) 
  ) +
  guides(color = "none",
   # color = guide_legend(
   #   title = NULL,
      # nrow = 5,          
      #  byrow = TRUE ,   
   #   override.aes = list(shape = shape_for_method)  
   # ),
     shape = "none"  
  ) +
  labs(x = "Number of cells per group", y = "Max memory (GB)")+
  p_theme+
  theme(
    legend.position = "right",
    axis.text.x = element_text(angle = 0, hjust = 0.5,size=7),
    #axis.text.x = element_blank(),
    #axis.ticks.x = element_blank(),
    axis.text.x.top = element_blank(),     
    axis.ticks.x.top = element_blank(),   
    axis.line.x.top = element_blank(),
    plot.title = element_text(hjust = 0.5, size = 10, face = "bold"),
    legend.text = element_text(size = 7)
    
  )


topptx(p, filename = paste0("D:/DEAPA/summary/Figure/summary/use_memory.pptx"), width = 7, height = 6)


print(p)
graph2png(file=paste0("D:/DEAPA/summary/Figure/summary/use_memory.png") ,width=7,height=6)


###*****2.Performance evaluation of DEPA detection*******--------------------------------------------


##(1)DEPA detection abundance score-------------------------------------------------------

sample.data <- read.csv("D:/DEAPA/summary/temp/fig1/depa.number.csv",header = T)

#DEPA significance criterion: padj < 0.05
sample.data=subset(sample.data,sample.data$group=="padj<0.05")

res <- sample.data %>%
  group_by(species, sample) %>%  
  mutate(
    max.num = max(depa.num),
    min.num = min(depa.num),
    score = ifelse(
      max.num == min.num,  
      0.5,
      (depa.num - min.num) / (max.num - min.num)  
    )
  ) %>%
  ungroup()

###Calculate the mean score across datasets within each species / across all datasets-----------------------------
res <- res %>%
  group_by(species, method) %>%  
  mutate(species.mean.score = mean(score, na.rm = TRUE)) %>% 
  ungroup() %>%
  #arrange(species,desc(mean.score))
  group_by( method) %>%  
  mutate(all.mean.score = mean(score, na.rm = TRUE)) %>%  
  ungroup()

write.csv(res,file="D:/DEAPA/summary/temp/summary_bench/depa.abundance.score.csv",row.names = FALSE)


#tool order--------------------------------------------------------------------

order= res %>% 
  group_by( method) %>%  
  summarise(all.mean.score = mean(score, na.rm = TRUE)) %>%  
  ungroup() %>%
  arrange(desc(all.mean.score))


res$species<-factor(res$species,
                         levels = c("Human","Mouse","Arabidopsis")
)

res$sample=factor(res$sample,
               levels= c("Human_Pbmc1","Human_Pbmc2","Human_Pbmc3","Human_Pbmc4","Human_Covid_Pbmc1","Human_Covid_Pbmc2",
                         "Mouse_Sperm","Mouse_T_Cell","Mouse_TIP","Mouse_Stem_Cell","Mouse_GFP",
                         "Arabidopsis1","Arabidopsis2"))

res$method=factor(res$method,
                       levels = rev(order$method))

text.cols2 <- text.cols2[levels(res$method)]

###Heatmap showing the results--------------------------------------------------------
col=colorRampPalette(c("#0f86a9","white","#fc8452"), alpha = TRUE)
col <- colorRampPalette(c("#5A827E","#FCF8E8","#ECB390"), alpha = TRUE)

lab="DEPA set size score"

p=ggplot(res, aes(x =sample, y =method, fill =score)) + #fill =-1*log10(p.adj)
  geom_tile(
    color = "#FAFAFA", 
    lwd = 0.8, 
    linetype = 1) + 
  #scale_fill_gradient2(low = '#3E4F94',
  #                     mid = 'white',
  #                     high = '#b5182b'
  #)+
  scale_fill_gradientn(
    colours = col(10))+  #col2(10)
  geom_text(aes(#label = sprintf("%.2f", round(score, 2))
    label = round(score, 2)),  
            size = 3, 
            color = "black") + 
  theme_minimal()+
  theme_bw()+
  labs(x=element_blank(),y=element_blank(),fill=lab) + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1,size = 7),
        axis.text.y = element_text(size = 7,color=text.cols2),
        legend.title = element_text(size = 7), 
        panel.grid = element_blank()        
        #axis.title.y = element_blank(),       
        #axis.text.y = element_blank(),         
        #axis.ticks.y = element_blank()         
  )

topptx(p, filename = paste0("score.heatmap/depa.num.score.pptx"), width = 7, height = 7.5)

print(p)
graph2png(file=paste0( "score.heatmap/depa.num.score",".png") ,width=7,height=7.5)


###(2)Precision, recall, and F1 score-----------------------------------------------------
#Precision/Recall/F1 score
mode="simple"
index="F1 score"
level="L6"

res=read.csv(paste0("D:/DEAPA/summary/temp/fig2/",mode,"/depa.res.csv"))

res$precision[is.na(res$precision)] <- 0

res$f1_score=ifelse(res$precision + res$recall == 0, 
                    0, 
                    2*(res$precision * res$recall) / (res$precision + res$recall))

##Calculate the mean precision, recall, and F1 score across datasets for each species / across all datasets-------------

input.data = res[which(res$level == level),]%>% 
  group_by(species,level,method)%>%
  mutate(species.mean.f1=mean(f1_score, na.rm = TRUE),
         species.mean.precision=mean(precision, na.rm = TRUE),
         species.mean.recall=mean(recall, na.rm = TRUE))%>%
  ungroup() %>%
  #arrange(desc(mean.precision))
  group_by(level,method)%>%
  mutate( mean.f1=mean(f1_score, na.rm = TRUE),
          mean.precision=mean(precision, na.rm = TRUE),
          mean.recall=mean(recall, na.rm = TRUE))%>%
  ungroup()

write.csv(input.data,file="D:/DEAPA/summary/temp/summary_bench/depa.res.csv",row.names = FALSE)

#tool order-----------------------------------------------------------------------
if(index=="F1 score"){
  
  #tool order
  order=res[which(res$level == level),]%>% 
    group_by(method)%>%
    summarise(mean.f1=mean(f1_score, na.rm = TRUE))%>%
    arrange(desc(mean.f1)) 
  
}else if(index=="Precision"){
  
  
  #tool order
  order=res[which(res$level == level),]%>% 
    group_by(method)%>%
    summarise(mean.precision=mean(precision, na.rm = TRUE))%>%
    arrange(desc(mean.precision)) 
  
}else if(index=="Recall"){
  
  #tool order
  order=res[which(res$level == level),]%>% 
    group_by(method)%>%
    summarise(mean.recall=mean(recall, na.rm = TRUE))%>%
    arrange(desc(mean.recall)) 
  
}


input.data$method=factor(input.data$method,
                         levels = rev(order$method))

input.data$sample <- factor(input.data$sample,
                            levels=c(
                                     "Human_Pbmc1","Human_Pbmc2","Human_Pbmc3","Human_Pbmc4","Human_Covid_Pbmc1","Human_Covid_Pbmc2",
                                     "Mouse_Sperm","Mouse_T_Cell","Mouse_TIP","Mouse_Stem_Cell","Mouse_GFP",
                                     "Arabidopsis1","Arabidopsis2")
)


text.cols2 <- text.cols2[levels(input.data$method)]

###Heatmap showing the results--------------------------------------------------------
col=colorRampPalette(c("#0f86a9","white","#fc8452"), alpha = TRUE)(10)
col <- colorRampPalette(c("#5A827E","#FCF8E8","#ECB390"), alpha = TRUE)(10)
#col <- colorRampPalette(c("#6378af", "white", "#d07787"), alpha = TRUE)

col=c("#3799bf","#0f86a9","#a7d3e3","#c4e4eb","#edf3f3",
      "#fdf3f2","#faebea","#f4d5d3","#f1b6b7","#ec9594")


if(index=="F1 score"){
  
  input.data$score=input.data$mean.f1
  
}else if(index=="Precision"){
  
  input.data$score=input.data$mean.precision
  
}else if(index=="Recall"){
  
  input.data$score=input.data$mean.recall
}



p=ggplot(input.data, aes(x =sample, y =method, fill =score)) + #fill =-1*log10(p.adj)
  geom_tile(
    color = "#FAFAFA", 
    lwd = 0.8, 
    linetype = 1) + 
  #scale_fill_gradient2(low = '#3E4F94',
  #                     mid = 'white',
  #                     high = '#b5182b'
  #)+
  scale_fill_gradientn(
    colours = col)+  #col2(10)
  geom_text(aes(#label = sprintf("%.2f", round(score, 2))
    label = round(score, 2)),  
    size = 3, 
    color = "black") + 
  theme_minimal()+
  theme_bw()+
  labs(x=element_blank(),y=element_blank(),fill=index) + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1,size = 7),
        axis.text.y = element_text(size = 7,color=text.cols2),
        legend.title = element_text(size = 7), 
        panel.grid = element_blank()        
        #axis.title.y = element_blank(),        
        #axis.text.y = element_blank(),         
        #axis.ticks.y = element_blank()         
  )

topptx(p, filename = paste0("score.heatmap/",index,".pptx"), width = 7, height = 7.5)

print(p)
graph2png(file=paste0( "score.heatmap/",index,".png") ,width=7,height=7.5)


###******3.Performance evaluation of DEAPA gene detection*******------------------------------------
###*
###*

##(1)DEAPA gene detection abundance score------------------------------------------------------------

sample.data <- read.csv("D:/DEAPA/summary/temp/fig3/deapa.number.csv",header = T)

#DEAPA gene significance criterion: padj < 0.05
sample.data=subset(sample.data,sample.data$group=="padj<0.05")

res <- sample.data %>%
  group_by(species, sample) %>%  
  mutate(
    max.num = max(deapa.num),
    min.num = min(deapa.num),
    score = ifelse(
      max.num == min.num,  
      0.5,
      (deapa.num - min.num) / (max.num - min.num)  
    )
  ) %>%
  ungroup()


###Calculate the mean score across datasets within each species / across all datasets---------------------------

res <- res %>%
  group_by(species, method) %>%  
  mutate(species.mean.score = mean(score, na.rm = TRUE)) %>% 
  ungroup() %>%
  #arrange(species,desc(mean.score))
  group_by( method) %>%  
  mutate(all.mean.score = mean(score, na.rm = TRUE)) %>%  
  ungroup()

write.csv(res,file="D:/DEAPA/summary/temp/summary_bench/deapa.abundance.score.csv",row.names = FALSE)


#tool order-----------------------------------------------------------------------------

order= res %>% 
  group_by( method) %>%  
  summarise(all.mean.score = mean(score, na.rm = TRUE)) %>% 
  ungroup() %>%
  arrange(desc(all.mean.score))


res$species<-factor(res$species,
                    levels = c("Human","Mouse","Arabidopsis")
)

res$sample=factor(res$sample,
                  levels= c("Human_Pbmc1","Human_Pbmc2","Human_Pbmc3","Human_Pbmc4","Human_Covid_Pbmc1","Human_Covid_Pbmc2",
                            "Mouse_Sperm","Mouse_T_Cell","Mouse_TIP","Mouse_Stem_Cell","Mouse_GFP",
                            "Arabidopsis1","Arabidopsis2"))

res$method=factor(res$method,
                  levels = rev(order$method))

text.cols2 <- text.cols2[levels(res$method)]

###Heatmap showing the results--------------------------------------------------------
col=colorRampPalette(c("#0f86a9","white","#fc8452"), alpha = TRUE)(10)
col <- colorRampPalette(c("#5A827E","#FCF8E8","#ECB390"), alpha = TRUE)(10)

lab="DEAPA set size score"

p=ggplot(res, aes(x =sample, y =method, fill =score)) + #fill =-1*log10(p.adj)
  geom_tile(
    color = "#FAFAFA", 
    lwd = 0.8, 
    linetype = 1) + 
  #scale_fill_gradient2(low = '#3E4F94',
  #                     mid = 'white',
  #                     high = '#b5182b'
  #)+
  scale_fill_gradientn(
    colours = col)+  
  geom_text(aes(#label = sprintf("%.2f", round(score, 2))
    label = round(score, 2)),  
    size = 3, 
    color = "black") + 
  theme_minimal()+
  theme_bw()+
  labs(x=element_blank(),y=element_blank(),fill=lab) + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1,size = 7),
        axis.text.y = element_text(size = 7,color=text.cols2),
        legend.title = element_text(size = 7), 
        panel.grid = element_blank()        
        #axis.title.y = element_blank(),        
        #axis.text.y = element_blank(),         
        #axis.ticks.y = element_blank()         
  )

topptx(p, filename = paste0("score.heatmap/deapa.num.score.pptx"), width = 7.5, height = 9)

print(p)
graph2png(file=paste0( "score.heatmap/deapa.num.score",".png") ,width=7.5,height=9)


###(2)Precision, recall, and F1 score-----------------------------------------------------
#Precision/Recall/F1 score
mode="simple"
index="Precision"
level="L9"

res=read.csv(paste0("D:/DEAPA/summary/temp/fig3/",mode,"/deapa.res.csv"))

res$precision[is.na(res$precision)] <- 0

res$f1_score=ifelse(res$precision + res$recall == 0, 
                    0, 
                    2*(res$precision * res$recall) / (res$precision + res$recall))

##Calculate the mean precision, recall, and F1 score across datasets for each species / across all datasets-------------

input.data = res[which(res$level == level),]%>% 
  group_by(species,level,method)%>%
  mutate(species.mean.f1=mean(f1_score, na.rm = TRUE),
         species.mean.precision=mean(precision, na.rm = TRUE),
         species.mean.recall=mean(recall, na.rm = TRUE))%>%
  ungroup() %>%
  #arrange(desc(mean.precision))
  group_by(level,method)%>%
  mutate( mean.f1=mean(f1_score, na.rm = TRUE),
          mean.precision=mean(precision, na.rm = TRUE),
          mean.recall=mean(recall, na.rm = TRUE))%>%
  ungroup()

write.csv(input.data,file="D:/DEAPA/summary/temp/summary_bench/deapa.res.csv",row.names = FALSE)

#tool order---------------------------------------------------------------------------------
if(index=="F1 score"){
  
  #tool order
  order=res[which(res$level == level),]%>% 
    group_by(method)%>%
    summarise(mean.f1=mean(f1_score, na.rm = TRUE))%>%
    arrange(desc(mean.f1)) 
  
}else if(index=="Precision"){
  
  
  #tool order
  order=res[which(res$level == level),]%>% 
    group_by(method)%>%
    summarise(mean.precision=mean(precision, na.rm = TRUE))%>%
    arrange(desc(mean.precision)) 
  
}else if(index=="Recall"){
  
  #tool order
  order=res[which(res$level == level),]%>% 
    group_by(method)%>%
    summarise(mean.recall=mean(recall, na.rm = TRUE))%>%
    arrange(desc(mean.recall)) 
  
}


input.data$method=factor(input.data$method,
                         levels = rev(order$method))

input.data$sample <- factor(input.data$sample,
                            levels=c(
                              "Human_Pbmc1","Human_Pbmc2","Human_Pbmc3","Human_Pbmc4","Human_Covid_Pbmc1","Human_Covid_Pbmc2",
                              "Mouse_Sperm","Mouse_T_Cell","Mouse_TIP","Mouse_Stem_Cell","Mouse_GFP",
                              "Arabidopsis1","Arabidopsis2")
)

text.cols2 <- text.cols2[levels(input.data$method)]

###Heatmap showing the results--------------------------------------------------------
col=colorRampPalette(c("#0f86a9","white","#fc8452"), alpha = TRUE)(10)
col <- colorRampPalette(c("#5A827E","#FCF8E8","#ECB390"), alpha = TRUE)(10)
#col <- colorRampPalette(c("#6378af", "white", "#d07787"), alpha = TRUE)

col=c("#3799bf","#0f86a9","#a7d3e3","#c4e4eb","#edf3f3",
      "#fdf3f2","#faebea","#f4d5d3","#f1b6b7","#ec9594")


if(index=="F1 score"){
  
  input.data$score=input.data$mean.f1
  
}else if(index=="Precision"){
  
  input.data$score=input.data$mean.precision
  
}else if(index=="Recall"){
  
  input.data$score=input.data$mean.recall
}


p=ggplot(input.data, aes(x =sample, y =method, fill =score)) + #fill =-1*log10(p.adj)
  geom_tile(
    color = "#FAFAFA", 
    lwd = 0.8, 
    linetype = 1) + 
  #scale_fill_gradient2(low = '#3E4F94',
  #                     mid = 'white',
  #                     high = '#b5182b'
  #)+
  scale_fill_gradientn(
    colours = col)+  #col2(10)
  geom_text(aes(#label = sprintf("%.2f", round(score, 2))
    label = round(score, 2)),  
    size = 3, 
    color = "black") +
  theme_minimal()+
  theme_bw()+
  labs(x=element_blank(),y=element_blank(),fill=index) + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1,size = 7),
        axis.text.y = element_text(size = 7,color=text.cols2),
        legend.title = element_text(size = 7), 
        panel.grid = element_blank()        
        #axis.title.y = element_blank(),        
        #axis.text.y = element_blank(),         
        #axis.ticks.y = element_blank()         
  )

topptx(p, filename = paste0("score.heatmap/",index,"_deapa.pptx"), width = 7.5, height = 9)

print(p)
graph2png(file=paste0( "score.heatmap/",index,"_deapa.png") ,width=7.5,height=9)


###3.Summary of Performance Metrics----------------------
##(1)Calculate the average values of the evaluation metrics--------------------
path.lists=list()
path.lists[["depa.number"]]="D:/DEAPA/summary/temp/summary_bench/depa.abundance.score.csv"
path.lists[["depa.accuracy"]]="D:/DEAPA/summary/temp/summary_bench/depa.res.csv"

path.lists[["deapa.number"]]="D:/DEAPA/summary/temp/summary_bench/deapa.abundance.score.csv"
path.lists[["deapa.accuracy"]]="D:/DEAPA/summary/temp/summary_bench/deapa.res.csv"

temp.res=data.frame(method=c("edgeR","edgeR","limma","limma","Swish","Swish","DTUrtle","DTUrtle","satuRn","satuRn",
                             "DEXSeq","DoubleExpSeq","RATs","NBSplice","SCAPE","PASTA","fisher.test",
                             "RUP","RUD","sRUD","PSI","wPSI","LinearTD","LABRAT","fisher.test"),
                    `Applicable data`=c("Bulk","Single-cell","Bulk","Single-cell","Bulk","Single-cell","Bulk","Single-cell","Bulk","Single-cell",
                                        "Bulk","Bulk", "Bulk","Bulk","Single-cell","Single-cell","Bulk", 
                                        "Single-cell","Single-cell","Single-cell","Single-cell","Single-cell","Single-cell",
                                        "Bulk", "Bulk"),
                    `Analysis type`=c(rep("DEPA",17),rep("DEAPA",8)),
                    `Code language`=c(rep("R",23),"Python","R")
                    
                    
)

temp.res <- temp.res %>%
  mutate(id = case_when(
    method == "fisher.test" & `Analysis.type` == "DEPA" ~ paste0(method, "_DEPA_bulk"),
    method == "fisher.test" & `Analysis.type` == "DEAPA" ~ paste0(method, "_DEAPA_bulk"),
    `Applicable.data` == "Single-cell" ~ paste0(method, "_sc"),
    `Applicable.data` == "Bulk" ~ paste0(method, "_bulk"),
    TRUE ~ method
  ))%>%
  mutate(id = case_when(
    id == "Swish_sc" ~ "swish_sc",
    id == "Swish_bulk" ~ "swish_bulk",
    id == "RATs_bulk" ~ "rats_bulk",
    TRUE ~ id
  ))


indexs=names(path.lists)

res.lists=list()
mean.res.lists=list()

for(i in 1:4){
  
  index=indexs[i]
  
  if(i==1){
    data=read.csv(path.lists[[index]])
    
    mean.res<- data %>%
      group_by(method) %>%  
      summarise(depa_mean.score = mean(score, na.rm = TRUE)) %>%  
      ungroup() %>%
      mutate(depa_number.rank = rank(-depa_mean.score, ties.method = "min"))%>%
      arrange(depa_number.rank) 
    
    colnames(mean.res)[1]="id"
    
    
  }else if(i==2){
    data=read.csv(path.lists[[index]])
    
    
    mean.res<- data %>%
      group_by(method)%>%
      summarise(depa_mean.precision=mean(precision, na.rm = TRUE),
                depa_mean.recall=mean(recall, na.rm = TRUE),
                depa_mean.f1=mean(f1_score, na.rm = TRUE))%>%
      ungroup()%>%
      mutate(
              depa_precision.rank= rank(- depa_mean.precision,ties.method = "min"),
              depa_recall.rank= rank(- depa_mean.recall,ties.method = "min"),
              depa_f1.rank= rank(- depa_mean.f1,ties.method = "min")
              )
    
    colnames(mean.res)[1]="id" 
    
  }else if(i==3){
    
    data=read.csv(path.lists[[index]])
    
    mean.res<- data %>%
      group_by(method) %>%  
      summarise(deapa_mean.score = mean(score, na.rm = TRUE)) %>%  
      ungroup() %>%
      mutate(deapa_number.rank = rank(-deapa_mean.score, ties.method = "min"))%>%
      arrange(deapa_number.rank) 
    
    colnames(mean.res)[1]="id"
    
  }else if(i==4){
    data=read.csv(path.lists[[index]])
    
    mean.res<- data %>%
      group_by(method)%>%
      summarise(deapa_mean.precision=mean(precision, na.rm = TRUE),
                deapa_mean.recall=mean(recall, na.rm = TRUE),
                deapa_mean.f1=mean(f1_score, na.rm = TRUE))%>%
      ungroup()%>%
      mutate(
        deapa_precision.rank= rank(- deapa_mean.precision,ties.method = "min"),
        deapa_recall.rank= rank(- deapa_mean.recall,ties.method = "min"),
        deapa_f1.rank= rank(- deapa_mean.f1,ties.method = "min")
      )
    
    colnames(mean.res)[1]="id"
  }
  
  temp.res=left_join(temp.res,mean.res,by="id") 
  
  res.lists[[index]]=data   
  mean.res.lists[[index]]=mean.res
  
  message(paste0("Calculation ",index," ranking"))
}


saveRDS( res.lists,file="D:/DEAPA/summary/temp/summary_bench/res.lists.rds")
saveRDS( mean.res.lists,file="D:/DEAPA/summary/temp/summary_bench/mean.res.lists.rds")
write.csv(temp.res,file="D:/DEAPA/summary/temp/summary_bench/summary.res.csv",row.names = FALSE)


##(2)plot------------------------------------------
library(funkyheatmap)

#Rank methods based on weighted rankings-------------------------------------------
order=temp.res %>%
  select(1:5,contains("rank")) %>%
  rowwise() %>% 
  mutate(
    depa.rank =  if_else(
      all(is.na(c(depa_number.rank, depa_precision.rank, depa_recall.rank, depa_f1.rank))),
      NA_real_,
      weighted.mean(
      c(depa_number.rank, depa_precision.rank, depa_recall.rank,depa_f1.rank),
      c(0.1,0.3, 0.3, 0.3),
      na.rm = TRUE
    )),
    deapa.rank = if_else(
      all(is.na(c(deapa_number.rank, deapa_precision.rank, deapa_recall.rank, deapa_f1.rank))),
      NA_real_,
      weighted.mean(
      c(deapa_number.rank, deapa_precision.rank, deapa_recall.rank,deapa_f1.rank),
      c(0.1,0.3, 0.3, 0.3),
      na.rm = TRUE
    ))
    )%>%
  #select( method,group,mean.rank)%>%
 
  group_by(Analysis.type) %>%
  arrange(deapa.rank,
           depa.rank 
          #,.by_group = TRUE
          ) %>%
  ungroup()

#Rank methods based on weighted evaluation scores--------------------------------------
order2=temp.res %>%
  select(1:5,!contains("rank")) %>%
  rowwise() %>% 
  mutate(
    depa.score =  if_else(
      all(is.na(c(depa_mean.score, depa_mean.precision, depa_mean.recall, depa_mean.f1))),
      NA_real_,
      weighted.mean(
        c(depa_mean.score, depa_mean.precision, depa_mean.recall, depa_mean.f1),
        c(0.1,0.3, 0.3, 0.3),
        na.rm = TRUE
      )),
    deapa.score = if_else(
      all(is.na(c(deapa_mean.score, deapa_mean.precision, deapa_mean.recall, deapa_mean.f1))),
      NA_real_,
      weighted.mean(
        c(deapa_mean.score, deapa_mean.precision, deapa_mean.recall, deapa_mean.f1),
        c(0.1,0.3, 0.3, 0.3),
        na.rm = TRUE
      ))
  )%>%
  #select( method,group,mean.rank)%>%
  
  group_by(Analysis.type) %>%
  arrange(desc(deapa.score),
          desc(depa.score) 
          #,.by_group = TRUE
  ) %>%
  ungroup() %>%
  mutate(
   
    deapa.score.rank = ifelse(!is.na(deapa.score), dense_rank(desc(deapa.score)), NA),
    depa.score.rank = ifelse(!is.na(depa.score), dense_rank(desc(depa.score)), NA)
  )


data=temp.res

loc=match(data$id,order$id)
table(is.na(loc))
data$depa.rank=order$depa.rank[loc]
data$deapa.rank=order$deapa.rank[loc]

loc=match(data$id,order2$id)
table(is.na(loc))
data$depa.score=order2$depa.score[loc]
data$depa.score.rank=order2$depa.score.rank[loc]

data$deapa.score=order2$deapa.score[loc]
data$deapa.score.rank=order2$deapa.score.rank[loc]


##Define grouping information for IDs------------------------------------------------------------
row_info<- data %>%
  mutate(
    id = id,  
    group = case_when(
      Analysis.type =="DEPA" ~ "DTU",
      Analysis.type =="DEAPA" ~ "DEAPA",
      TRUE ~ NA_character_  
    )
  ) %>%
  select(id, group)


row_groups <- 
  row_info %>% 
  transmute(  
    group, 
    Group = case_when( 
      group == "DTU" ~ "DEPA methods", 
      #TRUE ~ paste0(stringr::str_to_title(group), " methods") 
      group == "DEAPA" ~ "DEAPA methods"
    ) 
  ) %>% 
  unique()


##column_info: Define column information, including the columns to display and their attributes----------------
#group: Column group
#id: Column name in the data
#name: Display name in the plot
#geom: Geometric representation, with options "funkyrect", "circle", "rect", "bar", "pie", "text", or "image"

data=data %>%
  select(-method) %>%
  select(id,everything())

data$depa.score=round(data$depa.score,2)
data$deapa.score=round(data$deapa.score,2)

need.col=c(
  data %>% select(-contains("rank")) %>% colnames(),
  "depa.rank",
  "deapa.rank"
)

#need.col=c(need.col[1:8],"depa.rank",need.col[9:12],"deapa.rank")
need.col=c(need.col[1:8],"depa.score","depa.score",need.col[9:12],"deapa.score","deapa.score")

column_info=data.frame(id= need.col,
                       name=c("","Code language","Applicable data","Analysis type",
                              "Abundance score of DEPA","Precision","Recall","F1 score","Overall score","",
                              "Abundance score of DEAPA","Precision","Recall","F1 score","Overall score",""),
                       group=c("name","name","name","name",
                               "DEPA identification","DEPA identification","DEPA identification","DEPA identification",
                               "DEPA identification","DEPA identification",
                               "DEAPA identification","DEAPA identification","DEAPA identification",
                               "DEAPA identification","DEAPA identification","DEAPA identification"),
                       #geom=c("text","text","text","text",
                       #       "circle","circle","circle","circle",
                       #       "circle","circle","circle","circle"),
                       
                       geom=c("text","text","text","text",
                                     "funkyrect","funkyrect","funkyrect","funkyrect","bar","text",
                                    "funkyrect","funkyrect","funkyrect","funkyrect","bar","text"),
                       palette=c(NA,"legend.col","legend.col","legend.col",
                                 "DEPA_Score","DEPA_Score","DEPA_Score","DEPA_Score","DEPA_Score","DEPA_Score",
                                 "DEAPA_Score","DEAPA_Score","DEAPA_Score","DEAPA_Score","DEAPA_Score","DEAPA_Score")
)

column_info=as_tibble(column_info)
options=list(lst( legend = FALSE),lst( legend = FALSE),lst( legend = FALSE),lst( legend = FALSE),
             lst( legend = TRUE),lst( legend = FALSE),lst( legend = FALSE),lst( legend = FALSE),
             lst( legend = FALSE),lst( legend = FALSE),lst( legend = FALSE),lst( legend = FALSE))


legend=c(FALSE,FALSE,FALSE,FALSE,
         TRUE,TRUE,TRUE,TRUE,
         FALSE,FALSE,FALSE,FALSE)


##palettes:Set colors for different groups--------------------------------------------------

col1=c("#fdeae0","#fad6c6","#f7bfa9","#f3a387","#f0896a")
col2=c("#f1fae0","#e4f1cc","#d2e3b7","#bad19c","#91af71")
col3=c("#c3edfc","#a4ddf8","#8bcbf1","#65b0e8","#498ac7")
col4=c("#edeff1","#d0d8dc","#afbec4","#91a4ae","#77919d")
col5=c("#d8f5e6","#bbe3d1","#9dc8b9","#77a69a","#558c83")
grey<- c("#f0f0f0", "#d9d9d9", "#bdbdbd", "#969696", "#737373", "#525252", "#252525")

col2=rev(c("#f0f9e8","#daf1d6","#c5e8c5","#addfbe","#94d6c1","#7bccc4",
      "#64bbc7","#4eacc9","#3796c4","#1f7fb8","#0868ac"))

col3=rev(c("#832440","#9b3f5c","#b25f79","#c87d98","#dda1be","#ebcce2","#ffdeeb","#fff0f6"))



palettes <- list(
  DEPA_Score = col2,
  DEAPA_Score = col3,
  legend.col=grey
)


##Legend settings

legends <- list(
  list(
    geom = "funkyrect",
    palette = "legend.col",
    title = "Score"
    
  ),
  
  list(
    palette = "DEPA_Score",
    enabled=FALSE 
    
  ),
  list(
    #geom = "bar",
    palette = "DEAPA_Score",
    enabled=FALSE
    
  )
)

##column_groups:Define grouping information for column names------------------------------------------

column_groups=data.frame(group=c("name","name","name","name",
                                 "DEPA identification","DEPA identification","DEPA identification","DEPA identification",
                                 "DEPA identification","DEPA identification",
                                 
                                 "DEAPA identification","DEAPA identification","DEAPA identification",
                                 "DEAPA identification","DEAPA identification","DEAPA identification"),
                         Category=rep("\n", times =16 ),
                         Experiment=c("Method","Method","Method","Method",
                                      "DEPA\nidentification","DEPA\nidentification","DEPA\nidentification",
                                      "DEPA\nidentification","DEPA\nidentification","DEPA\nidentification",
                                      "DEAPA\nidentification","DEAPA\nidentification","DEAPA\nidentification",
                                      "DEAPA\nidentification","DEAPA\nidentification","DEAPA\nidentification"),
                         
                         palette=c(NA,"legend.col","legend.col","legend.col",
                                   "DEPA_Score","DEPA_Score","DEPA_Score","DEPA_Score","DEPA_Score","DEPA_Score",
                                   "DEAPA_Score","DEAPA_Score","DEAPA_Score","DEAPA_Score","DEAPA_Score","DEAPA_Score")
                         
)


p=funky_heatmap(
  data = data,
  column_info = column_info,
  column_groups = column_groups,
  row_groups = row_groups,
  row_info = row_info,
  legends=legends,
  palettes = palettes
  #position_args = position_arguments(col_annot_offset = 1.5)
)

print(p)

topptx(p, filename = paste0("score.heatmap/summary.res_overall.score",".pptx"), width = 14, height = 12)
graph2png(file=paste0("score.heatmap/summary.res_overall.score",".png"),width=14,height=12)


