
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
library(crayon)

#source("D:/DEAPA/code/DTU.function.R")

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
fig.path <- "D:/DEAPA/summary/Figure/fig3"
if(!dir.exists(fig.path)){
  dir.create(fig.path)
}

setwd(fig.path)

###output--------------------------------------------------------------
output <- "D:/DEAPA/summary/temp/fig3"
if(!dir.exists(output)){
  dir.create(output)
}

#setwd(output)

###Integrate results -------------------------------------------------------------

samples=c("Mouse_Sperm","Mouse_T_Cell","Mouse_TIP","Mouse_Stem_Cell","Mouse_GFP",
          "Human_Pbmc1","Human_Pbmc2","Human_Pbmc3","Human_Pbmc4","Human_Covid_Pbmc1","Human_Covid_Pbmc2",
          "Arabidopsis1","Arabidopsis2")

tool.lists=c("satuRn","edgeR","DTUrtle","limma","swish",
             "satuRn_bulk","edgeR_bulk","DTUrtle_bulk","limma_bulk","swish_bulk",
             "DEXSeq_bulk","DoubleExpSeq_bulk","rats_bulk","NBSplice_bulk","fisher.test_DEPA_bulk",
             "SCAPE","PASTA",
             "RUD","sRUD","RUP","PSI","wPSI","LinearTD","LABRAT_bulk","fisher.test_DEAPA_bulk")
#,"DEX","DE")

data=readRDS("D:/DEAPA/data/LABRAT_FisherTest_Res.rds")
names(data)

all.data=readRDS("D:/DEAPA/data/DEAPA_res/all_DEAPA_data.rds")

for(i in 1: length(samples)){
  sample=samples[i]
  
  if(sample == "Human_Covid_Pbmc1") {
    temp.data = data[["Human_Covid_Pbmc2"]]
    temp.data <- lapply(temp.data, function(df) {
      if("dataset" %in% colnames(df)) {  
        df$dataset <- "Human_Covid_Pbmc1"
      }
      return(df)
    })
    
  } else if(sample == "Human_Covid_Pbmc2") {
    temp.data = data[["Human_Covid_Pbmc1"]]
    temp.data <- lapply(temp.data, function(df) {
      if("dataset" %in% colnames(df)) {  
        df$dataset <- "Human_Covid_Pbmc2"
      }
      return(df)
    })
    
  } else {
    temp.data = data[[sample]]
  }
  
  all.data[[sample]][["LABRAT_bulk"]]=temp.data[["LABRAT"]]
  all.data[[sample]][["fisher.test_DEAPA_bulk"]]=temp.data[["Fisher"]]
  all.data[[sample]] = all.data[[sample]][!names(all.data[[sample]]) %in% c("DEX","DE","LABRAT")]
 
  
}

names( all.data[[1]])


saveRDS(all.data,file="D:/DEAPA/data/DEAPA_res/new.all_DEAPA_data.rds")


####*************I.Number and consistency of DEAPA identification**************#######################


##1. Number of identified DEAPA genes----------------------------------------------------------------

deapa.data=readRDS("D:/DEAPA/data/DEAPA_res/new.all_DEAPA_data.rds")
data=readRDS("D:/DEAPA/data/DEPA_res/all_data.rds")

samples=c("Mouse_Sperm","Mouse_T_Cell","Mouse_TIP","Mouse_Stem_Cell","Mouse_GFP",
          "Human_Pbmc1","Human_Pbmc2","Human_Pbmc3","Human_Pbmc4","Human_Covid_Pbmc1","Human_Covid_Pbmc2",
          "Arabidopsis1","Arabidopsis2")
tool.lists=c("satuRn","edgeR","DTUrtle","limma","swish",
             "satuRn_bulk","edgeR_bulk","DTUrtle_bulk","limma_bulk","swish_bulk",
             "DEXSeq_bulk","DoubleExpSeq_bulk","rats_bulk","NBSplice_bulk","fisher.test_DEPA_bulk",
             "SCAPE","PASTA",
             "RUD","sRUD","RUP","PSI","wPSI","LinearTD","LABRAT_bulk","fisher.test_DEAPA_bulk")
             #,"DEX","DE")

sub.tool.lists=c("satuRn","edgeR","DTUrtle","limma","swish",
                 "satuRn_bulk","edgeR_bulk","DTUrtle_bulk","limma_bulk","swish_bulk",
                 "DEXSeq_bulk","DoubleExpSeq_bulk","rats_bulk","NBSplice_bulk","fisher.test_DEPA_bulk",
                 "SCAPE","PASTA")


sample.data=data.frame()
data.lists=list()
for(i in 1: length(samples)){
  
  sample=samples[i]
  
  species <- ifelse(i %in% 1:5, "Mouse",
                    ifelse(i %in% 6:11, "Human",
                           ifelse(i %in% 11:13, "Arabidopsis",NA)))
  
  
  #tool.lists=names(data[[sample]])
  
  #data.lists[[sample]]=list()
  for(j in 1: length(tool.lists)){
    tool=tool.lists[[j]]
    
    used.data<- ifelse(tool %in% c("satuRn","edgeR","DTUrtle","limma","swish"  ), "Single-cell",
                       ifelse(tool %in% c("DEXSeq_bulk","satuRn_bulk","edgeR_bulk","DoubleExpSeq_bulk","DTUrtle_bulk",
                                          "limma_bulk","rats_bulk","NBSplice_bulk","swish_bulk",
                                          "fisher.test_DEPA_bulk","LABRAT_bulk","fisher.test_DEAPA_bulk"), "Bulk",
                              ifelse(tool %in% c("SCAPE","PASTA"), "Single-cell",
                                     ifelse(tool %in% c("RUD","sRUD","RUP","PSI","wPSI","LinearTD"), "Single-cell", NA))
                       ))
    
    level<- ifelse(tool %in% sub.tool.lists, "DEPA",
                   ifelse(tool %in% c("RUD","sRUD","RUP","PSI","wPSI",
                                      "LinearTD","LABRAT_bulk","fisher.test_DEAPA_bulk"), "DEAPA gene", NA))
 
 ######Process DEPA data: genes with identified DEPAs are considered DEAPA genes.     
       
if(tool %in% sub.tool.lists){
  
  temp.data=data[[sample]][[tool]]
 
  temp.data <- temp.data %>%
    separate(peak, into = c("chr", "coord", "strand"), sep = ":", remove = FALSE)%>%
    mutate(
      coord = as.numeric(coord))
  
  temp.data <- temp.data %>%
    group_by(gene_id) %>%
    mutate(
      #DEAPA.gene = ifelse(any(change == "sig"), TRUE, FALSE),
      pa.num = n(), 
      depa.num = sum(padj < 0.05, na.rm = TRUE),  
      rank = ifelse(
        strand == "+",  
        rank(coord, ties.method = "first"),  
        rank(-coord, ties.method = "first")  
      ),
      label = paste0(gene_id, "_pA", rank)  
      
    ) %>%
    ungroup() %>%
    arrange(gene_id, rank)
  
  #temp.data= temp.data[!is.na(deapa$log2FC) | !is.na(temp.data$padj), ]
  temp.data= temp.data[!is.na(temp.data$padj), ]
  
  #Select the DEPA with the most significant p-value for each gene
  temp.data <- temp.data %>%
    group_by(gene_id) %>%              
    arrange( padj, desc(rank), .by_group = TRUE) %>%  
    slice_head(n = 1) %>%                                          
    ungroup() 
  
  temp.data<-temp.data %>%
    arrange(padj)
  
  temp.data=temp.data[,c("gene_id","peak","padj","label","pa.num","depa.num")]
  
  
} else if (tool %in% setdiff( tool.lists,sub.tool.lists)){ 
  
  ####Process gene-level DEAPA detection results 
  
 temp.data=deapa.data[[sample]][[tool]] 
 
 if (tool == "LABRAT_bulk") {
   row.names(temp.data) <- temp.data$gene_id
   
 } else if (tool == "fisher.test_DEAPA_bulk") {
   temp.data$gene_id <- temp.data$gene
   row.names(temp.data) <- temp.data$gene_id
   
 } else {
   temp.data$gene_id <- row.names(temp.data)
 }
 
 
 ##Count the original number of pA sites for each gene
 ref.data=data[[sample]][["satuRn"]]
 ref.data<- ref.data %>%
   group_by(gene_id) %>%
   summarise(
     pa.num = n(),  
     .groups = 'drop'   
   ) %>%
   arrange(desc(pa.num))
 
 loc=match(temp.data$gene_id,ref.data$gene_id)
 if (any(is.na(loc))) {
   stop("存在未匹配的gene_id")
 }else if(length(loc)==0){
   warning(paste0(tool," (",sample,")",": DEPA的数量为0或gene_id完全不匹配"))
 }
 
 
 temp.data$pa.num=ref.data$pa.num[loc]
 temp.data$depa.num=NA
 temp.data$label=NA
 
 #temp.data=temp.data[,c("gene_id","padj","label","pa.num","depa.num")]
 
 temp.data<-temp.data %>%
   arrange(padj)
  
  }
 

    #Filter significant DEAPA events (padj < 0.05/padj < 0.01)
    data.lists[["all"]][[sample]][[tool]]=temp.data
    data.lists[["padj_0.1"]][[sample]][[tool]]=temp.data[!is.na(temp.data$padj) & temp.data$padj < 0.1, ]
    data.lists[["padj_0.05"]][[sample]][[tool]]=temp.data[!is.na(temp.data$padj) & temp.data$padj < 0.05, ]
    data.lists[["padj_0.01"]][[sample]][[tool]]=temp.data[!is.na(temp.data$padj) & temp.data$padj < 0.01, ]
    
    
    if (tool %in% sub.tool.lists){
      
      temp=data.frame(species=species,
                      sample=sample,
                      method=tool,
                      used.data=used.data,
                      level=level,
                      gene.num=length(unique(data[[sample]][[tool]]$gene_id)),
                      group=c("padj<0.1","padj<0.05","padj<0.01"),
                      deapa.num=c(nrow(data.lists[["padj_0.1"]][[sample]][[tool]]),
                                  nrow(data.lists[["padj_0.05"]][[sample]][[tool]]),
                                  nrow(data.lists[["padj_0.01"]][[sample]][[tool]]))
      )
      
    } else if( tool %in% setdiff( tool.lists,sub.tool.lists)){
      
      temp=data.frame(species=species,
                      sample=sample,
                      method=tool,
                      used.data=used.data,
                      level=level,
                      gene.num=nrow(deapa.data[[sample]][[tool]] ),
                      group=c("padj<0.1","padj<0.05","padj<0.01"),
                      deapa.num=c(nrow(data.lists[["padj_0.1"]][[sample]][[tool]]),
                                 nrow(data.lists[["padj_0.05"]][[sample]][[tool]]),
                                 nrow(data.lists[["padj_0.01"]][[sample]][[tool]]))
                     # check.names = FALSE
      ) 
      
    }
    
    sample.data=rbind(sample.data,temp)
    
    print((paste("(",sample,")",tool,"检测的DEAPA数(padj < 0.05):", nrow(data.lists[["padj_0.05"]][[sample]][[tool]]))))
    
  }
}

##rename the name of method
sample.data$method <- ifelse(
  !grepl("_bulk$", sample.data$method),  
  paste0(sample.data$method, "_sc"), 
  sample.data$method                 
)


write.csv(sample.data,file = paste0("D:/DEAPA/summary/temp/fig3/deapa.number.csv"),row.names = FALSE)
saveRDS(data.lists,file=paste0("D:/DEAPA/summary/temp/fig3/deapa_res.rds"))

##(1)plot1:deapa number---------------------------------------------------------
legend.data=readRDS("D:/DEAPA/summary/temp/fig1/sample_legend_bar_annotation.rds")

data=sample.data[sample.data$group=="padj<0.05",]

data$species <- factor(data$species,
                       levels= c("Human","Mouse","Arabidopsis"))

###Order methods based on the total/mean number of identified DEAPA genes
tool.order <- data %>%
  group_by(method) %>%
  summarize(total_deapa = sum(deapa.num),
         mean.deapa.num = mean(deapa.num, na.rm = TRUE),
         .groups = 'drop') %>%
  arrange(species,desc(mean.deapa.num))


##Order samples based on the mean number of DEAPA genes identified by all methods
sample.order<- data %>%
  group_by(species, sample) %>%
  summarize(
    mean.deapa.num = mean(deapa.num, na.rm = TRUE),
    .groups = 'drop'
  ) %>%
  arrange(species,desc(mean.deapa.num))



data$method=factor(data$method,
                   levels = rev(unique(tool.order$method)),
                   labels =rev(unique(tool.order$method))
)

data$sample=factor(data$sample,
                   levels= c("Human_Pbmc1","Human_Pbmc2","Human_Pbmc3","Human_Pbmc4","Human_Covid_Pbmc1","Human_Covid_Pbmc2",
                             "Mouse_Sperm","Mouse_T_Cell","Mouse_TIP","Mouse_Stem_Cell","Mouse_GFP",
                             "Arabidopsis1","Arabidopsis2"))
#sample.data$sample=factor(sample.data$sample,
#                          levels = sample.order$sample)


text.cols2 <- text.cols2[levels(data$method)]


strip_colors <- ggh4x::strip_themed(
  text_y = lapply(unname(text.cols2), function(col) {
    element_text(size = 8, angle = 0, color = col)
  })
)


p1<- ggplot(data=data, 
            aes(x=sample, y=deapa.num, group=sample,fill=sample)) +
  geom_bar(stat="identity")+
  p_theme+
  labs(x=NULL,y="No. of DEAPA gene")+  #bquote("# DEPA (x 10"^2~")")
  theme(axis.text.x = element_text(angle = 45,hjust=1))+
  guides(fill='none')+
  scale_fill_manual(values=sample.col)+
  ggh4x::facet_grid2(vars(method),scales="free_x",drop=TRUE,space="free",
                     strip = strip_colors)+
  theme(
    strip.text.y = element_text(size = 7,angle = 0
                                #color = unname(text.cols2)  
    ),   
    strip.background = element_rect(fill = NA, color = "lightgrey", linewidth = 0.5))+   
  #strip.placement = "outside"  # 可选：将标签放在外侧
  scale_y_continuous(
    trans = "log10",  
    breaks = c(1, 10, 100, 1000, 10000,100000),  
    labels = c("1", "10", "100", "1000", "10000","100000")  
  )


topptx(p1, filename ="deapa.number.pptx", width = 8.5, height = 14,units = "in")

print(p1)
graph2png(file="deapa.number.png",width=8.5,height=14)


sup.p1<-(p1 + theme(axis.text.x = element_blank())) %>% 
  aplot::insert_bottom((legend.data$sample+theme(legend.position = "none")), height=.05)  %>% 
  aplot::insert_bottom((legend.data$special+theme(legend.position = "none")), height=.05)

topptx(sup.p1, filename ="sup.deapa.number.pptx", width = 8.5, height = 14,units = "in")

print(sup.p1)
graph2png(file="sup.deapa.number.png",width=8.5,height=14)

##(2)plot2:Sensitivity score for DEAPA gene detection-------------------------------------------
sample.data=read.csv("D:/DEAPA/summary/temp/fig3/deapa.number.csv")

# Min-max normalization of the number of identified DEAPA genes
res <- sample.data[sample.data$group=="padj<0.05",] %>%
  group_by(species, sample) %>%  
  mutate(
    max.num = max(deapa.num),
    min.num = min(deapa.num),
    score = ifelse(
      max.num == min.num,  # If all methods have the same number of DEAPA genes , set the score to 0.5
      0.5,
      (deapa.num - min.num) / (max.num - min.num)  
    )
  ) %>%
  ungroup()


mean.res<- res %>%
  group_by(species, method) %>%  
  summarise(mean.score = mean(score, na.rm = TRUE)) %>% 
  ungroup() %>%
  arrange(species,desc(mean.score))

#tool order
order= res %>% 
  group_by( method) %>%  
  summarise(all.mean.score = mean(score, na.rm = TRUE)) %>%  
  ungroup() %>%
  arrange(desc(all.mean.score))


mean.res$species<-factor(mean.res$species,
                         levels = c("Human","Mouse","Arabidopsis")
)


mean.res$method=factor(mean.res$method,
                       levels = rev(order$method))


##plot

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



  text.cols2 <- text.cols2[levels(mean.res$method)]

p=ggplot(data=mean.res, 
         aes(x=mean.score, y= method,group=method,fill=method)) +
  geom_bar(stat="identity",alpha=0.7)+
  p_theme+
  geom_text(data=mean.res,aes(y= method, label=round(mean.score , 2)), 
            #position = position_stack(vjust = 0.5),  
            hjust =  -0.2,
            color="black", 
            size=2.5)+
  labs(y=NULL,x="DEAPA gene set size score")+
  theme(#axis.text.x = element_text(angle = 45,hjust=1),
    axis.text.y = element_text(size = 7,color=text.cols2),
    strip.text.y = element_text(size = 7))+
  #guides(fill=guide_legend(title=NULL))+
  guides(fill='none')+
  scale_fill_manual(values=tool.col2)+
  facet_wrap(~ species,nrow=1,drop=TRUE) #scales="free_x"


topptx(p, filename =paste0( "deapa.num.score",".pptx"), width = 7, height = 9.5)
print(p)
graph2png(file=paste0( "deapa.num.score",".png") ,width=7,height=9.5)


###2.Proportion of DEAPA genes jointly identified by different numbers of methods across datasets----------------

samples=c("Mouse_Sperm","Mouse_T_Cell","Mouse_TIP","Mouse_Stem_Cell","Mouse_GFP",
          "Human_Pbmc1","Human_Pbmc2","Human_Pbmc3","Human_Pbmc4","Human_Covid_Pbmc1","Human_Covid_Pbmc2",
          "Arabidopsis1","Arabidopsis2")

tool.lists=c("satuRn","edgeR","DTUrtle","limma","swish",
             "satuRn_bulk","edgeR_bulk","DTUrtle_bulk","limma_bulk","swish_bulk",
             "DEXSeq_bulk","DoubleExpSeq_bulk","rats_bulk","NBSplice_bulk","fisher.test_DEPA_bulk",
             "SCAPE","PASTA",
             "RUD","sRUD","RUP","PSI","wPSI","LinearTD","LABRAT_bulk","fisher.test_DEAPA_bulk")
#,"DEX","DE")

deapa=readRDS("D:/DEAPA/summary/temp/fig3/deapa_res.rds")
deapa=deapa[["padj_0.05"]]

sample.data=read.csv("D:/DEAPA/summary/temp/fig3/deapa.number.csv")
sample.data=sample.data[sample.data$group=="padj<0.05",]

res=data.frame()
sc.res=data.frame()
bulk.res=data.frame()

depa.res=data.frame()
depa.sc.res=data.frame()
depa.bulk.res=data.frame()

deapa.res=data.frame()
deapa.sc.res=data.frame()
deapa.bulk.res=data.frame()

for(i in 1:length(samples)){
  sample=samples[i]
  species <- unique(sample.data[sample.data$sample==sample,]$species)
  #species <- "Mouse"
  
  #Count how many methods jointly identify each DEAPA gene in each sample
  # 1)Results of all methods----------------------------------------------
  temp=as.data.frame(table(unlist(lapply(deapa[[sample]], function(df) df[, "gene_id"]))))
  temp= temp[order(-temp$Freq), ]
  
  temp$deapa.num=nrow(temp)
  #Count the number of methods with non-zero DEAPA detections
  sub.sample.data=sample.data[sample.data$sample==sample & sample.data$deapa.num>0,]
  temp$tools.num=nrow(sub.sample.data)
  #Calculate the agreement score
  temp$tools.score=(temp$Freq-1)/(temp$tools.num-1)
  temp$score=sum(temp$tools.score/temp$deapa.num)
  temp$sample=sample
  temp$species=species
  
  res=rbind(res,temp)
  
  
  ## 2）Results of single-cell methods-----------------------------------------------------
  
  sc.methods=unique(sample.data[sample.data$sample==sample & sample.data$used.data =="Single-cell",]$method)
  sc.methods<- sub("_.*$", "", sc.methods)
  
  sc.temp=as.data.frame(table(unlist(lapply(deapa[[sample]][sc.methods], function(df) df[, "gene_id"]))))
  
  sc.temp= sc.temp[order(-sc.temp$Freq), ]
  
  sc.temp$deapa.num=nrow(sc.temp)
 
  sub.sample.data=sample.data[sample.data$sample==sample & sample.data$deapa.num>0 & sample.data$used.data =="Single-cell",]
  sc.temp$tools.num=nrow(sub.sample.data)
  
  sc.temp$tools.score=(sc.temp$Freq-1)/(sc.temp$tools.num-1)
  sc.temp$score=sum(sc.temp$tools.score/sc.temp$deapa.num)
  sc.temp$sample=sample
  sc.temp$species=species
  
  sc.res=rbind(sc.res,sc.temp)
  
  
  ## 3））Results of bulk methods----------------------------------------------------
  #bulk.methods=c("satuRn_bulk","edgeR_bulk","DTUrtle_bulk","limma_bulk","swish_bulk",
  #               "DEXSeq_bulk","DoubleExpSeq_bulk","rats_bulk","NBSplice_bulk","fisher.test_DEPA_bulk")
  
  bulk.methods=unique(sample.data[sample.data$sample==sample & sample.data$used.data =="Bulk",]$method)
  bulk.temp=as.data.frame(table(unlist(lapply(deapa[[sample]][bulk.methods], function(df) df[, "gene_id"]))))
  
  bulk.temp= bulk.temp[order(-bulk.temp$Freq), ]
  
  bulk.temp$deapa.num=nrow(bulk.temp)
  
  sub.sample.data=sample.data[sample.data$sample==sample & sample.data$deapa.num>0 & sample.data$used.data =="Bulk",]
  bulk.temp$tools.num=nrow(sub.sample.data)
 
  bulk.temp$tools.score=(bulk.temp$Freq-1)/(bulk.temp$tools.num-1)
  bulk.temp$score=sum(bulk.temp$tools.score/bulk.temp$deapa.num)
  bulk.temp$sample=sample
  bulk.temp$species=species
  
  bulk.res=rbind(bulk.res,bulk.temp)
  
  ## 4）Results of DEPA detection methods-----------------------------------------------------
  
  depa.methods=unique(sample.data[sample.data$sample==sample & sample.data$level=="DEPA",]$method)
  depa.methods<- sub("_sc$", "", depa.methods)
  
  depa.temp=as.data.frame(table(unlist(lapply(deapa[[sample]][depa.methods], function(df) df[, "gene_id"]))))
  
  depa.temp= depa.temp[order(-depa.temp$Freq), ]
  
  depa.temp$deapa.num=nrow(depa.temp)
  
  sub.sample.data=sample.data[sample.data$sample==sample & sample.data$deapa.num>0 & sample.data$level=="DEPA",]
  depa.temp$tools.num=nrow(sub.sample.data)
  
  depa.temp$tools.score=(depa.temp$Freq-1)/(depa.temp$tools.num-1)
  depa.temp$score=sum(depa.temp$tools.score/depa.temp$deapa.num)
  depa.temp$sample=sample
  depa.temp$species=species
  
  depa.res=rbind(depa.res,depa.temp)
  
  ## 4.1）Results of single-cell methods for DEPA detection----------------------------------------
  
  depa.sc.methods=unique(sample.data[sample.data$sample==sample & sample.data$level=="DEPA" & 
                                       sample.data$used.data == "Single-cell",]$method)
  depa.sc.methods<- sub("_sc$", "", depa.sc.methods)
  
  depa.sc.temp=as.data.frame(table(unlist(lapply(deapa[[sample]][depa.sc.methods], function(df) df[, "gene_id"]))))
  
  depa.sc.temp= depa.sc.temp[order(-depa.sc.temp$Freq), ]
  
  depa.sc.temp$deapa.num=nrow(depa.sc.temp)
 
  sub.sample.data=sample.data[sample.data$sample==sample & sample.data$deapa.num>0 & sample.data$level=="DEPA" &
                                sample.data$used.data == "Single-cell",]
  depa.sc.temp$tools.num=nrow(sub.sample.data)
  
  depa.sc.temp$tools.score=(depa.sc.temp$Freq-1)/(depa.sc.temp$tools.num-1)
  depa.sc.temp$score=sum(depa.sc.temp$tools.score/depa.sc.temp$deapa.num)
  depa.sc.temp$sample=sample
  depa.sc.temp$species=species
  
  depa.sc.res=rbind(depa.sc.res,depa.sc.temp)
  
  ## 4.2）Results of bulk methods for DEPA detection----------------------------------------
  
  depa.bulk.methods=unique(sample.data[sample.data$sample==sample & sample.data$level=="DEPA" & 
                                       sample.data$used.data == "Bulk",]$method)
  
  depa.bulk.temp=as.data.frame(table(unlist(lapply(deapa[[sample]][depa.bulk.methods], function(df) df[, "gene_id"]))))
  
  depa.bulk.temp= depa.bulk.temp[order(-depa.bulk.temp$Freq), ]
  
  depa.bulk.temp$deapa.num=nrow(depa.bulk.temp)
 
  sub.sample.data=sample.data[sample.data$sample==sample & sample.data$deapa.num>0 & sample.data$level=="DEPA" &
                                sample.data$used.data == "Bulk",]
  depa.bulk.temp$tools.num=nrow(sub.sample.data)
 
  depa.bulk.temp$tools.score=(depa.bulk.temp$Freq-1)/(depa.bulk.temp$tools.num-1)
  depa.bulk.temp$score=sum(depa.bulk.temp$tools.score/depa.bulk.temp$deapa.num)
  depa.bulk.temp$sample=sample
  depa.bulk.temp$species=species
  
  depa.bulk.res=rbind(depa.bulk.res,depa.bulk.temp)
  
  
  ## 5）Results of DEAPA gene detection methods-----------------------------------------------------
  
  deapa.methods=unique(sample.data[sample.data$sample==sample & sample.data$level=="DEAPA gene",]$method)
  deapa.methods<- sub("_sc$", "", deapa.methods)
  
  deapa.temp=as.data.frame(table(unlist(lapply(deapa[[sample]][deapa.methods], function(df) df[, "gene_id"]))))
  
  deapa.temp= deapa.temp[order(-deapa.temp$Freq), ]
  
  deapa.temp$deapa.num=nrow(deapa.temp)
  
  sub.sample.data=sample.data[sample.data$sample==sample & sample.data$deapa.num>0 & sample.data$level=="DEAPA gene",]
  deapa.temp$tools.num=nrow(sub.sample.data)
  
  deapa.temp$tools.score=(deapa.temp$Freq-1)/(deapa.temp$tools.num-1)
  deapa.temp$score=sum(deapa.temp$tools.score/deapa.temp$deapa.num)
  deapa.temp$sample=sample
  deapa.temp$species=species
  
  deapa.res=rbind(deapa.res,deapa.temp)
  
  ## 5.1）Results of single-cell methods for DEAPA detection-----------------------------------------------------
 
  deapa.sc.methods=unique(sample.data[sample.data$sample==sample & sample.data$level=="DEAPA gene" &
                                        sample.data$used.data=="Single-cell" ,]$method)
  deapa.sc.methods<- sub("_sc$", "", deapa.sc.methods)
  
  deapa.sc.temp=as.data.frame(table(unlist(lapply(deapa[[sample]][deapa.sc.methods], function(df) df[, "gene_id"]))))
  
  deapa.sc.temp=  deapa.sc.temp[order(- deapa.sc.temp$Freq), ]
  
  deapa.sc.temp$deapa.num=nrow(deapa.sc.temp)
  
  sub.sample.data=sample.data[sample.data$sample==sample & sample.data$deapa.num>0 & sample.data$level=="DEAPA gene"
                              & sample.data$used.data=="Single-cell" ,]
  deapa.sc.temp$tools.num=nrow(sub.sample.data)
  
  deapa.sc.temp$tools.score=(deapa.sc.temp$Freq-1)/(deapa.sc.temp$tools.num-1)
  deapa.sc.temp$score=sum(deapa.sc.temp$tools.score/deapa.sc.temp$deapa.num)
  deapa.sc.temp$sample=sample
  deapa.sc.temp$species=species
  
  deapa.sc.res=rbind(deapa.sc.res,deapa.sc.temp)
  
  ## 5.2）Results of bulk methods for DEAPA detection-----------------------------------------------------

  deapa.bulk.methods=unique(sample.data[sample.data$sample==sample & sample.data$level=="DEAPA gene" &
                                        sample.data$used.data=="Bulk" ,]$method)
  
  deapa.bulk.temp=as.data.frame(table(unlist(lapply(deapa[[sample]][deapa.bulk.methods], function(df) df[, "gene_id"]))))
  
  deapa.bulk.temp= deapa.bulk.temp[order(- deapa.bulk.temp$Freq), ]
  
  deapa.bulk.temp$deapa.num=nrow(deapa.bulk.temp)
 
  sub.sample.data=sample.data[sample.data$sample==sample & sample.data$deapa.num>0 & sample.data$level=="DEAPA gene"
                              & sample.data$used.data=="Bulk" ,]
  deapa.bulk.temp$tools.num=nrow(sub.sample.data)
  
  deapa.bulk.temp$tools.score=(deapa.bulk.temp$Freq-1)/(deapa.bulk.temp$tools.num-1)
  deapa.bulk.temp$score=sum(deapa.bulk.temp$tools.score/deapa.bulk.temp$deapa.num)
  deapa.bulk.temp$sample=sample
  deapa.bulk.temp$species=species
  
  deapa.bulk.res=rbind(deapa.bulk.res,deapa.bulk.temp)
  
  
  
}

colnames(res)[1:2]=c("pA","freq")
colnames(sc.res)[1:2]=c("pA","freq")
colnames(bulk.res)[1:2]=c("pA","freq")

colnames(depa.res)[1:2]=c("pA","freq")
colnames(depa.sc.res)[1:2]=c("pA","freq")
colnames(depa.bulk.res)[1:2]=c("pA","freq")

colnames(deapa.res)[1:2]=c("pA","freq")
colnames(deapa.sc.res)[1:2]=c("pA","freq")
colnames(deapa.bulk.res)[1:2]=c("pA","freq")

res$group="ALL"
sc.res$group="SC"
bulk.res$group="Bulk"

depa.res$group="DEPA"
depa.sc.res$group="DEPA & SC"
depa.bulk.res$group="DEPA & Bulk"

deapa.res$group="DEAPA gene"
deapa.sc.res$group="DEAPA gene & SC"
deapa.bulk.res$group="DEAPA gene & Bulk"

res=rbind(res,sc.res,bulk.res,depa.res,deapa.res,
          depa.sc.res,depa.bulk.res,deapa.sc.res,deapa.bulk.res)


write.csv(res,file="D:/DEAPA/summary/temp/fig3/com.depa.stat.csv",row.names = FALSE)
write.csv(sc.res,file="D:/DEAPA/summary/temp/fig3/com.depa.stat(sc).csv",row.names = FALSE)
write.csv(bulk.res,file="D:/DEAPA/summary/temp/fig3/com.depa.stat(bulk).csv",row.names = FALSE)
write.csv(depa.res,file="D:/DEAPA/summary/temp/fig3/com.depa.stat(depa).csv",row.names = FALSE)
write.csv(deapa.res,file="D:/DEAPA/summary/temp/fig3/com.depa.stat(deapa).csv",row.names = FALSE)


sub.res=unique(res[,c(8,7,3,4,6,9)])

sub.sc.res=unique(sc.res[,c(8,7,3,4,6,9)])

sub.bulk.res=unique(bulk.res[,c(8,7,3,4,6,9)])

sub.depa.res=unique(depa.res[,c(8,7,3,4,6,9)])

sub.deapa.res=unique(deapa.res[,c(8,7,3,4,6,9)])

#sub.res=rbind(sub.res,sub.sc.res,sub.bulk.res,sub.depa.res,sub.deapa.res)
row.names(sub.res) <- NULL


write.csv(sub.res,file="D:/DEAPA/summary/temp/fig3/depa.agreement.score.csv",row.names = FALSE) 


###p1:Boxplot showing the results------------------------------------

#Calculate the proportions identified by 1–4 methods across datasets from different species----------------
temp <- res[res$group=="ALL",] %>%
  group_by(species,sample) %>%
  summarize(
    total_pA = n(), 
    
  
    single_method = sum(freq == 1),
    prop_single = single_method / total_pA,
    
   
    one_to_four_methods = sum(freq >= 1 & freq <= 4),
    prop_one_to_four =  one_to_four_methods / total_pA,
    
   
    two_to_four_methods = sum(freq >= 2 & freq <= 4),
    prop_two_to_four = two_to_four_methods / total_pA,
    
  
    five_to_ten_methods = sum(freq >= 5 & freq <= 10),
    prop_five_to_ten = five_to_ten_methods / total_pA,
    
   
    more_than_ten_methods = sum(freq > 10),
    prop_more_than_ten = more_than_ten_methods / total_pA
  ) %>%
  ungroup()

test<- temp %>%
  group_by(species) %>%
  summarise(
    mean_prop_one_to_four = mean(prop_one_to_four, na.rm = TRUE),
    n_samples = n(),
    .groups = "drop"
  )

test

###----------------------------------------------------------------------

data<- res %>%
  group_by(group,species,  sample) %>%  
  dplyr::count(freq, name = "count") %>%  
  mutate(fre = count / sum(count) ,
         percent = scales::percent(fre, accuracy = 0.01) 
  ) 


data$species=factor(data$species,
                    levels= c("Human","Mouse","Arabidopsis"))

cols=c("#b7282e","#f03e3e","#d16d5b","#dc917b","#fee3ce",  #"#eabaa1", 
       "#832440","#9b3f5c","#b25f79","#c87d98","#dda1be","#ebcce2",
       "#a8dde1","#75b5dc","#478ecc","#326db6","#2c4ca0","#313772",
       "#eaebd0", "#cdd8a3", "#bcd381", "#87aa61","#f2ca92", "#e0a155", "#e6a72d", "#d27929")

#types=unique(data$group)
types= c("ALL","SC","Bulk","DEPA","DEAPA gene","DEPA & SC","DEPA & Bulk","DEAPA gene & SC","DEAPA gene & Bulk")

p.lists=list()
for(i in 1: length(types)){
  type=types[i]
  
  max.breaks=max(data[data$group==type,]$freq)

p=ggplot(data[data$group==type,], aes(x=freq,y=round(fre,2),
                   group=factor(freq),
                   color=factor(freq))) +
  geom_boxplot(width=0.7,outlier.shape = 23,outlier.size = 1,outliers=F)+
  scale_color_manual(values=cols)+
  stat_boxplot(geom='errorbar',width=0.15)+
  labs(x="No. of methods",y=bquote("Percentage of DEAPA gene"), #% of pAs
       title = "")+
  p_theme+
  scale_x_continuous(
    breaks = seq(1, paste0(max.breaks),1),
    labels = seq(1, paste0(max.breaks), 1))+ 
  guides(fill="none",color="none")+
  theme(#legend.position = "top",
    #axis.text.x = element_text(angle = 45,hjust=1),
    #strip =FALSE, 
    strip.text.x = element_text(size=8),
    element_rect(fill = "grey"))+
  facet_wrap(~ species,
             scales="free_x",
             nrow=3,drop=TRUE)

if(type=="ALL"){
  topptx(p, filename = paste0("com.deapa/com.deapa_species_",type,".pptx"), width =12.5, height = 5)
  
  print(p)
  graph2png(file=paste0("com.deapa/com.deapa_species_",type,".png") ,width=12.5,height=5)
  
}else if(type=="Bulk"){
  topptx(p, filename = paste0("com.deapa/com.deapa_species_",type,".pptx"), width =7, height = 4)
  
  print(p)
  graph2png(file=paste0("com.deapa/com.deapa_species_",type,".png") ,width=7,height=4)
  
}else if(type=="SC"){
  topptx(p, filename = paste0("com.deapa/com.deapa_species_",type,".pptx"), width =7, height = 4)
  
  print(p)
  graph2png(file=paste0("com.deapa/com.deapa_species_",type,".png") ,width=7,height=4)
  
}else if(type=="DEPA"){
  topptx(p, filename = paste0("com.deapa/com.deapa_species_",type,".pptx"), width =8, height = 4.5)
  
  print(p)
  graph2png(file=paste0("com.deapa/com.deapa_species_",type,".png") ,width=8,height=4.5)
  
}else if(type=="DEAPA gene"){
  topptx(p, filename = paste0("com.deapa/com.deapa_species_",type,".pptx"), width =5.5, height = 4)
  
  print(p)
  graph2png(file=paste0("com.deapa/com.deapa_species_",type,".png") ,width=5.5,height=4)
  
}else if(type=="DEPA & SC"){
  topptx(p, filename = paste0("com.deapa/com.deapa_species_",type,".pptx"), width =5.5, height = 4)
  
  print(p)
  graph2png(file=paste0("com.deapa/com.deapa_species_",type,".png") ,width=5.5,height=4)
  
}else if(type=="DEPA & Bulk"){
  topptx(p, filename = paste0("com.deapa/com.deapa_species_",type,".pptx"), width =5.5, height = 4)
  
  print(p)
  graph2png(file=paste0("com.deapa/com.deapa_species_",type,".png") ,width=5.5,height=4)
  
}else if(type=="DEAPA gene & SC"){
  topptx(p, filename = paste0("com.deapa/com.deapa_species_",type,".pptx"), width =5, height = 4)
  
  print(p)
  graph2png(file=paste0("com.deapa/com.deapa_species_",type,".png") ,width=5,height=4)
  
}else if(type=="DEAPA gene & Bulk"){
  topptx(p, filename = paste0("com.deapa/com.deapa_species_",type,".pptx"), width =4, height = 4)
  
  print(p)
  graph2png(file=paste0("com.deapa/com.deapa_species_",type,".png") ,width=4,height=4)
  
}

p.lists[[type]]=p

}

saveRDS(p.lists,file="D:/DEAPA/summary/temp/fig3/plot_com.depa.rds")


###p2:Bar plot showing the agreement score-----------------------------------------------

raw.res=read.csv("D:/DEAPA/summary/temp/fig3/depa.agreement.score.csv")

group.num=5
if(group.num==7){
  res=subset(raw.res,!raw.res$group %in% c("SC","Bulk"))
  col=c("ALL"="#bcd381",          
        "DEPA level"="#2c4ca0","DEPA & Bulk level"="#3182BD","DEPA & Single-cell level"="#c4e4eb", 
        "DEAPA gene level"="#9e4058","DEAPA gene & Bulk level"="#d07787","DEAPA gene & Single-cell level"="#ffdeeb")
  
}else if(group.num==6){
  res=subset(raw.res,!raw.res$group %in% c("ALL","SC","Bulk"))
  col=c(
        "DEPA level"="#2c4ca0","DEPA & Bulk level"="#3182BD","DEPA & Single-cell level"="#c4e4eb", 
        "DEAPA gene level"="#9e4058","DEAPA gene & Bulk level"="#d07787","DEAPA gene & Single-cell level"="#ffdeeb")
  
}else if(group.num==5){
  res=subset(raw.res,!raw.res$group %in% c("SC","Bulk","DEPA","DEAPA gene"))
  col=c("ALL"="#bcd381",           
       "DEPA & Bulk level"="#2c4ca0","DEPA & Single-cell level"="#c4e4eb", 
        "DEAPA gene & Bulk level"="#b25f79","DEAPA gene & Single-cell level"="#ffdeeb")
  
}


res$percent = scales::percent(res$score, accuracy = 0.01) 

#res$sample <-factor(res$sample,
#                    levels=c("rep1","rep2","rep3"))


res$group=factor(res$group,
                 levels= c("ALL","DEPA","DEPA & Bulk","DEPA & SC","DEAPA gene","DEAPA gene & Bulk","DEAPA gene & SC"),
                 labels = c("ALL","DEPA level","DEPA & Bulk level","DEPA & Single-cell level",
                            "DEAPA gene level", "DEAPA gene & Bulk level", "DEAPA gene & Single-cell level"))


res$species<-factor(res$species,
                    level=c("Human","Mouse","Arabidopsis"))

raw.res$species<-factor(raw.res$species,
                    level=c("Human","Mouse","Arabidopsis"))

test <- raw.res[raw.res$group=="ALL",] %>%
  arrange(species,desc(score)) 

res$sample=factor(res$sample,level=test$sample)




###Grouped bar plot----------------------------------------------------------------

p=ggplot(data=res, 
         aes(x=sample, y=score,
             group=group,
             fill=group)) +
  geom_bar(
    stat = "identity",
    width = 0.7,                  
    alpha=0.8,
    position = position_dodge(0.8) 
  )+
  # 添加数值标签（关键修改）
  #geom_text(
  #  aes(label = sprintf("%.3f", score)),  
  #  position = position_dodge(0.8), 
  #  vjust = -0.5,       
  #  size = 1.8           
  #) +
  p_theme+
  labs(x="",y=bquote("Agreement Score "),
       title = "")+
  #scale_x_reverse() + 
  #scale_y_discrete(position = "right") +  
  #guides(fill='none')+  #隐藏图例
  #scale_fill_d3(palette = "category20")+
  scale_fill_manual(values=col)+
  guides(fill = guide_legend(
    title = '',
    nrow = 2,        
    byrow = TRUE    
  ))+ 
  theme(
    legend.position = "top",
    legend.text = element_text(size = 6), 
    axis.text.x = element_text(angle = 45,hjust=1,size = 7),
    strip.text.x = element_text(size=8),
    #element_rect(fill = "grey")
  )

+facet_wrap(~ group,
             #scales="free_x",
             nrow=5,drop=TRUE)


if(group.num==7){
  topptx(p, filename = paste0("com.deapa/agreement.score3.pptx"), width = 9, height = 7)
  
  graph2png(file=paste0("com.deapa/agreement.score3.png") ,width=9,height=7)
  
}else if(group.num==6){
  topptx(p, filename = paste0("com.deapa/agreement.score3.2.pptx"), width = 8.5, height = 7)
  
  graph2png(file=paste0("com.deapa/agreement.score3.2.png") ,width=8.5,height=7)
  
}else if(group.num==5){
  topptx(p, filename = paste0("com.deapa/agreement.score3.3.pptx"), width = 8, height = 7)
  
  graph2png(file=paste0("com.deapa/agreement.score3.3.png") ,width=8,height=7)
  
}

#####-----------------------------------------------------------------------------

###3.Distribution of methods that uniquely identify DEAPA genes--------------------------------------

samples=c("Mouse_Sperm","Mouse_T_Cell","Mouse_TIP","Mouse_Stem_Cell","Mouse_GFP",
          "Human_Pbmc1","Human_Pbmc2","Human_Pbmc3","Human_Pbmc4","Human_Covid_Pbmc1","Human_Covid_Pbmc2",
          "Arabidopsis1","Arabidopsis2")

tool.lists=c("satuRn","edgeR","DTUrtle","limma","swish",
             "satuRn_bulk","edgeR_bulk","DTUrtle_bulk","limma_bulk","swish_bulk",
             "DEXSeq_bulk","DoubleExpSeq_bulk","rats_bulk","NBSplice_bulk","fisher.test_DEPA_bulk",
             "SCAPE","PASTA",
             "RUD","sRUD","RUP","PSI","wPSI","LinearTD","LABRAT_bulk","fisher.test_DEAPA_bulk")
#,"DEX","DE")




# Main function: summarize DEAPA identification by all methods in each sample-----------------------------------

create_depa_binary_matrix <- function(depa_list,feature_id) {
# depa_list: depa_list: a list containing 13 samples, with each sample containing DEAPA identification results from 25 methods
  
  res.lists <- list()
  
  for (i in 1:length(depa_list)) {
    sample <- names(depa_list)[i]
    cat("正在处理样本:", sample, "\n")
    
    all_depas <- as.data.frame(table(unlist(lapply(depa_list[[sample]], function(df) df[, feature_id]))))
    all_depas <- all_depas$Var1
    
    tools=names(depa_list[[sample]])

    if (length(all_depas) == 0) {
      res<- data.frame(matrix(0, nrow = 0, ncol = length(tools)))
      colnames(res) <- tools
      res.lists[[sample]] <- res
      next
    }
    
    binary_matrix <- matrix(0, 
                            nrow = length(all_depas), 
                            ncol = length(tools))
    rownames(binary_matrix) <- all_depas
    colnames(binary_matrix) <- tools
    
    for (tool in tools) {
      if (tool %in% names(depa_list[[sample]])) {
        tool_depas <- depa_list[[sample]][[tool]]
        if (!is.null(tool_depas) && length(tool_depas) > 0) {
          #detected_indices <- which(all_depas %in% tool_depas$peak)
          detected_indices <- which(all_depas %in% tool_depas[[feature_id]])
          binary_matrix[detected_indices, tool] <- 1
        }
      }
    }
    
    res <- as.data.frame(binary_matrix)
    #res$DEPA <- rownames(binary_matrix)
    #res <- res[, c("DEPA", tools)]  
    
    
    res.lists[[sample]] <- res
  }
  
  return(res.lists)
}


####-------------------------------------------------------------------------
deapa.lists=readRDS("D:/DEAPA/summary/temp/fig3/deapa_res.rds")
deapa.lists=deapa.lists[["padj_0.05"]]

res.lists<- create_depa_binary_matrix(deapa.lists,feature_id = "gene_id")
saveRDS(res.lists,file="D:/DEAPA/summary/temp/fig3/deapa.distribution.res.rds")


uni.deapa.lists=list()
res=data.frame()

for (i in 1:length(res.lists)) {
  sample <- names(res.lists)[i]
  
 
  if (nrow(res.lists[[sample]]) == 0) {
    warning(paste("样本", sample_name, "没有数据，跳过"))
    next
  }
  
  tools=colnames(res.lists[[sample]])
  
  for (j in 1:length(tools)) {
    tool=tools[j]
    
    data=as.matrix(res.lists[[sample]])
    
    # 1. Calculate the total number of DEAPA genes identified by this method 
    deapa.num= colSums(data != 0)[[tool]]  
    
    #depa.num<- sum(data[[tool]])
    
    # 2. Identify unique DEAPA genes (identified only by this method and not by any other methods)
   
    is.unique <- sapply(1:ncol(data), function(i) {
      (data[, i] > 0) & (rowSums(data > 0) == 1)  
    })
    
    unique.deapa = rownames(data)[is.unique[, j]]
    
    uni.deapa.lists[[sample]][[tool]]=subset(deapa.lists[[sample]][[tool]],
                                            deapa.lists[[sample]][[tool]]$gene_id %in% unique.deapa)
    row.names(uni.deapa.lists[[sample]][[tool]])=NULL
    
    ##3.Generate a data frame of summary statistics
    over.deapa.num=deapa.num-length(unique.deapa)
    uni.deapa.num=length(unique.deapa)
    
    temp=data.frame(sample=sample,
                    all.deapa.num=nrow(data),
                    method=tool,
                    deapa.num=deapa.num,
                    group=c("overlap","unique"),
                    count=c(over.deapa.num,uni.deapa.num),
                    pro=c((over.deapa.num/deapa.num),(uni.deapa.num/deapa.num))
    )
    
    res=rbind(res,temp)
    message(paste0(sample,": ",j,"/",length(tools)))
  }
}

##Calculate the total number of unique DEAPA genes in each sample
res <- res %>%
  group_by(sample) %>%
  mutate(
    all.uni.deapa.num = sum(count[group == "unique"]) 
  ) %>%
  ungroup()


##rename method
res$method <- ifelse(
  !grepl("_bulk$", res$method),  
  paste0(res$method, "_sc"), 
  res$method                 
)

write.csv(res,file="D:/DEAPA/summary/temp/fig3/uni.deapa.res.csv",row.names = FALSE)
saveRDS(uni.depa.lists,file="D:/DEAPA/summary/temp/fig3/uni.deapa.lists.rds")

####（1）Proportion of unique DEAPA genes identified by each method among all unique DEAPA genes in each dataset-----------
res=read.csv("D:/DEAPA/summary/temp/fig3/uni.deapa.res.csv")

head(res)

data<- res %>%
  filter(group == "unique") %>%  
  mutate(proportion = count / all.uni.deapa.num) %>%  
  select(sample, method, all.uni.deapa.num = all.uni.deapa.num,uni.deapa.num = count,  proportion)


test=data %>%
  group_by(sample) %>%
  summarise(pro=sum(proportion))
test

# plot1:stacked bar plot--------------------------------------------------

data$sample <- factor(data$sample,
                      levels= c("Human_Pbmc1","Human_Pbmc2","Human_Pbmc3","Human_Pbmc4","Human_Covid_Pbmc1","Human_Covid_Pbmc2",
                                "Mouse_Sperm","Mouse_T_Cell","Mouse_TIP","Mouse_Stem_Cell","Mouse_GFP",
                                "Arabidopsis1","Arabidopsis2")
)



order<- data %>% 
  dplyr::group_by(method) %>% 
  dplyr::summarise(mean.pro=mean(proportion),.groups = 'keep') %>%
  ungroup()%>%
  arrange(desc(mean.pro))

data$method=factor(data$method,
                   levels = rev(order$method)
)


data$label_ypos = data$proportion 
##Show only the proportions of unique DEAPA genes for the top three methods with the highest values
head(order)
data[!data$method %in% c("limma_sc","edgeR_sc","satuRn_sc"),]$label_ypos=NA

data=data[!data$uni.deapa.num==0,]

data <- data %>%
  mutate(species = case_when(
    sample %in% c("Mouse_Sperm", "Mouse_T_Cell", "Mouse_TIP", 
                  "Mouse_Stem_Cell", "Mouse_GFP") ~ "Mouse",
    sample %in% c("Human_Pbmc1", "Human_Pbmc2", "Human_Pbmc3", 
                  "Human_Pbmc4", "Human_Covid_Pbmc1", 
                  "Human_Covid_Pbmc2") ~ "Human",
    sample %in% c("Arabidopsis1", "Arabidopsis2") ~ "Arabidopsis",
    TRUE ~ NA_character_  
  ))

data$species <- factor(data$species,
                       levels = c("Human","Mouse","Arabidopsis"))
sample.order<- data %>%
  filter(method == "limma_sc") %>% 
  group_by(species) %>%     
  arrange(desc(proportion), .by_group = TRUE)  

data$sample <- factor(data$sample,
                      levels= sample.order$sample
)


#class(df_cumsum_mean$pa.signal)
p=ggplot(data=data,
         aes(x=sample, y=proportion, fill=method)) +
  geom_bar(stat="identity")+p_theme+
  labs(x=NULL,y="Percentage of unique DEAPA gene")+  #(%)
  guides(fill=guide_legend(title=NULL))+
  scale_fill_manual(values= tool.col2)+
  #scale_fill_manual(values=rev(c("#F2AD00","#ECCBAE","#D6D6D6")))+
  geom_text(aes(y=label_ypos, label=paste0(round(proportion,2)*100,"%")), 
            position = position_stack(vjust = 0.5),  
            vjust=1, 
            color="white", size=3)+
  #coord_flip()+
  theme(legend.position = "top",
        axis.text.x = element_text(angle = 45,hjust=1),
        #strip =FALSE, 
        strip.text.x = element_text(size=9),
        element_rect(fill = "grey"))+
  guides(fill = guide_legend(reverse=TRUE,title=""))+
  scale_y_continuous(labels = scales::percent_format())


topptx(p, filename = "unique.deapa.pro2.pptx", width = 6.5, height = 6)

print(p)
graph2png(file="unique.deapa.pro2.png",width=6.5,height=6)



###---(2)Calculate the number and proportion of DEAPA genes identified by ----------------------------
###---each method that are jointly identified by different numbers of methods in each sample----------
samples=c("Mouse_Sperm","Mouse_T_Cell","Mouse_TIP","Mouse_Stem_Cell","Mouse_GFP",
          "Human_Pbmc1","Human_Pbmc2","Human_Pbmc3","Human_Pbmc4","Human_Covid_Pbmc1","Human_Covid_Pbmc2",
          "Arabidopsis1","Arabidopsis2")

tool.lists=c("satuRn","edgeR","DTUrtle","limma","swish",
             "satuRn_bulk","edgeR_bulk","DTUrtle_bulk","limma_bulk","swish_bulk",
             "DEXSeq_bulk","DoubleExpSeq_bulk","rats_bulk","NBSplice_bulk","fisher.test_DEPA_bulk",
             "SCAPE","PASTA",
             "RUD","sRUD","RUP","PSI","wPSI","LinearTD","LABRAT_bulk","fisher.test_DEAPA_bulk")
#,"DEX","DE")


res.lists=readRDS("D:/DEAPA/summary/temp/fig3/deapa.distribution.res.rds")

samples=names(res.lists)

res <- data.frame()
for(i in 1: length(samples)){
  sample=samples[i]
  depa_matrix=res.lists[[sample]]
  
  # 1. Calculate the number of methods identifying each DEAPA gene
  depa_matrix$n_methods <- rowSums(depa_matrix, na.rm = TRUE)
  
  # 2.For each method, calculate the number and proportion of 
  #its identified DEAPA genes that are jointly identified by n methods
  
  temp.data=data.frame()
  for (method in colnames(depa_matrix)[!colnames(depa_matrix) %in% "n_methods"]) {
    # for (j in 1: length(tool.lists)) { 
    #   method=tool.lists[j]
    
    depa_detected <- rownames(depa_matrix)[depa_matrix[[method]] == 1]
    
    if (length(depa_detected) == 0) {
      next
    }
    
    
    n_methods_vec <- depa_matrix[depa_detected, "n_methods"]
    
    count_table <- table(n_methods_vec)
    prop_table <- prop.table(count_table)
    
    temp <- data.frame(
      sample = sample,
      method = method,
      n_methods = 1:(ncol(depa_matrix)-1),
      count = 0,                  
      proportion = 0,            
      total_detected = length(depa_detected)
    )
    
    for (k in seq_along(count_table)) {
      n_val <- as.numeric(names(count_table)[k])
      temp[temp$n_methods == n_val, "count"] <- as.numeric(count_table[k])
      temp[temp$n_methods == n_val, "proportion"] <- as.numeric(prop_table[k])
    }
    
    
    temp.data=rbind(temp.data,temp)
    # message(paste0(sample,": ",tool_name," ",j,"/",nrow(tool.lists)))
  }
  
  res <- rbind(res, temp.data)
  message(paste0(sample,": ",i,"/",length(samples)))
}


res$method <- ifelse(
  !grepl("_bulk$", res$method),  
  paste0(res$method, "_sc"), 
  res$method                 
)


print(res)
write.csv(res,file=paste0(output,"/each.tool_com.deapa.pro.csv"),row.names = FALSE)

###---plot:stacked bar plot---------------------------------------------------------
data<- res %>%
  group_by(method, n_methods) %>%
  summarise(
    mean_proportion = mean(proportion, na.rm = TRUE),
    median_proportion = median(proportion, na.rm = TRUE),
    sd_proportion = sd(proportion, na.rm = TRUE),  
    n_samples = n(),                               
    .groups = "drop"
  ) %>%
  arrange(method, n_methods)

#Determine how many methods jointly identify at least 95% of DEAPA genes for each method
test<- data %>%
  group_by(method) %>%
  arrange(desc(n_methods), .by_group = TRUE) %>%
  mutate(cum_prop = cumsum(mean_proportion)) %>%
  summarise(
    n_methods_max = max(n_methods),
    n_methods_cutoff = n_methods[which(cum_prop >= 0.95)[1]],
    cum_prop_at_95 = cum_prop[which(cum_prop >= 0.95)[1]],
    range_95 = paste0(n_methods_cutoff, "-", n_methods_max),
    .groups = "drop"
  )



##Order methods by the proportion of DEAPA genes jointly identified by different numbers of methods

sort.by="com.method_18"

if(sort.by=="com.method_1"){
  
  data$n_methods=as.numeric(data$n_methods)
  order<- data %>%
    group_by(method) %>% 
    summarise(
      prop_n1 = mean_proportion[n_methods == 1],
      prop_sum_n2 = sum(mean_proportion[n_methods > 2], na.rm = TRUE),
      prop_sum_n6 = sum(mean_proportion[n_methods > 6], na.rm = TRUE),
      prop_sum_n9 = sum(mean_proportion[n_methods > 9], na.rm = TRUE),
      prop_sum_n12 = sum(mean_proportion[n_methods > 12], na.rm = TRUE),
      prop_sum_n18 = sum(mean_proportion[n_methods > 18], na.rm = TRUE),
      median_n1 = median_proportion[n_methods == 1],
      .groups = "drop"
    ) %>%
    arrange(
      desc(prop_n1),
      prop_sum_n2,
      prop_sum_n6,
      prop_sum_n12,
      prop_sum_n18
    )
  
  fig.name="com.deapa.pro(sort.by.com1)"
  
}else if(sort.by=="com.method_6"){
  
  data$n_methods=as.numeric(data$n_methods)
  order<- data %>%
    group_by(method) %>% 
    summarise(
      prop_n1 = mean_proportion[n_methods == 1],
      prop_sum_n2 = sum(mean_proportion[n_methods > 2], na.rm = TRUE),
      prop_sum_n6 = sum(mean_proportion[n_methods > 6], na.rm = TRUE),
      prop_sum_n9 = sum(mean_proportion[n_methods > 9], na.rm = TRUE),
      prop_sum_n12 = sum(mean_proportion[n_methods > 12], na.rm = TRUE),
      prop_sum_n18 = sum(mean_proportion[n_methods > 18], na.rm = TRUE),
      median_n1 = median_proportion[n_methods == 1],
      .groups = "drop"
    ) %>%
    arrange(
      prop_sum_n6,
      prop_sum_n9,
      prop_sum_n12,
      prop_sum_n18
    )
  
  fig.name="com.deapa.pro(sort.by.com6)"
  
}else if(sort.by=="com.method_9"){
  
  data$n_methods=as.numeric(data$n_methods)
  order<- data %>%
    group_by(method) %>% 
    summarise(
      prop_n1 = mean_proportion[n_methods == 1],
      prop_sum_n2 = sum(mean_proportion[n_methods > 2], na.rm = TRUE),
      prop_sum_n6 = sum(mean_proportion[n_methods > 6], na.rm = TRUE),
      prop_sum_n9 = sum(mean_proportion[n_methods > 9], na.rm = TRUE),
      prop_sum_n12 = sum(mean_proportion[n_methods > 12], na.rm = TRUE),
      prop_sum_n18 = sum(mean_proportion[n_methods > 18], na.rm = TRUE),
      median_n1 = median_proportion[n_methods == 1],
      .groups = "drop"
    ) %>%
    arrange(
      prop_sum_n9,
      prop_sum_n12,
      prop_sum_n18
    )
  
  fig.name="com.deapa.pro(sort.by.com9)"
  
}else if(sort.by=="com.method_12"){
  
  data$n_methods=as.numeric(data$n_methods)
  order<- data %>%
    group_by(method) %>% 
    summarise(
      prop_n1 = mean_proportion[n_methods == 1],
      prop_sum_n2 = sum(mean_proportion[n_methods > 2], na.rm = TRUE),
      prop_sum_n6 = sum(mean_proportion[n_methods > 6], na.rm = TRUE),
      prop_sum_n9 = sum(mean_proportion[n_methods > 9], na.rm = TRUE),
      prop_sum_n12 = sum(mean_proportion[n_methods > 12], na.rm = TRUE),
      prop_sum_n18 = sum(mean_proportion[n_methods > 18], na.rm = TRUE),
      median_n1 = median_proportion[n_methods == 1],
      .groups = "drop"
    ) %>%
    arrange(
      prop_sum_n12,
      prop_sum_n18
    )
  
  fig.name="com.deapa.pro(sort.by.com12)"
  
}else if(sort.by=="com.method_18"){
  
  data$n_methods=as.numeric(data$n_methods)
  order<- data %>%
    group_by(method) %>% 
    summarise(
      prop_n1 = mean_proportion[n_methods == 1],
      prop_sum_n2 = sum(mean_proportion[n_methods > 2], na.rm = TRUE),
      prop_sum_n6 = sum(mean_proportion[n_methods > 6], na.rm = TRUE),
      prop_sum_n9 = sum(mean_proportion[n_methods > 9], na.rm = TRUE),
      prop_sum_n12 = sum(mean_proportion[n_methods > 12], na.rm = TRUE),
      prop_sum_n18 = sum(mean_proportion[n_methods > 18], na.rm = TRUE),
      median_n1 = median_proportion[n_methods == 1],
      .groups = "drop"
    ) %>%
    arrange(
      prop_sum_n18
    )
  
  fig.name="com.deapa.pro(sort.by.com18)"
  
}

  
data$method=factor(data$method,
                   levels = order$method
)

data <- data %>%
  mutate(
    n_methods = factor(
      n_methods, 
      levels = rev(unique(n_methods[order(readr::parse_number(as.character(n_methods)))])
      ))
  )


cols=rev(c("#b7282e","#f03e3e","#d16d5b","#dc917b","#eabaa1","#fee3ce",  
       "#832440","#9b3f5c","#b25f79","#c87d98","#dda1be","#ebcce2",
       "#a8dde1","#75b5dc","#478ecc","#326db6","#2c4ca0","#313772",
       "#eaebd0", "#cdd8a3", "#bcd381", "#87aa61","#f2ca92", "#e0a155",  "#d27929"))#"#e6a72d",


text.cols2 <- text.cols2[levels(data$method)]


p=ggplot(data=data,
         aes(x=method, y=mean_proportion, fill=n_methods)) +
  geom_bar(stat="identity")+p_theme+
  labs(x=NULL,y="Percentage of DEAPA genes")+  #(%)
  guides(fill=guide_legend(title=NULL))+
  scale_fill_manual(values= cols)+
  #scale_fill_manual(values=rev(c("#F2AD00","#ECCBAE","#D6D6D6")))+
  #geom_text(aes(y=label_ypos, label=paste0(round(proportion,2)*100,"%")), 
  #          position = position_stack(vjust = 0.5), 
  #          vjust=1, 
  #          color="white", size=3)+
  #coord_flip()+
  theme(legend.position = "top",
        axis.text.x = element_text(angle = 45,hjust=1,size=7,color = text.cols2),
        legend.title = element_text(size = 7),  
        legend.text = element_text(size = 7),                  
        #strip =FALSE, 
        strip.text.x = element_text(size=9),
        element_rect(fill = "grey"))+
  guides(
    fill = guide_legend(
      title = "Number of methods \nsharing DEAPA gene identification",
      nrow = 3,              
      reverse = TRUE
    )
  )+
  scale_y_continuous(labels = scales::percent_format())

topptx(p, filename = paste0(fig.name,".pptx"), width = 8.5, height = 7.5)

print(p)
graph2png(file=paste0(fig.name,".png"),width=8.5,height=7.5)


##4.Consistency of DEAPA identification----------------------------------------------------------

compare.method="padj" #padj/log2FC

samples=c("Mouse_Sperm","Mouse_T_Cell","Mouse_TIP","Mouse_Stem_Cell","Mouse_GFP",
          "Human_Pbmc1","Human_Pbmc2","Human_Pbmc3","Human_Pbmc4","Human_Covid_Pbmc1","Human_Covid_Pbmc2",
          "Arabidopsis1","Arabidopsis2")
tool.lists=c("satuRn","edgeR","DTUrtle","limma","swish",
             "satuRn_bulk","edgeR_bulk","DTUrtle_bulk","limma_bulk","swish_bulk",
             "DEXSeq_bulk","DoubleExpSeq_bulk","rats_bulk","NBSplice_bulk","fisher.test_DEPA_bulk",
             "SCAPE","PASTA",
             "RUD","sRUD","RUP","PSI","wPSI","LinearTD","LABRAT_bulk","fisher.test_DEAPA_bulk")
#,"DEX","DE")

sample.data=read.csv(paste0("D:/DEAPA/summary/temp/fig3/deapa.number.csv"))

deapa=readRDS("D:/DEAPA/summary/temp/fig3/deapa_res.rds")
deapa=deapa[["padj_0.05"]]

res=data.frame()
res.jaccard=data.frame()
for( i in 1 :length(samples)){
  
  sample=samples[i]
  species <- unique(sample.data[sample.data$sample==sample,]$species)
  #tool.lists=names(anno.deapa[[GSM]])
  
  for(j in 1: length(tool.lists)){
    
    tool=tool.lists[j]
    
    sub.deapa=deapa[[sample]][[tool]]
    
    
    
    for(k in tool.lists){
      temp.deapa=deapa[[sample]][[k]]
      
      info=intersect(sub.deapa$gene_id, temp.deapa$gene_id)
      
      sub.deapa=as.data.frame(sub.deapa)
      row.names(sub.deapa)=sub.deapa$gene_id
      
      temp.deapa=as.data.frame(temp.deapa)
      row.names(temp.deapa)=temp.deapa$gene_id
      
      sub.deapa2=sub.deapa[info,]
      temp.deapa2=temp.deapa[info,]
      
      ##（.1）jaccard index of DEAPA--------------------
      all.deapa=union(sub.deapa$gene_id, temp.deapa$gene_id)
      
      temp.jaccard=data.frame(species=species,
                              sample=sample,
                              method=tool,
                              compare.method=k,
                              overlap.deapa.num=length(info),
                              all.deapa.num=length(all.deapa),
                              jaccard.index= length(info)/ length(all.deapa)
                              
      )
      
      res.jaccard=rbind( res.jaccard,temp.jaccard)
      
      ###（.2）Comparison of log2FC/padj Correlation------------------------------
      # Correlations are not calculated when fewer than 10 DEAPA genes are shared,
      # as the results would be of limited significance
      if(length(info)<10){
        next
      }else{
        
        ###log2FC corr---------------------------   
        
        if(compare.method=="log2FC"){
          
          temp=data.frame(row.names = row.names(sub.deapa2),
                          log2fc=sub.deapa2$log2FC,   
                          temp_log2fc=abs(temp.deapa2$log2FC)  
                          
          )
          
          
          temp<- temp %>%
            mutate(diff = log2fc-temp_log2fc) %>%
            arrange(abs(diff))  %>% 
            #slice_head(n = 600)
            slice_head(prop= 1)
          
          
          
          cor=psych::corr.test(temp$log2fc,  temp$temp_log2fc,
                               use = "pairwise", 
                               method="pearson", 
                               adjust = "fdr"  
          )
          
          
          temp.res=data.frame(species=species,
                              sample=GSM,
                              method=tool,
                              compare.method=k,
                              cor=cor$r,
                              p.adj=cor$p.adj,
                              deapa.num=cor$n
                              
          )
          
          
          #padj corr-------------------------------------------------
          
        } else if(compare.method=="padj"){
          
          
          #sub.temp.deapa=sub.temp.deapa[row.names(sub.deapa),]
          sub.deapa2$padj.rank <- rank(sub.deapa2$padj, ties.method = "min")
          temp.deapa2$padj.rank <- rank(temp.deapa2$padj, ties.method = "min")
          
          temp=data.frame(row.names = row.names(sub.deapa2),
                          padj.rank=sub.deapa2$padj.rank,
                          temp_padj.rank=temp.deapa2$padj.rank
          )
          
          cor=psych::corr.test(temp$padj.rank,  temp$temp_padj.rank,
                               use = "pairwise", 
                               method="spearman", 
                               adjust = "fdr"   
          )
          
          temp.res=data.frame(species=species,
                              sample=sample,
                              method=tool,
                              compare.method=k,
                              cor=cor$r,
                              p.adj=cor$p.adj,
                              deapa.num=cor$n
                              
          )
          
        }
        
        res=rbind(res,temp.res)
        
      }
    }
    
    message(paste0(sample,": (",tool," vs ",k,") ",j,"/",length(tool.lists)))
  }
}



##rename the name of method
rename_method<- function(x) {
  ifelse(!grepl("_bulk$", x), paste0(x, "_sc"), x)
}

res.jaccard$method <- rename_method(res.jaccard$method)
res.jaccard$compare.method <- rename_method(res.jaccard$compare.method)

res$method<- rename_method(res$method)
res$compare.method <- rename_method(res$compare.method)

write.csv(res.jaccard,file="D:/DEAPA/summary/temp/fig3/res.jaccard.csv",row.names = FALSE)
write.csv(res,file="D:/DEAPA/summary/temp/fig3/tool.cor_padj.csv",row.names = FALSE)


###(.3)plot jaccard------------------------------------------------------------------
res.jaccard=read.csv("D:/DEAPA/summary/temp/fig3/res.jaccard.csv")

######Calculate the mean Jaccard index
data= res.jaccard %>%
  group_by(method, compare.method) %>%
  summarise(
    mean_jaccard = mean(jaccard.index,na.rm = TRUE),
    num_samples = n(),
    .groups = 'drop'
  )


##Order methods based on Jaccard similarity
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

text.cols2 <- text.cols2[levels(data$method)]

##p1:Create the clustering dendrogram------------------------------------------------
#Create a colored dendrogram object
library(dendextend)
library(ggdendro)
dend <- as.dendrogram(hc) %>%
  set("branches_k_color", k = 3, 
      value = c("#6c506e", "#dd6b6b", "#c2dbc0")) %>%  
  set("labels_cex", 0.8)              

plot(dend)
#cluster_groups <- cutree(hc, k = 3) 

dend_data <- ggdendro::dendro_data(dend)       


n_columns=ncol(cor)
dend_plot <- ggplot(segment(dend_data)) +
  geom_segment(aes(x = x, y = y, xend = xend, yend = yend))+
  scale_x_continuous(
    # Key: align the x-axis range of the dendrogram with the heatmap columns
    breaks = 1:n_columns,
    limits = c(0.5, n_columns + 0.5),
    expand = expansion(0)  
  )+ 
  #geom_segment(aes(x = x, y = y, xend = xend, yend = yend,color = factor(cluster_groups))  
  #) +
  #scale_color_manual(values = c("#E6CDC6", "#a0afb6", "#B3B69C")) +  
  theme_void() +
    theme(
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      plot.margin = margin(t = 5, r = 5, b = -12, l = 5, unit = "pt")
    ) +scale_y_reverse(expand = c(0, 0))  

###p2:plot heatmap------------------------------------------------------------------

text.cols2 <- text.cols2[levels(data$method)]

#col=brewer.pal(9,"Greens")
col=rev(c("#1c3a4b","#2b5060","#3a6775","#4a7f89","#5c979c","#6eada8",
      "#88c2b2","#a4d3d3","#c8e2d6","#e8f1eb"))

col3=rev(c("#501f2a","#6b2e38","#833d47","#9a4d57","#b15f69","#c97a83",
           "#e19c9f","#efbdb6","#f7d9ca","#fae9dc"))

col2=c("#F7FBFF", "#DEEBF7", "#C6DBEF", "#9ECAE1", "#6BAED6",
       "#4292C6", "#2171B5", "#08519C", "#08306B")

heatmap_plot=ggplot(data, aes(x = method, y =compare.method, fill =mean_jaccard)) + #fill =-1*log10(p.adj)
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
  ###点的大小相关设置
  #scale_size_continuous(
  #  range = c(5, 10) ,    
  #  guide = guide_legend(         
#    override.aes = list(shape = 22))
#,guide = "none"         
#) + 
# 形状映射设置（显著=实心圆，不显著=星号）
#scale_shape_manual(
#  values = c("Not significant" = 8, "Significant" = 22),
#  guide = guide_legend(title = "")
#) +
scale_fill_gradientn(
  colors =col2)+  
  geom_text(aes(label = round(mean_jaccard, 2)), 
            size = 2, 
            color = "black") + 
  theme_minimal()+
  theme_bw()+
  labs(x=element_blank(),y=element_blank(),
       title = "",
       fill="Average Jaccard Index",
       size="Sample Number") + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1,size = 7,colour = text.cols2),
        axis.text.y = element_text(angle = 45, hjust = 1,size = 7,colour = text.cols2),
        legend.position = "top",
        panel.background = element_rect(fill =  "gray100", color = 'white'),
        panel.grid.major = element_line(color = 'white', linetype = 'dotted'),
        panel.grid.minor = element_line(color = 'green', size = 2),
        legend.title = element_text(size = 7),  
        panel.grid = element_blank(),        
        axis.title.y = element_blank(),        
        #axis.text.y = element_blank(),         
        axis.ticks.y = element_blank()         
       
  ) 


print(heatmap_plot)

topptx(heatmap_plot, filename = paste0("tool_agreement/jaccard.index/","tool.jaccard.pptx"), width = 7, height = 8)
graph2png(file=paste0("tool_agreement/jaccard.index/","tool.jaccard.png") ,width=7,height=8) 


p<- heatmap_plot /  dend_plot + 
  plot_layout(heights = c(4, 0.7))  



topptx(p, filename = paste0("tool_agreement/jaccard.index/","sup.tool.jaccard.pptx"), width = 8, height = 7.5)

print(p)
graph2png(file=paste0("tool_agreement/jaccard.index/","sup.tool.jaccard.png") ,width=8,height=7.5)  


##(.4)pot_padj.cor----------------------------------------------------------
index="padj"  #log2fc

res=read.csv("D:/DEAPA/summary/temp/fig3/tool.cor_padj.csv")

##Calculate the mean correlation between methods across all samples
# Remove records with deapa.gene.num < 10 (too few shared DEAPA genes may lead to unreliable correlations)
#Remove records with p.adj > 0.05 (statistically non-significant results)

res$group=paste0(res$method,"_",res$compare.method)
table(res$group)

#res$method<- rename_method(res$method)
#res$compare.method <- rename_method(res$compare.method)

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


##p1:Create the clustering dendrogram----------------------------------------------------------

#Create a colored dendrogram object
library(dendextend)
library(ggdendro)
dend <- as.dendrogram(hc) %>%
  set("branches_k_color", k = 3, 
      value = c("#6c506e", "#dd6b6b", "#c2dbc0")) %>%  
  set("labels_cex", 0.8)              

#cluster_groups <- cutree(hc, k = 3)  
plot(dend)

dend_data <- ggdendro::dendro_data(dend)    



dend_plot <- ggplot(segment(dend_data)) +
  geom_segment(aes(x = x, y = y, xend = xend, yend = yend))+
  scale_x_continuous(
    # Key: align the x-axis range of the dendrogram with the heatmap columns
    breaks = 1:n_columns,
    limits = c(0.5, n_columns + 0.5),
    expand = expansion(0)  
  )+ 
  #geom_segment(aes(x = x, y = y, xend = xend, yend = yend,color = factor(cluster_groups))  
  #) +
  #scale_color_manual(values = c("#E6CDC6", "#a0afb6", "#B3B69C")) +  
  theme_void() +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    plot.margin = margin(t = 5, r = 5, b = -12, l = 5, unit = "pt")
  ) +scale_y_reverse(expand = c(0, 0))  


###p2:plot heatmap---------------------------------------------------------------

input.data=cor
input.data$method=row.names(input.data)
input.data=input.data%>%
  pivot_longer(
    cols = -method,  
    names_to = "compare.method",  
    values_to = "mean_cor"  
  ) 
input.data$mean_cor[input.data$mean_cor == 0] <- NA




input.data$group=paste0(input.data$method,"_",input.data$compare.method)
data$group=paste0(data$method,"_",data$compare.method)
#t=setdiff(input.data$group,data$group)


loc=match(input.data$group,data$group)
input.data$num_samples=data$num_samples[loc]

#tool order
input.data$method=factor(input.data$method,
                         levels = order)

text.cols2 <- text.cols2[levels(input.data$method)]


input.data$compare.method=factor(input.data$compare.method,
                                 levels = order)
input.data$num_samples[is.na(input.data$num_samples)] <- 1

input.data <- input.data %>%
  mutate(
    is_significant = ifelse(is.na(mean_cor), "Not significant", "Significant") 
  )


col <- colorRampPalette(c("#2b5060","#FCF8E8","#ECB390"), alpha = TRUE)

col2 <- colorRampPalette(c("#2058a2","#FCF8E8","#ECB390"), alpha = TRUE)
col3 <- colorRampPalette(c("#0f86a9","#FCF8E8","#ECB390"), alpha = TRUE)


heatmap_plot=ggplot(input.data, aes(x = method, y =compare.method, fill =mean_cor)) + #fill =-1*log10(p.adj)
  geom_tile(aes(fill = rectheat),color="black",fill="white") + 
  geom_point(
    aes(#size = num_samples,         
       size=13,
        fill =mean_cor,         
        shape = is_significant ), 
    color = "#909fac",    
    stroke = 0.4          
  ) +
  scale_size_continuous(
 #   range = c(2, 7) ,    
 #   breaks = c(13,10,7,4,1),  
 #   guide = guide_legend(         
 #     override.aes = list(shape = 22))
    guide = "none"        
  ) + 
  scale_shape_manual(
    values = c("Not significant" = 8, "Significant" = 22),
    guide = guide_legend(title = "")
  ) +
  scale_fill_gradientn(
    colors =col3(8))+  #col2(10)
  geom_text(aes(label =ifelse(is_significant=="Not significant", "*", round(mean_cor, 2))), 
            size = 2, 
            color = "black") + 
  theme_minimal()+
  theme_bw()+
  labs(x=element_blank(),y=element_blank(),
       title = "",
       fill="Average Correlation Coefficient",
       size="Sample Number") + 
  theme(axis.text.x = element_text(angle = 90, hjust = 1,size = 7,colour = text.cols2),
        axis.text.y = element_text(angle = 45, hjust = 1,size = 7,colour = text.cols2),
        legend.position = "top",
        panel.background = element_rect(fill =  "gray100", color = 'white'),
        panel.grid.major = element_line(color = 'white', linetype = 'dotted'),
        panel.grid.minor = element_line(color = 'green', size = 2),
        legend.title = element_text(size = 7),  
        panel.grid = element_blank(),         
        axis.title.y = element_blank(),        
        #axis.text.y = element_blank(),         
        axis.ticks.y = element_blank()        
  ) 


print(heatmap_plot)

topptx(heatmap_plot, filename = paste0("tool_agreement/padj.cor/","tool.",index,".cor.pptx"), width = 6, height = 7)
graph2png(file=paste0("tool_agreement/padj.cor/","tool.",index,".cor.png") ,width=6,height=7)


p<- heatmap_plot /  dend_plot + 
  plot_layout(heights = c(4, 0.7))  #


topptx(p, filename = paste0("tool_agreement/padj.cor/","sup.tool.",index,".cor.pptx"), width = 8, height = 7.5)

print(p)
graph2png(file=paste0("tool_agreement/padj.cor/","sup.tool.",index,".cor.png") ,width=8,height=7.5)  



###5.Consistency analysis between DEAPA genes identified by APA index-based methods and pA-level DEPA detection methods-----------------------------

#Aim: Quantify the overlap between DEAPA genes identified by the two types of methods.

###(1)Similarity of identified DEAPA genes---------------------------------------------------

res.jaccard=read.csv("D:/DEAPA/summary/temp/fig3/res.jaccard.csv")
res=read.csv("D:/DEAPA/summary/temp/fig3/tool.cor_padj.csv")


index="jaccard"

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
  
} else if(index=="padj"){
  
  data<- res %>% 
    filter(depa.num >= 10, p.adj < 0.05)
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
  
  }





con1=c("sRUD_sc","RUD_sc","RUP_sc","PSI_sc","wPSI_sc","LinearTD_sc")
con2=setdiff(order,con1)

data=subset(data,data$method %in% con1 )


###plot-----------------------------------------

heatmap_plot=ggplot(data, aes(x = method, y =compare.method, fill =mean_cor)) + #fill =-1*log10(p.adj)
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
  ###点的大小相关设置
  #scale_size_continuous(
  #  range = c(5, 10) ,    
  #  guide = guide_legend(         
#    override.aes = list(shape = 22))
#,guide = "none"        
#) + 
# 形状映射设置（显著=实心圆，不显著=星号）
#scale_shape_manual(
#  values = c("Not significant" = 8, "Significant" = 22),
#  guide = guide_legend(title = "")
#) +
scale_fill_gradientn(
  colors =col)+  #col2(10)
  geom_text(aes(label = round(mean_cor, 2)), 
            size = 2, 
            color = "black") + 
  theme_minimal()+
  theme_bw()+
  labs(x=element_blank(),y=element_blank(),
       title = "",
       fill=label,
       size="Sample Number") + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1,size = 7),
        axis.text.y = element_text(angle = 45, hjust = 1,size = 7),
        panel.background = element_rect(fill =  "gray100", color = 'white'),
        panel.grid.major = element_line(color = 'white', linetype = 'dotted'),
        panel.grid.minor = element_line(color = 'green', size = 2),
        legend.title = element_text(size = 7),  
        panel.grid = element_blank(),        
        axis.title.y = element_blank(),       
        #axis.text.y = element_blank(),        
        axis.ticks.y = element_blank()       
        
  ) 

topptx(heatmap_plot, filename = paste0("sub.tool.",index,".cor.pptx"), width = 5.5, height = 6)

print(heatmap_plot)
graph2png(file=paste0("sub.tool.",index,".cor.png") ,width=5.5,height=6) 


###6.Network visualization of similarity in DEAPA gene identification between methods-----------------------------
library(igraph)
library(ggraph)
library(tidygraph)

type="jaccard.index" #jaccard.index/padj.cor

if(type=="jaccard"){
  res.jaccard=read.csv("D:/DEAPA/summary/temp/fig3/res.jaccard.csv")
  fig.name="jaccard.index/tool.jaccard"
  lab="Method similarity network (Jaccard Index > "
  col= c("Pseudo-bulk DEPA"="#2c4ca0","Single-cell DEPA"="#c4e4eb", 
  "Pseudo-bulk DEAPA"="#b25f79","Single-cell DEAPA"="#ffdeeb")
  
  ###Calculate the mean Jaccard index
  
  data= res.jaccard %>%
    group_by(method, compare.method) %>%
    summarise(
      mean_jaccard = mean(jaccard.index,na.rm = TRUE),
      num_samples = n(),
      .groups = 'drop'
    )
  
  
  #Create the similarity matrix
  cor=data[,c(1,2,3)]
  cor=tidyr::pivot_wider(cor, 
                         names_from = compare.method, 
                         values_from = mean_jaccard)
  
  row.names(cor)=cor$method
  cor=as.matrix(cor)
  cor=cor[,-1] 
  
 # Set the threshold and retain only pairs with values >= 0.5
  threshold <- 0.5
  
}else if (type==padj.cor){
  
  res=read.csv("D:/DEAPA/summary/temp/fig3/tool.cor_padj.csv")
  fig.name="padj.cor/padj.cor"
  lab="Method similarity network (Correlation Coefficient > "
  
  col= c("Pseudo-bulk DEPA"="#5e8b3e","Single-cell DEPA"="#a9bfbf", 
         "Pseudo-bulk DEAPA"="#e68e70","Single-cell DEAPA"="#fee3ce")
  
  res$group=paste0(res$method,"_",res$compare.method)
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
  
  #Create the similarity matrix
  cor=data[,c(1,2,3)]
  cor=tidyr::pivot_wider(cor, 
                         names_from = compare.method, 
                         values_from = mean_cor)
 
  cor[is.na(cor)]=0
  
  row.names(cor)=cor$method
  cor=as.matrix(cor)
  cor=cor[,-1] 
  
  #Set the threshold and retain only pairs with values >= 0.8
  threshold <- 0.8
}


mat=cor

# Set values below the threshold to 0

mat[mat < threshold] <- 0
diag(mat) <- 0 

# Create the graph object
g <- graph_from_adjacency_matrix(mat, mode = "undirected", weighted = TRUE)


## Identify isolated nodes with no edges (Jaccard index < 0.5 or correlation coefficient < 0.8 with all other nodes)
iso_nodes <- V(g)[degree(g) == 0]$name

if (length(iso_nodes) > 0) {
  g_final <- delete_vertices(g, iso_nodes)
  message("已删除以下无连接的节点: ", paste(iso_nodes, collapse = ", "))
} else {
  g_final <- g
  message("所有节点至少存在一条连线，无需删除。")
}

node_df <- data.frame(name = V(g_final)$name) %>%
  mutate(
    type = case_when(
      # Category 1: Single-cell DEPA
      name %in% c("satuRn_sc","edgeR_sc","DTUrtle_sc","limma_sc","swish_sc","SCAPE_sc","PASTA_sc") ~ "Single-cell DEPA",
      
      # Category 2: Pseudo-bulk DEPA
      name %in% c("satuRn_bulk","edgeR_bulk","DTUrtle_bulk","limma_bulk","swish_bulk",
                  "DEXSeq_bulk","DoubleExpSeq_bulk","rats_bulk","NBSplice_bulk","fisher.test_DEPA_bulk") ~ "Pseudo-bulk DEPA",
      
      # Category 3: Single-cell DEAPA
      name %in% c("RUD_sc","sRUD_sc","RUP_sc","PSI_sc","wPSI_sc","LinearTD_sc") ~ "Single-cell DEAPA",
      
      # Category 4: Pseudo-bulk DEAPA
      name %in% c("LABRAT_bulk","fisher.test_DEAPA_bulk") ~ "Pseudo-bulk DEAPA",
      
      # label any unclassified methods as "Other"
      TRUE ~ "Other"
    )
  )


V(g_final)$type <- node_df$type

node_df <- data.frame(name = V(g)$name) %>%
  mutate(
    type = case_when(
      name %in% c("satuRn_sc","edgeR_sc","DTUrtle_sc","limma_sc","swish_sc","SCAPE_sc","PASTA_sc") ~ "Single-cell DEPA",
      
      name %in% c("satuRn_bulk","edgeR_bulk","DTUrtle_bulk","limma_bulk","swish_bulk",
                  "DEXSeq_bulk","DoubleExpSeq_bulk","rats_bulk","NBSplice_bulk","fisher.test_DEPA_bulk") ~ "Pseudo-bulk DEPA",
      
      name %in% c("RUD_sc","sRUD_sc","RUP_sc","PSI_sc","wPSI_sc","LinearTD_sc") ~ "Single-cell DEAPA",
      
      name %in% c("LABRAT_bulk","fisher.test_DEAPA_bulk") ~ "Pseudo-bulk DEAPA",
      
      TRUE ~ "Other"
    )
  )

V(g)$type <- node_df$type



set.seed(123) 
p1=ggraph(g, layout = "fr") + 
  geom_edge_link(aes(width = weight, alpha = weight), colour = "grey50") +
  scale_edge_width(range = c(0.5, 3)) +  
  scale_edge_alpha(range = c(0.4, 0.9)) + 
  
  geom_node_point(aes(colour = type), size = 6) +
  geom_node_text(aes(label = name), repel = TRUE, size = 3, fontface = "bold") +
  scale_colour_manual(values = col) +
  theme_void() +
  labs(title = paste0(lab, threshold, ")"),
       colour = "Method category")  +
  theme(legend.position = "top", plot.title = element_text(hjust = 0.5),
        legend.text = element_text(size = 7),  
        legend.title = element_text(size = 9, face = "bold") 
  )+
  guides(color = guide_legend(nrow = 2, byrow = TRUE)) 


print(p1)

topptx(p1, filename = paste0("tool_agreement/",fig.name,"(network).pptx"), width = 7.5, height =7.5)
graph2png(file=paste0("tool_agreement/",fig.name,"(network).png") ,width=7.5,height=7.5) 

##Remove isolated nodes
set.seed(123)
p2=ggraph(g_final, layout = "fr") + 
  geom_edge_link(aes(width = weight, alpha = weight), colour = "grey50") +
  scale_edge_width(range = c(0.5, 3)) +  
  scale_edge_alpha(range = c(0.4, 0.9)) + 
 
  geom_node_point(aes(colour = type), size = 6) +
  geom_node_text(aes(label = name), repel = TRUE, size = 3, fontface = "bold") +
  scale_colour_manual(values = col) +
  theme_void() +
  labs(title = paste0(lab, threshold, ")"),
       colour = "Method category") +
  theme(legend.position = "top", plot.title = element_text(hjust = 0.5),
        legend.text = element_text(size = 7),  
        legend.title = element_text(size = 9, face = "bold") 
        )+
  guides(color = guide_legend(nrow = 2, byrow = TRUE)) 

print(p2)

topptx(p2, filename = paste0("tool_agreement/",fig.name,"_sub(network)2.pptx"), width = 7.5, height =7.5)
graph2png(file=paste0("tool_agreement/",fig.name,"_sub(network)2.png") ,width=7.5,height=7.5) 





##********************II.Construct the consensus DEAPA gene set******************-------------------------

samples=c("Mouse_Sperm","Mouse_T_Cell","Mouse_TIP","Mouse_Stem_Cell","Mouse_GFP",
          "Human_Pbmc1","Human_Pbmc2","Human_Pbmc3","Human_Pbmc4","Human_Covid_Pbmc1","Human_Covid_Pbmc2",
          "Arabidopsis1","Arabidopsis2")
tool.lists=c("satuRn","edgeR","DTUrtle","limma","swish",
             "satuRn_bulk","edgeR_bulk","DTUrtle_bulk","limma_bulk","swish_bulk",
             "DEXSeq_bulk","DoubleExpSeq_bulk","rats_bulk","NBSplice_bulk","fisher.test_DEPA_bulk",
             "SCAPE","PASTA",
             "RUD","sRUD","RUP","PSI","wPSI","LinearTD","LABRAT_bulk","fisher.test_DEAPA_bulk")
#,"DEX","DE")

sub.tool.lists=c("satuRn","edgeR","DTUrtle","limma","swish",
                 "satuRn_bulk","edgeR_bulk","DTUrtle_bulk","limma_bulk","swish_bulk",
                 "DEXSeq_bulk","DoubleExpSeq_bulk","rats_bulk","NBSplice_bulk","fisher.test_DEPA_bulk",
                 "SCAPE","PASTA")


sample.data=read.csv("D:/DEAPA/summary/temp/fig3/deapa.number.csv")
deapa.lists=readRDS("D:/DEAPA/summary/temp/fig3/deapa_res.rds")
data=readRDS("D:/DEAPA/data/DEPA_res/all_data.rds")

###Key parameter settings----------------------------------------------------------
# precise: considers the number of supporting methods, significance ranking, and direction of regulation;
# simple: does not consider the direction of regulation
mode="simple"

##Criteria for filtering consensus DEAPA genes
sup.tools=c("L5","L6","L7","L8","L9","L10")

###--------------------------------------------------------------------------

com.deapa.lists=list()
anno.deapa.lists=list()
com.res=data.frame()
for( i in 1 :length(samples)){
  sample=samples[i]
  species <- unique(sample.data[sample.data$sample==sample,]$species)
  #tool.lists=names(depa.lists[[sample]])
  
  for(j in 1: length(tool.lists)){
    tool=tool.lists[j]
    
    deapa=deapa.lists[["padj_0.05"]][[sample]][[tool]]
    
    ###(1)Process DEAPA results (regulatory direction is temporarily not considered)--------------------------
    if(nrow(deapa)==0){
      col <- c("feature_id","peak","label","pa.num","depa.num","padj","padj.rank","PR")
   
      df <- data.frame(matrix(ncol = length(col), nrow = 0))
      colnames(df) <- col
      
      anno.deapa.lists[[sample]][[tool]]=df
      
    }else{
      
      #depa$feature_id=paste0(depa$peak,":",depa$change)
      deapa$feature_id=deapa$gene_id
      
      ####(2)Calculate significance rankings and percentile ranks----------------------------------------
      deapa <- deapa %>%
        {
          if("log2FC" %in% colnames(.)) {
            arrange(., padj, desc(abs(log2FC)))
            
          } else if("logFC" %in% colnames(.)) {
            arrange(., padj, desc(abs(logFC)))
          } else if("odd" %in% colnames(.)) {
            arrange(., padj, desc(abs(odd)))  
          } else if("estimates" %in% colnames(.)) {
            arrange(., padj, desc(abs(estimates)))
          } else if("Estimate" %in% colnames(.)) {
            arrange(., padj, desc(abs(Estimate)))
          } else {
            arrange(., padj)
           
          }
        } %>%
        mutate(padj.rank = row_number()) %>%
        mutate(PR = (padj.rank / nrow(.)) * 100)
     
      ### Gene-level DEAPA methods cannot identify the pA site with the most significant differential usage;
      # therefore, peak is set to NA.
      if(tool %in% c("RUD","sRUD","RUP","PSI","wPSI","LinearTD","LABRAT_bulk","fisher.test_DEAPA_bulk")){
        deapa$peak=NA
      }
      
      
      deapa=deapa[,c("feature_id","peak","label","pa.num","depa.num","padj","padj.rank","PR")]
      anno.deapa.lists[[sample]][[tool]]=deapa
      
    }
  }
  
  
  ####(3)Calculate WF (Weighted Frequency) scores--------------------------------
  if(mode=="precise"){
    # WF_gene = Σ (1 - PR) × I(DEG)
  
    wf.res=calculate_wf(anno.depa.lists[[sample]][sub.tool.lists])
    
    ####(4)Filter consensus DEAPA genes based on WF scores and the number of supporting methods----------------
    
    ## Count the number of methods supporting each DEAPA gene
    temp=as.data.frame(table(unlist(lapply( anno.deapa.lists[[sample]][sub.tool.lists], function(df) df[, 1]))))
    colnames(temp)=c("feature_id","tool.num")    
    
    
  } else if(mode=="simple"){
    
    wf.res=calculate_wf(anno.deapa.lists[[sample]][tool.lists])
    
    
    temp=as.data.frame(table(unlist(lapply( anno.deapa.lists[[sample]][tool.lists], function(df) df[, 1]))))
    colnames(temp)=c("feature_id","tool.num")  
    
  }
  
  res=left_join(wf.res,temp, by = "feature_id")
  

  ####(5)Check the final number of DEAPA genes obtained using different filtering criteria----------------------
  for(t in sup.tools){
    
    if(t== "L5"){
      min.wf=1.5
      min.tool=5 
    } else if(t=="L6"){
      min.wf=1.8
      min.tool=6 
    } else if(t=="L7"){
      min.wf=2.1
      min.tool=7 
    } else if(t=="L8"){
      min.wf=2.4
      min.tool=8 
    } else if(t=="L9"){
      min.wf=2.7
      min.tool=9 
      
    } else if(t=="L10"){
      min.wf=3
      min.tool=10 
    }
    
    sub.res=subset(res,res$wf>=min.wf & tool.num>=min.tool)
    
    com.res.temp=data.frame(species=species,
                            sample=sample,
                            mode=mode,
                            level=t,
                            deapa.num=nrow(res),
                            com.deapa.num=nrow(sub.res))
    com.res=rbind(com.res,com.res.temp)
    
    ##Count the original number of pA sites for each gene
    ref.data=data[[sample]][["satuRn"]]
    ref.data<- ref.data %>%
      group_by(gene_id) %>%
      summarise(
        pa.num = n(),  
        .groups = 'drop'   
      ) %>%
      arrange(desc(pa.num))
    
    loc=match(sub.res$feature_id,ref.data$gene_id)
    sub.res$pa.num=ref.data$pa.num[loc]
    
    if (any(is.na(loc))) {
      error("存在未匹配的gene_id")
    }else if(length(loc)==0){
      warning(paste0(tool," (",sample,")",": DEAPA的数量为0或gene_id完全不匹配"))
    }
    
    com.deapa.lists[[t]][[sample]]=sub.res
    
  }
  
  message(paste0(sample,": ",i,"/",length(samples)))
  
}

saveRDS(anno.deapa.lists,file="D:/DEAPA/summary/temp/fig3/anno.deapa.lists.rds")


saveRDS(com.deapa.lists,file=paste0("D:/DEAPA/summary/temp/fig3/",mode,"/com.deapa.lists.rds"))
write.csv(com.res,file=paste0("D:/DEAPA/summary/temp/fig3/",mode,"/com.deapa.res.csv"),row.names = FALSE)


###************III. Accuracy of DEAPA gene identification based on the consensus DEAPA gene set**************----------------

###1.Number of consensus DEAPA genes across different samples---------------------------------------------------

mode="simple"
level="L9"
res=read.csv(paste0("D:/DEAPA/summary/temp/fig3/",mode,"/com.deapa.res.csv"))

#data=res[,c(8,1,3)]
data=res[res$level==level,]
data$species<-factor(data$species,
                     levels = c("Mouse","Human","Arabidopsis"))

order=data %>%
  group_by(species,level)%>%
  arrange(desc(com.deapa.num),.by_group = TRUE)



data$sample <- factor(data$sample,
                      levels=unique(order$sample)
)

col=c("Mouse" ="#D99267","Human"='#163859',"Arabidopsis"="#064D4B")

p=ggplot(data, 
         aes(x=sample, y=com.deapa.num,
             fill=species)) +
  geom_bar(
    stat = "identity"
    ,alpha=0.7
    #width = 0.7,                  
    #position = position_dodge(0.8) 
  )+
  
  geom_text(
    aes(#label = sprintf("%.3f", score)),  
      label =com.deapa.num ),  
    position = position_dodge(0.8),  
    vjust = -0.3,       
    size = 1.5           
  ) +
  p_theme+
  labs(x="",y=bquote("No. of consensus DEAPA genes"),
       #fill="Species",
       title = "")+
  #scale_x_reverse() +  
  #scale_y_discrete(position = "right") + 
  #guides(fill='none')+  
  guides(fill = guide_legend(title = 'Species'))+
  scale_fill_manual(values=col)+
  theme(
    axis.text.x = element_text(angle = 45,hjust=1,size = 7),

    strip.text.x = element_text(size=7),
    #strip.placement = "right"  ,
    element_rect(fill = "grey"),
    legend.position = "top",  
    #legend.justification = "center",  
    legend.direction = "horizontal"  
  )


topptx(p, filename = paste0(mode,"/",level,"_con.deapa.num.pptx"), width = 3.5, height = 3.5)

print(p)
graph2png(file=paste0(mode,"/",level,"_con.deapa.num.png") ,width=3.5,height=3.5) 

###2.Evaluate the accuracy of DEAPA gene identification-----------------------------------------------------
###(1)Calculate precision and recall-------------------------------------------
mode="simple"
sup.tools=c("L5","L6","L7","L8","L9","L10")

sample.data=read.csv("D:/DEAPA/summary/temp/fig3/deapa.number.csv")
anno.deapa.lists=readRDS("D:/DEAPA/summary/temp/fig3/anno.deapa.lists.rds")
com.deapa.lists=readRDS(paste0("D:/DEAPA/summary/temp/fig3/",mode,"/com.deapa.lists.rds"))


samples=c("Mouse_Sperm","Mouse_T_Cell","Mouse_TIP","Mouse_Stem_Cell","Mouse_GFP",
          "Human_Pbmc1","Human_Pbmc2","Human_Pbmc3","Human_Pbmc4","Human_Covid_Pbmc1","Human_Covid_Pbmc2",
          "Arabidopsis1","Arabidopsis2")

tool.lists=c("satuRn","edgeR","DTUrtle","limma","swish",
             "satuRn_bulk","edgeR_bulk","DTUrtle_bulk","limma_bulk","swish_bulk",
             "DEXSeq_bulk","DoubleExpSeq_bulk","rats_bulk","NBSplice_bulk","fisher.test_DEPA_bulk",
             "SCAPE","PASTA",
             "RUD","sRUD","RUP","PSI","wPSI","LinearTD","LABRAT_bulk","fisher.test_DEAPA_bulk")
#,"DEX","DE")

sub.tool.lists=c("satuRn","edgeR","DTUrtle","limma","swish",
                 "satuRn_bulk","edgeR_bulk","DTUrtle_bulk","limma_bulk","swish_bulk",
                 "DEXSeq_bulk","DoubleExpSeq_bulk","rats_bulk","NBSplice_bulk","fisher.test_DEPA_bulk",
                 "SCAPE","PASTA")


res=data.frame()
for( i in 1 :length(samples)){
  sample=samples[[i]]
  species <- unique(sample.data[sample.data$sample==sample,]$species)
  
  if(mode=="precise"){
    tool.lists=sub.tool.lists
    
  } else if(mode=="simple"){
    tool.lists=names(anno.deapa.lists[[sample]]) 
    #tool.lists=sub.tool.lists
  } else {
    warning("mode must be precise or simple!!")
  }
  
  
  for(j in 1: length(tool.lists)){
    tool=tool.lists[j]
    
    deapa=anno.deapa.lists[[sample]][[tool]]
    
    for (t in sup.tools){
      
      com.deapa=com.deapa.lists[[t]][[sample]]
      
  
    
        temp.res=data.frame(species=species,
                            sample=sample,
                            mode=mode,
                            level=t,
                            method=tool,
                            #pa.num.category = pa.num,
                            com.deapa.num=nrow(com.deapa),
                            deapa.num=nrow(deapa),
                            overlap.deapa.num=length(intersect(deapa$feature_id,com.deapa$feature_id))
                            
                            
        )
      
      temp.res <-temp.res %>%
        group_by(sample, level,method) %>%
        mutate(
          
          precision = overlap.deapa.num / deapa.num,
          recall = overlap.deapa.num / com.deapa.num
        ) %>%
        #fill(precision, recall, .direction = "downup") %>%
        ungroup()
      
      
      res=rbind(res,as.data.frame(temp.res))
      
      
      }
    
    message(paste0(sample,"(",tool,")",": ",j,"/",length(tool.lists)))
    
  }
  
}


##rename method
res$method <- ifelse(
  !grepl("_bulk$", res$method),  
  paste0(res$method, "_sc"), 
  res$method                
)



write.csv(res,file=paste0("D:/DEAPA/summary/temp/fig3/",mode,"/deapa.res.csv"),row.names = FALSE)

###plot--------------------------------------------------------------------------

###p1:Scatter plot with error bars-----------------------------------------------------------
mode="simple"
level="L9"

sample.data=read.csv("D:/DEAPA/summary/temp/fig3/deapa.number.csv")

res=read.csv(paste0("D:/DEAPA/summary/temp/fig3/",mode,"/deapa.res.csv"))

res$precision[is.na(res$precision)] <- 0

test= res[res$sample=="Mouse_Sperm" & res$level=="L9",]%>%
  arrange(desc(recall))
test


data <- res[res$level==level,] %>%
  group_by(method) %>%
  summarise(
    mean.precision=mean(precision, na.rm = TRUE),
    mean.recall=mean(recall, na.rm = TRUE),
    se_precision = sd(precision, na.rm = TRUE) / sqrt(n()),
    se_recall = sd(recall, na.rm = TRUE) / sqrt(n()),
    n_samples = n()  # 样本数量
  ) %>%
  ungroup()

loc=match(data$method,sample.data$method)
if (any(is.na(loc))) {
  stop("data中存在匹配的method")
}

data$type=sample.data$level[loc]

# tool order(based on F1-score)
res$f1_score=ifelse(res$precision + res$recall == 0, 
                    0, 
                    2*(res$precision * res$recall) / (res$precision + res$recall))

order=res[res$level==level,]%>% 
  group_by(method)%>%
  summarise(mean.f1=mean(f1_score, na.rm = TRUE),
            mean.precision=mean(precision, na.rm = TRUE),
            mean.recall=mean(recall, na.rm = TRUE))%>%
  arrange(desc(mean.f1))

data$method=factor(data$method,
                   levels =order$method )

# Assign point shapes to each method according to the desired method order
method_order <- order$method  
shape_for_method <- sapply(method_order, function(m) {
  if (!m %in% c("RUD_sc","sRUD_sc","RUP_sc","PSI_sc","wPSI_sc","LinearTD_sc","LABRAT_bulk","fisher.test_DEAPA_bulk")) {
    return(16)  
  } else {
    return(8)   
  }
})


p=ggplot(data, aes(x = mean.recall, y = mean.precision, 
                   color = method,shape=type)) +
  geom_point(size =4, alpha = 1,stroke = 0.8) + 
 
  scale_shape_manual(values = c("DEPA" = 16, 
                                "DEAPA gene" = 8))+
  
  geom_errorbar(aes(ymin = mean.precision - se_precision, 
                    ymax = mean.precision + se_precision),
                width = 0.01, size = 0.6) +

  geom_errorbarh(aes(xmin = mean.recall - se_recall, 
                     xmax = mean.recall + se_recall),
                 height = 0.01, size = 0.6) +
 
  scale_x_continuous(limits = c(0, 1),
                     breaks = seq(0, 1, by = 0.2)) +
  scale_y_continuous(limits = c(0, 1),
                     breaks = seq(0,1, by = 0.2)) +
  scale_color_manual(values=tool.col)+
  labs(x = "Recall", y = "Precision",
       color = NULL, size = "Sample Size") +
  theme_classic() +
  theme(legend.text = element_text(size = 7),
        legend.position = "top",
        legend.direction = "horizontal",
        legend.spacing.x = unit(0.2, "cm"),  
        legend.spacing.y = unit(0.1, "cm"),  
        legend.margin = margin(0, 0, 10, 0))+  
  guides(color="none",
    color = guide_legend(
      nrow = 5,        
      byrow = TRUE,    
    override.aes = list(shape = shape_for_method)  
  ),
shape = "none"  
)    


topptx(p, filename = paste0(mode,"/",level,"_precision+recall.pptx"), width = 6.5, height = 7)

print(p)
graph2png(file=paste0(mode,"/",level,"_precision+recall.png") ,width=6.5,height=7) 



###p2:Lollipop plot showing mean F1 scores------------------------------------------------------------
mode="simple"
#precision/recall/F1 score
index="F1 score"
level="L9"

res=read.csv(paste0("D:/DEAPA/summary/temp/fig3/",mode,"/deapa.res.csv"))

res$precision[is.na(res$precision)] <- 0

res$f1_score=ifelse(res$precision + res$recall == 0, 
                    0, 
                    2*(res$precision * res$recall) / (res$precision + res$recall))

data =res[res$level==level,]%>% 
  group_by(level,method)%>%
  summarise(mean.f1=mean(f1_score, na.rm = TRUE),
            mean.precision=mean(precision, na.rm = TRUE),
            mean.recall=mean(recall, na.rm = TRUE))

loc=match(data$method,sample.data$method)
if (any(is.na(loc))) {
  stop("data中存在匹配的method")
}

data$type=sample.data$level[loc]


if(index=="F1 score"){
  
  #tool order
  order=res[res$level==level,]%>% 
    group_by(method)%>%
    summarise(mean.f1=mean(f1_score, na.rm = TRUE))%>%
    arrange(desc(mean.f1)) 
  
  
}else if(index=="precision"){
  
  
  #tool order
  order=res[res$level==level,]%>% 
    group_by(method)%>%
    summarise(mean.precision=mean(precision, na.rm = TRUE))%>%
    arrange(desc(mean.precision)) 
  
}else if(index=="recall"){
  
  #tool order
  order=res[res$level==level,]%>% 
    group_by(method)%>%
    summarise(mean.recall=mean(recall, na.rm = TRUE))%>%
    arrange(desc(mean.recall)) 
  
}

#data$method=factor(data$method,
#                   levels = rev(order$method))

data$method=factor(data$method,
                   levels = order$method)

text.cols2 <- text.cols2[levels(data$method)]

p=ggplot(data, aes(x =method, y = mean.f1,fill=method,group=method)) +
  geom_segment(
    aes(x = method, xend = method, y = 0, yend = mean.f1),
    color = "grey50",  
    linewidth = 1      
  ) +
  geom_point(
    #aes(shape = type,color=method),  
    size=3.5,
    color = "grey50",      
    #fill = "white",         
    shape = 21,           
    stroke = 1,           
    alpha=0.9
  ) +
  
  scale_shape_manual(values = c("DEPA" = 16, 
                                "DEAPA gene" = 8))+
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, by = 0.2))+
  p_theme+
  labs(x=NULL,y=paste0("Average ",index),title = "")+
  guides(
    #fill=guide_legend(title="Method")
    #shape=guide_legend(title="Type"),
    shape="none",
    color="none",
    fill='none' )+
  #guides(fill='none')+
  scale_fill_manual(values=tool.col)+
  scale_color_manual(values=tool.col)+
  theme(legend.position = "top",
        axis.text.x = element_text(angle = 45,hjust=1,size=7,colour = text.cols2),
        strip.text.x = element_text(size=8),
        element_rect(fill = "grey")
       
  )

topptx(p, filename = paste0(mode,"/",level,"_mean.",index,".pptx"), width = 6, height = 5)

print(p)
graph2png(file=paste0(mode,"/",level,"_mean.",index,".png") ,width=6,height=5)


###***************IV. Downstream evaluation of DEAPA events identified by different methods------------------------

###1.Boxplot showing clustering scores based on the expression profiles of DEPAs or all pAs of DEAPA genes-----------
res=read.csv("D:/DEAPA/summary/temp/fig3/cell.cluster/cluster.res.csv")
head(res)

index.type="ARI"
#head(res)
if(index.type=="ARI"){
  data=subset(res,res$method=="ARI")
  
  y.lab="Adjusted Rand Index"
  
}else if(index.type=="NMI"){
  data=subset(res,res$method=="NMI")
  y.lab="Normalized Mutual Information"
  
}else if(index.type=="SC"){
  data=subset(res,res$method=="SC")
  y.lab="Silhouette Coefficient"
  
} else if(index.type=="DBI"){
  data=subset(res,res$method=="DBI")
  y.lab="Davies-Bouldin Index"
  
} else if(index.type=="SC_ground"){
  data=subset(res,res$method=="SC_ground")
  y.lab="Silhouette Coefficient (based on true label)"
  
  
}

##tool order
order= data %>%
  group_by(tool)%>%
  summarise(
    mean.value= mean(value, na.rm = TRUE),
    
    sd_score = sd(value, na.rm = TRUE),
    min_score = min(value, na.rm = TRUE),
    max_score = max(value, na.rm = TRUE),
    median_score = median(value, na.rm = TRUE),
    mad_score = mad(value, na.rm = TRUE),  
    cv_mad = mad_score / median_score,    
    n = n()
    
  )%>%
  mutate(
    median_norm = (median_score - min(median_score)) / 
      (max(median_score) - min(median_score)),
    cv_norm = 1 - (cv_mad - min(cv_mad)) / 
      (max(cv_mad) - min(cv_mad)),
    combined_score = 0.8 * median_norm + 0.2 * cv_norm
  ) %>%
  arrange(desc(median_score), cv_mad)  
#arrange(desc(combined_score))

if(index.type=="DBI") {
  data$tool=factor(data$tool,
                   levels = rev(order$tool)
                 
  )
  
  
} else{
  data$tool=factor(data$tool,
                   levels = order$tool
                 
  )
  
}

text.cols2 <- text.cols2[levels(data$tool)]


cols=c("Gene Counts"="#fff9c4",
       "pA Counts"="#6acfc7",
       "RUD"="#e0f7e6")

cols=c("Gene Counts"="#E6CDC6",
       "pA Counts"="#B3B69C",
       "RUD"="#a0afb6")



p=ggplot(data, aes(x=tool,y=round(value,2),
                   color=tool,
                   fill=tool
)
) +
  geom_boxplot(
    width = 0.6,               
    alpha = 0.7,               
    outlier.shape = 21,        
    outlier.size = 1,           
    outliers=F,
    #coef = 0,               
    position = position_dodge(width = 0.8)  
  ) +
  scale_color_manual(values = tool.col) +  
  scale_fill_manual(values =tool.col) +  
  stat_boxplot(geom='errorbar',width=0.15,
               position = position_dodge(width = 0.8))+
  labs(
    x = "", 
    y = y.lab, 
    title = "" ,
    fill = ""  
  )+
  p_theme+
  guides(fill="none",color="none")+ 
  theme(legend.position = "top",
        axis.text.x = element_text(angle = 45,hjust=1,size=7,colour = text.cols2),
        #strip =FALSE, 
        strip.text.x = element_text(size=9),
        element_rect(fill = "grey"))


topptx(p, filename = paste0("cell.cluster/",index.type,".boxplot.pptx"), width = 5, height = 5)

print(p)
graph2png(file=paste0("cell.cluster/",index.type,".boxplot.png"),width=5,height=5) 

###*****************************************************************------------
###**2.Gene enrichment analysis--------------------------------------------------------------
###*

#(P1)Bubble plot showing GO enrichment results--------------------------------------------------------
level="L9"
res.lists=readRDS(paste0("D:/DEAPA/summary/temp/fig3/",level,"_go_res.lists.rds"))


samples=c("Mouse_Sperm","Mouse_T_Cell","Mouse_TIP","Mouse_Stem_Cell","Mouse_GFP",
          "Human_Pbmc1","Human_Pbmc2","Human_Pbmc3","Human_Pbmc4","Human_Covid_Pbmc1","Human_Covid_Pbmc2",
          "Arabidopsis1","Arabidopsis2")


sample=samples[1]

#GO enrichment results (extract the top 5 terms from the GO results of each method)----------
top_go=5
tool.lists=names(res.lists[[sample]])

res=data.frame()
for (j in 1: length(tool.lists)){
  tool=tool.lists[j]
  temp.res=subset(res.lists[[sample]][[tool]],res.lists[[sample]][[tool]]$ONTOLOGY=="BP")
  
  temp.res=temp.res[,c(1,3,4,5,7,10)]
  
  temp.res=temp.res %>%
    mutate(log10padj=-log10(p.adjust),
           method=tool)%>%
    arrange(p.adjust,desc(Count)) %>%          
    slice_head(n = top_go) 
  
  res=rbind(res,temp.res)
  
}

res$method <- ifelse(
  grepl("_bulk$", res$method) | res$method == "com.gene",
  res$method,
  paste0(res$method, "_sc")
  
)

##Order and group GO terms---------------------------------------------------
input.data=res

# Count the number of methods in which each GO term appears
# Sort by the number of supporting methods, and by padj when supported by only one method
term.order <- res %>%
  group_by(Description) %>%
  summarise(
    count = n(),               
    min_padj = min(p.adjust)       
  ) %>%
  arrange(
    desc(count),              
    min_padj                
  )

## Place literature-reported pathways first, followed by pathways supported by multiple methods, 
#and finally pathways enriched by a single method

important.term=c("proteasome-mediated ubiquitin-dependent protein catabolic process",
                 "cilium organization","cilium assembly","autophagy", #"spermatid differentiation",
                 "spermatid development","germ cell development","Golgi vesicle transport")

term.order.arranged <- term.order[order(
  !term.order$Description %in% important.term,
  
  match(term.order$Description, important.term),
  -term.order$count,
  term.order$min_padj,
  na.last = TRUE), ]

#Add grouping information to GO terms

term.order.arranged <- term.order.arranged %>%
  mutate(group = case_when(
    Description %in% important.term ~ "Key biological processes",
    count > 1 ~ "Biological processes\n supported by multiple methods",
    count == 1 ~ "Biological processes\n supported by a single method",
    TRUE ~ NA_character_  
  ))

loc=match(input.data$Description,term.order.arranged$Description)
table(is.na(loc))
input.data$group=term.order.arranged$group[loc]



##Order methods by F1 score for DEAPA detection---------------------------
data.res=read.csv("D:/DEAPA/summary/temp/fig3/simple/deapa.res.csv")

data.res$precision[is.na(data.res$precision)] <- 0

data.res$f1_score=ifelse(data.res$precision + data.res$recall == 0, 
                    0, 
                    2*(data.res$precision * data.res$recall) / (data.res$precision + data.res$recall))


tool.order =data.res[data.res$sample==samples[1] & data.res$level=="L9",] %>% 
  #group_by(method) %>%
  #summarise(
  #  mean.precision = mean(precision, na.rm = TRUE),
  #  mean.recall    = mean(recall,    na.rm = TRUE)
  #) %>%
  arrange(desc(f1_score))


input.data$Description<- factor(input.data$Description,
                                levels =term.order.arranged$Description)
input.data$method <- factor(input.data$method,
                            levels =c("com.gene",tool.order$method),
                            labels = c("Consensus Gene",tool.order$method))


text.cols2 <- c("black",text.cols2[tool.order$method])


##Custom function for grouped y-axis background display---------------------------------------------
add_annotation_custom <- function (grob, xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf, data) 
{
  layer(data = data, stat = StatIdentity, position = PositionIdentity, 
        geom = ggplot2:::GeomCustomAnn,
        inherit.aes = TRUE, params = list(grob = grob, 
                                          xmin = xmin, xmax = xmax, 
                                          ymin = ymin, ymax = ymax))
} 

annotation_custom2 <- function(plot_data, group_name, fill_color, 
                               x_base = 0.1, y_base = 0.5,text.size=0.6) {
  
  n_rows <- plot_data %>%
    filter(group == group_name) %>%
    pull(Description) %>%
    n_distinct()
  
  max_text_width <- plot_data %>%
    #filter(group == group_name) %>%
    pull(Description) %>%
    strwidth(units = "inches", cex = text.size) %>% 
    max(na.rm = TRUE)
  
  x_offset <- max_text_width * 9  
  ymax_value <- n_rows + y_base + 0.1  
  
  add_annotation_custom(
    grob = rectGrob(gp = gpar(fill = fill_color, col = fill_color)),
    data = plot_data %>% filter(group == group_name),
    xmin = -x_offset,
    xmax = x_base,
    ymin = y_base,
    ymax = ymax_value
  )
}


#####plot---------------------------------------------------------

col=rev(c("#501f2a","#6b2e38","#833d47","#9a4d57","#b15f69","#c97a83",
          "#e19c9f","#efbdb6","#f7d9ca","#fae9dc"))


##Set facet style
ridiculous_strips <- strip_themed(  
  text_y = elem_list_text(           
    colour = c("#6378af","#EDB749","#9a4d57"),  
    face = c("bold","bold","bold"),  
    size = c(7,7,7)),    
  background_y = elem_list_rect(      
    fill = c("#acbedc","#FCFAD9","#f1c0be"))
) 



p= ggplot(input.data, aes(x = method, y = Description, fill =log10padj)) + #fill =-1*log10(p.adj)
  geom_tile(aes(fill = rectheat),color="grey80",fill="white") + 
  #geom_tile(color="grey80",fill="white",size=0.1)+
  geom_point(
    aes(size = Count,        
        fill =log10padj) ,        
    #size=3,
    shape = 21 ,
    color = "#909fac",    
    stroke = 0.3          
  ) +
  scale_size_continuous(
    range = c(3, 7) ,    
    guide = guide_legend(         
      override.aes = list(shape = 21)),
    #guide = "none"        
  ) + 
  #scale_shape_manual(
  #  values = c("Not significant" = 8, "Significant" = 22),
  #  guide = guide_legend(title = "")
  #) +
  scale_fill_gradientn(
    colors =col)+  #col2(10)
  #geom_text(aes(label =round(log10padj, 2)), 
  #          size = 3, 
  #          color = "black") +
  facet_grid2(vars(group),scale="free_y",switch = "y",
              space = "free_y",
              strip = ridiculous_strips)+
  theme_bw()+ 
  labs(x=element_blank(),y=element_blank(),
       title =sample,
       fill="-log10(p.adjust)",
       size="Gene Number") + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1,size = 7,color = text.cols2),
        axis.text.y = element_text(angle = 0, hjust = 1,size = 6),
        #panel.background = element_rect(fill =  "gray100", color = 'white'),
        #panel.grid.major = element_line(color = 'white', linetype = 'dotted'),
        #panel.grid.minor = element_line(color = 'green', size = 2),
        panel.background = element_blank(),  
        panel.grid.minor = element_blank(), 
        panel.grid.major = element_blank(), 
        legend.title = element_text(size = 7),  
        panel.grid = element_blank(),         
        axis.title.y = element_blank(),       
        #axis.text.y = element_blank(),        
        #axis.ticks.y = element_blank()        
        strip.placement = 'outside',  
        strip.text.y = element_text(size = 6, color = "black", face = "bold"),  
        panel.spacing.y = unit(0, "cm") 
        
  ) +
  
  coord_cartesian(clip = 'off')+
  annotation_custom2(input.data, "Key biological processes", "#f1c0be") +
  annotation_custom2(input.data, "Biological processes\n supported by multiple methods", "#FCFAD9") +
  annotation_custom2(input.data, "Biological processes\n supported by a single method", "#acbedc")


####top_go=5
topptx(p, filename = paste0(level,"_top",top_go,"_go.res(",sample,")_new.pptx"), width = 10.5, height = 10.5)

print(p)
graph2png(file=paste0(level,"_top",top_go,"_go.res(",sample,")_new.png") ,width=10.5,height=9.5) 



  
  
