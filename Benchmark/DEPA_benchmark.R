
###Load required R packages---------------------------------------------------------------------------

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
library(dplyr)
library(tidyr)
library(patchwork)
library(ggpubr)
library(cowplot) 
library(aplot)
library(RColorBrewer)
library(pROC)
#library(UpSetR)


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

##Color palette for method groups----------------------------------------------------------------------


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
fig.path <- "D:/DEAPA/summary/Figure/fig1"
if(!dir.exists(fig.path)){
  dir.create(fig.path)
}

setwd(fig.path)

###output--------------------------------------------------------------
output <- "D:/DEAPA/summary/temp/fig1"
if(!dir.exists(output)){
  dir.create(output)
}

#setwd(output)

###Integrate results ----------------------------------------------

samples=c("Mouse_Sperm","Mouse_T_Cell","Mouse_TIP","Mouse_Stem_Cell","Mouse_GFP",
          "Human_Pbmc1","Human_Pbmc2","Human_Pbmc3","Human_Pbmc4","Human_Covid_Pbmc1","Human_Covid_Pbmc2",
          "Arabidopsis1","Arabidopsis2")

data=readRDS("D:/DEAPA/data/DEPAfisher_res_all.rds")
names(data)

all.data=readRDS("D:/DEAPA/data/DEPA_res/all_data.rds")

for(i in 1: length(samples)){
  sample=samples[i]
  
  if(sample == "Human_Covid_Pbmc1") {
    temp.data = data[["Human_Covid_Pbmc2"]]
    temp.data$dataset="Human_Covid_Pbmc1"
    
  } else if(sample == "Human_Covid_Pbmc2") {
    temp.data = data[["Human_Covid_Pbmc1"]]
    temp.data$dataset="Human_Covid_Pbmc2"
    
  } else {
    
    temp.data = data[[sample]]
  }
  
  all.data[[sample]][["fisher.test_DEPA_bulk"]]=temp.data
  
}

names( all.data[[1]])

saveRDS(all.data,file="D:/DEAPA/data/DEPA_res/all_data.rds")

##***1.Number of identified DEPAs----------------------------------------------------------------
#Count the number of input pA sites and significant DEPAs identified by each method

data=readRDS("D:/DEAPA/data/DEPA_res/all_data.rds")


samples=c("Mouse_Sperm","Mouse_T_Cell","Mouse_TIP","Mouse_Stem_Cell","Mouse_GFP",
          "Human_Pbmc1","Human_Pbmc2","Human_Pbmc3","Human_Pbmc4","Human_Covid_Pbmc1","Human_Covid_Pbmc2",
          "Arabidopsis1","Arabidopsis2")
tool.lists=c("satuRn","edgeR","DTUrtle","limma","swish",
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

  for(j in 1: length(tool.lists)){
    tool=tool.lists[[j]]
    temp.data=data[[sample]][[tool]]
    
    used.data<- ifelse(tool %in% c("satuRn","edgeR","DTUrtle","limma","swish"  ), "Single-cell",
                             ifelse(tool %in% c("DEXSeq_bulk","satuRn_bulk","edgeR_bulk",
                                                "DoubleExpSeq_bulk","DTUrtle_bulk","limma_bulk",
                                                "rats_bulk","NBSplice_bulk","swish_bulk","fisher.test_DEPA_bulk"), "Bulk",
                                    ifelse(tool %in% c("SCAPE","PASTA","LABRAT"), "Single-cell",NA)))
    
    # Filter significant DEPAs (padj < 0.05 / padj < 0.01)
    data.lists[["padj_0.1"]][[sample]][[tool]]=temp.data[!is.na(temp.data$padj) & temp.data$padj < 0.1, ]
    data.lists[["padj_0.05"]][[sample]][[tool]]=temp.data[!is.na(temp.data$padj) & temp.data$padj < 0.05, ]
    data.lists[["padj_0.01"]][[sample]][[tool]]=temp.data[!is.na(temp.data$padj) & temp.data$padj < 0.01, ]
    
    
    temp=data.frame(species=species,
                    sample=sample,
                    method=tool,
                    used.data=used.data,
                    pa.num=nrow(temp.data),
                    group=c("padj<0.1","padj<0.05","padj<0.01"),
                    depa.num=c(nrow(data.lists[["padj_0.1"]][[sample]][[tool]]),
                               nrow(data.lists[["padj_0.05"]][[sample]][[tool]]),
                               nrow(data.lists[["padj_0.01"]][[sample]][[tool]]))
    )
    
    sample.data=rbind(sample.data,temp)
    
    print((paste("(",sample,")",tool,"检测的DEPA数:", nrow(data.lists[["padj_0.05"]][[sample]][[tool]]))))
    
  }
}

##rename the name of method
sample.data$method <- ifelse(
  !grepl("_bulk$", sample.data$method),  
  paste0(sample.data$method, "_sc"), 
  sample.data$method                 
)


write.csv(sample.data,file = paste0("D:/DEAPA/summary/temp/fig1/depa.number.csv"),row.names = FALSE)
saveRDS(data.lists,file=paste0("D:/DEAPA/summary/temp/fig1/sig.depa.rds"))

##plot-----------------------------------------------------------------
##add species and sample legend

legend.data <- sample.data[!duplicated(sample.data$sample),]

legend.data$sample <- factor(legend.data$sample,
                                levels= c("Human_Pbmc1","Human_Pbmc2","Human_Pbmc3","Human_Pbmc4","Human_Covid_Pbmc1","Human_Covid_Pbmc2",
                                  "Mouse_Sperm","Mouse_T_Cell","Mouse_TIP","Mouse_Stem_Cell","Mouse_GFP",
                                          "Arabidopsis1","Arabidopsis2"))

legend.data$species <- factor(legend.data$species,
                              levels= c("Human","Mouse","Arabidopsis"))

legend.data$anno <- "Sample_ID"
one.sample <-ggplot(legend.data, aes(sample, y=anno, fill=sample)) + geom_tile() + 
  scale_y_discrete(position="left") +
  scale_fill_manual(breaks = levels(legend.data$sample),
                    values=sample.col,
                    name="Sample_ID")+
  theme_minimal() + 
  theme(axis.text.x = element_blank(), 
        #axis.text.x = element_text(angle = 45,hjust=1),
        axis.ticks.x = element_blank(),
        axis.text.y =element_text(color="black",size=9,family="Arial" )) +
  xlab(NULL) + ylab(NULL) #+guides(fill=guide_legend(nrow=3,byrow=TRUE))

legend.data$anno2 <- "Species"
one.special <-ggplot(legend.data, aes(sample, y=anno2, fill=species)) + geom_tile() + 
  scale_y_discrete(position="left") +
  scale_fill_manual(
    values=species.col2,
    name="Species")+
  theme_minimal() + 
  theme(axis.text.x = element_blank(), 
        #axis.text.x = element_text(angle = 45,hjust=1),
        axis.ticks.x = element_blank(),
        axis.text.y =element_text(color="black",size=9,family="Arial" )) +
  xlab(NULL) + ylab(NULL) 

 
legend.data<-list(special=one.special,sample=one.sample)

leg.sample <- ggpubr::get_legend(legend.data$sample+
                                   theme(legend.justification = "left")+
                                   guides(fill=guide_legend(nrow=3,byrow=TRUE)))
ggpubr::as_ggplot(leg.sample)

leg.species <- ggpubr::get_legend(legend.data$special+
                                       theme(legend.justification = "left")+
                                       #theme(legend.position = c(1, 1))+
                                       guides(fill=guide_legend(nrow=1,byrow=TRUE)))

ggpubr::as_ggplot(leg.species)

aplot::plot_list(ggpubr::as_ggplot(leg.species) ,ggpubr::as_ggplot(leg.sample)  ,
                 nrow=2, tag_levels= NULL)

graph2png(file="legend_bar_annotation2.png",
          width=7.5,height=3)

p=aplot::plot_list(ggpubr::as_ggplot(leg.species) ,ggpubr::as_ggplot(leg.sample)  ,
                   nrow=2, tag_levels= NULL)
topptx(p, filename ="legend_bar_annotation2.pptx", width = 7, height = 3,units = "in")

saveRDS(legend.data,file="D:/DEAPA/summary/temp/fig1/sample_legend_bar_annotation2.rds")

#legend.data=readRDS("D:/DEAPA/summary/temp/fig1/sample_legend_bar_annotation.rds")

###main figure
data=sample.data[sample.data$group=="padj<0.05",]

data$species <- factor(data$species,
                              levels= c("Human","Mouse","Arabidopsis"))

##Order methods based on the total number of identified DEPAs
tool.order <- data %>%
  group_by(method) %>%
  mutate(total_depa = sum(depa.num)) %>%
  ungroup() %>%
  arrange(desc(total_depa))


##Order samples based on the mean number of DEPAs identified by all methods
sample.order<- data %>%
  group_by(species, sample) %>%
  summarize(
    mean.depa.num = mean(depa.num, na.rm = TRUE),
    .groups = 'drop'
  ) %>%
  arrange(species,desc(mean.depa.num))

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
            aes(x=sample, y=depa.num, group=sample,fill=sample)) +
  geom_bar(stat="identity")+
  p_theme+
  labs(x=NULL,y="No. of DEPA")+  
  theme(axis.text.x = element_text(angle = 45,hjust=1))+
  guides(fill='none')+
  scale_fill_manual(values=sample.col)+
  ggh4x::facet_grid2(vars(method),scales="free_x",drop=TRUE,space="free",
             strip = strip_colors)+
  theme(
        strip.text.y = element_text(size = 7,angle = 0
                                    ),   
        strip.background = element_rect(fill = NA, color = "lightgrey", linewidth = 0.5))+   
                                                 
scale_y_continuous(
  trans = "log10",  
  breaks = c(1, 10, 100, 1000, 10000,100000),  
  labels = c("1", "10", "100", "1000", "10000","100000")  
)


topptx(p1, filename ="depa.number.pptx", width = 8, height = 11.5,units = "in")

print(p1)
graph2png(file="depa.number.png",width=8,height=11.5)


sup.p1<-(p1 + theme(axis.text.x = element_blank())) %>% 
  aplot::insert_bottom((legend.data$sample+theme(legend.position = "none")), height=.05)  %>% 
  aplot::insert_bottom((legend.data$special+theme(legend.position = "none")), height=.05)

topptx(sup.p1, filename ="sup.depa.number.pptx", width = 8, height = 11.5,units = "in")

print(sup.p1)
graph2png(file="sup.depa.number.png",width=8,height=11.5)


##*****2.Sensitivity score for DEPA detection-----------------------------------------------------------
sample.data=read.csv("D:/DEAPA/summary/temp/fig1/depa.number.csv")

sample.data=subset(sample.data,sample.data$group=="padj<0.05")

#Min-max normalization of the number of identified DEPAs
res <- sample.data %>%
  group_by(species, sample) %>%  
  mutate(
    max.num = max(depa.num),
    min.num = min(depa.num),
    score = ifelse(
      max.num == min.num,  # If all methods have the same number of DEPAs , set the score to 0.5
      0.5,
      (depa.num - min.num) / (max.num - min.num)  
    )
  ) %>%
  ungroup()

##(1)plot: grouped by species----------------------------------------------------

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
  labs(y=NULL,x="DEPA set size score")+
  theme(#axis.text.x = element_text(angle = 45,hjust=1),
    axis.text.y = element_text(size = 7,color=text.cols2),
    strip.text.y = element_text(size = 7))+
  #guides(fill=guide_legend(title=NULL))+
  guides(fill='none')+
  scale_fill_manual(values=tool.col)+
  facet_wrap(~ species,nrow=1,drop=TRUE) #scales="free_x"
           

topptx(p, filename =paste0( "depa.num.score",".pptx"), width = 7, height = 8.5)

print(p)
graph2png(file=paste0( "depa.num.score",".png") ,width=7,height=8.5)


##****3.Consistency of DEPA identification between methods--------------------------------------------------

##(1)Proportion of DEPAs jointly identified by different numbers of methods----------------------------------------

samples=c("Mouse_Sperm","Mouse_T_Cell","Mouse_TIP","Mouse_Stem_Cell","Mouse_GFP",
          "Human_Pbmc1","Human_Pbmc2","Human_Pbmc3","Human_Pbmc4","Human_Covid_Pbmc1","Human_Covid_Pbmc2",
          "Arabidopsis1","Arabidopsis2")

depa=readRDS("D:/DEAPA/summary/temp/fig1/sig.depa.rds")
sample.data=read.csv(paste0("D:/DEAPA/summary/temp/fig1/depa.number.csv"))

depa=depa[["padj_0.05"]]
sample.data=subset(sample.data,sample.data$group=="padj<0.05")

res=data.frame()
sc.res=data.frame()
bulk.res=data.frame()
for(i in 1:length(samples)){
  sample=samples[i]
  species <- unique(sample.data[sample.data$sample==sample,]$species)
  
  #Calculate how many methods jointly identify each DEPA in each sample
  #(1)Results of all methods
  temp=as.data.frame(table(unlist(lapply(depa[[sample]], function(df) df[, "peak"]))))
  temp= temp[order(-temp$Freq), ]
  
  temp$depa.num=nrow(temp)
  #Count the number of methods with non-zero DEPA detection results
  sub.sample.data=sample.data[sample.data$sample==sample & sample.data$depa.num>0,]
  temp$tools.num=nrow(sub.sample.data)
  #Calculate the agreement score
  temp$tools.score=(temp$Freq-1)/(temp$tools.num-1)
  temp$score=sum(temp$tools.score/temp$depa.num)
  temp$sample=sample
  temp$species=species
  
  res=rbind(res,temp)
  
  
  ##（2）Results of single-cell methods
  sc.methods=c("satuRn","edgeR","DTUrtle","limma","swish",
               "SCAPE","PASTA")
  #sc.methods=sample.data[sample.data$sample==sample & !sample.data$used.data =="Bulk",]$method
  #sc.methods<- sub("_.*$", "", sc.methods)
  
  sc.temp=as.data.frame(table(unlist(lapply(depa[[sample]][sc.methods], function(df) df[, "peak"]))))
  
  sc.temp= sc.temp[order(-sc.temp$Freq), ]
  
  sc.temp$depa.num=nrow(sc.temp)
  sub.sample.data=sample.data[sample.data$sample==sample & sample.data$depa.num>0 & !sample.data$used.data =="Bulk",]
  sc.temp$tools.num=nrow(sub.sample.data)
  
  sc.temp$tools.score=(sc.temp$Freq-1)/(sc.temp$tools.num-1)
  sc.temp$score=sum(sc.temp$tools.score/sc.temp$depa.num)
  sc.temp$sample=sample
  sc.temp$species=species
  
  sc.res=rbind(sc.res,sc.temp)
 
  
  ##（3）Results of bulk methods
  bulk.methods=c("satuRn_bulk","edgeR_bulk","DTUrtle_bulk","limma_bulk","swish_bulk",
  "DEXSeq_bulk","DoubleExpSeq_bulk","rats_bulk","NBSplice_bulk","fisher.test_DEPA_bulk")
  #bulk.methods=sample.data[sample.data$sample==sample & sample.data$used.data =="Bulk",]$method
  bulk.temp=as.data.frame(table(unlist(lapply(depa[[sample]][bulk.methods], function(df) df[, "peak"]))))
  
  bulk.temp= bulk.temp[order(-bulk.temp$Freq), ]
  
  bulk.temp$depa.num=nrow(bulk.temp)
  sub.sample.data=sample.data[sample.data$sample==sample & sample.data$depa.num>0 & sample.data$used.data =="Bulk",]
  bulk.temp$tools.num=nrow(sub.sample.data)
  
  bulk.temp$tools.score=(bulk.temp$Freq-1)/(bulk.temp$tools.num-1)
  bulk.temp$score=sum(bulk.temp$tools.score/bulk.temp$depa.num)
  bulk.temp$sample=sample
  bulk.temp$species=species
  
  bulk.res=rbind(bulk.res,bulk.temp)
 
  
}

colnames(res)[1:2]=c("pA","freq")
colnames(sc.res)[1:2]=c("pA","freq")
colnames(bulk.res)[1:2]=c("pA","freq")
write.csv(res,file="D:/DEAPA/summary/temp/fig1/com.depa.stat.csv",row.names = FALSE)
write.csv(sc.res,file="D:/DEAPA/summary/temp/fig1/com.depa.stat(sc).csv",row.names = FALSE)
write.csv(bulk.res,file="D:/DEAPA/summary/temp/fig1/com.depa.stat(bulk).csv",row.names = FALSE)

sub.res=unique(res[,c(8,7,3,4,6)])
sub.res$group="ALL"

sub.sc.res=unique(sc.res[,c(8,7,3,4,6)])
sub.sc.res$group="SC"

sub.bulk.res=unique(bulk.res[,c(8,7,3,4,6)])
sub.bulk.res$group="BULK"

sub.res=rbind(sub.res,sub.sc.res,sub.bulk.res)
row.names(sub.res) <- NULL


write.csv(sub.res,file="D:/DEAPA/summary/temp/fig1/depa.agreement.score.csv",row.names = FALSE) 

##plot-----------------------------------------------------------------------
cols=c("#d93f49","#c44438","#d16d5b","#dc917b","#eabaa1","#fee3ce",
      "#832440","#9b3f5c","#b25f79","#c87d98","#dda1be","#ebcce2",
      "#a8dde1","#75b5dc","#478ecc","#326db6","#2c4ca0","#313772")

##(p1)grouped by species--------------------------------------------------
res=read.csv("D:/DEAPA/summary/temp/fig1/com.depa.stat.csv")

data<- res %>%
  group_by(species,  sample) %>%  
  dplyr::count(freq, name = "count") %>%  
  mutate(fre = count / sum(count) ,
         percent = scales::percent(fre, accuracy = 0.01) 
  ) 

data$species=factor(data$species,
                   levels= c("Human","Mouse","Arabidopsis"))


p=ggplot(data, aes(x=freq,y=round(fre,2),
                  group=factor(freq),
                  color=factor(freq))) +
  geom_boxplot(width=0.7,outlier.shape = 23,outlier.size = 1,outliers=F)+
  scale_color_manual(values=cols)+
  stat_boxplot(geom='errorbar',width=0.15)+
  labs(x="No. of methods",y=bquote("Proportion of DEPAs"), 
       title = "")+
  p_theme+
  scale_x_continuous(
    breaks = seq(1, 17, 1),
    labels = seq(1, 17, 1))+ 
  guides(fill="none",color="none")+
  theme(#legend.position = "top",
    #axis.text.x = element_text(angle = 45,hjust=1),
    #strip =FALSE, 
    
    strip.text.x = element_text(size=9),
    element_rect(fill = "grey"))+
  facet_wrap(~ species,scales="free_x",nrow=3,drop=TRUE)


print(p)

topptx(p, filename = paste0("com.depa_species.pptx"), width =6, height = 7)
graph2png(file=paste0("com.depa_species.png") ,width=6,height=7)


##(2)Consistency of DEPA identification---------------------------

compare.method="padj" #padj/log2FC

samples=c("Mouse_Sperm","Mouse_T_Cell","Mouse_TIP","Mouse_Stem_Cell","Mouse_GFP",
          "Human_Pbmc1","Human_Pbmc2","Human_Pbmc3","Human_Pbmc4","Human_Covid_Pbmc1","Human_Covid_Pbmc2",
          "Arabidopsis1","Arabidopsis2")
tool.lists=c("satuRn","edgeR","DTUrtle","limma","swish",
             "satuRn_bulk","edgeR_bulk","DTUrtle_bulk","limma_bulk","swish_bulk",
             "DEXSeq_bulk","DoubleExpSeq_bulk","rats_bulk","NBSplice_bulk","fisher.test_DEPA_bulk",
             "SCAPE","PASTA")

depa=readRDS("D:/DEAPA/summary/temp/fig1/sig.depa.rds")
sample.data=read.csv(paste0("D:/DEAPA/summary/temp/fig1/depa.number.csv"))

depa=depa[["padj_0.05"]]
sample.data=subset(sample.data,sample.data$group=="padj<0.05")


res=data.frame()
res.jaccard=data.frame()

for( i in 1 :length(samples)){
 
  sample=samples[i]
  species <- unique(sample.data[sample.data$sample==sample,]$species)
  #tool.lists=names(anno.deapa[[GSM]])
  
  for(j in 1: length(tool.lists)){
    
    tool=tool.lists[j]
    
    sub.depa=depa[[sample]][[tool]]

    for(k in tool.lists){
      temp.depa=depa[[sample]][[k]]
      
      info=intersect(sub.depa$peak, temp.depa $peak)
      
      sub.depa=as.data.frame(sub.depa)
      row.names(sub.depa)=sub.depa$peak
      
      temp.depa=as.data.frame(temp.depa)
      row.names(temp.depa)=temp.depa$peak
      
      sub.depa2=sub.depa[info,]
      temp.depa2=temp.depa[info,]
      
      ##（2.1）jaccard index of DEPA--------------------
      all.depa=union(sub.depa$peak, temp.depa$peak)
      
      temp.jaccard=data.frame(species=species,
                              sample=sample,
                              method=tool,
                              compare.method=k,
                              overlap.depa.num=length(info),
                              all.depa.num=length(all.depa),
                              jaccard.index= length(info)/ length(all.depa)
                              
      )
      
      res.jaccard=rbind( res.jaccard,temp.jaccard)
      
      ###（2.2）Comparison of log2FC/padj Correlation------------------------------
      # Correlations are not calculated when fewer than 10 DEPAs are shared,
      # as the results would be of limited significance
      if(length(info)<10){
        next
      }else{
        
        ###log2FC corr---------------------------   
        
        if(compare.method=="log2FC"){
          
          temp=data.frame(row.names = row.names(sub.depa2),
                          log2fc=sub.depa2$log2FC,   
                          temp_log2fc=abs(temp.depa2$log2FC)  
                          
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
                              gene.num=cor$n
                              
          )
          
          
          #padj corr-------------------------------------------------
          
        } else if(compare.method=="padj"){
          
          
          #sub.temp.deapa=sub.temp.deapa[row.names(sub.deapa),]
          sub.depa2$padj.rank <- rank(sub.depa2$padj, ties.method = "min")
          temp.depa2$padj.rank <- rank(temp.depa2$padj, ties.method = "min")
          
          temp=data.frame(row.names = row.names(sub.depa2),
                          padj.rank=sub.depa2$padj.rank,
                          temp_padj.rank=temp.depa2$padj.rank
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
                              depa.num=cor$n
                              
          )
          
        }
        
        res=rbind(res,temp.res)
        
      }
    }
    
    message(paste0(sample,": (",tool," vs ",k,") ",j,"/",length(tool.lists)))
  }
}

##rename method
rename_method<- function(x) {
  ifelse(!grepl("_bulk$", x), paste0(x, "_sc"), x)
}

res.jaccard$method <- rename_method(res.jaccard$method)
res.jaccard$compare.method <- rename_method(res.jaccard$compare.method)

res$method<- rename_method(res$method)
res$compare.method <- rename_method(res$compare.method)

write.csv(res.jaccard,file="D:/DEAPA/summary/temp/fig1/res.jaccard.csv",row.names = FALSE)
write.csv(res,file="D:/DEAPA/summary/temp/fig1/tool.cor_padj.csv",row.names = FALSE)

###(2.3)plot_jaccard------------------------------------------------------
res.jaccard=read.csv("D:/DEAPA/summary/temp/fig1/res.jaccard.csv")


##Compare all methods /pseudo-bulk methods /single-cell methods
index="all" #all/bulk/sc


###Calculate the mean Jaccard index

if(index=="all"){
  data= res.jaccard %>%
    group_by(method, compare.method) %>%
    summarise(
      mean_jaccard = mean(jaccard.index,na.rm = TRUE),
      num_samples = n(),
      .groups = 'drop'
    )
  
}else if(index=="bulk"){
 
  data= res.jaccard[!grepl("sc$", res.jaccard$method) & 
                      !grepl("sc$", res.jaccard$compare.method), ] %>%
    group_by(method, compare.method) %>%
    summarise(
      mean_jaccard = mean(jaccard.index,na.rm = TRUE),
      num_samples = n(),
      .groups = 'drop'
    ) 
  
}else if(index=="sc"){
  
  data= res.jaccard[grepl("sc$", res.jaccard$method) & 
                      grepl("sc$", res.jaccard$compare.method), ] %>%
    group_by(method, compare.method) %>%
    summarise(
      mean_jaccard = mean(jaccard.index,na.rm = TRUE),
      num_samples = n(),
      .groups = 'drop'
    ) 
}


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

##p1:Create the clustering dendrogram------------------------------------------------
#Create a colored dendrogram object
library(dendextend)
library(ggdendro)
dend <- as.dendrogram(hc) %>%
  set("branches_k_color", k = 3, 
      value = c("#6c506e", "#dd6b6b", "#c2dbc0")) %>%  
  set("labels_cex", 0.8)              

plot(dend)

dend_data <- ggdendro::dendro_data(dend)      



dend_plot <- ggplot(segment(dend_data)) +
  geom_segment(aes(x = x, y = y, xend = xend, yend = yend))+
  #geom_segment(aes(x = x, y = y, xend = xend, yend = yend,color = factor(cluster_groups)) 
  #) +
  #scale_color_manual(values = c("#E6CDC6", "#a0afb6", "#B3B69C")) +  
  theme_void() +
  scale_y_reverse(expand = c(0, 0))  



###p2:plot heatmap--------------------------------------------------------------

col=brewer.pal(9,"Purples")

text.cols2 <- text.cols2[levels(data$method)]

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
  geom_text(aes(label = round(mean_jaccard, 2)), 
            size = 3, 
            color = "black") + 
  theme_minimal()+
  theme_bw()+
  labs(x=element_blank(),y=element_blank(),
       title = "",
       fill="Average Jaccard Index",
       size="Sample Number") + 
  theme(axis.text.x = element_text(angle = 90, hjust = 1,size = 7
                                   ,color = text.cols2
                                   ),
        axis.text.y = element_text(angle = 45, hjust = 1,size = 7
                                   ,color = text.cols2
                                   ),
        panel.background = element_rect(fill =  "gray100", color = 'white'),
        panel.grid.major = element_line(color = 'white', linetype = 'dotted'),
        panel.grid.minor = element_line(color = 'green', size = 2),
        legend.title = element_text(size = 7),  
        panel.grid = element_blank(),         
        axis.title.y = element_blank(),       
        #axis.text.y = element_blank(),        
        axis.ticks.y = element_blank()         
  ) 


topptx(heatmap_plot, filename = paste0("tool_agreement/jaccard.index/",index,"_tool.jaccard.pptx"), width = 9.5, height = 8)

print(heatmap_plot)
graph2png(file=paste0("tool_agreement/jaccard.index/",index,"_tool.jaccard.png") ,width=9.5,height=8) 


p<- heatmap_plot /  dend_plot + 
  plot_layout(heights = c(5, 1))  

topptx(p, filename = paste0("tool_agreement/jaccard.index/",index,"_sup.tool.jaccard.pptx"), width = 9.5, height = 9)

print(p)
graph2png(file=paste0("tool_agreement/jaccard.index/",index,"_sup.tool.jaccard.png") ,width=9.5,height=9)  


##(2.4)pot_padj.cor----------------------------------------------------------

res=read.csv("D:/DEAPA/summary/temp/fig1/tool.cor_padj.csv")

##Calculate the mean correlation between methods across all samples
# Remove records with depa.num < 10 (too few shared DEPAs may lead to unreliable correlations)
#Remove records with p.adj > 0.05 (statistically non-significant results)

res$group=paste0(res$method,"_",res$compare.method)
table(res$group)


data<- res %>% 
  filter(depa.num >= 10, p.adj < 0.05)
table(data$group)

##Compare all methods /pseudo-bulk methods /single-cell methods
index="all" #all/bulk/sc

if(index=="all"){
  data= data %>%
    group_by(method, compare.method) %>%
    summarise(
      mean_cor = mean(cor),
      num_samples = n(),
      .groups = 'drop'
    )
  
} else if(index=="bulk"){
  data= data[!grepl("sc$", data$method) & 
                      !grepl("sc$", data$compare.method), ] %>%
    group_by(method, compare.method) %>%
    summarise(
      mean_cor = mean(cor),
      num_samples = n(),
      .groups = 'drop'
    )
  
}else if(index=="sc"){
  
  data= data[grepl("sc$", data$method) & 
               grepl("sc$", data$compare.method), ] %>%
    group_by(method, compare.method) %>%
    summarise(
      mean_cor = mean(cor),
      num_samples = n(),
      .groups = 'drop'
    )
  
}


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


plot(dend)

dend_data <- ggdendro::dendro_data(dend)      


dend_plot <- ggplot(segment(dend_data)) +
  geom_segment(aes(x = x, y = y, xend = xend, yend = yend))+
  #geom_segment(aes(x = x, y = y, xend = xend, yend = yend,color = factor(cluster_groups))  
  #) +
  #scale_color_manual(values = c("#E6CDC6", "#a0afb6", "#B3B69C")) +  
  theme_void() +
  scale_y_reverse(expand = c(0, 0)) 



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
input.data$compare.method=factor(input.data$compare.method,
                                 levels = order)
input.data$num_samples[is.na(input.data$num_samples)] <- 1


input.data <- input.data %>%
  mutate(
    is_significant = ifelse(is.na(mean_cor), "Not significant", "Significant") 
  )


text.cols2 <- text.cols2[levels(input.data$method)]

col <- colorRampPalette(c("#2b2e77","white","#f29a73"), alpha = TRUE)(8)

col3=colorRampPalette(c("#6378af", "white", "#e39f9f"), alpha = TRUE)(8) 
col2=colorRampPalette(c("#a9bfbf", "#FCF8E8", "#e68e70"), alpha = TRUE)(8)


heatmap_plot=ggplot(input.data, aes(x = method, y =compare.method, fill =mean_cor)) + 
  geom_tile(aes(fill = rectheat),color="black",fill="white") + 
  geom_point(
    aes(#size = num_samples,         
      size = ifelse(is_significant == "Significant", 10, 6),  
        fill =mean_cor,          
        shape = is_significant ), 
    color = "#909fac",     
    stroke = 0.5         
  ) +
  scale_size_continuous(
    #range = c(2, 9) ,    
    #breaks = c(13,10,7,4,1),  
    #guide = guide_legend(         
      #override.aes = list(shape = 22))
    guide = "none"         
  ) + 
  scale_shape_manual(
    values = c("Not significant" = 8, "Significant" = 22),
    guide = guide_legend(title = "")
  ) +
  scale_fill_gradientn(
    colors =col3)+  
  geom_text(aes(label =ifelse(is_significant=="Not significant", "*", round(mean_cor, 2))), 
            size = 2, 
            color = "black") + 
  theme_minimal()+
  theme_bw()+
  labs(x=element_blank(),y=element_blank(),
       title = "",
       fill="Average Correlation Coefficient",
       size="Sample Number") + 
  theme(#legend.position = "top" ,
       axis.text.x = element_text(angle = 90, hjust = 1,size = 7
                                   ,color = text.cols2
                                   ),
        axis.text.y = element_text(angle = 45, hjust = 1,size = 7
                                   ,color = text.cols2
                                   ),
        panel.background = element_rect(fill =  "gray100", color = 'white'),
        panel.grid.major = element_line(color = 'white', linetype = 'dotted'),
        panel.grid.minor = element_line(color = 'green', size = 2),
        legend.title = element_text(size = 7),  
        panel.grid = element_blank(),         
        axis.title.y = element_blank(),        
        #axis.text.y = element_blank(),         
        axis.ticks.y = element_blank()         
  ) 


topptx(heatmap_plot, filename = paste0("tool_agreement/padj.cor/",index,"_tool.padj.cor.pptx"), width = 7.5, height =6.5)
print(heatmap_plot)
graph2png(file=paste0("tool_agreement/padj.cor/",index,"_tool.padj.cor.png") ,width=7.5,height=6.5) 


p<- heatmap_plot /  dend_plot + 
  plot_layout(heights = c(4, 1))  #


topptx(p, filename = paste0("tool_agreement/padj.cor/",index,"_sup.tool.padj.cor.pptx"), width = 7.5, height = 7.5)

print(p)
graph2png(file=paste0("tool_agreement/padj.cor/",index,"_sup.tool.padj.cor.png") ,width=7.5,height=7.5)  


###(3)Agreement scores for DEPA identification across different sample data---------------------------------------

res=read.csv("D:/DEAPA/summary/temp/fig1/depa.agreement.score.csv")


data=res
data$species<-factor(data$species,
                     levels = c("Mouse","Human","Arabidopsis"))

order=data[data$group=="ALL",] %>%
  group_by(species,group)%>%
  arrange(desc(score),.by_group = TRUE)



data$sample <- factor(data$sample,
                      levels=unique(order$sample)
)

data$group <- factor(data$group,
                      levels=c("BULK","SC","ALL"),
                     label=c("Bulk level","Single-cell level","All"))


col=c("Mouse" ="#D99267","Human"='#163859',"Arabidopsis"="#064D4B")

##p1:Faceted bar plot showing the results-------------------------------------------------------------

p=ggplot(data, 
         aes(x=sample, y=score,
             fill=species)) +
  geom_bar(
    stat = "identity"
    ,alpha=0.7
    #width = 0.7,                  
    #position = position_dodge(0.8) 
  )+
  geom_text(
    aes(label = sprintf("%.2f", score)),  
      #label =com.depa.num ),  
    position = position_dodge(0.8),  
    vjust = -0.3,       
    size = 1.5           
  ) +
  p_theme+
  labs(x="",y=bquote("Agreement score "),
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
    element_rect(fill = "grey")
  )+facet_grid(vars(group),
               #scales="free_y",
               drop=TRUE)+ 
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) 

topptx(p, filename = paste0("agreement.score_species.pptx"), width = 5, height = 4.5)

print(p)
graph2png(file=paste0("agreement.score_species.png") ,width=5,height=4.5) 


##p2:分组柱状图展示---------------------------------------------------------
data$group <- factor(data$group,
                     levels =rev(c("Bulk level","Single-cell level","All")))


col=c("All"="#bcd381","Single-cell level"="#b25f79","Bulk level"="#ebcce2"
      )

p=ggplot(data, 
       aes(x=sample, y=score,
           fill=group)) +
  geom_bar(
    stat = "identity",
    alpha=0.7,
    width = 0.7,                  
    position = position_dodge(0.8) 
  )+
  #geom_text(
  #  aes(label = sprintf("%.2f", score)),  
    #label =com.depa.num ),  
  #  position = position_dodge(0.8),  
  #  vjust = -0.7,       
  #  size = 1.2          
  #) +
  p_theme+
  labs(x="",y=bquote("Agreement score "),
       #fill="Species",
       title = "")+
  #scale_x_reverse() +  
  #scale_y_discrete(position = "right") +  
  #guides(fill='none')+  
  guides(fill = guide_legend(title = ''))+
  scale_fill_manual(values=col)+
  
  scale_y_continuous(
    limits = c(0, 0.8),          
    breaks = seq(0, 0.8, 0.2)   
  )+
  theme(
    axis.text.x = element_text(angle = 45,hjust=1,size = 7),
    legend.position = "top" ,
    strip.text.x = element_text(size=7),
    #strip.placement = "right"  ,
    element_rect(fill = "grey")
  )


topptx(p, filename = paste0("agreement.score_group.pptx"), width = 6, height = 5)

print(p)
graph2png(file=paste0("agreement.score_group.png") ,width=6,height=5) 


###***4.Distribution of methods that uniquely identify DEPAs--------------------------------------

samples=c("Mouse_Sperm","Mouse_T_Cell","Mouse_TIP","Mouse_Stem_Cell","Mouse_GFP",
          "Human_Pbmc1","Human_Pbmc2","Human_Pbmc3","Human_Pbmc4","Human_Covid_Pbmc1","Human_Covid_Pbmc2",
          "Arabidopsis1","Arabidopsis2")

tool.lists=c("satuRn","edgeR","DTUrtle","limma","swish",
             "satuRn_bulk","edgeR_bulk","DTUrtle_bulk","limma_bulk","swish_bulk",
             "DEXSeq_bulk","DoubleExpSeq_bulk","rats_bulk","NBSplice_bulk","fisher.test_DEPA_bulk",
             "SCAPE","PASTA") 
           


# Main function: summarize DEPA identification by all methods in each sample-----------------------------------
create_depa_binary_matrix <- function(depa_list) {
  # depa_list: depa_list: a list containing 13 samples, with each sample containing DEPA identification results from 17 methods
  
  res.lists <- list()
  
  for (i in 1:length(depa_list)) {
    sample <- names(depa_list)[i]
    cat("正在处理样本:", sample, "\n")
    
    all_depas <- as.data.frame(table(unlist(lapply(depa_list[[sample]], function(df) df[, "peak"]))))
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
          detected_indices <- which(all_depas %in% tool_depas$peak)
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
depa=readRDS("D:/DEAPA/summary/temp/fig1/sig.depa.rds")
depa=depa[["padj_0.05"]]

res.lists<- create_depa_binary_matrix(depa)
saveRDS(res.lists,file="D:/DEAPA/summary/temp/fig1/depa.distribution.res.rds")

depa.lists=readRDS("D:/DEAPA/summary/temp/fig1/sig.depa.rds")
depa.lists=depa.lists[["padj_0.05"]]

uni.depa.lists=list()
res=data.frame()

##Summarize DEPA identification in each sample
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
    
    # 1. Calculate the total number of DEPAs identified by this method
    depa.num= colSums(data != 0)[[tool]]  
    
    #depa.num<- sum(data[[tool]])
    
    # 2.Identify unique DEPAs (identified only by this method and not by any other methods)
    is.unique <- sapply(1:ncol(data), function(i) {
      (data[, i] > 0) & (rowSums(data > 0) == 1) 
    })

    unique.depa = rownames(data)[is.unique[, j]]
    
    uni.depa.lists[[sample]][[tool]]=subset(depa.lists[[sample]][[tool]],
                                            depa.lists[[sample]][[tool]]$peak %in% unique.depa)
    row.names(uni.depa.lists[[sample]][[tool]])=NULL
    
    ##3.Generate a data frame of summary statistics
    over.depa.num=depa.num-length(unique.depa)
    uni.depa.num=length(unique.depa)
    
    temp=data.frame(sample=sample,
                    all.depa.num=nrow(data),
                    method=tool,
                    depa.num=depa.num,
                    group=c("overlap","unique"),
                    count=c(over.depa.num,uni.depa.num),
                    pro=c((over.depa.num/depa.num),(uni.depa.num/depa.num))
                    )
    
    res=rbind(res,temp)
    message(paste0(sample,": ",j,"/",length(tools)))
  }
}
    
###Calculate the total number of unique DEPAs in each sample
res <- res %>%
  group_by(sample) %>%
  mutate(
    all.uni.depa.num = sum(count[group == "unique"]) 
  ) %>%
  ungroup()
    

##rename method
res$method <- ifelse(
  !grepl("_bulk$", res$method),  
  paste0(res$method, "_sc"), 
  res$method                 
)

write.csv(res,file="D:/DEAPA/summary/temp/fig1/uni.depa.res.csv",row.names = FALSE)
saveRDS(uni.depa.lists,file="D:/DEAPA/summary/temp/fig1/uni.depa.lists.rds")

####（1）Proportion of unique DEPAs identified by each method among all unique DEPAs in each dataset---------------
res=read.csv("D:/DEAPA/summary/temp/fig1/uni.depa.res.csv")

head(res)

data<- res %>%
  filter(group == "unique") %>%  
  mutate(proportion = count / all.uni.depa.num) %>%  
  select(sample, method, all.uni.depa.num = all.uni.depa.num,uni.depa.num = count,  proportion)


test=data %>%
  group_by(sample) %>%
  summarise(pro=sum(proportion))
test

#plot1:stacked bar plot--------------------------------------------------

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
##Show only the proportions of unique DEPAs for the top three methods with the highest values
head(order)
data[!data$method %in% c("limma_sc","edgeR_sc","satuRn_sc"),]$label_ypos=NA

data=data[!data$uni.depa.num==0,]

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
  labs(x=NULL,y="Percentage of unique DEPA")+  #(%)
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

topptx(p, filename = "unique.depa.pro.pptx", width = 6.5, height = 6)

print(p)
graph2png(file="unique.depa.pro.png",width=6.5,height=6)


###---(2)Calculate the number and proportion of DEPAs identified by ----------------------------
###---each method that are jointly identified by different numbers of methods in each sample----------

samples=c("Mouse_Sperm","Mouse_T_Cell","Mouse_TIP","Mouse_Stem_Cell","Mouse_GFP",
          "Human_Pbmc1","Human_Pbmc2","Human_Pbmc3","Human_Pbmc4","Human_Covid_Pbmc1","Human_Covid_Pbmc2",
          "Arabidopsis1","Arabidopsis2")

tool.lists=c("satuRn","edgeR","DTUrtle","limma","swish",
             "satuRn_bulk","edgeR_bulk","DTUrtle_bulk","limma_bulk","swish_bulk",
             "DEXSeq_bulk","DoubleExpSeq_bulk","rats_bulk","NBSplice_bulk","fisher.test_DEPA_bulk",
             "SCAPE","PASTA")


res.lists=readRDS("D:/DEAPA/summary/temp/fig1/depa.distribution.res.rds")

samples=names(res.lists)

res <- data.frame()
for(i in 1: length(samples)){
  sample=samples[i]
  depa_matrix=res.lists[[sample]]

# 1. Calculate the number of methods identifying each DEPA event
depa_matrix$n_methods <- rowSums(depa_matrix, na.rm = TRUE)

# 2.For each method, calculate the number and proportion of 
#its identified DEPAs that are jointly identified by n methods

temp.data=data.frame()

for (method in colnames(depa_matrix)[!colnames(depa_matrix) %in% "n_methods"]) {
 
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


##rename method
res$method <- ifelse(
  !grepl("_bulk$", res$method),  
  paste0(res$method, "_sc"), 
  res$method                 
)


print(res)

write.csv(res,file=paste0(output,"/each.tool_com.depa.pro.csv"),row.names = FALSE)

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

#Determine how many methods jointly identify at least 95% of DEPAs for each method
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

#Order methods by the proportion of DEPAs jointly identified by different numbers of methods
sort.by="com.method_12"

if(sort.by=="com.method_1"){
  
  data$n_methods=as.numeric(data$n_methods)
  order <- data %>%
    group_by(method) %>% 
    summarise(
      prop_n1 = mean_proportion[n_methods == 1],
      prop_sum_n2 = sum(mean_proportion[n_methods > 2], na.rm = TRUE),
      prop_sum_n6 = sum(mean_proportion[n_methods > 6], na.rm = TRUE),
      prop_sum_n12 = sum(mean_proportion[n_methods > 12], na.rm = TRUE),
      median_n1 = median_proportion[n_methods == 1],
      .groups = "drop"
    ) %>%
    arrange(
      desc(prop_n1),
      prop_sum_n2,
      prop_sum_n6,
      prop_sum_n12
    )
  
  fig.name="com.depa.pro(sort.by.com1)"
  
}else if(sort.by=="com.method_6"){
  
  data$n_methods=as.numeric(data$n_methods)
  order <- data %>%
    group_by(method) %>% 
    summarise(
      prop_n1 = mean_proportion[n_methods == 1],
      prop_sum_n2 = sum(mean_proportion[n_methods > 2], na.rm = TRUE),
      prop_sum_n6 = sum(mean_proportion[n_methods > 6], na.rm = TRUE),
      prop_sum_n12 = sum(mean_proportion[n_methods > 12], na.rm = TRUE),
      median_n1 = median_proportion[n_methods == 1],
      .groups = "drop"
    ) %>%
    arrange(
      prop_sum_n6,
      prop_sum_n12
    )
  
  fig.name="com.depa.pro(sort.by.com6)" 
  
}else if(sort.by=="com.method_12"){
  
  data$n_methods=as.numeric(data$n_methods)
  order <- data %>%
    group_by(method) %>% 
    summarise(
      prop_n1 = mean_proportion[n_methods == 1],
      prop_sum_n2 = sum(mean_proportion[n_methods > 2], na.rm = TRUE),
      prop_sum_n6 = sum(mean_proportion[n_methods > 6], na.rm = TRUE),
      prop_sum_n12 = sum(mean_proportion[n_methods > 12], na.rm = TRUE),
      median_n1 = median_proportion[n_methods == 1],
      .groups = "drop"
    ) %>%
    arrange(
      prop_sum_n12
    )
  
  fig.name="com.depa.pro(sort.by.com12)" 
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


cols=rev(c("#d93f49","#c44438","#d16d5b","#dc917b","#eabaa1","#fee3ce",
       "#832440","#9b3f5c","#b25f79","#c87d98","#dda1be","#ebcce2",
       "#a8dde1","#75b5dc","#478ecc","#326db6","#2c4ca0"))


text.cols2 <- text.cols2[levels(data$method)]


p=ggplot(data=data,
         aes(x=method, y=mean_proportion, fill=n_methods)) +
  geom_bar(stat="identity")+p_theme+
  labs(x=NULL,y="Percentage of DEPAs")+ 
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
      title = "Number of methods \nsharing DEPA identification",
      nrow = 2,                
      reverse = TRUE
    )
  )+
  scale_y_continuous(labels = scales::percent_format())


topptx(p, filename =paste0(fig.name,".pptx") , width = 7, height = 7)

print(p)
graph2png(file=paste0(fig.name,".png"),width=7,height=7)


###***5.Network visualization of similarity in DEPA identification between methods-----------------------------
library(igraph)
library(ggraph)
library(tidygraph)

type="jaccard.index" #jaccard.index/padj.cor

if(type=="jaccard"){
  res.jaccard=read.csv("D:/DEAPA/summary/temp/fig1/res.jaccard.csv")
  fig.name="jaccard.index/tool.jaccard"
  lab="Method similarity network (Jaccard Index > "
  col=c("Pseudo-bulk" = "#e39f9f", "Single-cell" = "#6378af")
  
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
  
  res=read.csv("D:/DEAPA/summary/temp/fig1/tool.cor_padj.csv")
  fig.name="padj.cor/padj.cor"
  lab="Method similarity network (Correlation Coefficient > "
  col=c("Pseudo-bulk" = "#e68e70", "Single-cell" = "#a9bfbf")
  
  
  res$group=paste0(res$method,"_",res$compare.method)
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


#Identify isolated nodes with no edges (Jaccard index < 0.5 or correlation coefficient < 0.8 with all other nodes)
iso_nodes <- V(g)[degree(g) == 0]$name

if (length(iso_nodes) > 0) {
  g_final <- delete_vertices(g, iso_nodes)
  message("已删除以下无连接的节点: ", paste(iso_nodes, collapse = ", "))
} else {
  g_final <- g
  message("所有节点至少存在一条连线，无需删除。")
}

# Reassign category attributes to the remaining nodes
V(g_final)$type <- ifelse(grepl("bulk", V(g_final)$name), "Pseudo-bulk", "Single-cell")

V(g)$type <- ifelse(grepl("bulk", V(g)$name), "Pseudo-bulk", "Single-cell")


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
       colour = "Method category") +
  theme(legend.position = "top", plot.title = element_text(hjust = 0.5))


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
  theme(legend.position = "top", plot.title = element_text(hjust = 0.5))

print(p2)

topptx(p2, filename = paste0("tool_agreement/",fig.name,"(network)2.pptx"), width = 7.5, height =6.5)
graph2png(file=paste0("tool_agreement/",fig.name,"(network)2.png") ,width=7.5,height=6.5) 


