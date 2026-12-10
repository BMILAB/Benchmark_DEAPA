
###Load required R packages---------------------------------------------------------------------------
rm(list=ls())
options(stringsAsFactors = FALSE)
#library(liftOver)
library(rtracklayer)
library(Biostrings)
library(plyr)
library(ggplot2)
library(ggh4x)
library(grid)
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
#library(UpSetR)
library(enrichplot)
library(clusterProfiler)
library(org.Hs.eg.db)
library(org.Mm.eg.db)
library(org.At.tair.db)

source("D:/DEAPA/code/DEAPA_function.R")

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


###output----------------------------------------------------------------
output <- "D:/DEAPA/summary/Figure/fig2"
if(!dir.exists(output)){
  dir.create(output)
}

setwd(output)

##********************1.Construct the consensus DEPA set******************-------------------------

samples=c("Mouse_Sperm","Mouse_T_Cell","Mouse_TIP","Mouse_Stem_Cell","Mouse_GFP",
          "Human_Pbmc1","Human_Pbmc2","Human_Pbmc3","Human_Pbmc4","Human_Covid_Pbmc1","Human_Covid_Pbmc2",
          "Arabidopsis1","Arabidopsis2")

tool.lists=c("satuRn","edgeR","DTUrtle","limma","swish",
             "satuRn_bulk","edgeR_bulk","DTUrtle_bulk","limma_bulk","swish_bulk",
             "DEXSeq_bulk","DoubleExpSeq_bulk","rats_bulk","NBSplice_bulk","fisher.test_DEPA_bulk",
             "SCAPE","PASTA")

sub.tool.lists=setdiff(c("satuRn","edgeR","DTUrtle","limma","swish",
             "satuRn_bulk","edgeR_bulk","DTUrtle_bulk","limma_bulk","swish_bulk",
             "DEXSeq_bulk","DoubleExpSeq_bulk","rats_bulk","NBSplice_bulk","fisher.test_DEPA_bulk",
             "SCAPE","PASTA"),c("DTUrtle","DTUrtle_bulk","DEXSeq_bulk","DoubleExpSeq_bulk")
             )

             
sample.data=read.csv("D:/DEAPA/summary/temp/fig1/depa.number.csv")
depa.lists=readRDS("D:/DEAPA/summary/temp/fig1/sig.depa.rds")
depa.lists=depa.lists[["padj_0.05"]]

###Key parameter settings----------------------------------------------------------
# precise: considers the number of supporting methods, significance ranking, and direction of regulation;
# simple: does not consider the direction of regulation
mode="simple"

##Criteria for filtering consensus DEPAs
sup.tools=c("L4","L5","L6","L7")

###--------------------------------------------------------------------------

com.depa.lists=list()
anno.depa.lists=list()
com.res=data.frame()
for( i in 1 :length(samples)){
  sample=samples[i]
  species <- unique(sample.data[sample.data$sample==sample,]$species)
  #tool.lists=names(depa.lists[[sample]])
  
  for(j in 1: length(tool.lists)){
    tool=tool.lists[j]
    
    depa=depa.lists[[sample]][[tool]]

###(1)Process DEPA results-------------------------------------------
    if(nrow(depa)==0){
      
      col <- c("feature_id","peak","log2FC","change","change_type","change_value","padj","padj.rank","PR")
      df <- data.frame(matrix(ncol = length(col), nrow = 0))
      colnames(df) <- col
      
      anno.depa.lists[[sample]][[tool]]=df
      
    }else{
      
      if(tool == "satuRn" | tool == "satuRn_bulk") {
        
        depa= depa[!is.na(depa$estimates) & !is.na(depa$padj), ]
        depa$change <- ifelse(depa$estimates < 0, "down", "up")
        depa$change_type="estimates"
        depa$change_value=depa$estimates
        depa$log2FC=NA
        
      } else if(tool == "PASTA") {
        
        depa= depa[!is.na(depa$Estimate) & !is.na(depa$padj), ]
        depa$change <- ifelse(depa$Estimate < 0, "down", "up")
        depa$change_type="Estimates"
        depa$change_value=depa$Estimate
        depa$log2FC=NA
        
      } else if(tool == "NBSplice_bulk") {
        
        depa= depa[!is.na(depa$odd) & !is.na(depa$padj), ]
        depa$change <- ifelse(depa$odd < 0, "down", "up")
        depa$change_type="odd"
        depa$change_value=depa$odd
        depa$log2FC=NA
        
      }else if(tool == "fisher.test_DEPA_bulk") {
        
        depa= depa[!is.na(depa$odds.ratio) & !is.na(depa$padj), ]
        depa$change <- ifelse(depa$odds.ratio < 1, "down", "up")
        depa$change_type="odds.ratio"
        depa$change_value=depa$odds.ratio
        depa$log2FC=NA
        
      } else if(!tool %in% c("satuRn","satuRn_bulk","PASTA","NBSplice_bulk","fisher.test_DEPA_bulk",
                             "DTUrtle","DTUrtle_bulk","DEXSeq_bulk","DoubleExpSeq_bulk")) {
        
        if("log2FC" %in% colnames(depa)) {
          depa= depa[!is.na(depa$log2FC) & !is.na(depa$padj), ]
          depa$change <- ifelse(depa$log2FC < 0, "down", "up")
          depa$change_type="log2FC"
          depa$change_value=depa$log2FC
          
        } else if("logFC" %in% colnames(depa)) {
          depa= depa[!is.na(depa$logFC) & !is.na(depa$padj), ]
          depa$change <- ifelse(depa$logFC < 0, "down", "up")
          depa$change_type="logFC"
          depa$change_value=depa$logFC
          depa$log2FC=depa$logFC
          
        }else {
          warning("数据框中没有log2FC或logFC列")
        } 
      } else if(tool %in% c("DTUrtle","DTUrtle_bulk","DEXSeq_bulk","DoubleExpSeq_bulk"
                            )){
        depa= depa[!is.na(depa$padj), ]
        depa$change <- NA
        depa$change_type <- NA
        depa$change_value=NA
        depa$log2FC=NA
        warning(paste0(tool," :数据框中没有判断DEPA调控方向的列"))
      }
      
      depa$feature_id=paste0(depa$peak,":",depa$change)
      
####(2)Calculate significance rankings and percentile ranks----------------------------------------
      depa <- depa %>%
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
          } else if("odds.ratio" %in% colnames(.)) {
            arrange(., padj, desc(abs(odds.ratio)))
          }else {
            arrange(., padj)
            #warning("数据框中没有判断DEPA调控方向的列")
          }
        } %>%
        mutate(padj.rank = row_number()) %>%
        mutate(PR = (padj.rank / nrow(.)) * 100)
      
      depa=depa[,c("feature_id","peak","log2FC","change","change_type","change_value","padj","padj.rank","PR")]
      anno.depa.lists[[sample]][[tool]]=depa
      
    }
  }
   
        
####(3)Calculate WF (Weighted Frequency) scores---------------------------------
 
   if(mode=="precise"){
    wf.res=calculate_wf(anno.depa.lists[[sample]][sub.tool.lists])
    
####(4)Filter consensus DEPAs based on WF scores and the number of supporting methods--------------------------------
    
    #Count the number of methods supporting each DEPA
    temp=as.data.frame(table(unlist(lapply( anno.depa.lists[[sample]][sub.tool.lists], function(df) df[, 1]))))
    colnames(temp)=c("feature_id","tool.num")    
    
  
  } else if(mode=="simple"){
    sub.anno.depa.lists=list()
    
    sub.anno.depa.lists <- lapply(anno.depa.lists[[sample]], function(df) {

      new_df <- df[, -1, drop = FALSE]
      colnames(new_df)[1] <- "feature_id"
      return(new_df)
    })
      
    wf.res=calculate_wf(sub.anno.depa.lists)
   
      
      temp=as.data.frame(table(unlist(lapply( sub.anno.depa.lists, function(df) df[, 1]))))
      colnames(temp)=c("feature_id","tool.num")  
                        
  }
  
  res=left_join(wf.res,temp, by = "feature_id")
  
 
####(5)Check the final number of DEPAs obtained using different filtering criteria---------------------------
  for(t in sup.tools){
    
    if(t=="L4"){
      min.wf=1.2
      min.tool=4 
    } else if(t=="L5"){
      min.wf=1.5
      min.tool=5 
    } else if(t=="L6"){
      min.wf=1.8
      min.tool=6 
    } else if(t=="L7"){
      min.wf=2.1
      min.tool=7 
    }   
    
    sub.res=subset(res,res$wf>=min.wf & tool.num>=min.tool)
    
    com.res.temp=data.frame(species=species,
                            sample=sample,
                            mode=mode,
                            level=t,
                            depa.num=nrow(res),
                            com.depa.num=nrow(sub.res))
    com.res=rbind(com.res,com.res.temp)
    
    com.depa.lists[[t]][[sample]]=sub.res
    
  }
  
  message(paste0(sample,": ",i,"/",length(samples)))
  
}

saveRDS(anno.depa.lists,file="D:/DEAPA/summary/temp/fig2/anno.depa.lists.rds")

saveRDS(com.depa.lists,file=paste0("D:/DEAPA/summary/temp/fig2/",mode,"/com.depa.lists.rds"))
write.csv(com.res,file=paste0("D:/DEAPA/summary/temp/fig2/",mode,"/com.depa.res.csv"),row.names = FALSE)


###plot:Number of consensus DEPAs across different samples---------------------------------------------------

mode="simple"
level="L6" 
res=read.csv(paste0("D:/DEAPA/summary/temp/fig2/",mode,"/com.depa.res.csv"))

data=res[res$level==level,]
data$species<-factor(data$species,
                     levels = c("Mouse","Human","Arabidopsis"))

order=data %>%
  group_by(species,level)%>%
  arrange(desc(depa.num),.by_group = TRUE)


data$sample <- factor(data$sample,
                      levels=unique(order$sample)
                      )



data$nocom.depa.num=data$depa.num-data$com.depa.num

input.data<- data%>%
  pivot_longer(
    cols = c(com.depa.num, nocom.depa.num),  
    names_to = "type",                
    values_to = "value"             
  ) %>%
  mutate(
    type = case_when(
      type == "com.depa.num" ~ "Consensus DEPA",     
      type == "nocom.depa.num" ~ "Non-consensus DEPA"  
    )
  )


input.data$type <-factor(input.data$type,
                         levels =rev(c("Consensus DEPA","Non-consensus DEPA"))
                         )



cols=c("Non-consensus DEPA"="#bedeeb","Consensus DEPA"="#437c93") 
cols=c("Non-consensus DEPA"="#fad6c6","Consensus DEPA"="#f0896a") 

text.data=subset(input.data,input.data$type=="Consensus DEPA")
text.data$y.label=text.data$value *0.5

p=ggplot(data=input.data,
       aes(x=sample,  y=value, fill=type)) +
  geom_bar(stat="identity",
           width = 0.7,                  
           position = "stack" 
  )+
  geom_text(data=text.data,aes(y=y.label, label=paste0(value)), 
            #position = position_stack(vjust = 0.5),  
            #vjust = -0.2,  
            hjust = 0.5,   
            color="black", 
            size=1.5)+  
  p_theme+
  labs(x=NULL,y="No. of DEPAs",title = "")+
  guides(fill=guide_legend(title=NULL))+
  scale_fill_manual(values=cols)+
  theme(
    axis.text.x = element_text(angle = 45,hjust=1,size = 7),
    strip.text.x = element_text(size=8),
    element_rect(fill = "grey"),
    panel.spacing.x = unit(0.5, "cm"),  
    #strip.placement = "right"  ,
    element_rect(fill = "grey"),
    legend.position = "top",  
    #legend.justification = "center",  
    legend.direction = "horizontal"  
  )


print(p)

topptx(p, filename = paste0("com_",level,"/",mode,"/",level,"_con.depa.num.pptx"), width = 4, height = 4)
graph2png(file=paste0("com_",level,"/",mode,"/",level,"_con.depa.num.png") ,width=4,height=4)


###----------------------------------------------------------------------------

##*************2.Evaluate the accuracy of DEPA identification****************#################################

###(1)Calculate precision and recall-------------------------------------------
mode="simple"
sup.tools=c("L4","L5","L6","L7")

sample.data=read.csv("D:/DEAPA/summary/temp/fig1/depa.number.csv")
anno.depa.lists=readRDS("D:/DEAPA/summary/temp/fig2/anno.depa.lists.rds")
com.depa.lists=readRDS(paste0("D:/DEAPA/summary/temp/fig2/",mode,"/com.depa.lists.rds"))
#com.depa.lists=readRDS(paste0("D:/DEAPA/summary/temp/fig2/",mode,"/sub.com.depa.lists.rds"))

samples=c("Mouse_Sperm","Mouse_T_Cell","Mouse_TIP","Mouse_Stem_Cell","Mouse_GFP",
          "Human_Pbmc1","Human_Pbmc2","Human_Pbmc3","Human_Pbmc4","Human_Covid_Pbmc1","Human_Covid_Pbmc2",
          "Arabidopsis1","Arabidopsis2")

tool.lists=c("satuRn","edgeR","DTUrtle","limma","swish",
             "satuRn_bulk","edgeR_bulk","DTUrtle_bulk","limma_bulk","swish_bulk",
             "DEXSeq_bulk","DoubleExpSeq_bulk","rats_bulk","NBSplice_bulk","fisher.test_DEPA_bulk",
             "SCAPE","PASTA")

sub.tool.lists=setdiff(c("satuRn","edgeR","DTUrtle","limma","swish",
             "satuRn_bulk","edgeR_bulk","DTUrtle_bulk","limma_bulk","swish_bulk",
             "DEXSeq_bulk","DoubleExpSeq_bulk","rats_bulk","NBSplice_bulk","fisher.test_DEPA_bulk",
             "SCAPE","PASTA"),c("DTUrtle","DTUrtle_bulk","DEXSeq_bulk","DoubleExpSeq_bulk")
             )


res=data.frame()
for( i in 1 :length(samples)){
  sample=samples[[i]]
  species <- unique(sample.data[sample.data$sample==sample,]$species)
  
  if(mode=="precise"){
    tool.lists=sub.tool.lists
    
  } else if(mode=="simple"){
    tool.lists=names(anno.depa.lists[[sample]]) 
    
  } else {
    warning("mode must be precise or simple!!")
  }
  
  
  for(j in 1: length(tool.lists)){
    tool=tool.lists[j]
    
    depa=anno.depa.lists[[sample]][[tool]]
    
    for (t in sup.tools){
      
      com.depa=com.depa.lists[[t]][[sample]]
      
      if(mode=="precise"){
        temp.res=data.frame(species=species,
                            sample=sample,
                            mode=mode,
                            level=t,
                            method=tool,
                            com.depa.num=nrow(com.depa),
                            depa.num=nrow(depa),
                            overlap.depa.num=length(intersect(depa$feature_id,com.depa$feature_id))
                            
        )
      } else if(mode=="simple"){
        temp.res=data.frame(species=species,
                            sample=sample,
                            mode=mode,
                            level=t,
                            method=tool,
                            com.depa.num=nrow(com.depa),
                            depa.num=nrow(depa),
                            overlap.depa.num=length(intersect(depa$peak,com.depa$feature_id))
                            
                            
        ) 
        
      }
      

      temp.res <-temp.res %>%
        group_by(sample, level,method) %>%
        mutate(
         
          precision = overlap.depa.num / depa.num,
          recall = overlap.depa.num / com.depa.num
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


write.csv(res,file=paste0("D:/DEAPA/summary/temp/fig2/",mode,"/depa.res.csv"),row.names = FALSE)

##plot-------------------------------------------------------------------------

plot.Heatmap <- function(pac.data.need = NULL,input.label = "Overlapping DEPA%",
                         input.label2 =NULL,
                         cols=NULL,
                         text.col="black",
                         sample.info=NULL){
  label=input.label
  label2=input.label2
  p<- ggplot(pac.data.need, aes(y = factor(sample),
                                x = factor(group))) +       
    geom_tile(aes(fill = rectheat),color="black",fill="#F5F5F5") + 
    #      ## to get the rect filled
    geom_point(aes(fill = pro.value, 
                   size =total),  shape = 21,colour= "#C7B19C",stroke = 1.2)  +    
    scale_size_continuous(
      range = c(3, 7) ,    
      #breaks = c(13,10,7,4,1),  
      guide = guide_legend(         
        override.aes = list(shape = 21))
      #,guide = "none"        
    )+
    scale_fill_gradientn(
      colours = cols,
      name=label)+
    #scale_fill_gradientn(colours=c("#023FA5","#7D87B9","#BEC1D4",
    #                                  rev(colorspace::heat_hcl(20))),name=input.label)+       
    #scale_size(range = c(1, 20))+             ## to tune the size of circles
    theme_bw()+
    theme(panel.background = element_rect(fill =  "gray100", color = 'white'),
          panel.grid.major = element_line(color = 'white', linetype = 'dotted'),
          panel.grid.minor = element_line(color = 'green', size = 2),
          text=element_text(family="Arial" ),
          axis.text.y =element_blank(),
          axis.title.x =element_text(color="black",size=9,family="Arial" ) ,
          #axis.title.y =element_text(color="black",size=12,family="Helvetica" ) ,
          axis.text.x =element_text(color=text.col,size=8,family="Arial" ,angle = 45,hjust=1) ,
          #axis.text.y =element_text(color=rep(c("black","blue","darkgreen"),c(9,5,2)),size=10,family="Helvetica" ) ,
          legend.text =element_text(color="black",size=9,family="Arial"),
          legend.title=element_text(color="black",size=10,family= "Arial" ))+
    #guides(size=guide_legend(title=input.label))+
    guides(size=guide_legend(title=label2))+
    labs(x=NULL,y=NULL)+
    #scale_size_continuous(range=c(4, 8))+
    geom_text(
      aes(label=round(pro.value,0)),
      size=3,
      #nudge_x=0, nudge_y=0.1,size=2.5,
      check_overlap=T,color="black"
    )
  
  temp <- pac.data.need[!duplicated(pac.data.need$sample),]
  temp <- temp[order(temp$sample),]
  print(temp$sample)
  temp$anno <- "Sample_ID"
  
  p1.sample <-ggplot(  temp, aes(y=sample, x=anno, fill=sample)) + geom_tile() + 
    scale_y_discrete(position="left") +
    scale_fill_manual(breaks = temp$sample,
                      values=sample.col,
                      name="Sample_ID")+
    theme_minimal() + 
    theme(axis.text.x = element_blank(), 
          #axis.text.x = element_text(angle = 45,hjust=1),
          axis.ticks.x = element_blank(),
          axis.text.y=element_blank())+
    #axis.text.y =element_text(color="black",size=10,family="Helvetica" )) +
    xlab(NULL) + ylab(NULL) +guides(fill="none")
  
  temp$anno2 <- "Species"
  
  
  p1.special <- ggplot(temp, aes(y=sample, x=anno2, fill=species)) + geom_tile() + 
    scale_y_discrete(position="left") +
    scale_fill_manual(
      values=species.col,
      name="Species")+
    theme_minimal() + 
    theme(axis.text.x = element_blank(), 
          #axis.text.x = element_text(angle = 45,hjust=1),
          axis.ticks.x = element_blank(),
          axis.text.y =element_blank()) +
    xlab(NULL) + ylab(NULL) +guides(fill="none")
  
  result <- list(p=p,p1=p1.special,p2=p1.sample)
  
  return(result)
  
}

#Heatmap showing the proportion of identified DEPAs validated by the consensus DEPA set-------------------------

mode="simple"
index="Precision" #Precision/Recall
level="L6" 

res=read.csv(paste0("D:/DEAPA/summary/temp/fig2/",mode,"/depa.res.csv"))

res$precision[is.na(res$precision)] <- 0

head(res)

data=res[which(res$level == level), ]

data$sample <- factor(data$sample,
                       levels = c("Human_Pbmc1","Human_Pbmc2","Human_Pbmc3","Human_Pbmc4","Human_Covid_Pbmc1","Human_Covid_Pbmc2",
                                  "Mouse_Sperm","Mouse_T_Cell","Mouse_TIP","Mouse_Stem_Cell","Mouse_GFP",
                                  "Arabidopsis1","Arabidopsis2"))


data$species <- factor(data$species,
                           levels=c("Human","Mouse","Arabidopsis"))

#tool order

if(index=="Precision"){
  order=data%>% 
    group_by(method)%>%
    summarise(mean.precision=mean(precision, na.rm = TRUE),
              mean.recall=mean(recall, na.rm = TRUE))%>%
    arrange(desc(mean.precision))
  
  #Precision: proportion of identified DEPAs validated by the consensus DEPA set
  data$pro.value <- round(data$overlap.depa.num/data$depa.num*100,2)
  data$pro.value[is.na(data$pro.value)] <- 0
  data$rectheat <- 1
  data$total=data$depa.num/10^3
  
  head(data)
  label="Overlapping DEPAs%"
  label2=bquote("# DEPAs (x 10"^3~")")
  
} else if(index=="Recall"){
  order=data %>% 
    group_by(method)%>%
    summarise(mean.precision=mean(precision, na.rm = TRUE),
              mean.recall=mean(recall, na.rm = TRUE))%>%
    arrange(desc(mean.recall))
  
  #Recall
  data$pro.value <- round(data$overlap.depa.num/data$com.depa.num*100,2)
  data$pro.value[is.na(data$pro.value)] <- 0
  data$rectheat <- 1
  data$total=data$overlap.depa.num/10^3
  
  head(data)
  label="Recall"
  label2=bquote("# Overlapping DEPAs (x 10"^3~")")
  
}


data$group=data$method
data$group=factor(data$group,
                   level=order$method)

text.cols2 <- text.cols2[levels(data$group)]


##Required columns: "species", "sample", "pro.value" (point color), "total" (point size), and "group"
p=plot.Heatmap(pac.data.need =data,
              input.label = label,
              input.label2 =label2,
              cols=heatmap.col,
              text.col = text.cols2,
              sample.info=NULL)
      
    
p$p %>% insert_left(p$p1,width=.1) %>% insert_left(p$p2,width=.1)
p.pac<-(p$p +scale_size_continuous(range=c(2,7)))  %>% insert_left(p$p1,width=.1) %>% insert_left(p$p2,width=.1)

graph2png(file=paste0("com_",level,"/",mode,"/",index,"_heatmap.png"),
          width=7,height=5)
topptx(p.pac, filename = paste0("com_",level,"/",mode,"/",index,"depa_heatmap.pptx"), width = 7, height = 5)

###(2)Precision/Recall----------------------------------------------------------- 

mode="simple"
index="Recall"
level="L6"

res=read.csv(paste0("D:/DEAPA/summary/temp/fig2/",mode,"/depa.res.csv"))

res$precision[is.na(res$precision)] <- 0


input.data =res[which(res$level == level),]%>% 
  group_by(level,method)%>%
  mutate(mean.precision=mean(precision, na.rm = TRUE),
         mean.recall=mean(recall, na.rm = TRUE))%>%
  arrange(desc(mean.precision))

#Calculate the mean precision and recall and order methods accordingly
if(index=="Precision"){
  order=res[which(res$level == level),]%>% 
    group_by(method)%>%
    summarise(mean.precision=mean(precision, na.rm = TRUE),
              mean.recall=mean(recall, na.rm = TRUE))%>%
    arrange(desc(mean.precision))
} else if(index=="Recall"){
  order=res[which(res$level == level),] %>% 
    group_by(method)%>%
    summarise(mean.precision=mean(precision, na.rm = TRUE),
              mean.recall=mean(recall, na.rm = TRUE))%>%
    arrange(desc(mean.recall))
}



input.data$method=factor(input.data$method,
                       levels = order$method)

input.data$sample <- factor(input.data$sample,
                            levels=c("Mouse_Sperm","Mouse_T_Cell","Mouse_TIP","Mouse_Stem_Cell","Mouse_GFP",
                                     "Human_Pbmc1","Human_Pbmc2","Human_Pbmc3","Human_Pbmc4","Human_Covid_Pbmc1","Human_Covid_Pbmc2",
                                     "Arabidopsis1","Arabidopsis2")
)


###plot1:Lollipop plot showing mean F1 scores------------------------------------------------------------
#"Precision"/Recall/F1 score
index="F1 score"
level="L6"

res=read.csv(paste0("D:/DEAPA/summary/temp/fig2/",mode,"/depa.res.csv"))

res$precision[is.na(res$precision)] <- 0

res$f1_score=ifelse(res$precision + res$recall == 0, 
                    0, 
                    2*(res$precision * res$recall) / (res$precision + res$recall))

data =res[which(res$level == level),]%>% 
  group_by(level,method)%>%
  summarise(mean.f1=mean(f1_score, na.rm = TRUE),
            mean.precision=mean(precision, na.rm = TRUE),
            mean.recall=mean(recall, na.rm = TRUE))%>% 
  arrange(desc(mean.f1))



if(index=="F1 score"){
  
  #tool order
  order=res[which(res$level == level),]%>% 
    group_by(method)%>%
    summarise(mean.f1=mean(f1_score, na.rm = TRUE))%>%
    arrange(desc(mean.f1)) 
  
  
}else if(index=="precision"){
  
  
  #tool order
  order=res[which(res$level == level),]%>% 
    group_by(method)%>%
    summarise(mean.precision=mean(precision, na.rm = TRUE))%>%
    arrange(desc(mean.precision)) 
  
}else if(index=="recall"){
  
  #tool order
  order=res[which(res$level == level),]%>% 
    group_by(method)%>%
    summarise(mean.recall=mean(recall, na.rm = TRUE))%>%
    arrange(desc(mean.recall)) 
  
}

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
    #aes(size = overlap.gene.num),  
    size=4,
    color = "grey50",      
    #fill = "white",        
    shape = 21,             
    stroke = 0.8,           
    alpha=0.8
  ) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, by = 0.2))+
  p_theme+
  labs(x=NULL,y=paste0("Average ",index),title = "")+
  #guides(#size=guide_legend(title="")
  #  fill=guide_legend(title="Method"))+
  guides(fill='none')+
  scale_fill_manual(values=tool.col2)+
  
  theme(legend.position = "right",
        axis.text.x = element_text(angle = 45,hjust=1,size=7,color = text.cols2),
        strip.text.x = element_text(size=8),
        element_rect(fill = "grey")
        
  )


print(p)

topptx(p, filename = paste0("com_",level,"/",mode,"/mean.",index,".pptx"), width = 6, height = 6)
graph2png(file=paste0("com_",level,"/",mode,"/mean.",index,".png") ,width=6,height=6)


###p2:Scatter plot with error bars-----------------------------------------------------------
mode="simple"
level="L6"  #L5/L6

res=read.csv(paste0("D:/DEAPA/summary/temp/fig2/",mode,"/depa.res.csv"))

res$precision[is.na(res$precision)] <- 0

data <- res[which(res$level == level),] %>%
  group_by(method) %>%
  summarise(
    mean.precision=mean(precision, na.rm = TRUE),
    mean.recall=mean(recall, na.rm = TRUE),
    se_precision = sd(precision, na.rm = TRUE) / sqrt(n()),
    se_recall = sd(recall, na.rm = TRUE) / sqrt(n()),
    n_samples = n()  # 样本数量
  ) %>%
  ungroup()

# tool order(based on F1-score)
res$f1_score=ifelse(res$precision + res$recall == 0, 
                    0, 
                    2*(res$precision * res$recall) / (res$precision + res$recall))

order=res[which(res$level == level),]%>% 
  group_by(method)%>%
  summarise(mean.f1=mean(f1_score, na.rm = TRUE),
            mean.precision=mean(precision, na.rm = TRUE),
            mean.recall=mean(recall, na.rm = TRUE))%>%
  arrange(desc(mean.f1))

data$method=factor(data$method,
                   levels =order$method )


p=ggplot(data, aes(x = mean.recall, y = mean.precision, color = method)) +
  geom_point(size =2.5, alpha = 0.8) +  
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
       color = "Method", size = "Sample Size") +
  theme_classic() +
  theme(legend.position = "right")

print(p)

topptx(p, filename = paste0("com_",level,"/",mode,"/",level,"_precision+recall.pptx"), width = 6, height = 5)
graph2png(file=paste0("com_",level,"/",mode,"/",level,"_precision+recall.png") ,width=6,height=5) 


###***************3.Validation of the reliability of the consensus DEPA set**************************#######


##(1)Number of consensus DEPAs identified by each method--------------------------------------

#com.depa=readRDS("G:/DEAPA/summary/temp/fig2/simple/com.depa.lists.rds")

mode="simple"

##Criteria for filtering consensus genes
sup.tools="L6"


res=read.csv("D:/DEAPA/summary/temp/fig2/simple/depa.res.csv")
head(res)

sub.res =res[res$mode==mode & res$level==sup.tools,c(1:5,7,8)] %>% 
  mutate(uni.depa=depa.num-overlap.depa.num)


input.data<- sub.res%>%
  pivot_longer(
    cols = c(overlap.depa.num, uni.depa),  
    names_to = "type",                
    values_to = "value"              
  ) %>%
  mutate(
    type = case_when(
      type == "overlap.depa.num" ~ "overlap",     
      type == "uni.depa" ~ "unique"  
    )
  )


input.data$sample <- factor(input.data$sample,
                            levels = c("Mouse_Sperm","Mouse_T_Cell","Mouse_TIP","Mouse_Stem_Cell","Mouse_GFP",
                                       "Human_Pbmc1", "Human_Pbmc2","Human_Pbmc3","Human_Pbmc4","Human_Covid_Pbmc1","Human_Covid_Pbmc2",
                                       "Arabidopsis1", "Arabidopsis2"))



input.data$type <-factor(input.data$type,
                         levels =rev(c("overlap","unique")),
                         labels =rev( c("Overlapping","Unique"))
)


cols=c("Unique"="#bedeeb","Overlapping"="#437c93") 

text.data=subset(input.data,input.data$type=="Overlapping")
text.data$y.label=text.data$value *0.5

p_theme= theme_bw()+theme(
  text=element_text(family="Arial" ),
  axis.title.x =element_text(color="black",size=10,family="Arial" ) ,
  axis.title.y =element_text(color="black",size=10,family="Arial" ) ,
  axis.text.x =element_text(color="black",size=8,family="Arial" ) ,
  axis.text.y =element_text(color="black",size=9,family="Arial" ) ,
  legend.text =element_text(color="black",size=8,family="Arial"),
  legend.title=element_text(color="black",size=9,family= "Arial" ),
  legend.background = element_blank(),
  panel.border = element_blank(),panel.grid.major = element_blank(),
  panel.grid.minor =element_blank(),
  axis.line=element_line(colour = "black",size=0.4))

# overlap: show only the number of identified DEPAs overlapping with the consensus DEPA set
# all: show both the total number of identified DEPAs and the number overlapping with the consensus DEPA set
plot.type=="all" 


if(plot.type=="all"){
  
  ###order by depa num
  order <- res[res$mode==mode & res$level==sup.tools,] %>%
    group_by(sample) %>%
    mutate(rank = rank(-depa.num, ties.method = "min")) %>%
    ungroup() %>%
    group_by(method) %>%
    summarise(mean_rank = mean(rank, na.rm = TRUE),
             mean_depa.num = mean(depa.num, na.rm = TRUE)) %>%
    arrange(-mean_depa.num)
  
  input.data$method=factor(input.data$method,
                           levels = rev(order$method))
  
  
  p=ggplot(data=input.data,
           aes(x=method,  y=value, fill=type)) +
    geom_bar(stat="identity",
             width = 0.7,                  
             position = "stack" 
    )+
    #geom_text(data=text.data,aes(y=value, label=paste0(value)), 
    #          #position = position_stack(vjust = 0.5),  
    #          vjust = -0.2,  
    #          hjust = 0.5,  
    #          color="#fed6a2", 
    #          size=2)+
    p_theme+
    labs(x=NULL,y="No. of DEPA",title = "")+
    guides(fill=guide_legend(title=NULL))+
    scale_fill_manual(values=cols)+
    
    theme(#legend.position = "top",
      #axis.text.x = element_text(angle = 45,hjust=1),
      #strip =FALSE, 

      strip.text.x = element_text(size=8),
      element_rect(fill = "grey"),
      panel.spacing.x = unit(0.5, "cm")
  
    )+
    coord_flip()+
    facet_wrap(~ sample,scales="free_x",nrow=3)
 
  
} else if(plot.type=="overlap"){
  
  
  ##order by overlap depa
  order2 <- res[res$mode==mode & res$level==sup.tools,] %>%
    group_by(sample) %>%
    mutate(rank = rank(-overlap.depa.num, ties.method = "min")) %>%
    ungroup() %>%
    group_by(method) %>%
    summarise(mean_rank = mean(rank, na.rm = TRUE),
              mean_overlap.depa.num = mean(overlap.depa.num, na.rm = TRUE)) %>%
    arrange(-mean_overlap.depa.num)
  
  
  input.data$method=factor(input.data$method,
                           levels = rev(order2$method))
  
  
  input.data=subset(input.data,input.data$type=="Overlapping")
  
  p=ggplot(data=input.data,
           aes(x=method,  y=value)) +
    geom_bar(stat="identity",
             width = 0.7,                 
             #position = "stack" ,
             fill = "#437c93"
    )+
    geom_text(data=input.data,aes(y=value, label=paste0(value)), 
              #position = position_stack(vjust = 0.5),  
              vjust = 0.5,
              hjust = -0.2,
              color="black",
              size=2)+
    p_theme+
    labs(x=NULL,y="No. of overlap DEPA",title = "")+
    #guides(fill=guide_legend(title=NULL))+
    guides(fill = "none") + 
    #scale_fill_manual(values=cols)+
    
    theme(#legend.position = "top",
      #axis.text.x = element_text(angle = 45,hjust=1),
      #strip =FALSE, 
      strip.text.x = element_text(size=8),
      element_rect(fill = "grey"),
      panel.spacing.x = unit(0.5, "cm")
     
    )+
    coord_flip()+
    facet_wrap(~ sample,scales="free_x",nrow=3)
 
}


###(2)Distribution of consensus DEPA co-identified by varying numbers of methods across different datasets---------

com.depa=readRDS("D:/DEAPA/summary/temp/fig2/simple/com.depa.lists.rds")

com.depa=com.depa[["L6"]]

com.depa <- lapply(names(com.depa), function(sample_name) {
  df <- com.depa[[sample_name]]
  df$sample <- sample_name
  return(df)
})


res <- do.call(rbind, com.depa)


rownames(res ) <- NULL

#Mean and median numbers of methods supporting consensus DEPA set
test<- res %>%
  group_by(sample) %>%
  summarise(
    mean_tool_num = mean(tool.num, na.rm = TRUE),
    median_tool_num = median(tool.num, na.rm = TRUE),
    n = n(),
    .groups = "drop"
  )


###p1:Boxplot showing the distribution of consensus DEPA co-identified------------ 
###by varying numbers of methods across different datasets.-----------------------

res$sample=factor(res$sample,
                  levels = c("Mouse_Sperm","Mouse_T_Cell","Mouse_TIP","Mouse_Stem_Cell","Mouse_GFP",
                           "Human_Pbmc1", "Human_Pbmc2","Human_Pbmc3","Human_Pbmc4","Human_Covid_Pbmc1","Human_Covid_Pbmc2",
                           "Arabidopsis1", "Arabidopsis2"))


p=ggplot(res, aes(x=sample,y=tool.num,
                 group=sample,
                 color=sample)) +
  geom_boxplot(width=0.7,outlier.shape = 23,outlier.size = 1,outliers=F)+
  scale_color_manual(values=sample.col)+
  stat_boxplot(geom='errorbar',width=0.15)+
  labs(x="",y=bquote("No. of methods supporting consensus DEPAs"), 
       title = "")+
  p_theme+
  scale_y_continuous(
    breaks = seq(6, 17, 2),
    labels = seq(6, 17, 2))+ 
  guides(fill="none",color="none")+
  theme(#legend.position = "top",
    axis.text.x = element_text(angle = 45,hjust=1),
    #strip =FALSE, 
    strip.text.x = element_text(size=8),
    element_rect(fill = "grey"))


topptx(p, filename = paste0("com_",level,"/",mode,"/com.depa/com.depa_sup.methods.pptx"), width = 5, height = 5)

print(p)
graph2png(file=paste0("com_",level,"/",mode,"/com.depa/com.depa_sup.methods.png") ,width=5,height=5) 


