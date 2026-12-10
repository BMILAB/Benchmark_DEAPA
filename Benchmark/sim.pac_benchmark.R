
###*Load required R packages--------------------------------------------------------------------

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




###output----------------------------------------------------------------
output <- "D:/DEAPA/summary/Figure/sim_pac"
if(!dir.exists(output)){
  dir.create(output)
}

setwd(output)


###Integrate pA-level DEPA and gene-level DEAPA detection results------------------------

samples=c("rep1","rep2","rep3")

tool.lists=c("satuRn","edgeR","DTUrtle","limma","swish",
             "satuRn_bulk","edgeR_bulk","DTUrtle_bulk","limma_bulk","swish_bulk",
             "DEXSeq_bulk","DoubleExpSeq_bulk","rats_bulk","NBSplice_bulk","fisher.test_DEPA_bulk",
             "SCAPE","PASTA",
             "RUD","sRUD","RUP","PSI","wPSI","LinearTD","LABRAT_bulk","fisher.test_DEAPA_bulk")
#,"DEX","DE")

deapa.data=readRDS("D:/DEAPA/data/sim_data/simlulate_APA_results.rds")

data=readRDS("D:/DEAPA/data/sim_data/simlulate_DEPA_results.rds")
names(data)

all.data=list()
for(i in 1: length(samples)){
  sample=samples[i]
  
  #Rename method names
  names(data[[sample]])[names(data[[sample]]) == "Fisher"] <- "fisher.test_DEPA_bulk"
  names(deapa.data[[sample]])[names(deapa.data[[sample]]) == "Fisher"] <- "fisher.test_DEAPA_bulk"
  names(deapa.data[[sample]])[names(deapa.data[[sample]]) == "LABRAT"] <- "LABRAT_bulk"
  
  #Add DEAPA results to the DEPA result list
  all.data[[sample]] = c(data[[sample]],deapa.data[[sample]][names(deapa.data[[sample]]) %in% c("RUD","sRUD","RUP","PSI","wPSI","LinearTD",
                                                                           "LABRAT_bulk","fisher.test_DEAPA_bulk")])
  
  colnames(all.data[[sample]][["fisher.test_DEAPA_bulk"]])[colnames(all.data[[sample]][["fisher.test_DEAPA_bulk"]]) == "p.adj"] <- "padj"
  
}

names( all.data[[1]])


saveRDS(all.data,file="D:/DEAPA/data/sim_data/sim_DEAPA_data.rds")

####****I.Count the number of significant DEAPA genes identified by each method***********-------------

samples=c("rep1","rep2","rep3")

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

data=readRDS("D:/DEAPA/data/sim_data/sim_DEAPA_data.rds")

sample.data=data.frame()
data.lists=list()
for(i in 1: length(samples)){
  
  sample=samples[i]
  
  species <- "Mouse"
  
  
  #tool.lists=names(data[[sample]])
  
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
    
    ###Process DEPA data: genes with identified DEPAs are considered DEAPA genes.  
    
    if(tool %in% sub.tool.lists){
      
      temp.data=data[[sample]][[tool]]
      
     
      if(tool=="SCAPE"){
        loc=match( temp.data$peak,data[[sample]][["satuRn"]]$peak)
        
        if (any(is.na(loc))) {
          stop("SCAPE存在未匹配的pA_id")
        }else if(length(loc)==0){
          warning(paste0(tool," (",sample,")",": pA_id完全不匹配"))
        }
        
        temp.data$gene_id=data[[sample]][["satuRn"]]$gene_id[loc]
        
      }
      
      #(1)Select the DEPA with the most significant p-value for each gene
      
      ## Determine the relative 3' UTR position of each pA site based on its coordinate
      ## and number pA sites within each gene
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
      temp.data=data[[sample]][[tool]] 
      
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
    
    
    #Filter significant DEAPA events (padj < 0.05)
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
                      gene.num=nrow(data[[sample]][[tool]] ),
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

write.csv(sample.data,file = paste0("D:/DEAPA/summary/temp/sim_pac/deapa.number.csv"),row.names = FALSE)
saveRDS(data.lists,file=paste0("D:/DEAPA/summary/temp/sim_pac/deapa_res.rds"))


##Count the number of EPAPA genes identified by each method
data=read.csv("D:/DEAPA/summary/temp/sim_pac/deapa.number.csv")

temp.data=subset(data,data$group=="padj<0.05")
head(temp.data)

temp<- temp.data %>%
  group_by( method) %>%
  summarise(
    mean_deapa_num = mean(deapa.num, na.rm = TRUE),
    n = n(),
    .groups = "drop"
  )%>% 
  arrange(desc(mean_deapa_num))
print(temp,n=25)


##*********II.Construct the consensus DEAPA gene set************-----------------
##*


samples=c("rep1","rep2","rep3")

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


sample.data=read.csv("D:/DEAPA/summary/temp/sim_pac/deapa.number.csv")
deapa.lists=readRDS("D:/DEAPA/summary/temp/sim_pac/deapa_res.rds")

data=readRDS("D:/DEAPA/data/sim_data/sim_DEAPA_data.rds")

###Key parameter settings----------------------------------------------------------
# precise: considers the number of supporting methods, significance ranking, and direction of regulation;
# simple: does not consider the direction of regulation
mode="simple"

## Criteria for filtering consensus DEAPA genes
sup.tools=c("L6","L7","L8","L9")

###--------------------------------------------------------------------------

com.deapa.lists=list()
anno.deapa.lists=list()
com.res=data.frame()
for( i in 1 :length(samples)){
  sample=samples[i]
  species <- unique(sample.data[sample.data$sample==sample,]$species)
  #tool.lists=names(depa.lists[[sample]])
  
  ##Contains ground-truth DEAPA gene information
  raw.data=readRDS(paste0("D:/DEAPA/data/sim_data/mouse_sperm(cell_2000)/pacds/pas1_gn5000_bn2000_",sample,"_anno.scPACds.rds"))
  
  raw.data=raw.data@anno
  raw.data$pa.id=paste0(raw.data$chr,":",raw.data$coord,":",raw.data$strand)
  
  for(j in 1: length(tool.lists)){
    tool=tool.lists[j]
    
    deapa=deapa.lists[["padj_0.05"]][[sample]][[tool]]
    
    ###(1)Process DEAPA results (regulatory direction is temporarily not considered)--------------------------
    if(nrow(deapa)==0){
      
      col <- c("feature_id","peak","label","pa.num","depa.num","padj","padj.rank","PR","pas.type")
     
      df <- data.frame(matrix(ncol = length(col), nrow = 0))
      colnames(df) <- col
      
      anno.deapa.lists[[sample]][[tool]]=df
      
    }else{
      
      #depa$feature_id=paste0(depa$peak,":",depa$change)
      deapa$feature_id=deapa$gene_id
      
      ####（2）Calculate significance rankings and percentile ranks----------------------------------------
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
        
       
        loc=match(deapa$feature_id,raw.data$gene_id)
       
        if(any(is.na(loc))) {
          error("现有gene.id与真实标签信息未完全匹配")
        }
        
        deapa$pas.type=raw.data$pas_type[loc]
        
      }else if (tool %in% sub.tool.lists){ 
        
       
        loc=match(deapa$peak,raw.data$pa.id)
        
        if(any(is.na(loc))) {
          error("现有pa.id与真实标签信息未完全匹配")
        }
        
        deapa$pas.type=raw.data$pas_type[loc]
      }
      
      deapa=deapa[,c("feature_id","peak","label","pa.num","depa.num","padj","padj.rank","PR","pas.type")]
      
      
      anno.deapa.lists[[sample]][[tool]]=deapa
      
    }
  }
  
  
  ####（3)Calculate WF (Weighted Frequency) scores----------
  if(mode=="precise"){
    # WF_gene = Σ (1 - PR) × I(DEG)
    
    wf.res=calculate_wf(anno.depa.lists[[sample]][sub.tool.lists])
    
  ####(4)Filter consensus DEAPA genes based on WF scores and the number of supporting methods--------------
    
    
    ## Count the number of methods supporting each DEAPA gene
    temp=as.data.frame(table(unlist(lapply( anno.deapa.lists[[sample]][sub.tool.lists], function(df) df[, 1]))))
    colnames(temp)=c("feature_id","tool.num")    
    
    
  } else if(mode=="simple"){
    
    wf.res=calculate_wf(anno.deapa.lists[[sample]][tool.lists])
    
    
    temp=as.data.frame(table(unlist(lapply( anno.deapa.lists[[sample]][tool.lists], function(df) df[, 1]))))
    colnames(temp)=c("feature_id","tool.num")  
    
  }
  
  res=left_join(wf.res,temp, by = "feature_id")
  
  ####(5)Check the final number of DEAPA genes obtained using different filtering criteria--------------
  for(t in sup.tools){
    
    if(t== "L6"){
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
    }  
    
    sub.res=subset(res,res$wf>=min.wf & tool.num>=min.tool)
    
    #Count the overlap between the consensus DEAPA genes and the ground-truth DEAPA genes
    overlap=length(intersect(sub.res$feature_id,unique(raw.data$gene_id[raw.data$pas_type == "diff_apa"])))
    
    com.res.temp=data.frame(species=species,
                            sample=sample,
                            mode=mode,
                            level=t,
                            deapa.num=nrow(res),
                            com.deapa.num=nrow(sub.res),
                            true.deapa.num=length(unique(raw.data$gene_id[raw.data$pas_type == "diff_apa"])),
                            overlap.deapa.num=overlap,
                            com_overlap.fre=overlap/nrow(sub.res)
                              )
    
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
   
    if (any(is.na(loc))) {
      error("存在未匹配的gene_id")
    }else if(length(loc)==0){
      warning(paste0(tool," (",sample,")",": DEAPA的数量为0或gene_id完全不匹配"))
    }
    
    sub.res$pa.num=ref.data$pa.num[loc]
    
    com.deapa.lists[[t]][[sample]]=sub.res
    
  }
  
  message(paste0(sample,": ",i,"/",length(samples)))
  
}


saveRDS(anno.deapa.lists,file="D:/DEAPA/summary/temp/sim_pac/anno.deapa.lists.rds")

saveRDS(com.deapa.lists,file=paste0("D:/DEAPA/summary/temp/sim_pac/",mode,"/com.deapa.lists.rds"))
write.csv(com.res,file=paste0("D:/DEAPA/summary/temp/sim_pac/",mode,"/com.deapa.res.csv"),row.names = FALSE)


###******III.Evaluate the accuracy of DEAPA identification******************************------------------
###*

mode="simple"
sup.tools=c("L6","L7","L8","L9")

sample.data=read.csv("D:/DEAPA/summary/temp/sim_pac/deapa.number.csv")
anno.deapa.lists=readRDS("D:/DEAPA/summary/temp/sim_pac/anno.deapa.lists.rds")
com.deapa.lists=readRDS(paste0("D:/DEAPA/summary/temp/sim_pac/",mode,"/com.deapa.lists.rds"))


samples=c("rep1","rep2","rep3")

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
                          #com.depa.num=nrow(com.depa),
                          #depa.num=nrow(depa),
                          #overlap.depa.num=length(intersect(depa$peak,com.depa$feature_id))
                          com.deapa.gene.num=length(unique(com.deapa$feature_id)),
                          deapa.gene.num=length(unique(deapa$feature_id)),
                          over.deapa.gene.num=length(intersect(deapa$feature_id,com.deapa$feature_id )),
                          sim.deapa.gene=2000,
                          true.deapa.gene.num=length(unique(deapa$feature_id[deapa$pas.type == "diff_apa"]))
                           )

      
      ## Calculate precision and recall
      ## Results based on the consensus DEAPA gene set
      temp.res1 <-temp.res %>%
        group_by(sample, level,method) %>%
        mutate(
          res.type="com.deapa.gene",
          precision = over.deapa.gene.num / deapa.gene.num,
          recall = over.deapa.gene.num / com.deapa.gene.num
        ) %>%
        
        #fill(precision, recall, .direction = "downup") %>%
        ungroup()
      
      ##Results based on the ground-truth labels of the simulated data
      temp.res2 <-temp.res %>%
        group_by(sample, level,method) %>%
        mutate(
          res.type="sim.deapa.gene",
          precision = true.deapa.gene.num / deapa.gene.num,
          recall = true.deapa.gene.num / 2000
        ) %>%
       
        #fill(precision, recall, .direction = "downup") %>%
        ungroup()
      
      temp.res=rbind(as.data.frame(temp.res1),as.data.frame(temp.res2))
      
      res=rbind(res,as.data.frame(temp.res))
      
    }
    
    message(paste0(sample,"(",tool,")",": ",j,"/",length(tool.lists)))
    
  }
}

            
##Rename methods to distinguish single-cell and pseudo-bulk implementations
res$method <- ifelse(
  !grepl("_bulk$", res$method),  
  paste0(res$method, "_sc"), 
  res$method                 
)


write.csv(res,file=paste0("D:/DEAPA/summary/temp/sim_pac/",mode,"/deapa.res.csv"),row.names = FALSE)

### Calculate precision and recall------------------------------------------------------------
mode="simple"
level="L9"

res=read.csv(paste0("D:/DEAPA/summary/temp/sim_pac/",mode,"/deapa.res.csv"))

res$precision[is.na(res$precision)] <- 0

res=res[res$level==level,]

# Precision/Recall/F1 score
index="Recall"

#F1-score
res$f1_score=ifelse(res$precision + res$recall == 0, 
                    0, 
                    2*(res$precision * res$recall) / (res$precision + res$recall))

###Calculate mean precision and recall, along with the corresponding standard errors
data <- res %>%
  group_by(method,level,res.type) %>%
  summarise(
    mean.precision=mean(precision, na.rm = TRUE),
    mean.recall=mean(recall, na.rm = TRUE),
    mean.f1=mean(f1_score, na.rm = TRUE),
    se_precision = sd(precision, na.rm = TRUE) / sqrt(n()),
    se_recall = sd(recall, na.rm = TRUE) / sqrt(n()),
    se_f1 = sd(f1_score, na.rm = TRUE) / sqrt(n()),
    n_samples = n()  # 样本数量
  ) %>%
  ungroup()


if(index=="F1 score"){
  
  #tool order
  order=res[res$res.type=="sim.deapa.gene",]%>% 
    group_by(method)%>%
    summarise(mean.f1=mean(f1_score, na.rm = TRUE))%>%
    arrange(desc(mean.f1)) 
  
  data$method=factor(data$method,
                     levels = order$method)
  
  #Differences in evaluation results based on ground-truth and consensus DEAPA gene sets
  line_data <- data %>%
  pivot_wider(id_cols = c(method, level),
              names_from = res.type,
              values_from = mean.f1) %>%
  mutate(
    max_value = pmax(com.deapa.gene, sim.deapa.gene),  
    diff =  sim.deapa.gene - com.deapa.gene ,
    abs_diff = abs(diff),
    x_com = as.numeric(factor(method)) + 0.2,  
    x_sim = as.numeric(factor(method)) - 0.2  
  )

  
}else if(index=="Precision"){
  
  
  #tool order
  order=res[res$res.type=="sim.deapa.gene",]%>% 
    group_by(method)%>%
    summarise(mean.precision=mean(precision, na.rm = TRUE))%>%
    arrange(desc(mean.precision)) 

  data$method=factor(data$method,
                     levels = order$method)
  
  line_data <- data %>%
    pivot_wider(id_cols = c(method, level),
                names_from = res.type,
                values_from = mean.precision) %>%
    mutate(
      max_value = pmax(com.deapa.gene, sim.deapa.gene),  
      diff = sim.deapa.gene - com.deapa.gene ,
      abs_diff = abs(diff),
      x_com = as.numeric(factor(method)) + 0.2,  
      x_sim = as.numeric(factor(method)) - 0.2   
    )
  
  
}else if(index=="Recall"){
  
  #tool order
  order=res[res$res.type=="sim.deapa.gene",]%>% 
    group_by(method)%>%
    summarise(mean.recall=mean(recall, na.rm = TRUE))%>%
    arrange(desc(mean.recall)) 
  
  data$method=factor(data$method,
                     levels = order$method)
  
  line_data <- data %>%
    pivot_wider(id_cols = c(method, level),
                names_from = res.type,
                values_from = mean.recall) %>%
    mutate(
      max_value = pmax(com.deapa.gene, sim.deapa.gene),  
      diff = sim.deapa.gene - com.deapa.gene ,
      abs_diff = abs(diff),
      x_com = as.numeric(factor(method)) + 0.2, 
      x_sim = as.numeric(factor(method)) - 0.2   
    )
  
}


###p1:# Grouped bar plot -------------------------------
#showing precision and recall based on ground-truth DEAPA genes and the consensus DEAPA gene set, respectively


data$res.type=factor(data$res.type,
                     level=c("sim.deapa.gene","com.deapa.gene"),
                     label=c("Simulated DEAPA genes","Consensus DEAPA genes"))


text.cols2 <- text.cols2[levels(data$method)]

#res.col=c("com.deapa.gene"="#6378af", "sim.deapa.gene" ="#d07787")

res.col=c("Consensus DEAPA genes"="#c6c6c6", "Simulated DEAPA genes" ="#fccdba")


p=ggplot(data, aes(x = method, y = mean.recall, fill = res.type)) +
  
  geom_col(position = position_dodge(0.7), width = 0.6
 #          ,fill = NA, linewidth = 0.6 + #fll=NA，
           )+
  
 
  geom_segment(data = line_data,
               aes(x = x_sim, xend = x_sim,
                   y = sim.deapa.gene, yend = max_value + 0.035),
               inherit.aes = FALSE,
               linewidth = 0.5, color = "black") +
  
  geom_segment(data = line_data,
               aes(x = x_com, xend = x_com,
                   y = com.deapa.gene, yend = max_value + 0.035),
               inherit.aes = FALSE,
               linewidth = 0.5, color = "black") +
  
  
  geom_segment(data = line_data,
               aes(x = x_com, xend = x_sim,
                   y = max_value + 0.035, yend = max_value + 0.035),
               inherit.aes = FALSE,
               linewidth = 0.6, color = "black") +
  
  
  geom_text(data = line_data,
            aes(x = as.numeric(factor(method)), 
                y = max_value + 0.066,
                label = paste0( round(diff, 2))),
            inherit.aes = FALSE,
            size = 2, color = "black") +
  
  
  scale_fill_manual(values = res.col) +
  
  p_theme +
  scale_y_continuous(
    breaks = seq(0, 1, 0.2),
    labels = seq(0, 1, 0.2))+
  theme(
    legend.position = "top",
    axis.text.x = element_text(angle = 45, hjust = 1, size = 7, color = text.cols2),
    strip.text.x = element_text(size = 7),
    panel.spacing.x = unit(0.5, "cm")
  ) +
  
  labs(title = "", y = index, x = "")+
  guides(fill=guide_legend(title=""))


topptx(p, filename = paste0(mode,"/com_",level,"/",index,"_com.vs.sim.pptx"), width = 7.5, height = 5.5)
print(p)
graph2png(file=paste0(mode,"/com_",level,"/",index,"_com.vs.sim.png") ,width=7.5,height=5.5) 


###p2:# Bar plot showing the total number of DEAPA genes identified by each method-------------------------
# and the number of validated DEAPA genes----------------------------

res=read.csv(paste0("D:/DEAPA/summary/temp/sim_pac/simple/deapa.res.csv"))

head(res)

sub.res =res[res$res.type=="sim.deapa.gene",]

sub.res$uni.deapa.num <- sub.res$deapa.gene.num - sub.res$true.deapa.gene.num
                               


input.data<- sub.res%>%
  pivot_longer(
    cols = c(true.deapa.gene.num, uni.deapa.num),  
    names_to = "type",                
    values_to = "value"              
  ) %>%
  mutate(
    type = case_when(
      type == "true.deapa.gene.num" ~ "overlap",     # 将 "num" 改为 "overlap"
      type == "uni.deapa.num" ~ "unique"  # 将 "uni.de.gene.num" 改为 "unique"
    )
  )


input.data$sample <- factor(input.data$sample,
                            levels=c("rep1","rep2","rep3")
                            )

level="L9"

input.data=input.data[input.data$level==level,c("sample","level","method","deapa.gene.num","type","value")]
  
##tool order--------------

order=input.data %>% 
  group_by(method)%>%
  summarise(mean.deapa.num=mean(deapa.gene.num, na.rm = TRUE))%>%
   arrange(desc(mean.deapa.num))




##Add ground-truth information

temp=data.frame(sample=c("rep1","rep1","rep2","rep2","rep3","rep3"),
                level=rep("L9",6),
                method=rep("Ground truth",6),
                deapa.gene.num=rep(2000,6),
                type=rep(c("overlap","unique"),3),
                value=rep(c(2000,0),3))

input.data=rbind(temp,input.data)



input.data$method=factor(input.data$method,
                       levels = c("Ground truth",order$method)
                        )

input.data$type <-factor(input.data$type,
                         levels =rev(c("overlap","unique")),
                         labels =rev( c("Overlapping","Unique"))
)


cols=c("Unique"="#CBC9E2","Overlapping"="#9392a9")
cols=c("Unique"="#CBC9E2","Overlapping"="#72749a") 




text.data=subset(input.data,input.data$type=="Unique")
text.data$uni.fre=text.data$value / text.data$deapa.gene.num


new.text.cols2 <- c("black",text.cols2[order$method])


p=ggplot(data=input.data,
         aes(x=method,  y=value, fill=type)) +
  geom_bar(stat="identity",
           width = 0.7,   
           alpha=0.7,
           position = "stack" 
  )+
  
  geom_text(data = text.data %>% filter(method != "Ground truth"),
            aes(y=deapa.gene.num, label=paste0((round(uni.fre , 2))* 100, "%")), 
            #position = position_stack(vjust = 0.5),  
            vjust = -0.2,
            hjust = 0.5,
            color="#CBC9E2", 
            size=2)+
  p_theme+
  labs(y="No. of DEAPA gene",x="",title = "")+
  guides(fill=guide_legend(title=NULL))+
  scale_fill_manual(values=cols)+
  
  theme(legend.position = "top",
    axis.text.x = element_text(angle = 45,hjust=1,size=7,color = new.text.cols2),
    #strip =FALSE, 
    strip.text.x = element_text(size=8),
    element_rect(fill = "grey"),
    panel.spacing.x = unit(0.5, "cm"),  
   
  )+
  #coord_flip()+
  facet_wrap(~ sample,
             #scales="free_x",
           nrow=3)

topptx(p, filename = paste0("simple/","com_",level,"/deapa.num.pptx"), width = 7, height = 8)


print(p)
graph2png(file=paste0("simple/","com_",level,"/deapa.num.png") ,width=7,height=8)


###p3:Scatter plot with error bars------------------------------------------
#showing mean precision and recall using the simulated ground-truth DEAPA gene set as the reference------

mode="simple"
level="L9"

sample.data=read.csv("D:/DEAPA/summary/temp/fig3/deapa.number.csv")
res=read.csv(paste0("D:/DEAPA/summary/temp/sim_pac/",mode,"/deapa.res.csv"))

res$precision[is.na(res$precision)] <- 0

data <- res[res$level==level & res$res.type=="sim.deapa.gene",] %>%
  group_by(method) %>%
  summarise(
    mean.precision=mean(precision, na.rm = TRUE),
    mean.recall=mean(recall, na.rm = TRUE),
    sd_precision = sd(precision, na.rm = TRUE),
    sd__recall = sd(recall, na.rm = TRUE),
    se_precision = sd(precision, na.rm = TRUE) / sqrt(n()),
    se_recall = sd(recall, na.rm = TRUE) / sqrt(n()),
    n_samples = n()  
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

order=res[res$level==level & res$res.type=="sim.deapa.gene",]%>% 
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
  geom_point(size =2.5, alpha = 1,stroke = 0.8) +  
 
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
        #legend.position = "none",
        legend.direction = "horizontal",
        legend.spacing.x = unit(0.2, "cm"),  
        legend.spacing.y = unit(0.1, "cm"),  
        legend.margin = margin(0, 0, 10, 0))+  
  guides(
    color = guide_legend(
      nrow = 5,          
      byrow = TRUE,    
      override.aes = list(shape = shape_for_method) 
    ),
    shape = "none"  
  )   


topptx(p, filename = paste0(mode,"/com_",level,"/",level,"_precision+recall.pptx"), width = 6.5, height = 7)

print(p)
graph2png(file=paste0(mode,"/com_",level,"/",level,"_precision+recall.png") ,width=6.5,height=7) 


###Zoom in on the overlapping region of method results---------------------------------------------------------
library(ggforce)
p2=ggplot(data, aes(x = mean.recall, y = mean.precision, 
                 color = method, shape = type)) +
  geom_point(size = 2.5, alpha = 1, stroke = 0.8) +
  scale_shape_manual(values = c("DEPA" = 16, "DEAPA gene" = 8)) +
  geom_errorbar(aes(ymin = mean.precision - se_precision, 
                    ymax = mean.precision + se_precision),
                width = 0.01, size = 0.6) +
  geom_errorbarh(aes(xmin = mean.recall - se_recall, 
                     xmax = mean.recall + se_recall),
                 height = 0.01, size = 0.6) +
  # 使用 facet_zoom 放大指定区域
  facet_zoom(xlim = c(0.8, 1), 
            #ylim = c(0.8, 1),
             zoom.size = 0.9) +  
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, by = 0.2)) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, by = 0.2)) +
  scale_color_manual(values = tool.col) +
  labs(x = "Recall", y = "Precision", color = NULL) +
  theme_classic() +
  theme(legend.text = element_text(size = 7),
        legend.position = "top",
        #legend.position = "none",
        legend.direction = "horizontal",
        legend.spacing.x = unit(0.2, "cm"),
        legend.spacing.y = unit(0.1, "cm"),
        legend.margin = margin(0, 0, 10, 0)) +
  guides(
    color = guide_legend(nrow = 5, byrow = TRUE,
                         override.aes = list(shape = shape_for_method)),
    shape = "none"
  )


topptx(p2, filename = paste0(mode,"/com_",level,"/",level,"_precision+recall3.pptx"), width = 6.5, height = 8)


print(p2)
graph2png(file=paste0(mode,"/com_",level,"/",level,"_precision+recall3.png") ,width=6.5,height=8) 


##p4:Lollipop plot showing mean F1 scores-----------------------------

mode="simple"
#precision/recall/F1 score
index="F1 score"
level="L9"

res=read.csv(paste0("D:/DEAPA/summary/temp/sim_pac/",mode,"/deapa.res.csv"))

res$precision[is.na(res$precision)] <- 0

res$f1_score=ifelse(res$precision + res$recall == 0, 
                    0, 
                    2*(res$precision * res$recall) / (res$precision + res$recall))

data =res[res$level==level & res$res.type=="sim.deapa.gene" ,]%>% 
  group_by(level,method)%>%
  summarise(mean.f1=mean(f1_score, na.rm = TRUE),
            mean.precision=mean(precision, na.rm = TRUE),
            mean.recall=mean(recall, na.rm = TRUE))%>%
  arrange(desc(mean.f1))

loc=match(data$method,sample.data$method)
if (any(is.na(loc))) {
  stop("data中存在匹配的method")
}

data$type=sample.data$level[loc]


if(index=="F1 score"){
  
  #tool order
  order=res[res$level==level & res$res.type=="sim.deapa.gene" ,]%>% 
    group_by(method)%>%
    summarise(mean.f1=mean(f1_score, na.rm = TRUE))%>%
    arrange(desc(mean.f1)) 
  
  
}else if(index=="precision"){
  
  
  #tool order
  order=res[res$level==level & res$res.type=="sim.deapa.gene" ,]%>% 
    group_by(method)%>%
    summarise(mean.precision=mean(precision, na.rm = TRUE))%>%
    arrange(desc(mean.precision)) 
  
}else if(index=="recall"){
  
  #tool order
  order=res[res$level==level & res$res.type=="sim.deapa.gene" ,]%>% 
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



topptx(p, filename = paste0(mode,"/com_",level,"/",level,"_mean.",index,".pptx"), width = 6, height = 6)

print(p)
graph2png(file=paste0(mode,"/com_",level,"/",level,"_mean.",index,".png") ,width=6,height=6)


#####*********************IV.Concordance of DEAPA identification********************################

###1:Concordance of DEAPA identification across methods-------------------------------------------------------

compare.method="padj" #padj/log2FC

samples=c("rep1","rep2","rep3")

tool.lists=c("satuRn","edgeR","DTUrtle","limma","swish",
             "satuRn_bulk","edgeR_bulk","DTUrtle_bulk","limma_bulk","swish_bulk",
             "DEXSeq_bulk","DoubleExpSeq_bulk","rats_bulk","NBSplice_bulk","fisher.test_DEPA_bulk",
             "SCAPE","PASTA",
             "RUD","sRUD","RUP","PSI","wPSI","LinearTD","LABRAT_bulk","fisher.test_DEAPA_bulk")
#,"DEX","DE")


deapa=readRDS("D:/DEAPA/summary/temp/sim_pac/deapa_res.rds")
deapa=deapa[["padj_0.05"]]

res=data.frame()
res.jaccard=data.frame()

for( i in 1 :length(samples)){
  
  sample=samples[i]
  species <- "Mouse"
  #species <- unique(sample.data[sample.data$sample==sample,]$species)
  #tool.lists=names(anno.deapa[[GSM]])
  
  for(j in 1: length(tool.lists)){
    
    tool=tool.lists[j]
    sub.deapa=deapa[[sample]][[tool]]
    
    for(k in tool.lists){
      temp.deapa=deapa[[sample]][[k]]
      
      #保留两者匹配的DEAPA
      info=intersect(sub.deapa$gene_id, temp.deapa$gene_id)
      
      sub.deapa=as.data.frame(sub.deapa)
      row.names(sub.deapa)=sub.deapa$gene_id
      
      temp.deapa=as.data.frame(temp.deapa)
      row.names(temp.deapa)=temp.deapa$gene_id
      
      sub.deapa2=sub.deapa[info,]
      temp.deapa2=temp.deapa[info,]
      
      ##（1.1）jaccard index of DEAPA--------------------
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
      
      ###（1.2）Comparison of log2FC/padj Correlation------------------------------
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

write.csv(res.jaccard,file="D:/DEAPA/summary/temp/sim_pac/res.jaccard.csv",row.names = FALSE)
write.csv(res,file="D:/DEAPA/summary/temp/sim_pac/tool.cor_padj.csv",row.names = FALSE)


###(1.3)plot jaccard------------------------------------------------------------------
res.jaccard=read.csv("D:/DEAPA/summary/temp/sim_pac/res.jaccard.csv")

###Calculate the mean Jaccard index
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

# plot(hc,hang = -1, main = "Cluster Dendrogram")  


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

###p2:plot heatmap-----------------------------------------------------------------

text.cols2 <- text.cols2[levels(data$method)]

#col=brewer.pal(9,"Greens")
#col=colorRampPalette(c("#ead7dc", "#FCF8E8", "#d07787"), alpha = TRUE)(10) 
col=colorRampPalette(c("#6378af", "white", "#d07787"), alpha = TRUE)(10) 
col=colorRampPalette(c("#8b9bc1", "#ffffff", "#e39f9f"), alpha = TRUE)(10) 

col2=colorRampPalette(c("#a9bfbf", "#FCF8E8", "#e68e70"), alpha = TRUE)(8) 
col2=colorRampPalette(c("#98b6b2", "#FCF8E8", "#f0c2a2"), alpha = TRUE)(10)
col2=c("#3799bf","#0f86a9","#a7d3e3","#c4e4eb","#edf3f3",
      "#fdf3f2","#faebea","#f4d5d3","#f1b6b7","#ec9594")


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
  colors =col2)+  #col2(10)
  geom_text(aes(label = round(mean_jaccard, 2)), 
            size = 2, 
            color = "black") + 
  theme_minimal()+
  theme_bw()+
  labs(x=element_blank(),y=element_blank(),
       title = "",
       fill="Average Jaccard Index",
       size="Sample Number") + 
  theme(axis.text.x = element_text(angle = 90, hjust = 1,size = 7,colour = text.cols2),
        axis.text.y = element_text(angle = 45, hjust = 1,size = 7,colour = text.cols2),
        panel.background = element_rect(fill =  "gray100", color = 'white'),
        panel.grid.major = element_line(color = 'white', linetype = 'dotted'),
        panel.grid.minor = element_line(color = 'green', size = 2),
        legend.title = element_text(size = 7),  
        panel.grid = element_blank(),         
        axis.title.y = element_blank(),       
        #axis.text.y = element_blank(),        
        axis.ticks.y = element_blank()         
        
  ) 

topptx(heatmap_plot, filename = paste0("tool.jaccard2.pptx"), width = 8, height = 7)


print(heatmap_plot)
graph2png(file=paste0("tool.jaccard2.png") ,width=8,height=7) 


p<- heatmap_plot /  dend_plot + 
  plot_layout(heights = c(4, 1))  



topptx(p, filename = paste0("sup.tool.jaccard2.pptx"), width = 8, height = 7.5)

print(p)
graph2png(file=paste0("sup.tool.jaccard2.png") ,width=8,height=7.5)  



###(1.4)pot_padj.cor----------------------------------------------------------
index="padj"  #log2fc

res=read.csv("D:/DEAPA/summary/temp/sim_pac/tool.cor_padj.csv")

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


col=colorRampPalette(c("#a9bfbf", "#FCF8E8", "#e68e70"), alpha = TRUE)(10) 
col2=colorRampPalette(c("#98b6b2", "#FCF8E8", "#f0c2a2"), alpha = TRUE)(10)


heatmap_plot=ggplot(input.data, aes(x = method, y =compare.method, fill =mean_cor)) + #fill =-1*log10(p.adj)
  geom_tile(aes(fill = rectheat),color="black",fill="white") + 
  geom_point(
    aes(#size = num_samples,         
      size = ifelse(is_significant == "Significant", 3, 2),  
        fill =mean_cor,          
        shape = is_significant ), 
    color = "#909fac",     
    stroke = 0.8          
  ) +
  ###点的大小相关设置
  scale_size_continuous(
    #range = c(2, 7) ,    
   # breaks = c(13,10,7,4,1),  
    #guide = guide_legend(         
    #  override.aes = list(shape = 22))
    guide = "none"        
  ) + 
  # 形状映射设置（显著=实心圆，不显著=星号）
  scale_shape_manual(
    values = c("Not significant" = 8, "Significant" = 22),
    guide = guide_legend(title = "")
  ) +
  scale_fill_gradientn(
    colors =col2)+  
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
        panel.background = element_rect(fill =  "gray100", color = 'white'),
        panel.grid.major = element_line(color = 'white', linetype = 'dotted'),
        panel.grid.minor = element_line(color = 'green', size = 2),
        legend.title = element_text(size = 7),  
        panel.grid = element_blank(),         
        axis.title.y = element_blank(),       
        #axis.text.y = element_blank(),         
        axis.ticks.y = element_blank()       
  ) 

topptx(heatmap_plot, filename = paste0("tool.",index,".cor.pptx"), width = 8, height = 7)

print(heatmap_plot)
graph2png(file=paste0("tool.",index,".cor.png") ,width=8,height=7) 


p<- heatmap_plot /  dend_plot + 
  plot_layout(heights = c(4, 1))  


topptx(p, filename = paste0("sup.tool.",index,".cor.pptx"), width = 8, height = 7.5)

print(p)
graph2png(file=paste0("sup.tool.",index,".cor.png") ,width=8,height=7.5)  


###2:Bar plot showing the proportion of DEAPA genes identified by different numbers of methods------------------------

##(1)Proportion of DEAPA genes jointly identified by different numbers of methods----------------------------------------

samples=c("rep1","rep2","rep3")

tool.lists=c("satuRn","edgeR","DTUrtle","limma","swish",
             "satuRn_bulk","edgeR_bulk","DTUrtle_bulk","limma_bulk","swish_bulk",
             "DEXSeq_bulk","DoubleExpSeq_bulk","rats_bulk","NBSplice_bulk","fisher.test_DEPA_bulk",
             "SCAPE","PASTA",
             "RUD","sRUD","RUP","PSI","wPSI","LinearTD","LABRAT_bulk","fisher.test_DEAPA_bulk")
#,"DEX","DE")

deapa=readRDS("D:/DEAPA/summary/temp/sim_pac/deapa_res.rds")
deapa=deapa[["padj_0.05"]]

sample.data=read.csv("D:/DEAPA/summary/temp/sim_pac/deapa.number.csv")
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
  #species <- unique(sample.data[sample.data$sample==sample,]$species)
  species <- "Mouse"
  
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
  
  
  ## 3）Results of bulk methods----------------------------------------------------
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

write.csv(res,file="D:/DEAPA/summary/temp/sim_pac/com.depa.stat.csv",row.names = FALSE)
write.csv(sc.res,file="D:/DEAPA/summary/temp/sim_pac/com.depa.stat(sc).csv",row.names = FALSE)
write.csv(bulk.res,file="D:/DEAPA/summary/temp/sim_pac/com.depa.stat(bulk).csv",row.names = FALSE)
write.csv(depa.res,file="D:/DEAPA/summary/temp/sim_pac/com.depa.stat(depa).csv",row.names = FALSE)
write.csv(deapa.res,file="D:/DEAPA/summary/temp/sim_pac/com.depa.stat(deapa).csv",row.names = FALSE)


sub.res=unique(res[,c(8,7,3,4,6,9)])

sub.sc.res=unique(sc.res[,c(8,7,3,4,6,9)])

sub.bulk.res=unique(bulk.res[,c(8,7,3,4,6,9)])

sub.depa.res=unique(depa.res[,c(8,7,3,4,6,9)])

sub.deapa.res=unique(deapa.res[,c(8,7,3,4,6,9)])

#sub.res=rbind(sub.res,sub.sc.res,sub.bulk.res,sub.depa.res,sub.deapa.res)
row.names(sub.res) <- NULL


write.csv(sub.res,file="D:/DEAPA/summary/temp/sim_pac/depa.agreement.score.csv",row.names = FALSE) 

##plot-----------------------------------------------------------------------
cols=c("#b7282e","#f03e3e","#d16d5b","#dc917b","#fee3ce",  #"#eabaa1", 
       "#832440","#9b3f5c","#b25f79","#c87d98","#dda1be","#ebcce2",
       "#a8dde1","#75b5dc","#478ecc","#326db6","#2c4ca0","#313772",
       "#eaebd0", "#cdd8a3", "#bcd381", "#87aa61","#f2ca92", "#e0a155", "#e6a72d", "#d27929")


##p1:p1: Plot the results for all groups in separate panels--------------------------------------------------

data<- res %>%
  group_by(group,species,  sample) %>%  
  dplyr::count(freq, name = "count") %>%  
  mutate(fre = count / sum(count) ,
         percent = scales::percent(fre, accuracy = 0.01) 
  ) 

#Proportion jointly identified by different numbers of methods
temp<- data %>%
  filter(group == "ALL") %>%
  group_by(sample) %>%
  summarise(
    total_gene = sum(count),                              
    n_ge20 = sum(count[freq >= 20], na.rm = TRUE),        
    n_ge9  = sum(count[freq >= 9],  na.rm = TRUE),       
    prop_ge20 = n_ge20 / total_gene,                     
    prop_ge9  = n_ge9  / total_gene,                    
    .groups = "drop"
  )

print(temp)


sub.data=subset(data,data$group %in% c("ALL","SC","Bulk","DEPA","DEAPA gene"))
sub.data$group=factor(sub.data$group,
                    levels= c("ALL","SC","Bulk","DEPA","DEAPA gene"),
                  labels = c("ALL","Single-cell level","Bulk level","DEPA level","DEAPA gene level"))


p=ggplot(sub.data, aes(x=freq,y=round(fre,2),
                   #group=factor(freq),
                   group=sample,
                   fill=factor(freq))) +
  #geom_boxplot(width=0.7,outlier.shape = 23,outlier.size = 1,outliers=F)+
  #stat_boxplot(geom='errorbar',width=0.15)+
  
  geom_bar(stat = "identity", position = position_dodge(0.9), width = 0.7,alpha=0.8) +
  scale_fill_manual(values=cols)+
  
  labs(x="No. of methods",y=bquote("Percentage of DEAPA"), #% of pAs
       title = "")+
  p_theme+
  scale_x_continuous(
    breaks = seq(1, 24, 1),
    labels = seq(1, 24, 1))+ 
  #scale_x_continuous(
  #  breaks = function(x) seq(floor(min(x)), ceiling(max(x)), by = 1)  # 动态计算每个 facet 的 breaks
  #) +
  
  guides(fill="none",color="none")+
  theme(#legend.position = "top",
    #axis.text.x = element_text(angle = 45,hjust=1),
    #strip =FALSE, 
    strip.text.x = element_text(size=8),
    element_rect(fill = "grey"))+
  facet_wrap(~ group,
             scales="free_x",
             nrow=5,drop=TRUE)



topptx(p, filename = paste0("com.depa_group.pptx"), width =6, height = 6.5)

print(p)
graph2png(file=paste0("com.depa_group.png") ,width=6,height=6.5)

##p2: Plot the results for each group separately and combine them-----------------------------------
#types=unique(data$group)

data$group=factor(data$group,
                 levels= c("ALL","Bulk","SC","DEPA","DEPA & Bulk","DEPA & SC","DEAPA gene","DEAPA gene & Bulk","DEAPA gene & SC"),
                 labels = c("ALL","Bulk level","Single-cell level","DEPA level","DEPA & Bulk level","DEPA & Single-cell level",
                            "DEAPA gene level", "DEAPA gene & Bulk level", "DEAPA gene & Single-cell level"))

types= c("ALL","Bulk level","Single-cell level","DEPA level","DEPA & Bulk level","DEPA & Single-cell level",
         "DEAPA gene level", "DEAPA gene & Bulk level", "DEAPA gene & Single-cell level")

p.lists=list()
 for(i in 1: length(types)){
  type=types[i]
  
  max.breaks=max(data[data$group==type,]$freq)
  
  #是指Y轴显示范围
  if(type=="DEPA & Bulk level" | type=="DEPA & Single-cell level"){
    y.lim=0.9
    
  }else if(type=="DEAPA gene & Bulk level" | type=="DEAPA gene & Single-cell level"){
    y.lim=0.75
    
  }else{
    
    y.lim=0.45
  }
  
   p=ggplot(data[data$group==type,], aes(x=freq,y=round(fre,2),
                      #group=factor(freq),
                      group=sample,
                      fill=factor(freq))) +
     #geom_boxplot(width=0.7,outlier.shape = 23,outlier.size = 1,outliers=F)+
     #stat_boxplot(geom='errorbar',width=0.15)+
     
     geom_bar(stat = "identity", position = position_dodge(0.9), width = 0.7,alpha=0.8) +
     scale_fill_manual(values=cols)+
     
     labs(#x="No. of methods",y=bquote("Percentage of DEPA"), #% of pAs
           x="",y="",
          title = "")+
     p_theme+
     scale_x_continuous(
       breaks = seq(1, paste0(max.breaks), 1),
       labels = seq(1, paste0(max.breaks), 1))+ 
     scale_y_continuous(
       breaks = seq(0, 0.9, 0.15),
       labels = seq(0, 0.9, 0.15),
       limits = c(0, y.lim))+
     #scale_x_continuous(
     #  breaks = function(x) seq(floor(min(x)), ceiling(max(x)), by = 1)  # 动态计算每个 facet 的 breaks
     #) +
     
     guides(fill="none",color="none")+
     theme(#legend.position = "top",
       #axis.text.x = element_text(angle = 45,hjust=1),
       #strip =FALSE, 
       #对于分面标题和文字大小的设置
       strip.text.x = element_text(size=8),
       element_rect(fill = "grey"))+
     facet_wrap(~ group,
                scales="free_x",
                #nrow=5,
                drop=TRUE)+theme(plot.margin = margin(0, 0, 0, 0),
                                       panel.spacing = unit(0, "lines"),
                                       plot.background = element_blank())
   
   p.lists[[type]]=p
   
   
}

p.lists[[6]]

combined <- (p.lists[[1]] / 
               #p.lists[[4]] / 
               (p.lists[[5]] + p.lists[[6]]) / 
               #p.lists[[7]] / 
               (p.lists[[8]] + p.lists[[9]] + plot_layout(widths = c(0.35, 0.65))))  + 
  #plot_layout(heights = c(1, 1, 1, 1, 1))
#plot_layout(heights = c(1, 1, 1, 1))
plot_layout(heights = c(1, 1, 1))


combined


# 使用 ggdraw 添加标题
p=ggdraw(combined) +
  draw_text("Percentage of DEAPA", 
            x = 0.01, y = 0.5, 
            angle = 90, 
            size = 8, 
            family="Arial") +
  draw_text("No. of methods", 
            x = 0.5, y = 0.01, 
            size = 8, 
            family="Arial")

#五组图：6/8；四组图：6/7；三组图：6/6
topptx(p, filename = paste0("com.depa_group.pptx"), width =6, height = 6)

print(p)
graph2png(file=paste0("com.depa_group.png") ,width=6,height=6)



###(2) Plot the agreement score--------------------------------------------------------------
raw.res=read.csv("D:/DEAPA/summary/temp/sim_pac/depa.agreement.score.csv")


group.num=7
if(group.num==7){
  res=subset(raw.res,!raw.res$group %in% c("SC","Bulk"))
  col=c("ALL"="#bcd381",           #"Single-cell level"="#b25f79","Bulk level"="#ebcce2",
        "DEPA level"="#2c4ca0","DEPA & Bulk level"="#3182BD","DEPA & Single-cell level"="#c4e4eb", 
        "DEAPA gene level"="#9e4058","DEAPA gene & Bulk level"="#d07787","DEAPA gene & Single-cell level"="#ffdeeb")
  
}else if(group.num==6){
  res=subset(raw.res,!raw.res$group %in% c("ALL","SC","Bulk"))
  col=c(
    "DEPA level"="#2c4ca0","DEPA & Bulk level"="#3182BD","DEPA & Single-cell level"="#c4e4eb", 
    "DEAPA gene level"="#9e4058","DEAPA gene & Bulk level"="#d07787","DEAPA gene & Single-cell level"="#ffdeeb")
  
}else if(group.num==5){
  res=subset(raw.res,!raw.res$group %in% c("SC","Bulk","DEPA","DEAPA gene"))
  col=c("ALL"="#bcd381",           #"Single-cell level"="#b25f79","Bulk level"="#ebcce2",
        "DEPA & Bulk level"="#2c4ca0","DEPA & Single-cell level"="#c4e4eb", 
        "DEAPA gene & Bulk level"="#b25f79","DEAPA gene & Single-cell level"="#ffdeeb")
  
}

res$percent = scales::percent(res$score, accuracy = 0.01)

res$sample <-factor(res$sample,
                    levels=c("rep1","rep2","rep3"))


res$group=factor(res$group,
                 levels= c("ALL","DEPA","DEPA & Bulk","DEPA & SC","DEAPA gene","DEAPA gene & Bulk","DEAPA gene & SC"),
                 labels = c("ALL","DEPA level","DEPA & Bulk level","DEPA & Single-cell level",
                            "DEAPA gene level", "DEAPA gene & Bulk level", "DEAPA gene & Single-cell level"))

test<- res %>%
  group_by(group) %>%
  summarise(
    avg_score = mean(score, na.rm = TRUE),
    sd_score = sd(score, na.rm = TRUE),  
    n = n()  
  )%>%
  arrange(desc(avg_score)) 

test

p=ggplot(data=res, 
         aes(x=group, y=score,
             group=sample,
             fill=group)) +
  geom_bar(
    stat = "identity",
    width = 0.7,                  
    alpha=0.8,
    position = position_dodge(0.9) 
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
  #guides(fill='none')+  
  guides(#fill = guide_legend(title = '')
    fill = "none"
         )+
  
  scale_fill_manual(values=col)+
  theme(
    axis.text.x = element_text(angle = 45,hjust=1,size = 7)
  )

print(p)


if(group.num==7){
  topptx(p, filename = paste0("agreement.score.pptx"), width = 5, height = 5)
  
  graph2png(file=paste0("agreement.score.png") ,width=5,height=5)
  
}else if(group.num==6){
  topptx(p, filename = paste0("agreement.score2.pptx"), width =4.5 , height = 5)
  
  graph2png(file=paste0("agreement.score2.png") ,width=4.5,height=5)
  
}else if(group.num==5){
  topptx(p, filename = paste0("agreement.score3.pptx"), width = 4, height =4.5)
  
  graph2png(file=paste0("agreement.score3.png") ,width=4,height=4.5)
  
}


