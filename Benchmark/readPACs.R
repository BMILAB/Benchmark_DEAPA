###****************read and annotation PACs*****************#####
##need R package
library(Sierra)
library(movAPA)
library(GenomicFeatures)
library(Seurat)
library(dplyr)
library(scAPA)
library(SCAPE)
library(ggplot2)
library(eoffice)
library(aqp)
library(Rsamtools)
library(BSgenome.Mmusculus.UCSC.mm10)
library(BSgenome.Hsapiens.UCSC.hg38)
library(BSgenome.Athaliana.TAIR.TAIR9)

source("G:/scAPA/code/DEAPA_function.R")

##sample data---------------------------------------------------
GSElists=c("mouse_sperm","mouse_tcell","mouse_tip","mouse_esc","mouse_gfp","mouse_bone","mouse_hyp","mouse_int","human_pbmc","human_covid_pbmc",
           "arab")

datalists=c("merge","merge","merge","merge","MI_DAY7_GFP","SHAM_DAY7_GFP","GSM2906396","GSM2906399","GSM2333586","GSM2333587",
            "GSM1524282","GSM1524283","GSM1524284","GSM1524285","GSM1524286","GSM1524287","3k","4k","5k","6k","GSM4712885","GSM4712907",
            "GSM3490689","GSM3490690","GSM3490691")


##Data from different species, parameter settings-------
species="mouse" #can be mouse/human/arab


if(species=="mouse"){
  reference.file <- "G:/ref_file/GRcm38fa+gtf/genecode/gencode.vM25.annotation.gtf"#mouse
  #gff<-parseGenomeAnnotation(reference.file)
  gff=makeTxDbFromGFF(reference.file , format="gtf")
  gff<-parseGenomeAnnotation(gff)
  
  
  chrs=paste0("chr",c(as.character(1:19),"X","Y"))#mouse
  bsgenome=BSgenome.Mmusculus.UCSC.mm10
  genome="mm10"
  ext.len=2000
  v=getVarGrams("mm")
}

if(species=="human"){
  reference.file <- "G:/ref_file/GRch38fa+gtf/v34/gencode.v34.annotation.gtf"
  gff=makeTxDbFromGFF(reference.file , format="gtf")
  gff<-parseGenomeAnnotation(gff)
  
  chrs=paste0("chr",c(as.character(1:22),"X","Y"))#human
  bsgenome=BSgenome.Hsapiens.UCSC.hg38
  genome="hg38"
  ext.len=2000
  v=c("AATAAA" ,"ATTAAA" ,"TATAAA", "AGTAAA" ,"AATACA" ,"CATAAA", "AATATA", "GATAAA" ,"AATGAA", "AATAAT" ,"AAGAAA" ,"ACTAAA" ,
      "AATAGA", "ATTACA", "AACAAA","ATTATA", "AACAAG", "AATAAG")
  
}

if(species=="arab"){
  reference.file <- "G:/ref_file/TAIR/Arabidopsis_thaliana.TAIR10.49.gtf"
  gff=makeTxDbFromGFF(reference.file , format="gtf")
  gff<-parseGenomeAnnotation(gff)
  
  chrs=c(as.character(1:5))#arab
  fafile<-"G:/ref_file/TAIR/Arabidopsis_thaliana.TAIR10.dna.toplevel.fa"
  bsgenome=FaFile(fafile)
  indexFa(bsgenome$path)
  genome="tair10"
  ext.len=1000
  v=getVarGrams("V1")
  
}


###process polyapipe PACs file---------------------------------------------------

toolfile="polyapipe"
tool="polyApipe"

#when species is mouse,j=1:8;specise is human,j=9:10;specise is arab,j=11

if (species == "mouse") {
  sample_index <- 1:8
} else if (species == "human") {
  sample_index <- 9:10
} else if (species == "arab") {
  sample_index <- 11
}

for (j in sample_index) {
  GSE=GSElists[j]
  GSEfile=paste0("G:/scAPA/PAC/",GSE)
 
  file.path=paste0(GSEfile,"/",toolfile)
  
  GSMlists=dir(file.path)#whenGSE=GSElists[5:11]
  #GSMlists="merge" #whenGSE=GSElists[1:4]
  #GSMlists=datas
  
  for(i in 1: length(GSMlists)){
    message("start") 
    GSM=GSMlists[i]
    path=paste0(file.path,"/",GSM)
    setwd(path)
    
   
    if (!dir.exists("./PACds")){
      dir.create("./PACds")
    } else {
      print("Output dir already exists!")
    }
    
    anno=paste0(GSM,"_polyA_peaks.gff")
    count=paste0(GSM,"_counts.tab.gz")
    
    sink("PACds/readPACs.log.txt")
    
    ##Load APA data, including expression and positional information, into a PACdataset object
    scPACds=read.polyapipe(anno,count)
    
    print("Filter PAC by main chrs")
    scPACds=subsetPACds(scPACds,chrs=chrs,minExprConds = 0,verbose =T)
    
    
    saveRDS(scPACds,file="PACds/raw.scPACds.rds")
    
   
    print("Filter PAC by expression")
    scPACds=subsetPACds(scPACds, totPACtag=1,minExprConds=ncol(scPACds@counts)/200,verbose =T)
    
    ##remove IP
   
    real.pa=subset(scPACds@anno,scPACds@anno$misprime=="False")
    scPACds=subsetPACds(scPACds, PAs = row.names(real.pa))
    print(paste0("Remove IP: subset real PAC(",nrow(scPACds@anno)," PACs)"))
    
    #####Annotate pA sites
    scPACds<- annotatePAC(scPACds,gff)
    
    ####Extend the 3' UTR downstream and classify pA sites located within the extended region as 3' UTR pA sites
    scPACds <- ext3UTRPACds(scPACds,ext3UTRlen = ext.len,extFtr='3UTR')
    summary(scPACds)
    
    saveRDS(scPACds,file = "PACds/anno.scPACds.rds")
    ##Plot the nucleotide distribution around pA sites in the 3' UTR region
    
    fafiles = faFromPACds(scPACds, bsgenome
                          , what = "updn", fapre = paste0(tool,"_",genome,".200nt"),
                          up = -100, dn = 100, byGrp = "ftr", chrCheck = FALSE)
    
    
    p=plotATCGforFAfile(paste0(tool,"_",genome,".200nt.3UTR.fa"), ofreq = FALSE, opdf = FALSE, refPos = 101,
                          filepre = "")
    topptx(p, filename =paste0("PACds/",tool,"_",genome,".200nt.3UTR.pptx"), width = 6, height = 4,units = "in")
    
    ######Calculate poly(A) signals
    
    priority=c(1,2,rep(3, length(v)-2))
    
    scPACds3UTR<-scPACds[scPACds@anno$ftr=='3UTR']
    scPACds3UTR <- annotateByPAS(pacds = scPACds3UTR, bsgenome,
                                 grams = v,
                                 priority = priority,
                                 from = -50, to = -1,
                                 label = "com", chrCheck = TRUE)
    
    pas=as.data.frame(cbind(region=scPACds3UTR@anno$ftr, PAS=scPACds3UTR@anno$com_gram))
    
    pas$PAS[is.na(pas$PAS)]='NO PAS'
    #pas$PAS[!pas$PAS %in% c("AATAAA","ATTAAA","AAGAAA","NOPAS")]='other PAS'
    pas$PAS[!pas$PAS %in% c("AATAAA","NO PAS")]='1nt variants'
    
    message(paste0("PAS.number: ", length(pas$PAS[!pas$PAS=="NO PAS"])))
    
    print(paste0("PAS.number: ", length(pas$PAS[!pas$PAS=="NO PAS"])))
    
    sink()
    cat(readLines("PACds/readPACs.log.txt"), sep="\n")
    
    #绘图
    n=pas %>% dplyr::group_by(region, PAS)  %>% dplyr::summarise(nPAC=n())
    n2=pas %>% dplyr::group_by(region)  %>% dplyr::summarise(nTot=n())
    
    n$PAC=n$nPAC/n2$nTot
    
    n$PAS=factor(n$PAS, levels=rev(c("NO PAS","1nt variants","AATAAA")))
    
    p=ggplot(data=n, aes(x=PAS, y=PAC, fill=PAS)) +
      geom_bar(stat="identity",width = 0.7) +
      #scale_fill_brewer(palette="Set3" )+      
      scale_fill_manual(values= c("#299D8F","#E9C46A","#D87659"))+ 
      ylab("PAS Fraction") + theme_classic()+
      geom_text(aes(label=round(PAC,2)), position = position_dodge2(width = 0.9, preserve = 'single'), 
                vjust = -0.2, hjust = 0.5)  
    topptx(p, filename = paste0("PACds/",tool,"_3UTR.PAS.pptx"), width = 6, height = 4)
    
    rm(pas)
    
    pas=scPACds3UTR@anno$com_gram[!is.na(scPACds3UTR@anno$com_gram)]
    p2=plotSeqLogo(pas)
    topptx(p2, filename = paste0("PACds/",tool,"_3UTR.PAS_logo.pptx"), width = 6, height = 4)
    
    saveRDS(scPACds3UTR,file = "PACds/scPACds3utr.rds")
    message(paste0(toolfile,": ",i,"/",length(GSMlists),GSM)) 
  }
}

