## add annotation to results tables with gene names and locations.
## Combine all results tables into a single .rds object
## extract table of Number of significant up/down regulated genes by different thresholds

## some special considerations for repeat families:
## If you are going to just look at family level alignment you can use star and randomly
## assign a multimapping read to a single locus
## If you want to get per locus information, it is better to use salmon pseudo alignment
## as it assigns multimappers based on EM from other reads.

library(GenomicRanges)
library(rtracklayer)
library(ggplot2)
library(dplyr)
library(BSgenome.Celegans.UCSC.ce11)
library(ggpubr)
library(plotly)
library(ggrepel)
library(rstatix)
library(htmlwidgets)
library(RColorBrewer)
library(ComplexHeatmap)
library(DESeq2)


theme_set(
  theme_classic()+
    theme(panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          axis.title.y=ggtext::element_markdown(size=9),
          axis.title.x=ggtext::element_markdown(size=9),
          title=ggtext::element_markdown(size=9)
    )
)

options(width=10000)

serverPath="/Volumes/external.data/MeisterLab"
#serverPath="Z:/MeisterLab"
workDir=paste0(serverPath,"/FischleLab_KarthikEswara/ribo0seq_telescope")
runName="/results"
prefix=""

setwd(workDir)
dir.create(paste0(workDir,runName,"/rds"), showWarnings = FALSE, recursive = TRUE)
dir.create(paste0(workDir,runName,"/txt"), showWarnings = FALSE, recursive = TRUE)
genomeVer<-"WS295"

contrasts<-read.csv(paste0(workDir,"/contrasts.csv"),sep=",",header=T)
samplesheet<-read.csv(paste0(workDir,"/samplesheet.csv"),sep=",",header=T)

dfam<-readRDS("/Volumes/external.data/MeisterLab/publicData/genomes/dfam35/repeats_ce11_Dfam_3.5_nr.rds")
dfamFam<-data.frame(dfam) %>% group_by(source,Name,Alias) %>% summarise(count=n(),avgLength=mean(width))

#rmsk<-import("/Volumes/external.data/MeisterLab/FischleLab_KarthikEswara/ribo0seq_squire/ce11_rmsk_TE.gtf")

## collect counts
countsTable<-NULL
#i=1
for(i in 1:length(samplesheet$sample)){
  sample<-samplesheet$sample[i]
  if(sample %in% colnames(countsTable)){
    next()
  }
  tmpCnts<-read.delim(paste0(workDir,"/telescope/",sample,"/",sample,"-telescope_report.tsv"),skip=1)
  tmpCnts_sample<-tmpCnts[,c("transcript","final_count")]
  colnames(tmpCnts_sample)<-c("gene_id",sample)
  if(is.null(countsTable)){
    countsTable<-tmpCnts_sample
  } else {
    countsTable<-left_join(countsTable,tmpCnts_sample,by="gene_id")
  }
}

dir.create(paste0(workDir,runName,"/txt"),showWarnings = F)
write.table(countsTable,paste0(workDir,runName,"/txt/","allCounts.tsv"))

# sum counts per family
rpts<-countsTable[!grepl("WBGene",countsTable$gene_id),]
rpts$gene_id<-gsub("_rpt.*$","",rpts$gene_id)
rptFam<-data.frame(rpts) %>% group_by(gene_id) %>%
  summarise(across(everything(),\(x) sum(x,na.rm=T)),count=n()) %>% as.data.frame()
rptFam<-left_join(rptFam,dfamFam,by=join_by("gene_id"=="Name"))
row.names(rptFam)<-rptFam$gene_id
#rptFam[is.na(rptFam)]<-0


# do DESeq2 on repeat families
results<-NULL
#i=2
for(i in 1:nrow(contrasts)){
  contrast<-contrasts$id[i]
  # if(contrast %in% c("lin61_vs_N2","lin61_vs_HPL2GFP__lin61")){
  #   next()
  # }
  print(contrast)
  ctrl<-contrasts$reference[i]
  treat<-contrasts$target[i]
  ctrls<-samplesheet$sample[grepl(paste0("^",ctrl,"$"),samplesheet$group)]
  treats<-unique(samplesheet$sample[grepl(paste0("^",treat,"$"),samplesheet$group)])
  tmpss<-samplesheet[samplesheet$group %in% c(ctrl,treat),]
  tmpss<-tmpss[!duplicated(tmpss$sample),]
  tmpss<-tmpss[match(colnames(rptFam)[colnames(rptFam) %in% tmpss$sample], tmpss$sample),]
  #rownames(tmpss)<-tmpss$sample
  tmpss$replicate<-factor(tmpss$replicate)
  tmpss$group<-factor(tmpss$group)

  dds<-DESeqDataSetFromMatrix(countData=round(rptFam[,colnames(rptFam) %in% tmpss$sample],0),
                              colData=tmpss,
                              design=~replicate+group)
  # Repeat-family matrices are sparse; poscounts handles zeros during size-factor estimation.
  dds <- DESeq(dds, sfType="poscounts")
  resultsNames(dds)
  res <- lfcShrink(dds, contrast=c("group",treat,ctrl),type="ashr")
  res$group<-contrast
  res$gene_id<-rownames(res)
  res$famSize<-rptFam$count.y
  res$avgLength<-rptFam$avgLength
  if(is.null(results)){
    results<-res
  } else {
    results<-rbind(results,res)
  }
}

dir.create(paste0(workDir,runName,"/rds"),showWarnings=F,recursive=T)
saveRDS(results,paste0(workDir,runName,"/rds/allResults.rds"))
results
head(rptFam)
