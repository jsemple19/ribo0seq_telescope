library(dplyr)


workDir="/Volumes/external.data/MeisterLab/FischleLab_KarthikEswara/ribo0seq_telescope"
setwd(workDir)
bl<-read.csv(paste0(workDir,"/bamlist.txt"),header=F)
sampleName<-sapply(strsplit(basename(bl$V1),"\\."),"[[",1)
df<-data.frame(sampleName=sampleName,
               bamFile=bl$V1,
              replicate=sub(".*_(Rep[0-9]+)", "\\1", sampleName),
              sampleGroup=sub("(.*)_Rep[0-9]+", "\\1", sampleName))
df

write.csv(df, file=paste0(workDir,"/bamlist.csv"),row.names=F,quote=F)


gtf<-import("/Volumes/external.data/MeisterLab/publicData/genomes/dfam35/WS295_canonicalgenes_Dfam3.5nr_repeats.gtf")

gtf[gtf$source=="Dfam_3.5"]

# contrasts<-read.csv(paste0(workDir,"/contrasts.csv"))
# contrasts$treatmentBams<-NA
# contrasts$controlBams<-NA
# i=1
# for(i in 1:nrow(contrasts)){
#   contrastName<-contrasts[i,"id"]
#   print(contrastName)
#   contrasts$treatmentBams[i]<-paste(df$bamFile[df$sampleGroup==contrasts[i,"target"]],collapse=" ")
#   contrasts$controlBams[i]<-paste(df$bamFile[df$sampleGroup==contrasts[i,"reference"]],collapse=" ")
# }
#
# write.csv(contrasts[,c("id","treatmentBams","controlBams")],
#             file=paste0(workDir,"/bamlist.csv"),row.names=F,quote=F)
