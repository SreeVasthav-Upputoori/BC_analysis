R.version.string

#Verify working directory
getwd()

#check the lists and files
list.files()

#Install required packages
install.packages(c("data.table","tidyverse","pheatmap","survival","survminer", "glmnet","BiocManager"))

#Check Bioconductor version
BiocManager::version()
#Install Bioconductor packages
BiocManager::install(c("DESeq2","clusterProfiler","org.Hs.eg.db"), update = FALSE, ask = FALSE)
