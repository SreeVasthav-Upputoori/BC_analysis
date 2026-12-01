getwd()

list.files()
#Explore the data folder
list.files("data")
#Explore the TCGA dataset
list.files("data/TCGA")
list.files("data/TCGA/brca_tcga_pan_can_atlas_2018")

#storing the dataset path
tcga_path <- "data/TCGA/brca_tcga_pan_can_atlas_2018"
list.files(tcga_path)

#Inspect expression metadata
readLines(file.path(tcga_path, "meta_mrna_seq_v2_rsem.txt"))

#Import Gene expression
library(data.table)
expression_data <- fread(file.path(tcga_path,"data_mrna_seq_v2_rsem.txt"))
dim(expression_data)

#Inspect Column names
colnames(expression_data)[1:10]
#Inspect the Values
expression_data[1:5,1:6]
