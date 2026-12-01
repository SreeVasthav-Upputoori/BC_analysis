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

#Import CNA dataset
cna_data <- fread(file.path(tcga_path, "data_cna.txt"))
#Check shape
dim(cna_data)
#Dataset preview
cna_data[1:5,1:6]

#Find ERBB2 gene
cna_data[Hugo_Symbol == 'ERBB2', 1:6]
#Extract ERBB2 values across the dataset
erbb2_cna <- cna_data[Hugo_Symbol == "ERBB2",]
dim(erbb2_cna)

#Inspect Clinical patient data
readLines(file.path(tcga_path, "data_clinical_patient.txt"),n = 6)
#Import Clinical patient data
clinical_data <- fread(file.path(tcga_path, "data_clinical_patient.txt"), skip=4)
#Shape and Dataset preview
dim(clinical_data)
clinical_data[1:5,1:6]
#Inspect survival info
clinical_data[1:5,.(PATIENT_ID, OS_STATUS, OS_MONTHS)]
table(clinical_data$OS_STATUS, useNA = "ifany")

#Data quality assessment
dim(expression_data)
dim(cna_data)
dim(clinical_data)
