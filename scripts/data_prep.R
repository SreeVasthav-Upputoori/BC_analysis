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
#Check duplicates
#Expression sample identifiers
sum(duplicated(colnames(expression_data)))
#CNA sample identifiers
sum(duplicated(colnames(cna_data)))
#Clinical patient identifiers
sum(duplicated(clinical_data$PATIENT_ID))
#Missing value inspection
#Missing values in expression data
sum(is.na(expression_data))
#Missing values in CNA data
sum(is.na(cna_data))
#Missing values in clinical data
sum(is.na(clinical_data))
#Missing values in ERBB2
sum(is.na(erbb2_cna))
#Missing survival status
sum(is.na(clinical_data$OS_STATUS))
#Missing survival duration
sum(is.na(clinical_data$OS_MONTHS))

#Duplicate gene symbols in expression data
sum(duplicated(expression_data$Hugo_Symbol))
#Duplicate Entrez IDs in expression data
sum(duplicated(expression_data$Entrez_Gene_Id))
#identify the duplicated genes
expression_data[duplicated(Entrez_Gene_Id),.(Hugo_Symbol, Entrez_Gene_Id)]   

#retrieve all duplicate gene entries
expression_data[duplicated(Entrez_Gene_Id),.(Hugo_Symbol, Entrez_Gene_Id)]
# Identify all rows associated with duplicated Entrez IDs
duplicate_genes <- expression_data[Entrez_Gene_Id %in% Entrez_Gene_Id[duplicated(Entrez_Gene_Id)],.(Hugo_Symbol, Entrez_Gene_Id)]
# Display all duplicated gene entries
duplicate_genes

# Inspect expression measurements for duplicated FGF13 entries
expression_data[Entrez_Gene_Id == 2258, 1:8]

# Store distinct duplicated Entrez IDs
ambiguous_gene_ids <- unique(duplicate_genes$Entrez_Gene_Id)
# Check the number of affected gene IDs
length(ambiguous_gene_ids)
# Exclude ambiguous gene entries
expression_clean <- expression_data[!(Entrez_Gene_Id %in% ambiguous_gene_ids),]

# Check dimensions after filtering
dim(expression_clean)
# Verify that no duplicate Entrez IDs remain
sum(duplicated(expression_clean$Entrez_Gene_Id))

#Match samples between expression and CNA
# Sample IDs = all column names except the 2 gene ID columns
expression_samples <- colnames(expression_clean)[-c(1, 2)]
cna_samples        <- colnames(cna_data)[-c(1, 2)]
#Samples present in BOTH files
shared_samples <- intersect(expression_samples, cna_samples)
length(shared_samples)
#Expression samples with no CNA data
setdiff(expression_samples, cna_samples)
#Sample type code (characters 14-15 of the ID): 01 = primary tumour
table(substr(shared_samples, 14, 15))
#Patient ID = first 12 characters; check for patients with 2+ samples
patient_ids <- substr(shared_samples, 1, 12)
sum(duplicated(patient_ids))
