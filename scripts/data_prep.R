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

#ERBB2 CNA values for the 1068 shared samples only
erbb2_values <- unlist(erbb2_cna[, shared_samples, with = FALSE])
#Build the sample metadata table
metadata <- data.frame(
  sample_id  = shared_samples,
  patient_id = patient_ids,
  erbb2_cna  = unname(erbb2_values),
  group      = ifelse(erbb2_values > 0, "Amplified", "Non_amplified")
)
table(metadata$erbb2_cna)
table(metadata$group)

#Keep gene ID columns + shared samples, in the metadata's order
expression_shared <- expression_clean[, c("Hugo_Symbol", "Entrez_Gene_Id", metadata$sample_id), with = FALSE]
dim(expression_shared)
#Must be TRUE: sample order matches metadata exactly
identical(colnames(expression_shared)[-c(1, 2)], metadata$sample_id)


#Numeric matrix of expression values only
expr_matrix <- as.matrix(expression_shared[, metadata$sample_id, with = FALSE])
#Use Entrez ID as row names (unique; many Hugo symbols are blank)
rownames(expr_matrix) <- as.character(expression_shared$Entrez_Gene_Id)
# Keep a gene lookup table for later (symbols for tables and plots)
gene_info <- data.frame(
  entrez = as.character(expression_shared$Entrez_Gene_Id),
  symbol = expression_shared$Hugo_Symbol)
dim(expr_matrix)
range(expr_matrix)                       # any negatives?
mean(expr_matrix == round(expr_matrix))  # fraction of whole-number values
summary(colSums(expr_matrix))            # total expression per sample

#filter, build the DESeq2 object, run it
library(DESeq2)
#Round to integers (documented approximation)
counts_matrix <- round(expr_matrix)
mode(counts_matrix) <- "integer"
#Metadata: row names must match the matrix columns; set the reference group
rownames(metadata) <- metadata$sample_id
metadata$group <- factor(metadata$group, levels = c("Non_amplified", "Amplified"))
#Keep genes with >= 10 in at least 30 samples
keep <- rowSums(counts_matrix >= 10) >= 30
sum(keep)
counts_filtered <- counts_matrix[keep, ]
#Build the DESeq2 object: design ~ group tests Amplified vs Non_amplified
dds <- DESeqDataSetFromMatrix(countData = counts_filtered,
                              colData   = metadata,
                              design    = ~ group)

#Fit the model (can take several minutes with 1,068 samples)
dds <- DESeq(dds)
#Extract results: log2 fold change = Amplified relative to Non_amplified
res <- results(dds, contrast = c("group", "Amplified", "Non_amplified"))
summary(res)

dir.create("results", showWarnings = FALSE)
saveRDS(dds, "results/dds.rds")
saveRDS(res, "results/res.rds")





