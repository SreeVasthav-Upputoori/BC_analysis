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

sig <- subset(as.data.frame(res), padj < 0.05 & abs(log2FoldChange) >= 1)
sig <- sig[order(sig$padj), ]
nrow(sig)
table(ifelse(sig$log2FoldChange > 0, "Up", "Down"))
head(sig, 20)
write.csv(sig, "results/DEGs_filtered.csv")

# adjust the path if yours differs
deg <- read.csv("results/DEGs_filtered.csv", row.names = 1)
deg$entrez    <- rownames(deg)
deg$symbol    <- gene_info$symbol[match(deg$entrez, gene_info$entrez)]
deg$direction <- ifelse(deg$log2FoldChange > 0, "Up", "Down")

table(deg$direction)
# Top 10 by absolute fold change (assignment definition)
top10 <- deg[order(abs(deg$log2FoldChange), decreasing = TRUE), ][1:10, ]
top10[, c("entrez", "symbol", "baseMean", "log2FoldChange", "padj")]
# Same, restricted to reasonably expressed genes (baseMean >= 10)
top10_expressed <- deg[deg$baseMean >= 10, ]
top10_expressed <- top10_expressed[order(abs(top10_expressed$log2FoldChange), decreasing = TRUE), ][1:10, ]
top10_expressed[, c("entrez", "symbol", "baseMean", "log2FoldChange", "padj")]

BiocManager::install("org.Hs.eg.db", update = FALSE, ask = FALSE)
BiocManager::install("clusterProfiler", update = FALSE, ask = FALSE)
BiocManager::install("KEGGREST", update = FALSE, ask = FALSE)
library(org.Hs.eg.db)
library(KEGGREST)
BiocManager::install("clusterProfiler", update = FALSE, ask = FALSE)
library(clusterProfiler)
BiocManager::install("GO.db", update = FALSE, ask = FALSE)
library(GO.db)
library(clusterProfiler)

#GO biological process enrichment
library(org.Hs.eg.db)
deg_ids  <- deg$entrez                 # the 485 DEGs (Entrez IDs)
universe <- rownames(counts_filtered)  # all genes tested in DESeq2
ego <- enrichGO(gene          = deg_ids,
                universe      = universe,
                OrgDb         = org.Hs.eg.db,
                keyType       = "ENTREZID",
                ont           = "BP",
                pAdjustMethod = "BH",
                pvalueCutoff  = 0.05,
                qvalueCutoff  = 0.05,
                readable      = TRUE)
nrow(as.data.frame(ego))
head(as.data.frame(ego)[, c("Description", "GeneRatio", "p.adjust", "Count")], 10)

#enrich up-regulated and down-regulated genes separately
up_ids   <- deg$entrez[deg$direction == "Up"]
down_ids <- deg$entrez[deg$direction == "Down"]
ego_up <- enrichGO(gene = up_ids, universe = universe, OrgDb = org.Hs.eg.db,
                   keyType = "ENTREZID", ont = "BP", pAdjustMethod = "BH",
                   pvalueCutoff = 0.05, qvalueCutoff = 0.05, readable = TRUE)
ego_down <- enrichGO(gene = down_ids, universe = universe, OrgDb = org.Hs.eg.db,
                     keyType = "ENTREZID", ont = "BP", pAdjustMethod = "BH",
                     pvalueCutoff = 0.05, qvalueCutoff = 0.05, readable = TRUE)
nrow(as.data.frame(ego))
nrow(as.data.frame(ego_up))
nrow(as.data.frame(ego_down))
head(as.data.frame(ego_up)[, c("Description", "GeneRatio", "p.adjust", "Count")], 10)
head(as.data.frame(ego_down)[, c("Description", "GeneRatio", "p.adjust", "Count")], 10)

#KEGG pathway enrichment
ekegg <- enrichKEGG(gene          = deg_ids,
                    universe      = universe,
                    organism      = "hsa",
                    pAdjustMethod = "BH",
                    pvalueCutoff  = 0.05)
ekegg <- setReadable(ekegg, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
nrow(as.data.frame(ekegg))
head(as.data.frame(ekegg)[, c("Description", "GeneRatio", "p.adjust", "Count")], 10)

#Save enrichment tables and plots
library(ggplot2)
dir.create("figures", showWarnings = FALSE)
dir.create("results", showWarnings = FALSE)
write.csv(as.data.frame(ego),      "results/GO_BP_all_DEGs.csv",  row.names = FALSE)
write.csv(as.data.frame(ego_up),   "results/GO_BP_up_DEGs.csv",   row.names = FALSE)
write.csv(as.data.frame(ego_down), "results/GO_BP_down_DEGs.csv", row.names = FALSE)
write.csv(as.data.frame(ekegg),    "results/KEGG_all_DEGs.csv",   row.names = FALSE)

p_go <- dotplot(ego, showCategory = 15, title = "GO biological process (all DEGs)")
p_go
ggsave("figures/GO_BP_dotplot.png", p_go, width = 8, height = 6, dpi = 300)

p_kegg <- dotplot(ekegg, showCategory = 6, title = "KEGG pathways (all DEGs)")
p_kegg
ggsave("figures/KEGG_dotplot.png", p_kegg, width = 8, height = 4, dpi = 300)

p_go <- dotplot(ego, showCategory = 12, label_format = 35,
                title = "GO biological process (all DEGs)")
p_go
ggsave("figures/GO_BP_dotplot.png", p_go, width = 9, height = 8, dpi = 300)

#variance-stabilising transformation
library(DESeq2)

vsd <- vst(dds, blind = TRUE)
vst_matrix <- assay(vsd)

saveRDS(vsd, "results/vsd.rds")

dim(vst_matrix)
range(vst_matrix)
vst_matrix[1:3, 1:3]

#PCA
library(ggplot2)
# prcomp expects samples as rows, so transpose with t()
pca <- prcomp(t(vst_matrix))

var_explained <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 1)
var_explained[1:5]

pca_df <- data.frame(PC1   = pca$x[, 1],
                     PC2   = pca$x[, 2],
                     group = metadata$group)

p_pca <- ggplot(pca_df, aes(x = PC1, y = PC2, colour = group)) +
  geom_point(alpha = 0.6) +
  labs(x = paste0("PC1 (", var_explained[1], "%)"),
       y = paste0("PC2 (", var_explained[2], "%)"),
       colour = "ERBB2 status") +
  theme_bw()

p_pca
ggsave("figures/pca_plot.png", p_pca, width = 7, height = 5, dpi = 300)

#Heatmap
library(pheatmap)

# Top 50 DEGs by adjusted p-value
top_genes <- deg[order(deg$padj), ][1:50, ]

heat_matrix <- vst_matrix[top_genes$entrez, ]
gene_labels <- ifelse(is.na(top_genes$symbol) | top_genes$symbol == "",
                      top_genes$entrez, top_genes$symbol)
rownames(heat_matrix) <- make.unique(gene_labels)
# Column annotation: ERBB2 group and PAM50 subtype from the clinical file
subtype <- clinical_data$SUBTYPE[match(metadata$patient_id, clinical_data$PATIENT_ID)]
annotation_col <- data.frame(ERBB2   = metadata$group,
                             Subtype = subtype,
                             row.names = metadata$sample_id)

# Clip the colour scale to z-scores between -3 and +3, blue-white-red
heat_breaks <- seq(-3, 3, length.out = 101)
heat_colors <- colorRampPalette(c("navy", "white", "firebrick3"))(100)

# Label missing subtype explicitly
subtype[is.na(subtype) | subtype == ""] <- "Unknown"
annotation_col <- data.frame(ERBB2   = metadata$group,
                             Subtype = subtype,
                             row.names = metadata$sample_id)
p_heat <- pheatmap(heat_matrix,
                   scale             = "row",
                   color             = heat_colors,
                   breaks            = heat_breaks,
                   show_colnames     = FALSE,
                   annotation_col    = annotation_col,
                   clustering_method = "ward.D2",
                   fontsize_row      = 7,
                   main              = "Top 50 DEGs (VST, row z-score)")

png("figures/heatmap_top50.png", width = 3000, height = 2400, res = 300)
grid::grid.newpage()
grid::grid.draw(p_heat$gtable)
dev.off()

#build the survival table
# Pull survival info for each sample via its patient ID
idx <- match(metadata$patient_id, clinical_data$PATIENT_ID)

surv_data <- data.frame(
  sample_id  = metadata$sample_id,
  patient_id = metadata$patient_id,
  time       = as.numeric(clinical_data$OS_MONTHS[idx]),
  status     = clinical_data$OS_STATUS[idx]
)

# "1:DECEASED" -> 1 (event), "0:LIVING" -> 0 (censored)
surv_data$event <- ifelse(substr(surv_data$status, 1, 1) == "1", 1, 0)

# Checks
nrow(surv_data)
table(surv_data$event)
summary(surv_data$time)
sum(is.na(surv_data$time))
sum(surv_data$time <= 0, na.rm = TRUE)

# Inspect the 13 first
surv_data[surv_data$time <= 0, c("patient_id", "time", "event")]
# Keep only positive follow-up times
surv_ok <- surv_data[surv_data$time > 0, ]
nrow(surv_ok)
table(surv_ok$event)

library(glmnet)
library(survival)
# DEGs present in the VST matrix (should be all 485)
deg_ids <- deg$entrez[deg$entrez %in% rownames(vst_matrix)]
length(deg_ids)
# Predictors: patients x genes (columns named by Entrez ID, mapped to symbols later)
x <- t(vst_matrix[deg_ids, surv_ok$sample_id])
# Response: survival time + event status
y <- Surv(surv_ok$time, surv_ok$event)
# Checks
dim(x)
any(is.na(x))
identical(rownames(x), surv_ok$sample_id)
head(y)

set.seed(123)   # makes the CV folds reproducible
cvfit <- cv.glmnet(x, y,
                   family       = "cox",
                   alpha        = 1,        # 1 = LASSO
                   nfolds       = 10,
                   type.measure = "C")      # concordance index

# Cross-validation curve
png("figures/lasso_cv_curve.png", width = 2000, height = 1500, res = 300)
plot(cvfit)
dev.off()
plot(cvfit)
# Two standard lambda choices
cvfit$lambda.min
cvfit$lambda.1se
# Number of genes selected at each
sum(as.matrix(coef(cvfit, s = "lambda.min")) != 0)
sum(as.matrix(coef(cvfit, s = "lambda.1se")) != 0)
# Best cross-validated C-index
max(cvfit$cvm)

#list the selected genes
get_sig <- function(s) {
  cf <- as.matrix(coef(cvfit, s = s))
  cf <- cf[cf[, 1] != 0, , drop = FALSE]
  data.frame(entrez = rownames(cf),
             symbol = gene_info$symbol[match(rownames(cf), gene_info$entrez)],
             coef   = cf[, 1],
             HR     = exp(cf[, 1]),
             row.names = NULL)
}

sig_1se <- get_sig("lambda.1se")
sig_min <- get_sig("lambda.min")

sig_1se[order(-abs(sig_1se$coef)), ]
head(sig_min[order(-abs(sig_min$coef)), ], 15)
# C-index at lambda.1se
cvfit$cvm[cvfit$lambda == cvfit$lambda.1se]

write.csv(sig_1se, "results/lasso_genes_1se.csv", row.names = FALSE)
write.csv(sig_min, "results/lasso_genes_min.csv", row.names = FALSE)
saveRDS(cvfit, "results/cvfit.rds")

#risk score, Kaplan-Meier curve and C-index
# install.packages("survminer")   # only if not already installed
library(survminer)
# Risk score = linear predictor from the 5-gene model
surv_ok$risk <- as.numeric(predict(cvfit, newx = x, s = "lambda.1se", type = "link"))
surv_ok$risk_group <- factor(ifelse(surv_ok$risk > median(surv_ok$risk), "High", "Low"),
                             levels = c("Low", "High"))

table(surv_ok$risk_group)
# Log-rank test and hazard ratio
survdiff(Surv(time, event) ~ risk_group, data = surv_ok)
summary(coxph(Surv(time, event) ~ risk_group, data = surv_ok))
# Apparent (training) C-index
concordance(Surv(time, event) ~ risk, data = surv_ok, reverse = TRUE)$concordance
# Kaplan-Meier plot
fit <- survfit(Surv(time, event) ~ risk_group, data = surv_ok)
p_km <- ggsurvplot(fit, data = surv_ok, pval = TRUE, risk.table = TRUE,
                   xlab = "Time (months)", ylab = "Overall survival probability",
                   legend.title = "Risk group", legend.labs = c("Low", "High"))
p_km
png("figures/km_lasso_1se.png", width = 2400, height = 2000, res = 300)
print(p_km)
dev.off()

getwd()
list.files(pattern = "metabric", recursive = TRUE, ignore.case = TRUE, include.dirs = TRUE)
unzip("data/METABRIC/brca_metabric.zip", exdir = "data/METABRIC_cbio")
list.files("data/METABRIC_cbio", recursive = TRUE)

library(data.table)
mb_path <- "data/METABRIC_cbio/brca_metabric"
mb_expr <- fread(file.path(mb_path, "data_mrna_illumina_microarray.txt"))
mb_cna  <- fread(file.path(mb_path, "data_cna.txt"))
mb_pat  <- fread(file.path(mb_path, "data_clinical_patient.txt"), skip = 4)
mb_samp <- fread(file.path(mb_path, "data_clinical_sample.txt"),  skip = 4)
# Sizes
dim(mb_expr); dim(mb_cna); dim(mb_pat); dim(mb_samp)
# Column names
colnames(mb_expr)[1:5]
colnames(mb_cna)[1:5]
colnames(mb_pat)
colnames(mb_samp)
# Value range of expression (first 200 genes) and duplicated gene symbols
range(as.matrix(mb_expr[1:200, -c(1, 2)]), na.rm = TRUE)
sum(duplicated(mb_expr$Hugo_Symbol))
# ERBB2 copy-number categories
table(unlist(mb_cna[Hugo_Symbol == "ERBB2", -c(1, 2)]), useNA = "ifany")

#match samples and define the ERBB2 groups
# Samples in each file
mb_expr_samples <- colnames(mb_expr)[-c(1, 2)]
mb_cna_samples  <- colnames(mb_cna)[-c(1, 2)]
mb_shared <- intersect(mb_expr_samples, mb_cna_samples)
length(mb_expr_samples); length(mb_cna_samples); length(mb_shared)
# ERBB2 CNA per shared sample, then the group (same rule as TCGA: CNA > 0)
mb_erbb2 <- unlist(mb_cna[Hugo_Symbol == "ERBB2", mb_shared, with = FALSE])
mb_meta <- data.frame(sample_id = mb_shared,
                      erbb2_cna = unname(mb_erbb2),
                      group = factor(ifelse(mb_erbb2 > 0, "Amplified", "Non_amplified"),
                                     levels = c("Non_amplified", "Amplified")))
table(mb_meta$erbb2_cna, useNA = "ifany")
table(mb_meta$group)
# Do the sample IDs match the clinical files?
all(mb_meta$sample_id %in% mb_pat$PATIENT_ID)
all(mb_meta$sample_id %in% mb_samp$SAMPLE_ID)
sum(duplicated(mb_meta$sample_id))
# Gene ID quality in the expression file
sum(duplicated(mb_expr$Entrez_Gene_Id))
sum(is.na(mb_expr$Entrez_Gene_Id))
sum(is.na(as.matrix(mb_expr[, -c(1, 2)])))

#build the METABRIC expression matrix
# Average duplicated Entrez IDs (multiple probes for one gene), ignoring the few NAs
mb_avg <- mb_expr[, c(list(Hugo_Symbol = Hugo_Symbol[1]),
                      lapply(.SD, mean, na.rm = TRUE)),
                  by = Entrez_Gene_Id,
                  .SDcols = mb_meta$sample_id]
# Matrix: genes x samples, in the same sample order as mb_meta
mb_matrix <- as.matrix(mb_avg[, mb_meta$sample_id, with = FALSE])
rownames(mb_matrix) <- as.character(mb_avg$Entrez_Gene_Id)
rownames(mb_meta) <- mb_meta$sample_id
dim(mb_matrix)
sum(is.na(mb_matrix))
identical(colnames(mb_matrix), mb_meta$sample_id)
# How many of our TCGA genes exist in METABRIC?
sum(deg$entrez %in% rownames(mb_matrix))        # out of 485 DEGs
sig_1se$symbol[sig_1se$entrez %in% rownames(mb_matrix)]   # LASSO genes found
"2064" %in% rownames(mb_matrix)                 # ERBB2

#Validation-1: differential expression in METABRIC
val_genes <- deg$entrez[deg$entrez %in% rownames(mb_matrix)]
grp <- mb_meta$group
# Welch t-test per gene: difference in mean log2 expression (Amplified - Non_amplified)
res_mb <- t(sapply(val_genes, function(g) {
  v  <- mb_matrix[g, ]
  tt <- t.test(v[grp == "Amplified"], v[grp == "Non_amplified"])
  c(mb_log2FC = unname(tt$estimate[1] - tt$estimate[2]), mb_p = tt$p.value)
}))
res_mb <- as.data.frame(res_mb)
res_mb$entrez <- val_genes
res_mb$mb_padj <- p.adjust(res_mb$mb_p, method = "BH")
# Combine with TCGA results
val_tab <- merge(res_mb, deg[, c("entrez", "symbol", "log2FoldChange", "padj")], by = "entrez")
names(val_tab)[names(val_tab) == "log2FoldChange"] <- "tcga_log2FC"
names(val_tab)[names(val_tab) == "padj"] <- "tcga_padj"
val_tab$same_direction <- sign(val_tab$mb_log2FC) == sign(val_tab$tcga_log2FC)
# Summary numbers
nrow(val_tab)
sum(val_tab$same_direction)
mean(val_tab$same_direction)
binom.test(sum(val_tab$same_direction), nrow(val_tab), p = 0.5)$p.value
cor(val_tab$tcga_log2FC, val_tab$mb_log2FC, method = "spearman")
sum(val_tab$same_direction & val_tab$mb_padj < 0.05)
val_tab[val_tab$symbol == "ERBB2", ]
write.csv(val_tab, "results/validation_DEGs_METABRIC.csv", row.names = FALSE)

library(ggplot2)
val_tab$status <- ifelse(!val_tab$same_direction, "Opposite direction",
                         ifelse(val_tab$mb_padj < 0.05, "Replicated (same direction, FDR < 0.05)",
                                "Same direction, not significant"))
val_tab$status <- factor(val_tab$status,
                         levels = c("Replicated (same direction, FDR < 0.05)",
                                    "Same direction, not significant",
                                    "Opposite direction"))

label_genes <- c("ERBB2", "GRB7", "STARD3", "PNMT")
p_val <- ggplot(val_tab, aes(x = tcga_log2FC, y = mb_log2FC, colour = status)) +
  geom_hline(yintercept = 0, colour = "grey70") +
  geom_vline(xintercept = 0, colour = "grey70") +
  geom_point(alpha = 0.7, size = 1.8) +
  geom_text(data = subset(val_tab, symbol %in% label_genes),
            aes(label = symbol), vjust = -0.8, size = 3.2, show.legend = FALSE) +
  scale_colour_manual(values = c("#D55E00", "#56B4E9", "grey50")) +
  labs(x = "TCGA log2 fold-change (Amplified vs Non-amplified)",
       y = "METABRIC log2 fold-change (Amplified vs Non-amplified)",
       colour = NULL,
       title = "Replication of TCGA DEGs in METABRIC",
       subtitle = "Spearman rho = 0.61; 394/458 genes in the same direction") +
  theme_classic(base_size = 12) +
  theme(legend.position = "bottom", legend.direction = "vertical")

p_val
ggsave("figures/validation_DEG_scatter.png", p_val, width = 7, height = 7, dpi = 300)


#validation-2: the LASSO survival signature in METABRIC
# Survival data for METABRIC samples (sample ID = patient ID here)
i <- match(mb_meta$sample_id, mb_pat$PATIENT_ID)
mb_surv <- data.frame(sample_id = mb_meta$sample_id,
                      time   = as.numeric(mb_pat$OS_MONTHS[i]),
                      status = mb_pat$OS_STATUS[i])
mb_surv$event <- ifelse(substr(mb_surv$status, 1, 1) == "1", 1,
                        ifelse(substr(mb_surv$status, 1, 1) == "0", 0, NA))

# Checks before filtering
nrow(mb_surv); sum(is.na(mb_surv$time)); sum(mb_surv$time <= 0, na.rm = TRUE); sum(is.na(mb_surv$event))

mb_surv <- mb_surv[!is.na(mb_surv$time) & mb_surv$time > 0 & !is.na(mb_surv$event), ]
nrow(mb_surv)
table(mb_surv$event)

# Risk score = sum(TCGA coefficient x METABRIC expression) over the 5 genes
all(sig_1se$entrez %in% rownames(mb_matrix))
mb_surv$risk <- as.numeric(t(mb_matrix[sig_1se$entrez, mb_surv$sample_id]) %*% sig_1se$coef)
mb_surv$risk_group <- factor(ifelse(mb_surv$risk > median(mb_surv$risk), "High", "Low"),
                             levels = c("Low", "High"))
table(mb_surv$risk_group)

# Tests
survdiff(Surv(time, event) ~ risk_group, data = mb_surv)
summary(coxph(Surv(time, event) ~ risk_group, data = mb_surv))
concordance(Surv(time, event) ~ risk, data = mb_surv, reverse = TRUE)

# Kaplan-Meier plot
fit_mb <- survfit(Surv(time, event) ~ risk_group, data = mb_surv)
p_km_mb <- ggsurvplot(fit_mb, data = mb_surv, pval = TRUE, risk.table = TRUE,
                      xlab = "Time (months)", ylab = "Overall survival probability",
                      legend.title = "Risk group", legend.labs = c("Low", "High"),
                      title = "METABRIC validation of the TCGA LASSO signature")
p_km_mb
png("figures/km_metabric_validation.png", width = 2400, height = 2000, res = 300)
print(p_km_mb)
dev.off()


survdiff(Surv(time, event) ~ risk_group, data = mb_surv)
summary(coxph(Surv(time, event) ~ risk_group, data = mb_surv))
concordance(Surv(time, event) ~ risk, data = mb_surv, reverse = TRUE)

write.csv(top10,           "results/top10_DEGs.csv",           row.names = FALSE)
write.csv(top10_expressed, "results/top10_DEGs_expressed.csv", row.names = FALSE)

writeLines(capture.output(sessionInfo()), "results/sessionInfo.txt")

# METABRIC survival summary table for the report
mb_cox <- summary(coxph(Surv(time, event) ~ risk_group, data = mb_surv))
write.csv(data.frame(HR = mb_cox$conf.int[1, "exp(coef)"],
                     lower95 = mb_cox$conf.int[1, "lower .95"],
                     upper95 = mb_cox$conf.int[1, "upper .95"],
                     p = mb_cox$coefficients[1, "Pr(>|z|)"],
                     n = mb_cox$n, events = mb_cox$nevent),
          "results/metabric_cox_summary.csv", row.names = FALSE)

list.files("results"); list.files("figures")
