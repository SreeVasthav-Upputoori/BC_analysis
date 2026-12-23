# 03 - Visualisation and LASSO Cox survival

#Load objects from 01 and 02
dds           <- readRDS("results/dds.rds")
metadata      <- readRDS("results/metadata.rds")
gene_info     <- readRDS("results/gene_info.rds")
clinical_data <- readRDS("results/clinical_data.rds")
deg           <- readRDS("results/deg.rds")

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

#Save the LASSO signature for METABRIC validation
saveRDS(sig_1se, "results/sig_1se.rds")
