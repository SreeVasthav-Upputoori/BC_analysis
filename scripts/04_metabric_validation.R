# 04 - METABRIC validation

library(survival)
library(survminer)
#Load objects from 02 and 03
deg     <- readRDS("results/deg.rds")
sig_1se <- readRDS("results/sig_1se.rds")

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
       subtitle = sprintf("Spearman rho = %.2f; %d/%d genes in the same direction",
                          cor(val_tab$tcga_log2FC, val_tab$mb_log2FC, method = "spearman"),
                          sum(val_tab$same_direction), nrow(val_tab))) +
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
