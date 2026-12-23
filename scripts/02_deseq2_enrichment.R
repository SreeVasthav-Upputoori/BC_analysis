# 02 - DESeq2 and enrichment

#Load objects from 01_data_preparation.R
expr_matrix <- readRDS("results/expr_matrix.rds")
metadata    <- readRDS("results/metadata.rds")
gene_info   <- readRDS("results/gene_info.rds")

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
write.csv(top10,           "results/top10_DEGs.csv",           row.names = FALSE)
write.csv(top10_expressed, "results/top10_DEGs_expressed.csv", row.names = FALSE)

library(org.Hs.eg.db)
library(KEGGREST)
library(clusterProfiler)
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

#Save objects for the next scripts
saveRDS(metadata, "results/metadata.rds")
saveRDS(deg,      "results/deg.rds")
