# ERBB2-amplified vs non-amplified breast cancer (ANAT40040 Assignment 2)

TCGA BRCA (PanCancer Atlas) discovery, METABRIC validation.

## Run order

Open `Breast Cancer Project.Rproj`, then run in order (each works from a fresh R session):

```r
source("scripts/01_data_preparation.R")
source("scripts/02_deseq2_enrichment.R")      # DESeq2 takes several minutes; KEGG needs internet
source("scripts/03_visualisation_survival.R")
source("scripts/04_metabric_validation.R")
```

Packages: data.table, ggplot2, pheatmap, glmnet, survival, survminer, R.utils (CRAN);
DESeq2, clusterProfiler, org.Hs.eg.db, KEGGREST, GO.db (Bioconductor).

| Script | Steps | Outputs |
|---|---|---|
| `01_data_preparation.R` | Import TCGA expression, CNA, clinical; QC; remove duplicated Entrez IDs; match samples; ERBB2 groups | `results/expr_matrix.rds`, `metadata.rds`, `gene_info.rds`, `clinical_data.rds` |
| `02_deseq2_enrichment.R` | Filtering, DESeq2, DEGs, top 10 DEGs, GO BP + KEGG enrichment | `results/dds.rds`, `res.rds`, `deg.rds`, `DEGs_filtered.csv`, `top10_DEGs*.csv`, `GO_BP_*.csv`, `KEGG_all_DEGs.csv`; `figures/GO_BP_dotplot.png`, `KEGG_dotplot.png` |
| `03_visualisation_survival.R` | VST, PCA, heatmap, LASSO Cox, risk score, Kaplan-Meier | `results/vsd.rds`, `cvfit.rds`, `sig_1se.rds`, `lasso_genes_*.csv`; `figures/pca_plot.png`, `heatmap_top50.png`, `lasso_cv_curve.png`, `km_lasso_1se.png` |
| `04_metabric_validation.R` | METABRIC DEG validation (Welch t-test) and survival signature validation | `results/validation_DEGs_METABRIC.csv`, `metabric_cox_summary.csv`, `sessionInfo.txt`; `figures/validation_DEG_scatter.png`, `km_metabric_validation.png` |
