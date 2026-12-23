# Gene Expression Analysis and Interpretation: ERBB2-amplified vs non-amplified breast cancer

ANAT40040 Assignment 2, University College Dublin.

This repository contains the R code used to compare gene expression between ERBB2-amplified and non-amplified breast tumours in the TCGA-BRCA cohort (discovery), and to validate two findings in the independent METABRIC cohort.

**Author:** Sree Vasthav Upputoori (26133613)

---

## 1. What the analysis does

| Stage | Question | Method |
|---|---|---|
| 1. Data preparation | Which tumours are ERBB2-amplified? | ERBB2 copy-number call (CNA > 0 = Amplified, otherwise Non_amplified), samples matched across expression and CNA files |
| 2. Differential expression | Which genes differ between the groups? | DESeq2 (design `~ group`), DEGs defined as adjusted p < 0.05 and abs(log2 fold-change) >= 1; top 10 DEGs ranked by fold change |
| 3. Pathway enrichment | What biology do the DEGs reflect? | GO Biological Process and KEGG over-representation analysis (clusterProfiler) |
| 4. Visualisation | How do tumours cluster? | Variance-stabilising transformation (VST), PCA plot, heatmap of the top 50 DEGs |
| 5. Survival modelling | Do DEGs relate to overall survival? | LASSO-regularised Cox regression (glmnet) on VST values of DEGs, 10-fold cross-validation, Kaplan-Meier curves |
| 6. Independent validation | Do the findings replicate? | METABRIC: (1) direction and rank agreement of DEGs, (2) TCGA survival signature applied to METABRIC |

---

## 2. Data sources

Data are **not stored in this repository** (size and licence). Download them from cBioPortal and place them as shown below.

| Cohort | Study | Source | Files used |
|---|---|---|---|
| TCGA (discovery) | Breast Invasive Carcinoma, TCGA PanCancer Atlas 2018 (`brca_tcga_pan_can_atlas_2018`) | https://www.cbioportal.org/study/summary?id=brca_tcga_pan_can_atlas_2018 | `data_mrna_seq_v2_rsem.txt`, `data_cna.txt`, `data_clinical_patient.txt` |
| METABRIC (validation) | Breast Cancer (METABRIC, Nature 2012 and Nat Commun 2016) (`brca_metabric`) | https://www.cbioportal.org/study/summary?id=brca_metabric | `data_mrna_illumina_microarray.txt`, `data_cna.txt`, `data_clinical_patient.txt`, `data_clinical_sample.txt` |

Expected folder layout after download:

```
data/
  TCGA/brca_tcga_pan_can_atlas_2018/   <- extracted TCGA study files
  METABRIC/brca_metabric.zip           <- downloaded METABRIC archive
  METABRIC_cbio/brca_metabric/         <- extracted METABRIC study files (script 04 unzips the archive here)
```

---

## 3. Repository structure

```
.
├── README.md
├── Breast Cancer Project.Rproj
├── scripts/
│   ├── 01_data_preparation.R          Import, QC, ambiguous genes, sample matching, ERBB2 groups
│   ├── 02_deseq2_enrichment.R         Filtering, DESeq2, DEGs, top 10 DEGs, GO and KEGG enrichment
│   ├── 03_visualisation_survival.R    VST, PCA, heatmap, LASSO Cox, risk score, Kaplan-Meier
│   ├── 04_metabric_validation.R       Validation 1 (DEGs) and validation 2 (survival signature)
│   └── work.R                         Original single-script version of the full analysis
├── data/                              Not included; see section 2
├── results/                           Tables written by the scripts (.rds objects are not tracked)
└── figures/                           Figures written by the scripts
```

---

## 4. Requirements

- R 4.6.1 (earlier 4.x versions are likely to work) and RStudio (optional)
- Bioconductor (for DESeq2 and the enrichment packages)
- Internet connection for installing packages and for KEGG enrichment (`enrichKEGG` queries the KEGG web service)

CRAN packages: `data.table`, `ggplot2`, `pheatmap`, `glmnet`, `survival`, `survminer`, `R.utils`.
Bioconductor packages: `DESeq2`, `clusterProfiler`, `org.Hs.eg.db`, `KEGGREST`, `GO.db`.

```r
install.packages(c("data.table", "ggplot2", "pheatmap", "glmnet", "survival",
                   "survminer", "R.utils", "BiocManager"))
BiocManager::install(c("DESeq2", "clusterProfiler", "org.Hs.eg.db", "KEGGREST", "GO.db"))
```

The exact package versions used are written to `results/sessionInfo.txt`.

---

## 5. How to reproduce

1. Clone the repository and open `Breast Cancer Project.Rproj` (or set the working directory to the repository root; all paths are relative to it).
2. Download the two datasets and place them as described in section 2.
3. Run the scripts in order. Each one works from a fresh R session:

```r
source("scripts/01_data_preparation.R")
source("scripts/02_deseq2_enrichment.R")
source("scripts/03_visualisation_survival.R")
source("scripts/04_metabric_validation.R")
```

Each script reads the objects saved by the previous one from `results/` (`.rds` files), so the order matters. Total run time is about 10 minutes on a standard laptop; DESeq2 in script 02 is the slowest step.

`set.seed(123)` is used before cross-validation, so the LASSO results are reproducible.

---

## 6. Script descriptions and outputs

| Script | Main steps | Main outputs |
|---|---|---|
| `01_data_preparation.R` | Reads the RSEM expression, CNA and clinical files; quality checks; removes genes with duplicated Entrez IDs; keeps samples present in both expression and CNA data; defines the ERBB2 groups | `results/expr_matrix.rds`, `metadata.rds`, `gene_info.rds`, `clinical_data.rds` |
| `02_deseq2_enrichment.R` | Rounds RSEM values to integers; removes low-expression genes; runs DESeq2; selects DEGs; ranks the top 10; GO Biological Process (all, up, down DEGs) and KEGG enrichment | `results/dds.rds`, `res.rds`, `deg.rds`, `DEGs_filtered.csv`, `top10_DEGs.csv`, `top10_DEGs_expressed.csv`, `GO_BP_*.csv`, `KEGG_all_DEGs.csv`; `figures/GO_BP_dotplot.png`, `KEGG_dotplot.png` |
| `03_visualisation_survival.R` | VST; PCA; heatmap of the top 50 DEGs annotated by ERBB2 group and PAM50 subtype; survival cohort; cross-validated LASSO Cox; risk score; Kaplan-Meier analysis | `results/vsd.rds`, `cvfit.rds`, `sig_1se.rds`, `lasso_genes_1se.csv`, `lasso_genes_min.csv`; `figures/pca_plot.png`, `heatmap_top50.png`, `lasso_cv_curve.png`, `km_lasso_1se.png` |
| `04_metabric_validation.R` | Imports METABRIC; matches samples and defines ERBB2 groups; Welch t-test of each DEG; applies the TCGA signature to METABRIC | `results/validation_DEGs_METABRIC.csv`, `metabric_cox_summary.csv`, `sessionInfo.txt`; `figures/validation_DEG_scatter.png`, `km_metabric_validation.png` |

---

## 7. Analysis decisions

These choices go beyond the assignment text and are documented here so the results can be interpreted correctly.

- **Ambiguous genes:** 24 Entrez IDs shared by 50 expression rows were removed in TCGA, because their expression cannot be assigned to one gene.
- **ERBB2 groups:** ERBB2 copy-number value > 0 is Amplified, following the assignment. This includes low-level gains (+1), so the amplified group is broader than clinical HER2-positive disease.
- **RSEM values:** the TCGA expression file contains normalised RSEM values, not raw counts. Values were rounded to integers to run DESeq2 as required. P-values should therefore be treated as approximate; fold-change direction and ranking remain informative.
- **Low-expression filter:** genes were kept if they had at least 10 counts in at least 30 samples.
- **DEG threshold:** adjusted p < 0.05 and abs(log2 fold-change) >= 1. The top 10 DEGs are ranked by absolute log2 fold-change. A second version restricted to genes with baseMean >= 10 is provided because extreme fold changes in very low-expressed genes are unreliable.
- **Enrichment:** the background (universe) is all genes tested in DESeq2. Up- and down-regulated DEGs were also analysed separately for GO.
- **Heatmap:** the 50 DEGs with the lowest adjusted p-values (dominated by the 17q12 amplicon around ERBB2), row z-scores, colour scale clipped to -3 to +3, Ward (ward.D2) clustering; missing PAM50 subtype is labelled "Unknown".
- **Survival cohort:** patients with follow-up time of 0 months were excluded because the Cox model requires positive times (13 patients, all censored).
- **LASSO:** 10-fold cross-validation with the concordance index as the criterion. The model at `lambda.1se` (the simplest model within one standard error of the best) is used as the main signature; `lambda.min` is reported as a sensitivity result. Risk groups are split at the median risk score.
- **METABRIC expression:** duplicated Entrez IDs (several probes per gene) were averaged. METABRIC data are log2 microarray intensities, so DESeq2 was not applicable and a Welch t-test on log2 values was used. The TCGA coefficients were applied unchanged, and patients were split at the METABRIC median risk score because the two platforms are on different scales.

---

## 8. Key results

| Item | Result |
|---|---|
| TCGA samples with expression and CNA | 1,068 (Amplified 328, Non_amplified 740) |
| Genes tested after filtering | 17,276 |
| Differentially expressed genes | 485 (157 up, 328 down) |
| DEGs present in METABRIC | 458 of 485 |
| DEGs with the same direction in METABRIC | 394 of 458 (86%); Spearman correlation of fold changes 0.61 |
| LASSO model (`lambda.1se`) | 5 genes (RAPGEFL1, CEL, SNTN, ADRB1, CLCA4); cross-validated C-index 0.585 |
| TCGA survival (high vs low risk) | HR 1.67 (95% CI 1.20 to 2.31), log-rank p = 0.002 (1,055 patients, 148 events) |
| METABRIC survival (high vs low risk) | HR 1.26 (95% CI 1.12 to 1.41), log-rank p = 0.0001; C-index 0.551 (1,979 patients, 1,143 events) |

The up-regulated genes, dominated by the 17q12 amplicon (ERBB2, GRB7, STARD3 and neighbours), replicate strongly (95% same direction). Down-regulated genes replicate more weakly (82%). The survival signature shows a statistically significant but modest association in both cohorts.

---

## 9. Limitations

- Low-level copy-number gains are counted as amplified, so the amplified group is heterogeneous.
- TCGA RSEM data are not raw counts, so DESeq2 p-values are approximate.
- The survival signature is exploratory: the model was not adjusted for age, stage or subtype, its discrimination is weak (C-index 0.55 in METABRIC), and METABRIC overall survival includes deaths from any cause.
- Differences between platforms (RNA-seq and microarray) compress METABRIC fold changes, so the validation compares direction and rank, not magnitude.
- KEGG enrichment queries the live KEGG database, so rerunning it later may give slightly different pathway results.

---

## 10. References

- Curtis, C. et al. (2012) 'The genomic and transcriptomic architecture of 2,000 breast tumours reveals novel subgroups', *Nature*, 486, pp. 346-352.
- Pereira, B. et al. (2016) 'The somatic mutation profiles of 2,433 breast cancers refine their genomic and transcriptomic landscapes', *Nature Communications*, 7, 11479.
- Hoadley, K.A. et al. (2018) 'Cell-of-origin patterns dominate the molecular classification of 10,000 tumors from 33 types of cancer', *Cell*, 173(2), pp. 291-304.
- Cerami, E. et al. (2012) 'The cBio Cancer Genomics Portal: an open platform for exploring multidimensional cancer genomics data', *Cancer Discovery*, 2(5), pp. 401-404.
- Love, M.I., Huber, W. and Anders, S. (2014) 'Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2', *Genome Biology*, 15, 550.
- Yu, G. et al. (2012) 'clusterProfiler: an R package for comparing biological themes among gene clusters', *OMICS*, 16(5), pp. 284-287.
- Friedman, J., Hastie, T. and Tibshirani, R. (2010) 'Regularization paths for generalized linear models via coordinate descent', *Journal of Statistical Software*, 33(1), pp. 1-22.
- Simon, N. et al. (2011) 'Regularization paths for Cox's proportional hazards model via coordinate descent', *Journal of Statistical Software*, 39(5), pp. 1-13.
- cBioPortal for Cancer Genomics: https://www.cbioportal.org
