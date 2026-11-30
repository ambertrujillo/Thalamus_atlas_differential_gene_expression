## Differential Gene Expression Pipeline - Thalamus atlas

This pipeline performs differential gene expression (DEG) analysis on pseudobulk RNA-seq
data while correcting for unwanted technical variation using RUVSeq. It consists of three
sequential scripts:

1. **`preprocess.R`** — creates metadata.csv and counts.csv for each cell type of interest and for AD and FTD separately. 
2. **`RUVseq_Eval.R`** — evaluates candidate values of `k` (number of latent
   factors of unwanted variation) using variance partitioning, to choose the optimal `k`
   for the final RUVs run.
3. **`RUVseq.R`** — runs RUVs at the selected `k`, producing PCA/RLE diagnostic plots
   and a metadata file with `W` factors appended.
4. **`DEGs.R`** — runs DESeq2 using the RUVs-corrected metadata, including a
   collinearity check (VIF), and outputs shrunk and unshrunk differential expression results.

---

## Pipeline Workflow

![screenshot](images/RUVseq.png)


---

## Dependencies

```
# Bioconductor
BiocManager::install(c(
  "RUVSeq", "EDASeq", "limma", "edgeR",
  "variancePartition", "DESeq2", "apeglm"
))

# CRAN
install.packages(c("RColorBrewer", "gridExtra", "car"))
```

---
## Script 1: `preprocess.R`

### Purpose

Create cell type specific metadata and raw count data for AD and FTD separately. It first pseudobulks the data by SampleID then ensures that metadata and count data are in the same order and formatted for RUVseq and DEG analysis.

### Inputs

| File | Description |
|---|---|
| `Thalamus_SampleID.csv` | Sample-level metadata. This can be downloaded from Synapse syn77615536 (csv_data.zip) Must include `SampleID`, `general_disease`, `study`, `Sex`, `AgeDeath` |
| `thalamus_adata.h5ad` | Raw pseudobulk gene × sample count matrix. First column (`X`) contains gene names. This can be downloaded from Synapse syn78779476 |

### Outputs

| File | Description |
|---|---|
| `metadata.csv` | cell type-specific and disease-specific metadata created by preprocess.R |
| `counts.csv` | cell type-specific and disease-specific raw count data created by preprocess.R |

### Dependencies

```
library(SummarizedExperiment)
library(zellkonverter)
library(harmony)
library(Seurat)
library(SeuratDisk)
library(reticulate)
library(anndata)
library(tidyverse)
library(ggplot2)
```
---

## Script 2: `RUVseq_Eval.R`

### Purpose

Evaluates candidate values of `k` (1 through 6) by comparing the proportion of expression
variance attributable to each covariate (`general_disease`, `study`, `Sex`, `AgeDeath`,
`Residuals`) before and after RUVs correction. This is the initial step in the differential
gene expression analysis, used to determine the optimal `k` empirically rather than by
default assumption.

### Inputs

| File | Description |
|---|---|
| `metadata.csv` | cell type-specific and disease-specific metadata created by preprocess.R |
| `counts.csv` | cell type-specific and disease-specific raw count data created by preprocess.R |

### Outputs

| File | Description |
|---|---|
| `RUVs_PCA_grid.pdf` | PCA plots for each candidate `k` (1–6), colored by disease group |
| `RUVs_varPart_grid.pdf` | Variance partition bar plots before and after RUVs, for each `k` |
| `k_summary_RUVs.csv` | Table of mean variance explained per covariate, before vs. after RUVs, for every `k` tested |

### How to Choose `k`

Inspect `k_summary_RUVs.csv` and the PCA/variance partition plots for the `k` that:

- Maximizes the reduction in `study`-attributable variance (the technical confound of interest)
- Minimally reduces variance attributable to `general_disease` (the biological signal of interest)
- Produces a PCA plot where samples no longer separate primarily by `study`

### Dependencies

```
library(RUVSeq)
library(EDASeq)
library(RColorBrewer)
library(limma)
library(edgeR)
library(variancePartition)
library(gridExtra)
```

---

## Script 3: `RUVseq.R`

### Purpose

Runs RUVs at the `selected_k` chosen from Script 1, extracts the resulting `W` factors,
and saves an updated metadata file ready for DESeq2.

### Inputs

| File | Description |
|---|---|
| `metadata.csv` | cell type-specific and disease-specific metadata created by preprocess.R |
| `counts.csv` | cell type-specific and disease-specific raw count data created by preprocess.R |

### User Configuration

```
selected_k <- 2  # set based on Script 1 results
```

### Replicate Structure Note

`makeGroups(x)` defines replicate structure for RUVs based on `general_disease`. Be aware
of study/disease confounding in your cohort structure — for example, if AD samples come
exclusively from one study while Control samples span multiple studies, this asymmetry
should be noted when interpreting RUVs results.

### Outputs

| File | Description |
|---|---|
| `RUVs_k{selected_k}_PCA_RLE.pdf` | PCA and RLE (relative log expression) diagnostic plots after RUVs |
| `metadata_RUVs_k{selected_k}.csv` | Original metadata with `W_1`, `W_2`, ... `W_k` factors appended, ready for DESeq2 |

### Dependencies

```
library(RUVSeq)
library(EDASeq)
library(RColorBrewer)
```

---

## Script 4: `DEGs.R`

### Purpose

Runs DESeq2 using the RUVs-corrected metadata (with `W` factors as covariates), checks for
collinearity between covariates, and outputs both unshrunk and `apeglm`-shrunk differential
expression results for FTD vs. Control.

### Inputs

| File | Description |
|---|---|
| `metadata_RUVs_k{selected_k}.csv` | Output of Script 2 — metadata with `W` factors |
| `counts.csv` | Same raw pseudobulk count matrix as Scripts 1 and 2 |

### User Configuration

```
selected_k <- 2  # must match the k used in Script 2
```

### Design Formula

```
design = ~ general_disease + Sex + AgeDeath + W_1 + W_2
```

`study` is intentionally dropped from the design due to collinearity with the `W` factors
(confirmed via the VIF check below). Adjust the design formula and number of `W` terms to
match your `selected_k`.

### Collinearity Checks

Before fitting, the script checks:

1. **Correlation** between `W` factors and known covariates (disease, sex, age, study)
2. **Variance Inflation Factor (VIF)** for all design covariates, using a dummy outcome —
   VIF > 5 is generally used as the threshold to drop a covariate due to collinearity

### Outputs

| File | Description |
|---|---|
| `FTD_DEGs_preShrink_RUVseq.csv` | Unshrunk DESeq2 results (`independentFiltering = FALSE`) for FTD vs. Control |
| `FTD_DEGs_RUVseq.csv` | `apeglm`-shrunk results, ordered by p-value — recommended for volcano plots, ranking, and reporting effect sizes |

### Reference Level

```{r script3-relevel, eval=FALSE}
dds$general_disease <- relevel(dds$general_disease, ref = "Control")
```

Control is set as the reference level, so all log2 fold changes represent FTD relative to
Control.

### Gene Filtering

Genes with fewer than 10 counts in at least 3 individuals are removed prior to running DESeq2:

```
individual_counts <- rowSums(counts(dds) >= 10)
keep <- individual_counts >= 3
dds <- dds[keep, ]
```

### Dependencies

```
library(DESeq2)
library(car)
```

`apeglm` must be installed (`BiocManager::install("apeglm")`) but does not require an
explicit `library()` call — it is accessed internally by `lfcShrink(type = "apeglm")`.

---

## Directory Structure

```
Thalamus_atlas_differential_gene_expression/
├── README.Rmd
    ├──scripts
       ├── preprocess.R
       ├── RUVseq_Eval.R
       ├── RUVseq.R
       ├── DEGs.R

    ├── outputs/
       ├── metadata.csv
       ├── counts.csv
       ├── k_summary_RUVs.csv
       ├── RUVs_PCA_grid.pdf
       ├── RUVs_varPart_grid.pdf
       ├── RUVs_k2_PCA_RLE.pdf
       ├── metadata_RUVs_k2.csv
       ├── FTD_DEGs_preShrink_RUVseq.csv
       └── FTD_DEGs_RUVseq.csv
```

---

## Running the Full Pipeline

Interactively in RStudio — set the configuration variables of each script before sourcing.

`selected_k` must be set consistently across Scripts 2 and 3 — a mismatch will cause the
metadata file lookup in Script 3 to fail or use the wrong `W` factors.

---

## Common Issues

| Error | Likely Cause | Fix |
|---|---|---|
| `model matrix is not full rank` | `SampleID` and `study` both in design, or `study` collinear with `W` factors | Drop `study` or `SampleID` from the design (see VIF check) |
| Sample names don't match between counts and metadata | Inconsistent delimiter characters (`-` vs `_`) | Both scripts already standardize with `gsub("-", "_", ...)` — confirm this ran before the `all(rownames(...) == colnames(...))` check |
| High VIF for `W_1` or `W_2` | RUV factors absorbing variance also explained by a covariate already in the design | Consider dropping the correlated covariate (e.g., `study`) rather than the `W` factor |
| `apeglm` shrinkage fails | Package not installed | `BiocManager::install("apeglm")` |
| Few or no significant genes after RUVs | `k` may be too high, over-correcting biological signal | Revisit Script 1 outputs and choose a lower `k` |

---

## Citation

- Risso D, Ngai J, Speed TP, Dudoit S (2014). *Normalization of RNA-seq data using factor
  analysis of control genes or samples.* Nature Biotechnology. (RUVSeq)
- Hoffman GE, Schadt EE (2016). *variancePartition: interpreting drivers of variation in
  complex gene expression studies.* BMC Bioinformatics.
- Love MI, Huber W, Anders S (2014). *Moderated estimation of fold change and dispersion
  for RNA-seq data with DESeq2.* Genome Biology.
- Zhu A, Ibrahim JG, Love MI (2019). *Heavy-tailed prior distributions for sequence count
  data: removing the noise and preserving large differences.* Bioinformatics. (apeglm)