####################################################################################
##### This is the final step in the differential gene expression analysis,     #####
##### in which W factors calculated from the previous step are included in the #####
##### DEG model                                                                #####
####################################################################################

setwd("")

BiocManager::install(c("DESeq2", "apeglm"))

library(DESeq2)
library(car)

##### This is how many k's were used in the previous step
selected_k = 2

##### Make sure that your count matrix matches the order of your metadata
metadata = read.csv(paste0("metadata_RUVs_k", selected_k, ".csv")

## Remove unnecessary column
counts = read.csv("counts.csv")
rownames(counts) = counts$X
counts = subset(counts, select=-X)

## Fix the sample names so the match and are compatible with DEseq2
colnames(counts) = gsub("\\.", "_", colnames(counts))
colnames(counts) = gsub("X", "", colnames(counts))
metadata$SampleID = gsub("-", "_", metadata$SampleID)

### See if SampleIDs are in colnames and if they match
table(colnames(counts) %in% metadata$SampleID)

# Change the rownames of the metadata to sample names
rownames(metadata) = metadata$SampleID #Change the rownames of the meta data to the sample names
all(rownames(metadata) == colnames(counts))
counts <- counts[, rownames(metadata)]
all(rownames(metadata) == colnames(counts))

# Turning general_disease and study into a factor
metadata$general_disease = as.factor(metadata$general_disease)
metadata$Sex = as.factor(metadata$Sex)
metadata$study = as.factor(metadata$study)


# See how W (include all below, which are included at the end of the metadata.csv file) factors correlate with ALL your covariates -- if W is not strongly correlated, keep all variables
metadata[, c("W_1", "W_2")] |>
  cor(cbind(
    disease = as.numeric(as.factor(metadata$general_disease)),
    sex = as.numeric(as.factor(metadata$Sex)),
    age = metadata$AgeDeath,
    study = as.numeric(as.factor(metadata$study))
  ))

#Variance Inflation Factor — it's a measure of multicollinearity in a regression model. It tells you how much the variance of a coefficient estimate is inflated because of correlation with other predictors. Higher the VIF, the more correlated
vif(lm(rnorm(nrow(metadata)) ~ general_disease + Sex + AgeDeath + study + W_1 + W_2, data = metadata))


### Running DEseq2 - Dropping study, colinear with W_1
dds <- DESeqDataSetFromMatrix(countData = counts,
                              colData = metadata,
                              design = ~ general_disease + Sex + AgeDeath + W_1 + W_2)

# Relevel so Control is the reference
dds$general_disease <- relevel(dds$general_disease, ref = "Control")

# filter out genes that have less than 10 counts across at least 3 individuals.
individual_counts <- rowSums(counts(dds) >= 10)
keep <- individual_counts >= 3
dds <- dds[keep,]

### Run DEseq2
dds = DESeq(dds)
# Get results names for contrasts
resultsNames(dds)

noShrink_res_FTD_Control <- results(dds, independentFiltering = FALSE, name = "general_disease_FTD_vs_Control")
noShrink_res_FTD_Control

write.csv(as.data.frame(noShrink_res_FTD_Control), 
          file="FTD_DEGs_preShrink_RUVseq.csv")

# Shrinkage for visualization and ranking
# Get names for specification of results desired
resultsNames(dds)

# Shrinnk results for both comparisons: FTD vs. Control and AD vs. Control
FTD_Control_shrink = lfcShrink(dds, coef="general_disease_FTD_vs_Control", type="apeglm", res = noShrink_res_FTD_Control)

# Reorder results by smalles p-value
FTD_Control_resOrdered <- FTD_Control_shrink[order(FTD_Control_shrink$pvalue),]

# How many adj p-valuyes are less than 0.1
sum(FTD_Control_resOrdered$padj < 0.05, na.rm=TRUE)


write.csv(as.data.frame(FTD_Control_resOrdered), 
          file="FTD_DEGs_RUVseq.csv")
