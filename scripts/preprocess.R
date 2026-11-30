##########################################
##### DEGs for Mixed subclusters #####
##########################################

library(SummarizedExperiment)
library(zellkonverter)
library(harmony)
library(Seurat)
library(SeuratDisk)
library(reticulate)
library(anndata)
library(tidyverse)
library(ggplot2)

### Choose celltype of interest to run DEGs on ###
celltype = "cell type of interest"

### Read in adata ###
data <- read_h5ad("thalamus_adata.h5ad")

### Subset AD and cell type of interest ###

counts = data$layers["counts"]
counts = CreateSeuratObject(counts = t(as.matrix(counts)), meta.data=data$obs)
pseudobulk = AggregateExpression(counts, group.by = "SampleID", assay = "RNA", slot = "counts")

count_matrix = pseudobulk$RNA

count_matrix = as.matrix(count_matrix)

# Work with Metadata
### Read in the metdata to see the sample numbers
metadata = read.csv("Thalamus_SampleID.csv")

length(unique(metadata$SampleID))

metadata = subset(metadata, study %in% "Mathys")
metadata = subset(metadata, annotation_04142026 %in% celltype)

### Fix the naming issues that SeuratAggregate introduced
colnames(count_matrix) <- gsub("^g", "", colnames(count_matrix))
count_matrix = as.matrix(count_matrix)

table(metadata$SampleID %in% colnames(count_matrix))

# See missing samples Count matrix
missing_in_metadata <- setdiff(colnames(count_matrix), metadata$SampleID)
print(missing_in_metadata) # None missing between count matrix and metadata

counts <- count_matrix[, colnames(count_matrix) %in% metadata$SampleID]

missing_in_sc <- setdiff(metadata$SampleID, colnames(counts))
print(missing_in_sc)
# We do not have sequencing data for ("D19-12386" "D19-12393" "Control4" "Control10" "FTLD-GRN1")
# Remove those we do not have sequencing data for 
metadata = subset(metadata, !(SampleID %in% missing_in_sc))

table(metadata$general_disease)

write.csv(metadata, file = "AD/metadata.csv", row.names = FALSE)
write.csv(counts, file = "AD/counts.csv")



### FTD ###

counts = data$layers["counts"]
counts = CreateSeuratObject(counts = t(as.matrix(counts)), meta.data=data$obs)
pseudobulk = AggregateExpression(counts, group.by = "SampleID", assay = "RNA", slot = "counts")

count_matrix = pseudobulk$RNA

count_matrix = as.matrix(count_matrix)

# Work with Metadata
### Read in the metdata to see the sample numbers
metadata = read.csv("Thalamus_SampleID.csv")

length(unique(metadata$SampleID))

metadata = subset(metadata, study %in% c("Biogen", "Marsan"))
metadata = subset(metadata, annotation_04142026 %in% celltype)

### Fix the naming issues that SeuratAggregate introduced
colnames(count_matrix) <- gsub("^g", "", colnames(count_matrix))
count_matrix = as.matrix(count_matrix)

table(metadata$SampleID %in% colnames(count_matrix))

# See missing samples Count matrix
missing_in_metadata <- setdiff(colnames(count_matrix), metadata$SampleID)
print(missing_in_metadata) # None missing between count matrix and metadata

counts <- count_matrix[, colnames(count_matrix) %in% metadata$SampleID]

missing_in_sc <- setdiff(metadata$SampleID, colnames(counts))
print(missing_in_sc)
# We do not have sequencing data for ("D19-12386" "D19-12393" "Control4" "Control10" "FTLD-GRN1")
# Remove those we do not have sequencing data for 
metadata = subset(metadata, !(SampleID %in% missing_in_sc))

table(metadata$general_disease)

write.csv(metadata, file = "FTD/metadata.csv", row.names = FALSE)
write.csv(counts, file = "FTD/counts.csv")





