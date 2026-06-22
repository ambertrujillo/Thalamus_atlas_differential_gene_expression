##################################################################################
##### This is the initial step in the differential gene expression analysis, #####
##### in which the optimal number of latent factors (k) is determined using  #####
##### variance partitioning analysis.                                        #####
##################################################################################

setwd("")

library(RUVseq)
library(EDASeq)
library(RColorBrewer)
library(limma)
library(edgeR)
library(variancePartition)
library(gridExtra)

meta <- read.csv("metadata.csv")
counts <- read.csv("counts.csv")

##### Format count data and metadata for evaluation
rownames(counts) <- counts$X
counts <- subset(counts, select = -X)

colnames(counts) <- gsub("\\.", "_", colnames(counts))
colnames(counts) <- gsub("X", "", colnames(counts))
meta$SampleID <- gsub("-", "_", meta$SampleID)

table(colnames(counts) %in% meta$SampleID)
rownames(meta) <- meta$SampleID
all(rownames(meta) == colnames(counts))
counts <- counts[, rownames(meta)]
all(rownames(meta) == colnames(counts))

counts_mat <- as.matrix(counts)
storage.mode(counts_mat) <- "integer"

filter <- apply(counts_mat, 1, function(x) length(x[x > 10]) >= 3)
filtered <- counts_mat[filter, ]
storage.mode(filtered) <- "integer"

# Covariates
w <- meta$AgeDeath
y <- as.factor(meta$study)
x <- as.factor(meta$general_disease)
z <- as.factor(meta$Sex)

colors <- brewer.pal(3, "Set2")

##### BUILD SeqExpressionSet #####
set <- newSeqExpressionSet(
  filtered,
  phenoData = data.frame(x, row.names = colnames(filtered))
)

##### DEFINE REPLICATE STRUCTURE FOR RUVs #####
# makeGroups treats within-group variation as unwanted technical noise
# Note: AD replicates are all Mathys, FTD replicates are Biogen/Marsan only
# Controls span all 3 studies and are the strongest cross-study signal
differences <- makeGroups(x)

##### BEFORE RUV (computed once) #####
vars <- c("general_disease", "study", "Sex", "AgeDeath", "Residuals")

dge_before <- DGEList(counts = counts(set))
dge_before <- calcNormFactors(dge_before, method = "TMM")
vobj_before <- voom(dge_before, model.matrix(~ x + y + z + w))

form_before <- ~ (1|general_disease) +
  (1|study) +
  (1|Sex) +
  AgeDeath 

varPart_before <- fitExtractVarPartModel(vobj_before, form_before, meta)
p1 <- plotVarPart(varPart_before, main = "Before RUV") + theme_classic()

##### COMBINED PCA + VARIANCE PARTITION LOOP #####
all_compare <- list()
plot_list <- list(p1)

## Save PCA grid to PDF
pdf("RUVs_PCA_grid.pdf", width = 12, height = 8)
par(mfrow = c(2, 3))

for (k in 1:6) {
  
  set_k <- RUVs(set, rownames(set), k = k, differences)
  
  ## PCA plot
  plotPCA(set_k, col = colors[x], main = paste0("RUVs k=", k))
  
  ## Extract only W_ columns
  W <- pData(set_k)[, grep("^W_", colnames(pData(set_k))), drop = FALSE]
  meta_ruv <- cbind(meta, W)
  w_terms <- paste(colnames(W), collapse = " + ")
  
  ## Voom design: consistent with before-RUV, adds W factors
  voom_design <- model.matrix(
    as.formula(paste("~ x + y + z + w +", w_terms)),
    data = meta_ruv
  )
  
  dge_after <- DGEList(counts = counts(set_k))
  dge_after <- calcNormFactors(dge_after, method = "TMM")
  vobj_after <- voom(dge_after, voom_design)
  
  form_after <- as.formula(paste(
    "~ (1|general_disease) + (1|study) + (1|Sex) + AgeDeath +",
    w_terms
  ))
  
  varPart_after <- fitExtractVarPartModel(vobj_after, form_after, meta_ruv)
  
  plot_list[[k + 1]] <- plotVarPart(
    varPart_after,
    main = paste0("After RUVs k=", k)
  ) + theme_classic()
  
  after_means <- colMeans(varPart_after[, vars, drop = FALSE])
  compare_k <- data.frame(
    variable = vars,
    before   = colMeans(varPart_before[, vars]),
    after    = after_means,
    change   = after_means - colMeans(varPart_before[, vars])
  )
  
  all_compare[[paste0("k=", k)]] <- compare_k
  cat("\n── k =", k, "──────────────────────────────\n")
  print(compare_k)
}

dev.off()

## VARIANCE PARTITION PLOTS 
pdf("RUVs_varPart_grid.pdf", width = 14, height = 20)
grid.arrange(grobs = plot_list, ncol = 2)
dev.off()

## COMBINED SUMMARY TABLE 
summary_wide <- data.frame(
  variable = vars,
  before = colMeans(varPart_before[, vars])
)

for (k in 1:6) {
  summary_wide[[paste0("k", k, "_after")]]  <- all_compare[[paste0("k=", k)]]$after
  summary_wide[[paste0("k", k, "_change")]] <- all_compare[[paste0("k=", k)]]$change
}

cat("\n── FULL COMPARISON TABLE ────────────────────────────────\n")
print(summary_wide, digits = 4)

write.csv(summary_wide, file = "k_summary_RUVs.csv", row.names = FALSE)



