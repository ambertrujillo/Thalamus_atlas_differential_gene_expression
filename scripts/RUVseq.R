#########################################################################################
##### This is the second step in the differential gene expression analysis,         #####
##### in which RUVseq is run to create W factors for the inclusion in the DEG model #####
#########################################################################################

setwd("")

library(RUVSeq)
library(EDASeq)
library(RColorBrewer)

# ── K SELECTION ──────────────────────────────────────────────
# Change this value to use a different k
selected_k <- 2

# ── LOAD & PREPROCESS ────────────────────────────────────────
meta <- read.csv("metadata.csv")
counts <- read.csv("counts.csv")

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

x <- as.factor(meta$general_disease)
colors <- brewer.pal(3, "Set2")

# ── BUILD SeqExpressionSet ───────────────────────────────────
set <- newSeqExpressionSet(
  filtered,
  phenoData = data.frame(x, row.names = colnames(filtered))
)

# Between-lane normalization not applied — RUVs requires raw counts
# set <- betweenLaneNormalization(set, which = "upper")

# ── DEFINE REPLICATE STRUCTURE FOR RUVs - Uses Control, FTD, and AD. Need a caveat here that AD is overlapping with Mathys ─────────────────────
differences <- makeGroups(x)

# ── RUN RUVs AT SELECTED K ───────────────────────────────────
set_k <- RUVs(set, rownames(set), k = selected_k, differences)

# ── PCA & RLE PLOTS ──────────────────────────────────────────
#pdf(paste0("RUVs_k", selected_k, "_PCA_RLE.pdf"), width = 12, height = 5)
par(mfrow = c(1, 2))
plotPCA(set_k, col = colors[x], main = paste0("RUVs k=", selected_k))
plotRLE(set_k, outline = FALSE, ylim = c(-4, 4), col = colors[x],
        main = paste0("RLE after RUVs k=", selected_k))
#dev.off()

# ── EXTRACT W FACTORS ────────────────────────────────────────
W <- pData(set_k)[, grep("^W_", colnames(pData(set_k))), drop = FALSE]

# ── SAVE METADATA WITH W FACTORS ─────────────────────────────
meta_out <- merge(meta, W, by = "row.names")
colnames(meta_out)[1] <- "SampleID"

write.csv(meta_out,
          file = paste0("metadata_RUVs_k", selected_k, ".csv"),
          row.names = FALSE)

w_terms <- paste(colnames(W), collapse = ", ")
cat(paste0("\nMetadata with W factors saved to: metadata_RUVs_k",
           selected_k, ".csv\n"))
cat(paste0("W factors added: ", w_terms, "\n"))




