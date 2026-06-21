suppressPackageStartupMessages({
  library(scDblFinder)
  library(zellkonverter)
  library(SingleCellExperiment)
})
set.seed(42)

BASE     <- "/Users/muhammedelnaggar/Desktop/Master's/Master's edits file "
IN_FILE  <- file.path(BASE, "05_Outputs/doublet_labeled/GSE112271_with_shards.h5ad")
OUT_CSV  <- file.path(BASE, "05_Outputs/doublet_labeled/GSE112271_doublet_results.csv")
PLT_PATH <- file.path(BASE, "05_Outputs/doublet_plots_v2/GSE112271_scDblFinder_per_shard.png")

cat("Loading clean intermediate h5ad...\n")
sce <- readH5AD(IN_FILE, use_hdf5 = TRUE)
cat(sprintf("Shape: %d cells x %d genes\n", ncol(sce), nrow(sce)))
cat("Assays:", paste(assayNames(sce), collapse=", "), "\n")

# Set counts assay
if ("counts" %in% assayNames(sce)) {
  counts(sce) <- assay(sce, "counts")
} else {
  counts(sce) <- assay(sce, 1)
}

shard_levels <- c("Pt13.a", "Pt13.b", "Pt13.c", "Pt14.a", "Pt14.b", "Pt14.c", "Pt14.d")

# Initialise result vectors (length = ncol(sce))
doublet_score <- rep(NA_real_, ncol(sce))
doublet_class <- rep("ambiguous", ncol(sce))

# Will overwrite for valid shards, then ambiguous cells keep their label
shard_vec <- as.character(sce$shard_recovered)
doublet_class[shard_vec == "ambiguous"] <- "ambiguous"

shard_results <- list()

for (sh in shard_levels) {
  idx <- which(shard_vec == sh)
  n   <- length(idx)
  cat(sprintf("\n[RUN] %s: %d cells\n", sh, n))

  if (n < 50) {
    cat("  SKIP - too small\n")
    doublet_class[idx] <- "skipped_too_small"
    shard_results[[sh]] <- data.frame(shard=sh, n_cells=n, n_doublets=NA, pct=NA, status="skipped_too_small")
    next
  }

  sub <- sce[, idx]
  result <- tryCatch(
    scDblFinder(sub, clusters=FALSE, verbose=FALSE),
    error = function(e) { cat(sprintf("  ERROR: %s\n", e$message)); NULL }
  )
  if (is.null(result)) {
    doublet_class[idx] <- "error"
    shard_results[[sh]] <- data.frame(shard=sh, n_cells=n, n_doublets=NA, pct=NA, status="error")
    next
  }

  doublet_score[idx] <- result$scDblFinder.score
  doublet_class[idx] <- as.character(result$scDblFinder.class)

  n_dbl <- sum(result$scDblFinder.class == "doublet")
  pct <- round(n_dbl/n*100, 2)
  cat(sprintf("  -> %d/%d doublets (%.2f%%)\n", n_dbl, n, pct))
  shard_results[[sh]] <- data.frame(shard=sh, n_cells=n, n_doublets=n_dbl, pct=pct, status="ok")
}

# Save CSV: barcode, shard, doublet_score, doublet_class
res_df <- data.frame(
  barcode       = colnames(sce),
  shard         = shard_vec,
  doublet_score = doublet_score,
  doublet_class = doublet_class
)
write.csv(res_df, OUT_CSV, row.names=FALSE)
cat(sprintf("\nResults CSV saved: %s\n", OUT_CSV))

# Print per-shard table
results_df <- do.call(rbind, shard_results)
cat("\n========== Per-shard results ==========\n")
print(results_df)

# Aggregate per-patient
results_df$patient <- ifelse(grepl("^Pt13", results_df$shard), "Pt13", "Pt14")
patient_agg <- aggregate(cbind(n_cells, n_doublets) ~ patient, data=results_df, sum, na.rm=TRUE)
patient_agg$pct <- round(patient_agg$n_doublets/patient_agg$n_cells*100, 2)
cat("\n========== Aggregated per patient ==========\n")
print(patient_agg)

# Plot
png(PLT_PATH, width=1400, height=500, res=150)
par(mfrow=c(1,2))
n_dbl_total <- sum(doublet_class == "doublet", na.rm=TRUE)
hist(doublet_score, breaks=60, col="steelblue", border="white",
     main=sprintf("GSE112271 per-shard\n%d/%d doublets (%.1f%%)",
                  n_dbl_total, length(doublet_score), n_dbl_total/length(doublet_score)*100),
     xlab="scDblFinder score")
abline(v=0.5, col="red", lty=2)

valid <- !is.na(doublet_score)
boxplot(doublet_score[valid] ~ shard_vec[valid],
        main="Score by shard", col="lightblue", ylab="scDblFinder score", las=2)
abline(h=0.5, col="red", lty=2)
dev.off()
cat(sprintf("Plot saved: %s\n", PLT_PATH))

cat("\nDONE.\n")
