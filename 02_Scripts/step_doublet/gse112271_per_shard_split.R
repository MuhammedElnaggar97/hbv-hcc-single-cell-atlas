suppressPackageStartupMessages({
  library(scDblFinder)
  library(zellkonverter)
  library(SingleCellExperiment)
  library(Matrix)
})
set.seed(42)

BASE    <- "/Users/muhammedelnaggar/Desktop/Master's/Master's edits file "
IN_DIR  <- file.path(BASE, "05_Outputs/doublet_labeled")
PLT_DIR <- file.path(BASE, "05_Outputs/doublet_plots_v2")
RAW_DIR <- file.path(BASE, "01_Datasets/SC-HCC-GSE112271")

shard_paths <- list(
  Pt13.a = file.path(RAW_DIR, "GSM3064818_Pt13.a_barcodes.tsv.gz"),
  Pt13.b = file.path(RAW_DIR, "GSM3064819_Pt13.b_barcodes.tsv.gz"),
  Pt13.c = file.path(RAW_DIR, "GSM3064820_Pt13.c_barcodes.tsv.gz"),
  Pt14.a = file.path(RAW_DIR, "GSM3064821_Pt14.a_barcodes.tsv.gz"),
  Pt14.b = file.path(RAW_DIR, "GSM3064822_Pt14.b_barcodes.tsv.gz"),
  Pt14.c = file.path(RAW_DIR, "GSM3064823_Pt14.c_barcodes.tsv.gz"),
  Pt14.d = file.path(RAW_DIR, "GSM3064824_Pt14.d_barcodes.tsv.gz")
)

cat("\n========== Shard file paths ==========\n")
for (sh in names(shard_paths)) {
  ex <- file.exists(shard_paths[[sh]])
  cat(sprintf("%s: %s [exists=%s]\n", sh, shard_paths[[sh]], ex))
  if (!ex) { cat("ABORT: missing shard file\n"); quit(status=1) }
}

# Load h5ad
in_path  <- file.path(IN_DIR, "GSE112271_metadata_fixed.h5ad")
bkp_path <- file.path(IN_DIR, "GSE112271_metadata_fixed_backup_pre_shard_fix.h5ad")
if (!file.exists(bkp_path)) {
  file.copy(in_path, bkp_path, overwrite=FALSE)
  cat(sprintf("\nBackup: %s\n", bkp_path))
} else {
  cat(sprintf("\nBackup already exists at %s — keeping existing backup.\n", bkp_path))
}

cat("\nLoading h5ad...\n")
sce <- readH5AD(in_path, use_hdf5=TRUE)
cat(sprintf("Loaded: %d cells x %d genes\n", ncol(sce), nrow(sce)))

# Build shard barcode sets (use 16bp core, strip any -1)
shard_sets <- list()
cat("\nReading raw shard barcodes:\n")
for (sh in names(shard_paths)) {
  bc <- readLines(gzfile(shard_paths[[sh]]))
  bc <- gsub("-1$", "", bc)
  shard_sets[[sh]] <- bc
  cat(sprintf("  %s: %d raw barcodes\n", sh, length(bc)))
}

# Map h5ad barcodes -> shard
h5_barcodes <- colnames(sce)
h5_cores    <- gsub("-1$", "", h5_barcodes)

cat("\nMatching h5ad barcodes to shards (this can take a moment)...\n")
match_mat <- sapply(shard_sets, function(s) h5_cores %in% s)
n_hits <- rowSums(match_mat)

shard_assignment <- rep(NA_character_, length(h5_cores))
single_idx <- which(n_hits == 1)
ambig_idx  <- which(n_hits > 1)
unmap_idx  <- which(n_hits == 0)

# Single-match assignment
if (length(single_idx) > 0) {
  shard_assignment[single_idx] <- colnames(match_mat)[apply(match_mat[single_idx, , drop=FALSE], 1, which.max)]
}
shard_assignment[ambig_idx]  <- "ambiguous"

cat("\nShard assignment results:\n")
print(table(shard_assignment, useNA="always"))
cat(sprintf("Unmapped: %d\n", length(unmap_idx)))

# Save mapping CSV
mapping_df <- data.frame(
  barcode = h5_barcodes,
  shard   = shard_assignment,
  patient = ifelse(grepl("^Pt13", shard_assignment), "Pt13",
            ifelse(grepl("^Pt14", shard_assignment), "Pt14", shard_assignment))
)
write.csv(mapping_df, file.path(IN_DIR, "GSE112271_barcode_to_shard.csv"), row.names=FALSE)
cat("Mapping CSV saved.\n")

# Sanity gate
if (length(unmap_idx) / length(h5_cores) > 0.01) {
  cat(sprintf("[ERROR] %d cells (%.2f%%) unmapped. Aborting.\n",
              length(unmap_idx), length(unmap_idx)/length(h5_cores)*100))
  quit(status=1)
}

# Write shard column + reset doublet results
sce$shard_recovered <- shard_assignment
sce$doublet_score <- NA_real_
sce$doublet_class <- NA_character_

# Ensure counts assay
if ("counts" %in% assayNames(sce)) {
  counts(sce) <- assay(sce, "counts")
} else {
  counts(sce) <- assay(sce, 1)
}

# Run scDblFinder per shard
shard_results <- list()
for (sh in names(shard_paths)) {
  idx <- which(sce$shard_recovered == sh)
  n   <- length(idx)
  cat(sprintf("\n[RUN] %s: %d cells\n", sh, n))

  if (n < 50) {
    cat("  SKIP - too small\n")
    sce$doublet_class[idx] <- "skipped_too_small"
    shard_results[[sh]] <- data.frame(shard=sh, n_cells=n, n_doublets=NA, pct=NA, status="skipped_too_small")
    next
  }

  sub <- sce[, idx]
  result <- tryCatch(
    scDblFinder(sub, clusters=FALSE, verbose=FALSE),
    error = function(e) { cat(sprintf("  ERROR: %s\n", e$message)); NULL }
  )
  if (is.null(result)) {
    sce$doublet_class[idx] <- "error"
    shard_results[[sh]] <- data.frame(shard=sh, n_cells=n, n_doublets=NA, pct=NA, status="error")
    next
  }

  sce$doublet_score[idx] <- result$scDblFinder.score
  sce$doublet_class[idx] <- result$scDblFinder.class

  n_dbl <- sum(result$scDblFinder.class == "doublet")
  pct <- round(n_dbl/n*100, 2)
  cat(sprintf("  -> %d/%d doublets (%.2f%%)\n", n_dbl, n, pct))

  shard_results[[sh]] <- data.frame(shard=sh, n_cells=n, n_doublets=n_dbl, pct=pct, status="ok")
}

# Handle ambiguous
amb_idx <- which(sce$shard_recovered == "ambiguous")
if (length(amb_idx) > 0) {
  sce$doublet_class[amb_idx] <- "ambiguous"
  cat(sprintf("\nAmbiguous cells (%d) marked 'ambiguous' - excluded from filtering.\n", length(amb_idx)))
}

# Save corrected file
cat("\nSaving corrected h5ad...\n")
writeH5AD(sce, in_path)
cat(sprintf("Saved: %s\n", in_path))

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
png(file.path(PLT_DIR, "GSE112271_scDblFinder_per_shard.png"), width=1400, height=500, res=150)
par(mfrow=c(1,2))
n_dbl_total <- sum(sce$doublet_class == "doublet", na.rm=TRUE)
hist(sce$doublet_score, breaks=60, col="steelblue", border="white",
     main=sprintf("GSE112271 per-shard\n%d/%d doublets (%.1f%%)",
                  n_dbl_total, ncol(sce), n_dbl_total/ncol(sce)*100),
     xlab="scDblFinder score")
abline(v=0.5, col="red", lty=2)

valid <- !is.na(sce$doublet_score)
boxplot(sce$doublet_score[valid] ~ sce$shard_recovered[valid],
        main="Score by shard", col="lightblue", ylab="scDblFinder score", las=2)
abline(h=0.5, col="red", lty=2)
dev.off()
cat("\nPlot saved.\n")

# Update summary CSV
csv_path <- file.path(IN_DIR, "doublet_summary.csv")
df <- read.csv(csv_path, stringsAsFactors=FALSE)
df <- df[df$dataset != "GSE112271", ]
new_rows <- data.frame(
  dataset = "GSE112271",
  sample  = results_df$shard,
  n_cells = results_df$n_cells,
  n_doublets = results_df$n_doublets,
  pct_doublets = results_df$pct,
  threshold = NA,
  status = "ok_per_shard"
)
df <- rbind(df, new_rows)
write.csv(df, csv_path, row.names=FALSE)
cat("Summary CSV updated.\n")

cat("\nDONE.\n")
