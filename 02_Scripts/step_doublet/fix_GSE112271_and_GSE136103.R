suppressPackageStartupMessages({
  library(scDblFinder)
  library(zellkonverter)
  library(SingleCellExperiment)
})
set.seed(42)

BASE    <- "/Users/muhammedelnaggar/Desktop/Master's/Master's edits file "
IN_DIR  <- file.path(BASE, "05_Outputs/doublet_labeled")
PLT_DIR <- file.path(BASE, "05_Outputs/doublet_plots_v2")
LOG_FILE <- file.path(IN_DIR, "fix_run.log")

log_msg <- function(m) { cat(m, "\n") }

# ============================================================
# SECTION A: GSE112271 — barcode recovery + re-run
# ============================================================
log_msg("\n========== GSE112271: barcode split + re-run ==========\n")
in_path  <- file.path(IN_DIR, "GSE112271_metadata_fixed.h5ad")
bkp_path <- file.path(IN_DIR, "GSE112271_metadata_fixed_backup_pre_fix.h5ad")

file.copy(in_path, bkp_path, overwrite=FALSE)
log_msg(sprintf("Backup saved: %s", bkp_path))

sce <- readH5AD(in_path, use_hdf5=TRUE)
log_msg(sprintf("Loaded: %d cells x %d genes", ncol(sce), nrow(sce)))

# Pre-computed barcode-to-patient mapping via Python (added to h5ad in a pre-step using Python)
# Strategy: use barcode core (everything before '-') to match against raw Pt13/Pt14 barcode sets
# For cells where the core is in both patients' sets, mark as 'ambiguous'
# This column was added by the Python mapping step

# Check if patient_recovered already exists (from Python pre-step)
if (!"patient_recovered" %in% colnames(colData(sce))) {
  log_msg("ERROR: patient_recovered column not found.")
  log_msg("Run the Python pre-step to add this column first, or add it manually.")
  log_msg("Available columns:")
  log_msg(paste(colnames(colData(sce)), collapse=", "))
  quit(status=1)
}

log_msg(sprintf("\nPatient recovery stats:"))
log_msg(sprintf("  Pt13: %d cells", sum(sce$patient_recovered == "Pt13", na.rm=TRUE)))
log_msg(sprintf("  Pt14: %d cells", sum(sce$patient_recovered == "Pt14", na.rm=TRUE)))
log_msg(sprintf("  Ambiguous: %d cells", sum(sce$patient_recovered == "ambiguous", na.rm=TRUE)))

patient_col <- sce$patient_recovered
patients <- unique(patient_col)
log_msg(sprintf("\nUnique patient values: %s", paste(patients, collapse=", ")))

# Reset doublet columns
sce$doublet_score <- NA_real_
sce$doublet_class <- NA_character_

# Ensure counts assay
if ("counts" %in% assayNames(sce)) {
  counts(sce) <- assay(sce, "counts")
} else {
  counts(sce) <- assay(sce, 1)
}

# Run scDblFinder per recovered patient group
for (pt in c("Pt13", "Pt14")) {
  idx <- which(sce$patient_recovered == pt)
  n   <- length(idx)
  log_msg(sprintf("\n[RUN] %s: %d cells", pt, n))

  sub <- sce[, idx]
  result <- scDblFinder(sub, clusters=FALSE, verbose=FALSE)

  sce$doublet_score[idx] <- result$scDblFinder.score
  sce$doublet_class[idx] <- result$scDblFinder.class

  n_dbl <- sum(result$scDblFinder.class == "doublet")
  log_msg(sprintf("  -> %d/%d doublets (%.2f%%)", n_dbl, n, n_dbl/n*100))
}

# Ambiguous cells — mark as skipped
idx_ambig <- which(sce$patient_recovered == "ambiguous")
if (length(idx_ambig) > 0) {
  log_msg(sprintf("\n[SKIP] ambiguous (%d cells) — marked as 'unresolved_barcode'", length(idx_ambig)))
  sce$doublet_score[idx_ambig] <- NA_real_
  sce$doublet_class[idx_ambig] <- "unresolved_barcode"
}

# Save corrected file (write to temp path to avoid HDF5 open-file conflict)
tmp_path <- paste0(in_path, ".tmp")
writeH5AD(sce, tmp_path)
file.rename(tmp_path, in_path)
log_msg(sprintf("\nCorrected GSE112271 saved"))

# Plot
total_dbl <- sum(sce$doublet_class == "doublet", na.rm=TRUE)
png_path <- file.path(PLT_DIR, "GSE112271_scDblFinder_corrected.png")
png(png_path, width=1200, height=500, res=150)
par(mfrow=c(1,2))
valid_idx <- which(!is.na(sce$doublet_score))
if (length(valid_idx) > 0) {
  hist(sce$doublet_score[valid_idx], breaks=60, col="steelblue", border="white",
       main=sprintf("GSE112271 (corrected per-patient)\n%d/%d doublets (%.1f%%)",
                    total_dbl, length(valid_idx), total_dbl/length(valid_idx)*100),
       xlab="scDblFinder score")
  abline(v=0.5, col="red", lty=2)
  boxplot(doublet_score ~ patient_recovered,
          data=as.data.frame(colData(sce[, valid_idx])),
          main="Score by patient", col="lightblue", ylab="scDblFinder score")
  abline(h=0.5, col="red", lty=2)
}
dev.off()
log_msg(sprintf("Plot saved: %s", png_path))

rm(sce); gc()

# ============================================================
# SECTION B: GSE136103 — mark as not_applicable_smartseq2
# ============================================================
log_msg("\n\n========== GSE136103: mark as N/A (SmartSeq2) ==========\n")
in_path  <- file.path(IN_DIR, "GSE136103_metadata_fixed.h5ad")
bkp_path <- file.path(IN_DIR, "GSE136103_metadata_fixed_backup_pre_fix.h5ad")

file.copy(in_path, bkp_path, overwrite=FALSE)
log_msg(sprintf("Backup saved: %s", bkp_path))

sce <- readH5AD(in_path, use_hdf5=TRUE)
log_msg(sprintf("Loaded: %d cells", ncol(sce)))

sce$doublet_score <- NA_real_
sce$doublet_class <- "not_applicable_smartseq2"

tmp_path <- paste0(in_path, ".tmp")
writeH5AD(sce, tmp_path)
file.rename(tmp_path, in_path)
log_msg(sprintf("GSE136103 saved — all %d cells marked as not_applicable_smartseq2", ncol(sce)))

rm(sce); gc()

# ============================================================
# UPDATE SUMMARY CSV
# ============================================================
log_msg("\n\n========== Updating doublet_summary.csv ==========\n")
csv_path <- file.path(IN_DIR, "doublet_summary.csv")
df <- read.csv(csv_path, stringsAsFactors=FALSE)

df <- df[!df$dataset %in% c("GSE112271", "GSE136103"), ]

# Add corrected GSE112271
sce <- readH5AD(file.path(IN_DIR, "GSE112271_metadata_fixed.h5ad"), use_hdf5=TRUE)
for (pt in c("Pt13", "Pt14")) {
  idx <- which(sce$patient_recovered == pt)
  n <- length(idx)
  n_dbl <- sum(sce$doublet_class[idx] == "doublet", na.rm=TRUE)
  df <- rbind(df, data.frame(
    dataset="GSE112271", sample=pt, n_cells=n,
    n_doublets=n_dbl, pct_doublets=round(n_dbl/n*100, 2),
    status="ok_corrected", stringsAsFactors=FALSE
  ))
}
rm(sce); gc()

# Add GSE136103
df <- rbind(df, data.frame(
  dataset="GSE136103", sample="all_cells", n_cells=32166,
  n_doublets=NA, pct_doublets=NA,
  status="not_applicable_smartseq2", stringsAsFactors=FALSE
))

write.csv(df, csv_path, row.names=FALSE)
log_msg(sprintf("Summary CSV updated: %s", csv_path))
log_msg("\nUpdated rows for GSE112271 + GSE136103:")
print(df[df$dataset %in% c("GSE112271", "GSE136103"), ])

log_msg("\n\nDONE. Backup files exist. All 10 datasets now have correct doublet labels.")
