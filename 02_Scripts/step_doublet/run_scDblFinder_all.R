suppressPackageStartupMessages({
  library(scDblFinder)
  library(zellkonverter)
  library(SingleCellExperiment)
})
set.seed(42)

BASE    <- "/Users/muhammedelnaggar/Desktop/Master's/Master's edits file "
IN_DIR  <- file.path(BASE, "05_Outputs/qc_passed")
OUT_DIR <- file.path(BASE, "05_Outputs/doublet_labeled")
PLT_DIR <- file.path(BASE, "05_Outputs/doublet_plots_v2")
LOG_FILE <- file.path(OUT_DIR, "scDblFinder_run.log")

dir.create(OUT_DIR, showWarnings = FALSE)
dir.create(PLT_DIR, showWarnings = FALSE)

h5ad_files <- c(
  "GSE156625_metadata_fixed.h5ad",
  "GSE282701_metadata_fixed.h5ad",
  "GSE282701_nonB_HCC.h5ad"
)

MIN_CELLS <- 50

# Determine if partial re-run
csv_path <- file.path(OUT_DIR, "doublet_summary.csv")
initial_log_str <- ifelse(file.exists(LOG_FILE), paste0("\n=== CONTINUED RUN ", Sys.time(), " ===\n"), "")

log_lines <- initial_log_str
summary_rows <- list()

log_msg <- function(msg) {
  cat(msg, "\n")
  log_lines <<- c(log_lines, msg)
}

existing_summary <- NULL
if (file.exists(csv_path)) {
  existing_summary <- tryCatch(read.csv(csv_path, stringsAsFactors=FALSE), error=function(e) NULL)
}

# Map dataset names to their sample/patient column names
sample_col_map <- list(
  "GSE112271_metadata_fixed.h5ad" = "patient_id",
  "GSE124395_metadata_fixed.h5ad" = "tissue_type",
  "GSE129933_metadata_fixed.h5ad" = NA,
  "GSE136103_metadata_fixed.h5ad" = NA,
  "GSE140228_metadata_fixed.h5ad" = "Donor",
  "GSE149614_metadata_fixed.h5ad" = "patient",
  "GSE151530_metadata_fixed.h5ad" = "sample_id",
  "GSE156625_metadata_fixed.h5ad" = "patient_id",
  "GSE282701_metadata_fixed.h5ad" = "patient_id",
  "GSE282701_nonB_HCC.h5ad" = "patient_id"
)

for (fname in h5ad_files) {
  dataset <- sub("_metadata_fixed\\.h5ad$|_nonB_HCC\\.h5ad$|\\.h5ad$", "", fname)
  log_msg(sprintf("\n========== %s ==========", dataset))

  in_path  <- file.path(IN_DIR, fname)
  out_path <- file.path(OUT_DIR, fname)

  log_msg(sprintf("Loading %s ...", fname))
  sce <- tryCatch(
    readH5AD(in_path, use_hdf5 = TRUE),
    error = function(e) { log_msg(sprintf("ERROR loading: %s", e$message)); NULL }
  )
  if (is.null(sce)) next

  log_msg(sprintf("Shape: %d cells x %d genes", ncol(sce), nrow(sce)))
  log_msg(sprintf("Assays: %s", paste(assayNames(sce), collapse=", ")))

  if ("counts" %in% assayNames(sce)) {
    counts(sce) <- assay(sce, "counts")
    log_msg("Using 'counts' layer as count matrix")
  } else {
    counts(sce) <- assay(sce, 1)
    log_msg(sprintf("No 'counts' layer \u2014 using first assay: %s", assayNames(sce)[1]))
  }

  # Map sample column
  sample_col <- sample_col_map[[fname]]
  if (is.na(sample_col)) {
    log_msg("No sample-level column available. Running scDblFinder on the whole dataset as one batch.")
    sce$sample_id <- "all_cells"
  } else if (!sample_col %in% colnames(colData(sce))) {
    log_msg(sprintf("WARNING: mapped column '%s' not found. Available: %s",
                    sample_col, paste(colnames(colData(sce)), collapse=", ")))
    log_msg("Running scDblFinder on the whole dataset as one batch.")
    sce$sample_id <- "all_cells"
  } else {
    sce$sample_id <- as.character(colData(sce)[[sample_col]])
    log_msg(sprintf("Using column '%s' as sample_id (%d unique values)", sample_col,
                    length(unique(sce$sample_id))))
  }

  samples <- unique(sce$sample_id)
  log_msg(sprintf("Samples (%d): %s", length(samples), paste(samples, collapse=", ")))

  sce$doublet_score <- NA_real_
  sce$doublet_class <- NA_character_

  dataset_summary <- list()

  for (samp in samples) {
    idx  <- which(sce$sample_id == samp)
    n    <- length(idx)
    sub  <- sce[, idx]

    if (n < MIN_CELLS) {
      log_msg(sprintf("  [SKIP] %s: only %d cells (< %d minimum)", samp, n, MIN_CELLS))
      sce$doublet_score[idx] <- NA_real_
      sce$doublet_class[idx] <- "skipped_too_small"
      dataset_summary[[samp]] <- data.frame(
        dataset=dataset, sample=samp, n_cells=n,
        n_doublets=NA, pct_doublets=NA, threshold=NA, status="skipped_too_small",
        stringsAsFactors=FALSE
      )
      next
    }

    log_msg(sprintf("  [RUN] %s: %d cells", samp, n))
    result <- tryCatch({
      scDblFinder(sub, clusters=FALSE, verbose=FALSE)
    }, error=function(e) {
      log_msg(sprintf("    ERROR: %s", e$message))
      NULL
    })

    if (is.null(result)) {
      sce$doublet_class[idx] <- "error"
      dataset_summary[[samp]] <- data.frame(
        dataset=dataset, sample=samp, n_cells=n,
        n_doublets=NA, pct_doublets=NA, threshold=NA, status="error",
        stringsAsFactors=FALSE
      )
      next
    }

    sce$doublet_score[idx] <- result$scDblFinder.score
    sce$doublet_class[idx] <- result$scDblFinder.class

    n_dbl <- sum(result$scDblFinder.class == "doublet")
    pct   <- round(n_dbl / n * 100, 2)
    log_msg(sprintf("    -> %d/%d doublets (%.2f%%)", n_dbl, n, pct))

    dataset_summary[[samp]] <- data.frame(
      dataset=dataset, sample=samp, n_cells=n,
      n_doublets=n_dbl, pct_doublets=pct,
      threshold=NA, status="ok",
      stringsAsFactors=FALSE
    )
  }

  log_msg(sprintf("Saving labeled file to %s ...", out_path))
  writeH5AD(sce, out_path)
  log_msg("Saved.")

  valid_idx <- which(!is.na(sce$doublet_score))
  if (length(valid_idx) > 0) {
    scores <- sce$doublet_score[valid_idx]
    calls  <- sce$doublet_class[valid_idx]
    n_dbl_total  <- sum(calls == "doublet", na.rm=TRUE)

    plt_path <- file.path(PLT_DIR, sprintf("%s_scDblFinder.png", dataset))
    png(plt_path, width=1200, height=500, res=150)
    par(mfrow=c(1,2))
    hist(scores, breaks=60, col="steelblue", border="white",
         main=sprintf("%s\n%d/%d doublets (%.1f%%)", dataset, n_dbl_total, length(scores), n_dbl_total/length(scores)*100),
         xlab="scDblFinder score")
    abline(v=0.5, col="red", lty=2)
    boxplot(doublet_score ~ sample_id, data=as.data.frame(colData(sce[, valid_idx])),
            main="Score by sample", xlab="", ylab="scDblFinder score",
            col="lightblue", las=2, cex.axis=0.7)
    abline(h=0.5, col="red", lty=2)
    dev.off()
    log_msg(sprintf("Plot saved: %s", plt_path))
  }

  summary_rows <- c(summary_rows, dataset_summary)

  rm(sce); gc()
}

new_rows <- do.call(rbind, summary_rows)
if (!is.null(existing_summary)) {
  summary_df <- rbind(existing_summary, new_rows)
} else {
  summary_df <- new_rows
}
csv_path <- file.path(OUT_DIR, "doublet_summary.csv")
write.csv(summary_df, csv_path, row.names=FALSE)
log_msg(sprintf("\n\nSummary CSV saved to %s", csv_path))
log_msg(sprintf("Total samples in CSV: %d", nrow(summary_df)))
log_msg(sprintf("Samples OK: %d", sum(summary_df$status == "ok", na.rm=TRUE)))
log_msg(sprintf("Samples skipped (too small): %d", sum(summary_df$status == "skipped_too_small", na.rm=TRUE)))
log_msg(sprintf("Samples errored: %d", sum(summary_df$status == "error", na.rm=TRUE)))
log_msg("\nFull summary:")
print(summary_df)

writeLines(log_lines, LOG_FILE)
log_msg(sprintf("Log written to %s", LOG_FILE))
