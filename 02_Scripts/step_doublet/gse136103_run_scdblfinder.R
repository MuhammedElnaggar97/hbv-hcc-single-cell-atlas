#!/usr/bin/env Rscript
# GSE136103 doublet re-check (scDblFinder step).
# Reads the Matrix-Market counts + per-capture labels exported by the Python step, runs
# scDblFinder PER CAPTURE (samples=), and writes per-cell + per-capture CSV summaries.
# R writes CSV only (project rule: R must never write .h5ad).
suppressMessages({library(scDblFinder); library(SingleCellExperiment); library(Matrix)})
set.seed(42)

OUT <- "05_Outputs/gse136103_doublet_recheck"
mat <- readMM(file.path(OUT, "counts_genes_x_cells.mtx"))      # genes x cells
mat <- as(mat, "CsparseMatrix")
cells <- read.csv(file.path(OUT, "cells.csv"), stringsAsFactors = FALSE)
stopifnot(ncol(mat) == nrow(cells))

sce <- SingleCellExperiment(assays = list(counts = mat))
sce <- scDblFinder(sce, samples = cells$capture, clusters = FALSE, verbose = FALSE)

cells$doublet_class <- as.character(sce$scDblFinder.class)
cells$doublet_score <- sce$scDblFinder.score
write.csv(cells, file.path(OUT, "gse136103_scdblfinder_percell.csv"), row.names = FALSE)

# per-capture summary
ncell <- aggregate(doublet_class ~ capture, cells, length)
ndbl  <- aggregate(doublet_class ~ capture, cells, function(x) sum(x == "doublet"))
summ  <- data.frame(capture = ncell$capture, n_cells = ncell$doublet_class,
                    n_doublet = ndbl$doublet_class)
summ$pct_doublet <- round(100 * summ$n_doublet / summ$n_cells, 2)
write.csv(summ, file.path(OUT, "gse136103_doublet_summary.csv"), row.names = FALSE)

cat(sprintf("\n==== GSE136103 scDblFinder (per capture) ====\nTOTAL: %d cells, %d doublets (%.2f%%)\n",
            nrow(cells), sum(cells$doublet_class == "doublet"),
            100 * mean(cells$doublet_class == "doublet")))
print(summ)
