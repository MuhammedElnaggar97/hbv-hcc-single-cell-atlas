#!/usr/bin/env Rscript
# Stage 7c (step 2) — CellChat cell-cell communication: HBV-HCC tumor vs adjacent-normal.
# Reads the two full-gene h5ads built in 7c-1 (R reads h5ad only; writes go to CSV/RDS per CLAUDE.md).
# Runs CellChat per condition, merges, and extracts: interaction counts/strength, per-pathway strength
# (tumor vs normal), and the significant ligand-receptor pairs in each condition.

suppressMessages({ library(CellChat); library(Matrix) })
set.seed(42); options(stringsAsFactors = FALSE)
try(future::plan("sequential"), silent = TRUE)
options(future.globals.maxSize = 8 * 1024^3)

BASE <- "/Users/muhammedelnaggar/Desktop/Master's/Master's edits file "
IN  <- file.path(BASE, "05_Outputs/downstream/cellchat_input")
OUT <- file.path(BASE, "05_Outputs/downstream/cellchat"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

run_one <- function(cond) {
  cat("== loading", cond, "==\n")
  expr <- as(Matrix::readMM(file.path(IN, paste0(cond, "_matrix.mtx"))), "CsparseMatrix")
  rownames(expr) <- readLines(file.path(IN, paste0(cond, "_genes.txt")))
  colnames(expr) <- readLines(file.path(IN, paste0(cond, "_barcodes.txt")))
  meta0 <- read.csv(file.path(IN, paste0(cond, "_meta.csv")), row.names = 1, check.names = FALSE)
  lab  <- as.character(meta0$cellchat_label)
  keep <- names(which(table(lab) >= 10))        # drop tiny groups
  sel  <- lab %in% keep
  expr <- expr[, sel]
  meta <- data.frame(labels = factor(lab[sel]), row.names = colnames(expr))
  cat("  cells:", ncol(expr), "| groups:", nlevels(meta$labels), "\n")
  cc <- createCellChat(object = expr, meta = meta, group.by = "labels")
  cc@DB <- CellChatDB.human
  cc <- subsetData(cc)
  cc <- identifyOverExpressedGenes(cc)
  cc <- identifyOverExpressedInteractions(cc)
  cc <- computeCommunProb(cc, population.size = TRUE)
  cc <- filterCommunication(cc, min.cells = 10)
  cc <- computeCommunProbPathway(cc)
  cc <- aggregateNet(cc)
  cc
}

ccN <- run_one("Normal")
ccT <- run_one("Tumor")
saveRDS(ccN, file.path(OUT, "cellchat_Normal.rds"))
saveRDS(ccT, file.path(OUT, "cellchat_Tumor.rds"))

# per-condition significant L-R pairs
write.csv(subsetCommunication(ccN), file.path(OUT, "LR_Normal.csv"), row.names = FALSE)
write.csv(subsetCommunication(ccT), file.path(OUT, "LR_Tumor.csv"),  row.names = FALSE)

# overall interaction counts + strength
summ <- data.frame(
  condition = c("Normal", "Tumor"),
  n_interactions = c(sum(ccN@net$count), sum(ccT@net$count)),
  total_strength = c(sum(ccN@net$weight), sum(ccT@net$weight))
)
write.csv(summ, file.path(OUT, "compare_interactions.csv"), row.names = FALSE)
cat("\nInteractions: Normal", summ$n_interactions[1], "| Tumor", summ$n_interactions[2], "\n")

# merge + per-pathway strength (tumor vs normal)
ol <- list(Normal = ccN, Tumor = ccT)
merged <- mergeCellChat(ol, add.names = names(ol))
saveRDS(merged, file.path(OUT, "cellchat_merged.rds"))
rn <- tryCatch(rankNet(merged, mode = "comparison", stacked = TRUE, do.stat = TRUE, return.data = TRUE),
               error = function(e) NULL)
if (!is.null(rn)) {
  write.csv(rn$signaling.contribution, file.path(OUT, "pathway_strength_by_condition.csv"), row.names = FALSE)
  cat("wrote pathway_strength_by_condition.csv\n")
}

# plots
pdf(file.path(OUT, "cellchat_overview.pdf"), width = 11, height = 6)
try(print(compareInteractions(merged, show.legend = FALSE, group = c(1, 2))))
try(print(rankNet(merged, mode = "comparison", stacked = TRUE, do.stat = TRUE)))
dev.off()

cat("\nSTAGE 7c (CellChat) DONE\n")
