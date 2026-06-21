#!/usr/bin/env Rscript
# Stage 7d (step 2) — paired pseudobulk DEG (tumor vs adjacent-normal) with edgeR.
# Design ~ patient + tissue (paired/blocked on patient). Output: ranked DEG + immunosuppression genes.
suppressMessages(library(edgeR))
BASE <- "/Users/muhammedelnaggar/Desktop/Master's/Master's edits file "
DEG <- file.path(BASE, "05_Outputs/downstream/deg")

counts <- read.csv(file.path(DEG, "pseudobulk_counts.csv"), row.names = 1, check.names = FALSE)
samp <- read.csv(file.path(DEG, "pseudobulk_samples.csv"), stringsAsFactors = FALSE)
samp <- samp[match(colnames(counts), samp$sample), ]
patient <- factor(samp$patient)
tissue  <- factor(samp$tissue, levels = c("Normal", "Tumor"))
cat("samples:", ncol(counts), "| patients:", nlevels(patient), "| tissue:", table(tissue)["Tumor"], "T /", table(tissue)["Normal"], "N\n")

y <- DGEList(counts = as.matrix(counts))
design <- model.matrix(~ patient + tissue)
keep <- filterByExpr(y, design)
y <- y[keep, , keep.lib.sizes = FALSE]
cat("genes after filter:", nrow(y), "\n")
y <- calcNormFactors(y)
y <- estimateDisp(y, design)
fit <- glmQLFit(y, design)
qlf <- glmQLFTest(fit, coef = "tissueTumor")
res <- topTags(qlf, n = Inf)$table
res$gene <- rownames(res)
write.csv(res, file.path(DEG, "deg_tumor_vs_normal.csv"), row.names = FALSE)

sig <- subset(res, FDR < 0.05)
cat(sprintf("\nSignificant (FDR<0.05): %d  (up in tumor %d, down %d)\n",
            nrow(sig), sum(sig$logFC > 0), sum(sig$logFC < 0)))
cat("\n== Top 15 UP in tumor ==\n");   print(head(res[order(-res$logFC), c("gene","logFC","FDR")], 15))
cat("\n== Top 15 DOWN in tumor ==\n"); print(head(res[order(res$logFC),  c("gene","logFC","FDR")], 15))

immuno <- c("FOXP3","CTLA4","IL2RA","TIGIT","MIF","LGALS9","GDF15","CD163","SPP1","TREM2","MRC1",
            "PDCD1","LAG3","HAVCR2","TOX","IDO1","CD274","TGFB1","ENTPD1")
cat("\n== Immunosuppression genes (tumor vs normal) ==\n")
print(res[res$gene %in% immuno, c("gene","logFC","FDR")])
cat("\nSTAGE 7d (edgeR) DONE\n")
