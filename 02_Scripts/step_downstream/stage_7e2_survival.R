#!/usr/bin/env Rscript
# Stage 7e (step 2) — TCGA-LIHC overall-survival validation of the immunosuppression players.
# Continuous Cox (HR per z-score unit) + median-split log-rank + KM plots. BH-FDR across scores.
suppressMessages(library(survival))
BASE <- "/Users/muhammedelnaggar/Desktop/Master's/Master's edits file "
TC <- file.path(BASE, "05_Outputs/downstream/tcga")
tab <- read.csv(file.path(TC, "tcga_patient_table.csv"), row.names = 1, check.names = FALSE)
surv <- Surv(tab$OS_months, tab$OS_event)
cat("patients:", nrow(tab), "| deaths:", sum(tab$OS_event), "\n")

scores <- c("Treg_sig","Exhaustion_sig","TAM_M2_sig",
            "FOXP3","MIF","SPP1","TREM2","GDF15","LGALS9","CTLA4","PDCD1","HAVCR2","LAG3")
scores <- scores[scores %in% colnames(tab)]
res <- data.frame()
for (s in scores) {
  x <- tab[[s]]
  cx <- summary(coxph(surv ~ x))
  HR <- cx$coefficients[1, "exp(coef)"]; p_cox <- cx$coefficients[1, "Pr(>|z|)"]
  hi <- factor(ifelse(x > median(x, na.rm = TRUE), "high", "low"), levels = c("low","high"))
  sd <- survdiff(surv ~ hi); p_lr <- 1 - pchisq(sd$chisq, length(sd$n) - 1)
  HR_split <- summary(coxph(surv ~ hi))$coefficients[1, "exp(coef)"]
  res <- rbind(res, data.frame(score = s, HR_per_SD = round(HR,3), p_cox = signif(p_cox,3),
                               HR_high_vs_low = round(HR_split,3), p_logrank = signif(p_lr,3)))
}
res$FDR_cox <- signif(p.adjust(res$p_cox, "BH"), 3)
res <- res[order(res$p_cox), ]
write.csv(res, file.path(TC, "tcga_survival_results.csv"), row.names = FALSE)
cat("\n=== TCGA-LIHC overall survival (HR>1 = higher score -> worse survival) ===\n")
print(res, row.names = FALSE)

# KM plots for the 3 signatures + prior-run hits
dir.create(file.path(TC, "plots"), showWarnings = FALSE)
for (s in c("Treg_sig","Exhaustion_sig","TAM_M2_sig","SPP1","MIF")) {
  if (!s %in% colnames(tab)) next
  hi <- factor(ifelse(tab[[s]] > median(tab[[s]], na.rm = TRUE), "high", "low"), levels = c("low","high"))
  fit <- survfit(surv ~ hi)
  p_lr <- 1 - pchisq(survdiff(surv ~ hi)$chisq, 1)
  png(file.path(TC, "plots", paste0("km_", s, ".png")), width = 600, height = 520, res = 110)
  plot(fit, col = c("steelblue","firebrick"), lwd = 2, xlab = "Months", ylab = "Overall survival",
       main = sprintf("TCGA-LIHC: %s (log-rank p=%.3g)", s, p_lr))
  legend("topright", legend = c(paste0(s, " low"), paste0(s, " high")), col = c("steelblue","firebrick"), lwd = 2, bty = "n")
  dev.off()
}
cat("\nSTAGE 7e DONE\n")
