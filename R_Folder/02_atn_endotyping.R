# Run from the repository root (the folder that contains Data/, R_Folder/ and Results/).
library(dplyr)

load("Results/final_preprocessed.RData")

# ---- Log-transform Biomarkers ----
final <- final %>%
  mutate(
    log_NfL = log(NfL),
    log_GFAP = log(GFAP),
    log_AB42_40_ratio = log(AB42_40_ratio),
    log_pTau181_recode = log(pTau181_recode)
  )

# ---- A/T/N Endotypes ----
# Same literature cutoffs as AnalysisReport/analysis_report.Rmd (this script used sample
# medians before, so its ATN groups did not match the report). See the report for the
# citations and the assay limitation.
final <- final %>%
  mutate(
    A = ifelse(AB42_40_ratio < 0.067, "A+", "A-"),
    T = ifelse(pTau181_recode > 2.2, "T+", "T-"),
    N = ifelse(NfL > 20, "N+", "N-"),
    ATN = paste(A, T, N, sep = "/")
  )

print(table(final$ATN))

save(final, file = "Results/final_atn.RData")
