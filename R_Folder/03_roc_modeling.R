library(dplyr)
# Run from the repository root (the folder that contains Data/, R_Folder/ and Results/).
source("R_Folder/utils.R")

load("Results/final_atn.RData")

biomarkers <- c("log_NfL", "log_GFAP", "log_AB42_40_ratio", "log_pTau181_recode")

roc_results <- lapply(biomarkers, function(b) run_roc(final, b))
names(roc_results) <- biomarkers

save(roc_results, file = "Results/roc_results.RData")
