library(pROC)
library(dplyr)

run_roc <- function(data, biomarker, outcome = "Dementia_IMP_2016",
                    case = "Dementia", control = "Normal") {
  
  # SEX and RACE_ETH are factors made in 01_preprocess.R (raw GENDER/RACE are numeric codes)
  vars <- c(outcome, biomarker, "PAGE", "SEX", "RACE_ETH", "SCHLYRS")
  df <- data[, vars] %>% na.omit()
  df <- df[df[[outcome]] %in% c(case, control), ]
  df[[outcome]] <- factor(df[[outcome]], levels = c(control, case))
  
  covariates <- "PAGE + SEX + RACE_ETH + SCHLYRS"
  fit <- glm(as.formula(paste(outcome, "~", biomarker, "+", covariates)),
             data = df, family = "binomial")
  # Covariates-only model on the same rows: the biomarker's value is the gain over it
  fit_base <- glm(as.formula(paste(outcome, "~", covariates)),
                  data = df, family = "binomial")
  
  roc_obj <- roc(response = df[[outcome]], predictor = predict(fit, type = "response"),
                 levels = c(control, case), direction = "<")
  roc_base <- roc(response = df[[outcome]], predictor = predict(fit_base, type = "response"),
                  levels = c(control, case), direction = "<")
  delta_p <- roc.test(roc_obj, roc_base, method = "delong", paired = TRUE)$p.value
  
  cat("\n=============================\n")
  cat("ROC for:", biomarker, "\n")
  cat("=============================\n")
  cat("AUC:", auc(roc_obj), " covariates only:", auc(roc_base),
      " DeLong p for the difference:", signif(delta_p, 3), "\n")
  
  best <- coords(roc_obj, "best", ret = c("threshold", "sensitivity", "specificity"))
  print(best)
  
  plot(roc_obj, main = paste("ROC Curve -", biomarker))
  
  return(list(model = fit, roc = roc_obj, auc = auc(roc_obj), best = best,
              base_auc = auc(roc_base), delta_p = delta_p))
}
