# Cross-check AMRvalid metrics against independent implementations
#
# Compares ROC-AUC and its DeLong interval with pROC, and threshold metrics,
# Brier score and log loss with yardstick, on simulated predictions.
# Writes paper/data/validation.csv, which the article reads.
#
# Run from the package root:
#   Rscript paper/scripts/validation.R

for (p in c("pROC", "yardstick")) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p, repos = "https://cloud.r-project.org")
}
suppressMessages(library(AMRvalid))

sim <- amr_simulate(n_lineages = 40, isolates_per_lineage = 25, external_lineages = 40, seed = 7,
                    return_distances = FALSE)
x <- amr_import_predictions(sim$predictions)
models <- sort(unique(x$model_id))
threshold <- 0.5

rows <- list()
add <- function(model, metric, amrvalid, reference, implementation) {
  rows[[length(rows) + 1]] <<- data.frame(model = model, metric = metric, amrvalid = amrvalid,
                                          reference = reference, implementation = implementation,
                                          abs_difference = abs(amrvalid - reference))
}

for (m in models) {
  sub <- x[x$model_id == m & x$dataset_id == "external", ]
  ours <- as.data.frame(amr_metrics(sub, threshold = threshold, split = NULL))
  get <- function(metric, col = "estimate") ours[ours$metric == metric, col]
  truth <- factor(as.character(sub$truth), levels = c("R", "S"))
  prob <- sub$probability
  pred <- factor(ifelse(prob >= threshold, "R", "S"), levels = c("R", "S"))

  r <- pROC::roc(response = truth, predictor = prob, levels = c("S", "R"), direction = "<", quiet = TRUE)
  ci <- as.numeric(pROC::ci.auc(r, method = "delong"))
  add(m, "roc_auc", get("roc_auc"), ci[2], "pROC")
  add(m, "roc_auc_lower", get("roc_auc", "lower"), ci[1], "pROC (DeLong)")
  add(m, "roc_auc_upper", get("roc_auc", "upper"), ci[3], "pROC (DeLong)")

  df <- data.frame(truth = truth, pred = pred, R = prob)
  ys <- list(sensitivity = yardstick::sens_vec, specificity = yardstick::spec_vec,
             ppv = yardstick::ppv_vec, npv = yardstick::npv_vec, mcc = yardstick::mcc_vec,
             f1 = yardstick::f_meas_vec, accuracy = yardstick::accuracy_vec)
  for (metric in names(ys)) {
    add(m, metric, get(metric), ys[[metric]](df$truth, df$pred, event_level = "first"), "yardstick")
  }
  add(m, "brier", get("brier"), yardstick::brier_class_vec(df$truth, df$R, event_level = "first"), "yardstick")
  add(m, "log_loss", get("log_loss"), yardstick::mn_log_loss_vec(df$truth, df$R, event_level = "first"), "yardstick")
}

out <- do.call(rbind, rows)
dir.create(file.path("paper", "data"), showWarnings = FALSE)
utils::write.csv(out, file.path("paper", "data", "validation.csv"), row.names = FALSE)
cat("Compared", nrow(out), "values for", length(models), "predictors.\n")
cat("Largest absolute difference:", format(max(out$abs_difference), digits = 3), "\n")
print(aggregate(abs_difference ~ implementation + metric, data = out, FUN = max), digits = 3)
cat("pROC", as.character(utils::packageVersion("pROC")), "| yardstick",
    as.character(utils::packageVersion("yardstick")), "\n")
