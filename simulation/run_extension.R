# AMRvalid simulation study: extension
#
# Follows up the main study (run_study.R) with four questions:
#   A. Does lineage-bootstrap coverage approach the nominal 95% as the number
#      of test lineages grows (8, 20, 50)?
#   B. Do the conclusions hold for a realistic learner that can pick up
#      spurious lineage associations (ridge logistic regression on the
#      causal marker plus lineage-specific accessory genes)?
#   C. Do they hold for a susceptibility-testing metric (very major error
#      rate at a probability threshold of 0.5) as well as for ROC-AUC?
#   D. Are the results sensitive to the number of bootstrap replicates
#      (B = 1000 versus B = 200)?
#
# All designs here are lineage-held-out: the internal test set consists of
# whole lineages not used for training. The estimand is performance on new
# lineages from the same population, estimated by the performance on 200
# external lineages never used for training.
#
# Usage (from the package root):
#   Rscript simulation/run_extension.R [replicates] [cores] [B]
# Defaults: 200 replicates, all but one core, B = 200.
# Outputs go to simulation/results/extension/.

args <- commandArgs(trailingOnly = TRUE)
replicates <- if (length(args) >= 1) as.integer(args[1]) else 200L
cores <- if (length(args) >= 2) as.integer(args[2]) else max(1L, parallel::detectCores() - 1L)
B <- if (length(args) >= 3) as.integer(args[3]) else 200L
B_check <- 1000L

if (file.exists("DESCRIPTION") && requireNamespace("pkgload", quietly = TRUE)) {
  suppressMessages(pkgload::load_all(".", quiet = TRUE))
} else {
  library(AMRvalid)
}

out_dir <- file.path("simulation", "results", "extension")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

settings <- list(isolates_per_lineage = 25, external_lineages = 200, marker_effect = 3,
                 lineage_sd = 1.5, intercept = -1.5, test_fraction = 0.2, k = 5,
                 n_accessory = 30, accessory_flip = 0.05, ridge_lambda = 1, threshold = 0.5)
# Development lineages; with test_fraction = 0.2 this gives 8, 20 and 50 test lineages.
sizes <- c(40L, 100L, 250L)

# Ridge-penalised logistic regression by iteratively reweighted least squares.
ridge_logit <- function(X, y, lambda) {
  X1 <- cbind(1, X)
  pen <- diag(c(0, rep(lambda, ncol(X))))
  beta <- rep(0, ncol(X1))
  for (i in 1:50) {
    p <- stats::plogis(drop(X1 %*% beta))
    w <- p * (1 - p)
    step <- solve(crossprod(X1, X1 * w) + pen, crossprod(X1, y - p) - pen %*% beta)
    beta <- beta + drop(step)
    if (max(abs(step)) < 1e-8) break
  }
  beta
}

# Accessory genes: each lineage has its own presence/absence profile, and each
# isolate differs from its lineage profile at a small fraction of genes. The
# genes carry no causal effect; they only identify lineages.
accessory_genes <- function(lineage, n_genes, flip) {
  lins <- unique(lineage)
  profile <- matrix(stats::rbinom(length(lins) * n_genes, 1, 0.5), nrow = length(lins),
                    dimnames = list(lins, NULL))
  g <- profile[lineage, , drop = FALSE]
  flips <- matrix(stats::rbinom(length(g), 1, flip), nrow = nrow(g))
  abs(g - flips)
}

metric_ci <- function(x, group, seed, B) {
  b <- as.data.frame(amr_bootstrap(x, resample_by = group, B = B, threshold = settings$threshold,
                                   split = NULL, seed = seed))
  out <- list()
  for (m in c("roc_auc", "very_major_error")) {
    r <- b[b$metric == m, ]
    out[[m]] <- c(lower = r$lower, upper = r$upper, n_groups = r$n_groups)
  }
  out
}

metric_values <- function(x) {
  auc <- amr_metrics(x, split = NULL)
  vme <- amr_ast_agreement(x, threshold = settings$threshold, split = NULL)
  c(roc_auc = auc$estimate[auc$metric == "roc_auc"],
    very_major_error = vme$estimate[vme$metric == "very_major_error"])
}

one_replicate <- function(r, n_dev, B, study) {
  seed <- 1e6 * match(n_dev, sizes) + r
  sim <- amr_simulate(n_lineages = n_dev, isolates_per_lineage = settings$isolates_per_lineage,
                      external_lineages = settings$external_lineages,
                      marker_effect = settings$marker_effect, lineage_sd = settings$lineage_sd,
                      intercept = settings$intercept, test_fraction = settings$test_fraction,
                      k = settings$k, return_distances = FALSE, seed = seed)
  iso <- sim$isolates
  set.seed(seed + 500000)
  genes <- accessory_genes(iso$lineage, settings$n_accessory, settings$accessory_flip)
  X <- cbind(marker = iso$marker, genes)
  rownames(X) <- iso$isolate_id

  # Ridge learner, trained on the same training isolates as the lineage design
  train_ids <- sim$train_manifest$isolate_id[sim$train_manifest$model_id == "marker/lineage"]
  y <- as.integer(iso$truth[match(train_ids, iso$isolate_id)] == "R")
  beta <- ridge_logit(X[train_ids, , drop = FALSE], y, settings$ridge_lambda)
  base <- sim$predictions[sim$predictions$model_id == "marker/lineage", ]
  ridge <- base
  ridge$model_id <- "ridge/lineage"
  ridge$probability <- stats::plogis(drop(cbind(1, X[ridge$isolate_id, , drop = FALSE]) %*% beta))
  preds <- rbind(sim$predictions[sim$predictions$model_id %in% c("knn/lineage", "marker/lineage"), ], ridge)
  x <- amr_import_predictions(preds)

  rows <- list()
  models <- c("knn/lineage", "marker/lineage", "ridge/lineage")
  for (model in models) {
    mseed <- 1e8 * (study == "bcheck") + 1e4 * match(n_dev, sizes) * 1000 + 100 * r + match(model, models)
    internal <- x[x$model_id == model & x$dataset_id == "internal", ]
    external <- x[x$model_id == model & x$dataset_id == "external", ]
    truth <- metric_values(external)
    est <- metric_values(internal)
    ci_iso <- metric_ci(internal, "isolate_id", mseed + 1, B)
    ci_lin <- metric_ci(internal, "lineage", mseed + 2, B)
    for (m in names(truth)) {
      rows[[length(rows) + 1]] <- data.frame(
        study = study, n_dev_lineages = n_dev, replicate = r, B = B,
        predictor = sub("/.*", "", model), metric = m,
        internal = est[[m]], truth = truth[[m]],
        iso_lower = ci_iso[[m]][["lower"]], iso_upper = ci_iso[[m]][["upper"]],
        lin_lower = ci_lin[[m]][["lower"]], lin_upper = ci_lin[[m]][["upper"]],
        n_test_lineages = ci_lin[[m]][["n_groups"]], n_test_isolates = nrow(internal),
        stringsAsFactors = FALSE
      )
    }
  }
  do.call(rbind, rows)
}

run_cells <- function(n_dev, B, study) {
  run <- function(r) tryCatch(one_replicate(r, n_dev, B, study), error = function(e) {
    message("replicate ", r, " failed: ", conditionMessage(e)); NULL
  })
  res <- if (cores > 1 && .Platform$OS.type == "unix") {
    parallel::mclapply(seq_len(replicates), run, mc.cores = cores, mc.preschedule = FALSE)
  } else {
    lapply(seq_len(replicates), run)
  }
  out <- do.call(rbind, res)
  cat(sprintf("  %-7s %3d development lineages, B = %4d: %d rows\n", study, n_dev, B, nrow(out)))
  out
}

started <- Sys.time()
cat("Extension:", replicates, "replicates on", cores, "core(s)\n")
reps <- do.call(rbind, c(
  lapply(sizes, run_cells, B = B, study = "lineages"),
  list(run_cells(sizes[1], B_check, "bcheck"))
))
reps$iso_covers <- reps$iso_lower <= reps$truth & reps$truth <= reps$iso_upper
reps$lin_covers <- reps$lin_lower <= reps$truth & reps$truth <= reps$lin_upper
reps$iso_width <- reps$iso_upper - reps$iso_lower
reps$lin_width <- reps$lin_upper - reps$lin_lower
reps$error <- reps$internal - reps$truth
utils::write.csv(reps, file.path(out_dir, "replicates.csv"), row.names = FALSE)

# Monte Carlo standard error of a proportion over replicates
mcse <- function(p, n) sqrt(p * (1 - p) / n)
key <- interaction(reps$study, reps$n_dev_lineages, reps$predictor, reps$metric, drop = TRUE, lex.order = TRUE)
summ <- do.call(rbind, lapply(split(reps, key), function(d) {
  n <- sum(!is.na(d$lin_covers))
  ci <- mean(d$iso_covers, na.rm = TRUE)
  cl <- mean(d$lin_covers, na.rm = TRUE)
  data.frame(
    study = d$study[1], n_dev_lineages = d$n_dev_lineages[1], B = d$B[1],
    test_lineages = stats::median(d$n_test_lineages), predictor = d$predictor[1], metric = d$metric[1],
    replicates = n, mean_truth = mean(d$truth), sd_truth = stats::sd(d$truth),
    mean_error = mean(d$error), mcse_error = stats::sd(d$error) / sqrt(n),
    coverage_isolate = ci, mcse_isolate = mcse(ci, n),
    coverage_lineage = cl, mcse_lineage = mcse(cl, n),
    width_isolate = mean(d$iso_width, na.rm = TRUE), width_lineage = mean(d$lin_width, na.rm = TRUE),
    stringsAsFactors = FALSE
  )
}))
summ <- summ[order(summ$study != "lineages", summ$metric, summ$predictor, summ$n_dev_lineages), ]
rownames(summ) <- NULL
utils::write.csv(summ, file.path(out_dir, "summary.csv"), row.names = FALSE)

info <- c(
  paste("Run finished:", format(Sys.time(), "%Y-%m-%d %H:%M %Z")),
  paste("Duration (minutes):", round(as.numeric(difftime(Sys.time(), started, units = "mins")), 1)),
  paste("Replicates per cell:", replicates), paste("Bootstrap replicates:", B, "(check:", B_check, ")"),
  paste("Development lineages:", paste(sizes, collapse = ", ")),
  paste("Settings:", paste(names(settings), unlist(settings), sep = " = ", collapse = ", ")),
  paste("AMRvalid version:", as.character(utils::packageVersion("AMRvalid"))),
  paste("R version:", R.version.string)
)
writeLines(info, file.path(out_dir, "run_info.txt"))
print(summ[, c("study", "test_lineages", "predictor", "metric", "mean_error", "coverage_isolate",
               "coverage_lineage", "width_isolate", "width_lineage")], digits = 3, row.names = FALSE)
