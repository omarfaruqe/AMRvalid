# AMRvalid simulation study: optimism of a realistic learner
#
# Does a ridge logistic regression on the causal marker plus lineage-specific
# accessory genes (see run_extension.R) also look better under a random split
# than on new lineages? No bootstrap is needed: for each replicate the
# internal test AUC is compared with the AUC on 200 external lineages, under
# the random and the lineage-held-out design, in the three scenarios of the
# main study.
#
# Usage (from the package root):
#   Rscript simulation/run_ridge_optimism.R [replicates] [cores]
# Outputs go to simulation/results/extension/.

args <- commandArgs(trailingOnly = TRUE)
replicates <- if (length(args) >= 1) as.integer(args[1]) else 200L
cores <- if (length(args) >= 2) as.integer(args[2]) else max(1L, parallel::detectCores() - 1L)

if (file.exists("DESCRIPTION") && requireNamespace("pkgload", quietly = TRUE)) {
  suppressMessages(pkgload::load_all(".", quiet = TRUE))
} else {
  library(AMRvalid)
}
out_dir <- file.path("simulation", "results", "extension")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

lineage_sds <- c(0.5, 1.5, 2.5)
settings <- list(n_lineages = 40, isolates_per_lineage = 25, external_lineages = 200,
                 marker_effect = 3, intercept = -1.5, test_fraction = 0.2,
                 n_accessory = 30, accessory_flip = 0.05, ridge_lambda = 1)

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
accessory_genes <- function(lineage, n_genes, flip) {
  lins <- unique(lineage)
  profile <- matrix(stats::rbinom(length(lins) * n_genes, 1, 0.5), nrow = length(lins),
                    dimnames = list(lins, NULL))
  g <- profile[lineage, , drop = FALSE]
  abs(g - matrix(stats::rbinom(length(g), 1, flip), nrow = nrow(g)))
}
auc <- function(p, truth) {
  y <- truth == "R"
  r <- rank(p)
  (sum(r[y]) - sum(y) * (sum(y) + 1) / 2) / (sum(y) * sum(!y))
}

one_replicate <- function(r, lsd) {
  seed <- 7e6 + 1e5 * match(lsd, lineage_sds) + r
  sim <- amr_simulate(n_lineages = settings$n_lineages, isolates_per_lineage = settings$isolates_per_lineage,
                      external_lineages = settings$external_lineages, marker_effect = settings$marker_effect,
                      lineage_sd = lsd, intercept = settings$intercept,
                      test_fraction = settings$test_fraction, return_distances = FALSE, seed = seed)
  iso <- sim$isolates
  set.seed(seed + 500000)
  X <- cbind(marker = iso$marker, accessory_genes(iso$lineage, settings$n_accessory, settings$accessory_flip))
  rownames(X) <- iso$isolate_id
  out <- list()
  for (design in c("random", "lineage")) {
    train <- sim$train_manifest$isolate_id[sim$train_manifest$model_id == paste0("marker/", design)]
    y <- as.integer(iso$truth[match(train, iso$isolate_id)] == "R")
    beta <- ridge_logit(X[train, , drop = FALSE], y, settings$ridge_lambda)
    te <- sim$predictions[sim$predictions$model_id == paste0("marker/", design), ]
    p <- stats::plogis(drop(cbind(1, X[te$isolate_id, , drop = FALSE]) %*% beta))
    int <- te$dataset_id == "internal"
    out[[design]] <- data.frame(lineage_sd = lsd, replicate = r, predictor = "ridge", design = design,
                                internal_auc = auc(p[int], te$truth[int]),
                                true_auc = auc(p[!int], te$truth[!int]))
  }
  do.call(rbind, out)
}

res <- list()
for (lsd in lineage_sds) {
  run <- function(r) one_replicate(r, lsd)
  res[[length(res) + 1]] <- do.call(rbind, if (cores > 1 && .Platform$OS.type == "unix")
    parallel::mclapply(seq_len(replicates), run, mc.cores = cores) else lapply(seq_len(replicates), run))
}
reps <- do.call(rbind, res)
reps$optimism <- reps$internal_auc - reps$true_auc
utils::write.csv(reps, file.path(out_dir, "ridge_optimism_replicates.csv"), row.names = FALSE)
key <- interaction(reps$lineage_sd, reps$design, drop = TRUE, lex.order = TRUE)
summ <- do.call(rbind, lapply(split(reps, key), function(d) data.frame(
  lineage_sd = d$lineage_sd[1], predictor = "ridge", design = d$design[1], replicates = nrow(d),
  mean_internal_auc = mean(d$internal_auc), mean_true_auc = mean(d$true_auc),
  mean_optimism = mean(d$optimism), mcse_optimism = stats::sd(d$optimism) / sqrt(nrow(d)),
  optimism_q05 = unname(stats::quantile(d$optimism, 0.05)),
  optimism_q95 = unname(stats::quantile(d$optimism, 0.95)))))
rownames(summ) <- NULL
utils::write.csv(summ, file.path(out_dir, "ridge_optimism_summary.csv"), row.names = FALSE)
print(summ, digits = 3, row.names = FALSE)
