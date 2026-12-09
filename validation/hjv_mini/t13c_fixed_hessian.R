# T13c: a bootstrap sample estimated by nlminb with the full-sample Hessian held fixed.
# Usage: Rscript t13c_fixed_hessian.R <case> <lib_dir> <first sample> <last sample>
#        Rscript t13c_fixed_hessian.R summary
# Cases: s3a_20000, s3_5000, s1_5000 (those of t13b_bootstrap_start.R, which must have run for the same samples).
# The start is the full-sample estimate. nlminb receives the analytical gradient and, as its Hessian at every
# point, the inverse of the full-sample covariance (cov_free of the full-sample fit). No Hessian is evaluated.
# The reference of a sample is its fit with the analytical Hessian, results/t13/boot_<case>_always/sample_<b>.rds.
# One process on one core holds the C++ model of the sample: the rows drawn, weighted by their frequency.
# The script calls stats::nlminb directly, with the bounds and limits of estimate_model_rcpp().
args <- commandArgs(trailingOnly = TRUE); csv <- "results/t13/t13c_fixed_hessian.csv"
if (args[1] == "summary") {
  x <- read.csv(csv); x <- x[!duplicated(x[c("case", "sample")], fromLast = TRUE), ]
  for (i in seq_len(nrow(x))) with(x[i, ], cat(sprintf(
    "%-10s sample %d | fixed Hessian: conv %d (%s), %2d it (%2d f, %2d g), %6.1f s on one core | loglik gap %.2e, est gap max %.2e SE (%s), median %.2e SE | harness loglik gap %.1e\n",
    case, sample, convergence, message, iterations, fn, gr, wall, loglik_gap, est_gap_max, est_gap_param, est_gap_median, harness_gap)))
  quit(save = "no")
}
case <- args[1]; lib <- args[2]; first <- as.integer(args[3]); last <- as.integer(args[4])
suppressMessages(library(factorana, lib.loc = lib)); ver <- as.character(packageVersion("factorana", lib.loc = lib))
stopifnot(packageVersion("factorana", lib.loc = lib) >= "1.8.7")
source("model_r.R")
extra <- NULL
full <- NULL
if (case == "s1_5000") {
  dat <- read.csv("data/mini_5000.csv"); ms <- build_mini_system(dat, 1); full <- readRDS("results/r_s1_5000.rds")$fit
} else if (case == "s3_5000") {
  dat <- read.csv("data/mini_5000.csv"); ms <- build_mini_system(dat, 3, readRDS("results/r_s1_5000.rds")$fit)
} else if (case == "s3a_20000") {
  dat <- read.csv("data/mini_20000.csv"); ms <- build_mini_system(dat, 3, readRDS("results/r_s1_20000.rds")$fit)
  fs <- readRDS("results/t8big/r_scores_post_20000.rds")
  extra <- list(factor_scores = as.matrix(fs[, c("factor_1", "factor_2", "factor_3")]),
                factor_ses = as.matrix(fs[, c("se_factor_1", "se_factor_2", "se_factor_3")]),
                factor_vars = c(factor_var_1 = 1, factor_var_2 = 1, factor_var_3 = 1))
} else stop("unknown case ", case)
if (is.null(full)) full <- readRDS(sprintf("results/t11/%s_newton.rds", case))
stopifnot(full$convergence == 0, !is.null(full[["cov_free"]]))
fi <- as.integer(full$free_idx); nf <- length(fi); x_full <- unname(full$estimates[fi])
H_fixed <- solve(full$cov_free); H_fixed <- (H_fixed + t(H_fixed)) / 2     # Hessian of minus the log-likelihood, full sample
samples <- generate_bootstrap_samples(dat, R = 20, seed = 13)              # the samples of t13b_bootstrap_start.R
init <- factorana:::initialize_parameters(ms, dat, verbose = FALSE); p0 <- init$init_params
meta <- factorana:::build_parameter_metadata(ms)
cons <- factorana:::setup_parameter_constraints(ms, p0, meta, init$factor_variance_fixed, verbose = FALSE)
stopifnot(identical(as.integer(cons$free_idx), fi))
lower <- cons$lower_bounds_free; upper <- cons$upper_bounds_free
for (b in first:last) {
  ref <- readRDS(sprintf("results/t13/boot_%s_always/sample_%d.rds", case, b)); stopifnot(ref$convergence == 0)
  w <- samples$weights[, b]; keep <- w > 0L
  fm_ptr <- initialize_factor_model_cpp(ms, as.matrix(dat[keep, , drop = FALSE]), 8L, p0)
  if (!is.null(extra)) set_adaptive_quadrature_cpp(fm_ptr, extra$factor_scores[keep, , drop = FALSE], extra$factor_ses[keep, , drop = FALSE],
                                                   extra$factor_vars, 0.5, 8L, verbose = FALSE)
  set_observation_weights_cpp(fm_ptr, as.numeric(w[keep]))
  ll <- function(x) evaluate_loglik_only_cpp(fm_ptr, x)
  gr <- function(x) evaluate_likelihood_cpp(fm_ptr, x, compute_gradient = TRUE, compute_hessian = FALSE)$gradient
  # The harness holds the objective of the package fit: the log-likelihood at the estimates of the reference
  harness_gap <- abs(ll(unname(ref$estimates[fi])) - ref$loglik); stopifnot(harness_gap < 1e-5)
  t0 <- Sys.time()
  opt <- stats::nlminb(start = x_full, objective = function(x) -ll(x), gradient = function(x) -gr(x),
                       hessian = function(x) H_fixed, lower = lower, upper = upper,
                       control = list(trace = 0, eval.max = 5000, iter.max = 10000))
  wall <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  gap <- abs(opt$par - ref$estimates[fi]) / ref$std_errors[fi]
  row <- data.frame(case = case, version = ver, sample = b, n_free = nf, convergence = opt$convergence, message = opt$message,
                    iterations = opt$iterations, fn = opt$evaluations[["function"]], gr = opt$evaluations[["gradient"]],
                    wall = round(wall, 1), loglik = sprintf("%.6f", -opt$objective), ref_loglik = sprintf("%.6f", ref$loglik),
                    loglik_gap = abs(-opt$objective - ref$loglik), est_gap_max = max(gap), est_gap_param = names(gap)[which.max(gap)],
                    est_gap_median = median(gap), max_gradient = max(abs(gr(opt$par))), harness_gap = harness_gap)
  write.table(row, csv, sep = ",", row.names = FALSE, col.names = !file.exists(csv), append = file.exists(csv), qmethod = "double")
  cat(sprintf("T13c %s sample %d [%s]: convergence %d (%s), %d iterations (%d f, %d g), %.1f s | loglik gap %.2e, est gap max %.2e SE (%s), final max |gradient| %.2e\n",
              case, b, ver, opt$convergence, opt$message, opt$iterations, row$fn, row$gr, wall, row$loglik_gap, row$est_gap_max,
              row$est_gap_param, row$max_gradient))
}
